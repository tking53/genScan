#include <algorithm>
#include <cmath>
#include <iomanip>
#include <sstream>
#include <stdexcept>

#include "Render.hpp"
#include "Session.hpp"

namespace Viewer {
	bool Session::FitCommand(const CommandLine& cmd) {
		const std::string& v = cmd.verb;
		FitSetup& f = this->Fit;
		auto number = [&](size_t ii) {
			double value = 0.0;
			if (ii >= cmd.args.size() or not this->Syms.Number(cmd.args[ii], value)) {
				throw std::runtime_error(v + " needs a number as argument " + std::to_string(ii + 1));
			}
			return value;
		};
		auto has = [&](size_t ii) {
			double value = 0.0;
			return ii < cmd.args.size() and this->Syms.Number(cmd.args[ii], value);
		};
		// the peaks with x in [X1, X2], all when the range is not given
		auto inrange = [&](size_t start) {
			std::vector<size_t> idx;
			double lo = -1e300, hi = 1e300;
			if (has(start) and has(start + 1)) {
				lo = std::min(number(start), number(start + 1));
				hi = std::max(number(start), number(start + 1));
			}
			for (size_t ii = 0; ii < f.peaks.size(); ++ii) {
				if (f.peaks[ii].x >= lo and f.peaks[ii].x <= hi) {
					idx.push_back(ii);
				}
			}
			return idx;
		};
		auto redrawfit = [&]() {
			for (size_t ii = 0; ii < this->Windows.size(); ++ii) {
				if (this->Windows[ii].fitdisplay and not this->Windows[ii].layers.empty()) {
					this->ShowWindow(ii, true);
				}
			}
		};
		if (v == "PZOT") {
			f.peaks.clear();
			redrawfit();
		} else if (v == "PK") {
			if (cmd.args.empty()) {
				throw std::runtime_error("PK needs X,W,ASLO,ASHI");
			}
			// one peak per group of four numbers, W ASLO ASHI may be left out for the last one
			for (size_t ii = 0; ii < cmd.args.size(); ii += 4) {
				FitPeak p;
				p.x = number(ii);
				p.w = has(ii + 1) ? number(ii + 1) : f.StdWidth(p.x);
				p.aslo = has(ii + 2) ? number(ii + 2) : f.aslo;
				p.ashi = has(ii + 3) ? number(ii + 3) : f.ashi;
				f.peaks.push_back(p);
			}
			std::sort(f.peaks.begin(), f.peaks.end(), [](const FitPeak& a, const FitPeak& b) { return a.x < b.x; });
			redrawfit();
		} else if (v == "BZOT") {
			f.bkgpoints.clear();
			redrawfit();
		} else if (v == "BACK") {
			for (size_t ii = 0; ii + 1 < cmd.args.size(); ii += 2) {
				f.bkgpoints.push_back({number(ii), number(ii + 1)});
			}
			std::sort(f.bkgpoints.begin(), f.bkgpoints.end());
			redrawfit();
		} else if (v == "SKIP") {
			f.skip.clear();
			for (size_t ii = 0; ii + 1 < cmd.args.size() and f.skip.size() < 4; ii += 2) {
				f.skip.push_back({number(ii), number(ii + 1)});
			}
		} else if (v == "FW") {
			f.fwa = number(0);
			f.fwb = has(1) ? number(1) : 0.0;
			f.fwc = has(2) ? number(2) : 0.0;
		} else if (v == "WLIM") {
			f.fwlo = number(0);
			f.fwhi = number(1);
		} else if (v == "ASYM") {
			f.aslo = number(0);
			f.ashi = has(1) ? number(1) : 0.0;
		} else if (v == "ALIM") {
			f.falo = number(0);
			f.fahi = number(1);
		} else if (v == "NBC") {
			f.nbc = std::clamp(static_cast<int>(number(0)), 0, 10);
		} else if (v == "WOOD") {
			std::string on = cmd.Upper(0);
			if (on != "ON" and on != "OFF") {
				throw std::runtime_error("WOOD ON or WOOD OFF");
			}
			f.wood = on == "ON";
		} else if (v == "ECAL") {
			f.eco = number(0);
			f.eca = has(1) ? number(1) : 1.0;
			f.ecb = has(2) ? number(2) : 0.0;
			f.hasecal = true;
		} else if (v == "DPX") {
			f.xstep = number(0);
			f.dxmax = has(1) ? number(1) : f.dxmax;
		} else if (v == "DEL") {
			f.del = number(0);
			f.delfac = has(1) ? number(1) : f.delfac;
			f.ndel = has(2) ? static_cast<int>(number(2)) : f.ndel;
			this->Out("DEL sets the first step of the widths and asymmetries, Minuit2 picks the later steps itself");
		} else if (v == "VB") {
			f.fixedbkg = false;
			f.snipbkg = false;
		} else if (v == "FB") {
			f.fixedbkg = true;
			f.snipbkg = false;
		} else if (v == "SB") {
			// the SNIP background : ITER N, SMOOTH M, DEC, SCALE, ADD N
			int iter = 0, smooth = 0, add = 0;
			bool dec = false, free = false;
			auto whole = [&](size_t ii, const std::string& usage, int lowest) {
				if (not has(ii)) {
					throw std::runtime_error(usage);
				}
				const double x = number(ii);
				if (x < lowest or x != std::floor(x)) {
					throw std::runtime_error(usage);
				}
				return static_cast<int>(x);
			};
			for (size_t ii = 0; ii < cmd.args.size(); ++ii) {
				const std::string o = cmd.Upper(ii);
				if (o == "ITER") {
					iter = whole(++ii, "ITER N : the largest SNIP window in bins, 1 or more", 1);
				} else if (o == "SMOOTH") {
					smooth = whole(++ii, "SMOOTH M : the bins averaged before clipping, 1 (none) or more", 1);
				} else if (o == "ADD") {
					add = whole(++ii, "ADD N : 0 to 3 polynomial terms on top of the SNIP background", 0);
					if (add > 3) {
						throw std::runtime_error("ADD N : 0 to 3 polynomial terms on top of the SNIP background");
					}
				} else if (o == "DEC") {
					dec = true;
				} else if (o == "SCALE") {
					free = true;
				} else {
					throw std::runtime_error("SB [ITER N] [SMOOTH M] [DEC] [SCALE] [ADD N] : " + cmd.args[ii] + " is not an option");
				}
			}
			f.snipbkg = true;
			f.fixedbkg = false;
			f.snipiter = iter;
			f.snipsmooth = smooth;
			f.snipadd = add;
			f.snipdec = dec;
			f.snipscale = free;
			this->Out("SB : the fits take the SNIP background of the whole plot (ITER " + (iter > 0 ? std::to_string(iter) : std::string("2 FWHM")) + ", SMOOTH " + (smooth > 0 ? std::to_string(smooth) : std::string("3/4 ITER")) + (dec ? ", DEC" : "") + ")" + (free ? ", its size free" : ", fixed") + (add > 0 ? ", " + std::to_string(add) + " polynomial terms on top" : "") + " ; FB or VB go back");
		} else if (v == "VX" or v == "VW" or v == "VALO" or v == "VAHI") {
			Vary kind;
			if (not ParseVary(cmd.Upper(0), kind)) {
				throw std::runtime_error(v + " takes UIND, CIND, ULOC, CLOC or FIX");
			}
			(v == "VX" ? f.vx : v == "VW" ? f.vw : v == "VALO" ? f.valo : f.vahi) = kind;
		} else if (v == "MON") {
			f.markers = true;
			redrawfit();
		} else if (v == "MOF") {
			f.markers = false;
			redrawfit();
		} else if (v == "DFI") {
			f.dispmode = 0;
		} else if (v == "DPK") {
			f.dispmode = 1;
		} else if (v == "DPPB") {
			f.dispmode = 2;
		} else if (v == "PKBASE") {
			// where the peaks drawn on their own (GFIT, DPK) start : at zero or at the lowest point of the background
			const std::string where = cmd.Upper(0);
			if (where == "LOW") {
				f.peaklow = true;
			} else if (where == "ZERO") {
				f.peaklow = false;
			} else {
				throw std::runtime_error("PKBASE ZERO (the peaks start at 0) or PKBASE LOW (at the lowest point of the background)");
			}
			this->Out(f.peaklow ? "the peaks are drawn from the lowest point of the background" : "the peaks are drawn from zero");
			redrawfit();
		} else if (v == "KPPL") {
			std::string kind = cmd.Upper(0);
			f.kppl = kind == "NONE" ? 0 : kind == "ALL" ? 2 : 1;
		} else if (v == "FIT" or v == "GFIT" or v == "RFIT" or v == "LFIT") {
			FitMethod m = v == "FIT" ? FitMethod::FIT : v == "GFIT" ? FitMethod::GFIT : v == "RFIT" ? FitMethod::RFIT : FitMethod::LFIT;
			this->RunFit(cmd, m);
		} else if (v == "DF") {
			std::optional<std::pair<double, double>> range;
			if (has(0) and has(1)) {
				range = std::make_pair(number(0), number(1));
			}
			this->ShowFit(0, range);
		} else if (v == "DC") {
			this->ShowFit(static_cast<int>(number(0)), std::nullopt);
		} else if (v == "PRP") {
			std::ostringstream out;
			double lo = has(0) ? number(0) : -1e300, hi = has(1) ? number(1) : 1e300;
			out << "  PK         X       FW     ASLO     ASHI  fixed  on\n";
			for (size_t ii = 0; ii < f.peaks.size(); ++ii) {
				const auto& p = f.peaks[ii];
				if (p.x < lo or p.x > hi) {
					continue;
				}
				out << std::setw(4) << ii + 1 << std::setw(10) << FormatValue(p.x, 7) << std::setw(9) << FormatValue(p.w, 5) << std::setw(9) << FormatValue(p.aslo, 4) << std::setw(9) << FormatValue(p.ashi, 4) << "  " << (p.fixx ? "X" : "-") << (p.fixw ? "W" : "-") << (p.fixl ? "L" : "-") << (p.fixh ? "H" : "-") << "   " << (p.on ? "on" : "off");
				if (p.reli) {
					out << "  reli " << FormatValue(*p.reli);
				}
				out << "\n";
			}
			this->Out(out.str());
		} else if (v == "PRB") {
			std::string text = "background points :";
			for (const auto& b : f.bkgpoints) {
				text += " (" + FormatValue(b.first) + ", " + FormatValue(b.second) + ")";
			}
			this->Out(text);
		} else if (v == "FSTAT") {
			std::ostringstream out;
			out << "FW " << FormatValue(f.fwa) << "," << FormatValue(f.fwb) << "," << FormatValue(f.fwc) << "  WLIM " << FormatValue(f.fwlo) << "," << FormatValue(f.fwhi) << "  ASYM " << FormatValue(f.aslo) << "," << FormatValue(f.ashi) << "  ALIM " << FormatValue(f.falo) << "," << FormatValue(f.fahi) << "\n";
			out << "NBC " << f.nbc << "  WOOD " << (f.wood ? "ON" : "OFF") << "  " << (f.snipbkg ? "SB" + std::string(f.snipscale ? " SCALE" : "") + (f.snipadd > 0 ? " ADD " + std::to_string(f.snipadd) : "") : f.fixedbkg ? "FB" : "VB") << "  DPX " << FormatValue(f.xstep) << "," << FormatValue(f.dxmax) << "  DEL " << FormatValue(f.del) << "\n";
			out << "VX " << VaryName(f.vx) << "  VW " << VaryName(f.vw) << "  VALO " << VaryName(f.valo) << "  VAHI " << VaryName(f.vahi) << "  RELI " << (f.relion ? "ON" : "OFF") << "\n";
			out << (f.dispmode == 0 ? "DFI" : f.dispmode == 1 ? "DPK" : "DPPB") << "  PKBASE " << (f.peaklow ? "LOW" : "ZERO") << "\n";
			out << f.peaks.size() << " peaks, " << f.bkgpoints.size() << " background points, " << f.skip.size() << " skip regions";
			if (f.fitlo and f.fithi) {
				out << ", fit region " << FormatValue(*f.fitlo) << " to " << FormatValue(*f.fithi);
			}
			this->Out(out.str());
		} else if (v == "DR" or v == "PR") {
			const FitResult& r = f.last;
			if (not r.valid) {
				throw std::runtime_error("there is no fit yet");
			}
			std::ostringstream out;
			auto energy = [&](double x) {
				if (f.hasecal) {
					return f.eco + f.eca * x + f.ecb * x * x;
				}
				return this->Energy(x);
			};
			out << "TIT$ " << r.hist << " fit " << FormatValue(r.lo) << " to " << FormatValue(r.hi) << ", " << r.npoints << " points, " << r.nfree << " parameters" << (r.converged ? "" : ", the search did not converge") << "\n";
			out << "  PK         X       dX         E      FWHM     ASLO     ASHI          AREA     PCE\n";
			for (size_t k = 0; k < r.peaks.size(); ++k) {
				const auto& p = r.peaks[k];
				const double pce = p.area != 0.0 ? 100.0 * p.darea / std::fabs(p.area) : 0.0;
				out << (v == "PR" ? "FIT$" : "    ") << std::setw(4) << k + 1 << std::setw(10) << FormatValue(p.x, 7) << std::setw(9) << FormatValue(p.dx, 3) << std::setw(10) << FormatValue(energy(p.x), 7) << std::setw(10) << FormatValue(p.w, 5) << std::setw(9) << FormatValue(p.aslo, 4) << std::setw(9) << FormatValue(p.ashi, 4) << std::setw(14) << FormatValue(p.area, 8) << std::setw(8) << FormatValue(pce, 3) << (p.atx ? "  at DXMAX" : "") << (p.atw ? "  at WLIM" : "") << (p.atasym ? "  at ALIM" : "") << "\n";
			}
			std::ostringstream limits;
			{
				// a parameter left at its limit : the limit decides it, not the data
				std::string atx, atw, ata;
				for (size_t k = 0; k < r.peaks.size(); ++k) {
					atx += r.peaks[k].atx ? " " + std::to_string(k + 1) : "";
					atw += r.peaks[k].atw ? " " + std::to_string(k + 1) : "";
					ata += r.peaks[k].atasym ? " " + std::to_string(k + 1) : "";
				}
				if (not atx.empty()) {
					limits << "\nwarning : peak" << atx << " ended DXMAX (" << FormatValue(f.dxmax, 4) << ") from its start : its position and error are those of the limit, DPX STEP,DXMAX widens it";
				}
				if (not atw.empty()) {
					limits << "\nwarning : peak" << atw << " ended with its width at WLIM (" << FormatValue(f.fwlo, 3) << " to " << FormatValue(f.fwhi, 3) << " times the start) : WLIM LO,HI widens it, FW sets the start";
				}
				if (not ata.empty()) {
					limits << "\nwarning : peak" << ata << " ended with an asymmetry at ALIM (" << FormatValue(f.falo, 3) << " to " << FormatValue(f.fahi, 3) << " times the start) : ALIM LO,HI widens it";
				}
			}
			out << "QFN " << FormatValue(r.qfn, 5) << "  (chi2 " << FormatValue(r.chi2, 6) << " for " << r.npoints - r.nfree << " degrees of freedom)";
			out << limits.str();
			if (r.snip) {
				out << "\nBGD$ SNIP (ITER " << r.snipiter << ", SMOOTH " << r.snipsmooth << ")";
				if (r.snipfree) {
					out << " x " << FormatValue(r.snipscale, 5) << " +- " << FormatValue(r.dsnipscale, 3);
				} else {
					out << " fixed : the area errors are those of the counts, the background has none";
				}
			}
			if (not r.fixedbkg and not r.bkg.empty()) {
				out << (r.snip ? " +" : "\nBGD$") << " (t = (x - " << FormatValue(r.center) << ") / " << FormatValue(r.scale) << ")";
				for (size_t j = 0; j < r.bkg.size(); ++j) {
					out << " " << FormatValue(r.bkg[j], 6) << (j > 0 ? " t^" + std::to_string(j) : "");
				}
			}
			if (r.woodon) {
				// the jog : one size for all the peaks, the step of each in % of its height
				out << "\nWOOD$ step under the peaks (the background above a peak less below it, % of the peak height) :";
				for (size_t k = 0; k < r.peaks.size(); ++k) {
					double pc = 0.0, dpc = 0.0;
					r.Step(k, pc, dpc);
					out << " " << k + 1 << " " << FormatValue(pc, 4) << " +- " << FormatValue(dpc, 3) << " %";
				}
				double pc = 0.0, dpc = 0.0;
				if (r.Step(0, pc, dpc) and std::fabs(pc) < 2.0 * dpc) {
					out << " (not significant : WOOD OFF fits as well)";
				}
			}
			for (int s = 0; s < 2; ++s) {
				double rel = 0.0, sig = 0.0;
				if (r.BesideOff(s, rel, sig)) {
					out << "\nwarning : " << (s == 0 ? "below" : "above") << " the peaks the data are " << FormatValue(100.0 * std::fabs(rel), 3) << " % " << (rel > 0 ? "over" : "under") << " the SNIP background (" << FormatValue(std::fabs(sig), 3) << " sigma, " << r.besiden[s] << " points) : an edge or a shape within ITER " << r.snipiter << " bins of the peaks ; a smaller SB ITER, SB ADD N, or VB";
				}
			}
			if (v == "PR") {
				this->ToLog(out.str());
				if (f.kppl == 2) {
					// KPPL ALL : the data, the fit and the background of every channel of the fit
					auto his = this->Fetch(this->LastDS.empty() ? 'N' : this->LastDS.front().code, r.hist);
					std::ostringstream comp;
					comp << "PLT$          x        data         fit  background";
					const TAxis* ax = his->GetXaxis();
					for (int ii = std::max(1, ax->FindFixBin(r.lo)); ii <= std::min(ax->GetNbins(), ax->FindFixBin(r.hi)); ++ii) {
						const double x = ax->GetBinCenter(ii);
						comp << "\nPLT$ " << std::setw(10) << FormatValue(x, 7) << std::setw(12) << FormatValue(his->GetBinContent(ii), 8) << std::setw(12) << FormatValue(r.Total(x), 8) << std::setw(12) << FormatValue(r.Background(x) + r.Wood(x), 8);
					}
					this->ToLog(comp.str());
				}
				this->Out("the fit results are in genviewer.log");
			} else {
				this->Out(out.str());
			}
		} else if (v == "SAV" or v == "SAX" or v == "SAW" or v == "SAL" or v == "SAH") {
			const FitResult& r = f.last;
			if (not r.valid) {
				throw std::runtime_error("there is no fit yet");
			}
			size_t first = 1, last = r.peaks.size();
			if (has(0)) {
				first = static_cast<size_t>(std::max(1.0, number(0)));
				last = has(1) ? static_cast<size_t>(number(1)) : first;
			}
			for (size_t k = first; k <= last and k <= r.peaks.size(); ++k) {
				const auto& rp = r.peaks[k - 1];
				if (rp.lib >= f.peaks.size()) {
					continue;
				}
				FitPeak& p = f.peaks[rp.lib];
				if (v == "SAV" or v == "SAX") {
					p.x = rp.x;
				}
				if (v == "SAV" or v == "SAW") {
					p.w = rp.w;
				}
				if (v == "SAV" or v == "SAL") {
					p.aslo = rp.aslo;
				}
				if (v == "SAV" or v == "SAH") {
					p.ashi = rp.ashi;
				}
			}
			std::sort(f.peaks.begin(), f.peaks.end(), [](const FitPeak& a, const FitPeak& b) { return a.x < b.x; });
		} else if (v == "SET-" or v == "SETW" or v == "SETL" or v == "SETH") {
			auto idx = inrange(0);
			for (size_t ii : idx) {
				FitPeak& p = f.peaks[ii];
				if (v == "SET-") {
					p.w = f.StdWidth(p.x);
					p.aslo = f.aslo;
					p.ashi = f.ashi;
				} else if (v == "SETW") {
					if (has(2)) {
						const double wa = number(2), wb = has(3) ? number(3) : 0.0, wc = has(4) ? number(4) : 0.0;
						p.w = wa + wb * std::sqrt(std::max(p.x, 0.0)) + wc * p.x;
					} else {
						p.w = f.StdWidth(p.x);
					}
				} else if (v == "SETL") {
					p.aslo = has(2) ? number(2) : f.aslo;
				} else {
					p.ashi = has(2) ? number(2) : f.ashi;
				}
			}
			this->Out(v + " changed " + std::to_string(idx.size()) + " peaks");
		} else if (v == "RELI") {
			std::string what = cmd.Upper(0);
			if (what == "ZOT") {
				for (auto& p : f.peaks) {
					p.reli.reset();
				}
			} else if (what == "OFF") {
				f.relion = false;
			} else if (what == "ON") {
				f.relion = true;
			} else {
				const int k = f.Nearest(number(0));
				if (k < 0) {
					throw std::runtime_error("the peak library is empty");
				}
				f.peaks[static_cast<size_t>(k)].reli = number(1);
			}
		} else {
			return false;
		}
		return true;
	}

	void Session::RunFit(const CommandLine& cmd, FitMethod method) {
		FitSetup& f = this->Fit;
		// FIT ID,ILO,IHI or FIT ID X (the fit region of the cursor), FIT alone fits the DS display
		std::vector<Ref> refs;
		double lo = 0.0, hi = 0.0;
		bool cursor = false;
		std::vector<std::string> args = cmd.args;
		if (not args.empty() and ToUpper(args.back()) == "X") {
			cursor = true;
			args.pop_back();
		}
		CommandLine idpart;
		idpart.args = args;
		double v1 = 0.0, v2 = 0.0;
		if (args.size() >= 3 and this->Syms.Number(args[args.size() - 2], v1) and this->Syms.Number(args.back(), v2)) {
			lo = v1;
			hi = v2;
			idpart.args.resize(args.size() - 2);
		} else {
			cursor = true;
		}
		refs = this->ResolveIDs(idpart, 0, 'N', false);
		if (refs.empty()) {
			refs = this->LastDS;
		}
		if (refs.empty()) {
			throw std::runtime_error(cmd.verb + " needs an ID, " + cmd.verb + " ID,ILO,IHI or " + cmd.verb + " ID X");
		}
		if (cursor) {
			if (not f.fitlo or not f.fithi) {
				throw std::runtime_error("set the fit region with the [ and ] cursor keys, or give ILO,IHI");
			}
			lo = *f.fitlo;
			hi = *f.fithi;
		}
		auto his = this->FetchRef(refs.front());
		std::string message;
		FitResult r = DoFit(*his, lo, hi, f, method, message);
		if (not message.empty()) {
			this->Out(message);
		}
		if (not r.valid) {
			throw std::runtime_error("the fit failed");
		}
		f.last = r;
		r.hist = refs.front().name;
		this->AddCalPeaks(r);
		CommandLine dr;
		dr.verb = "DR";
		this->FitCommand(dr);
		try {
			this->FcsvRecord(r, refs.front().code, refs.front().name, method);
		} catch (const std::exception& e) {
			// the fit stands, the row did not go to the file
			this->Error(std::string("FCSV : ") + e.what());
		}
		// draw it on the window that shows this plot, or the active one
		size_t target = this->ActiveWindow;
		for (size_t ii = 0; ii < this->Windows.size(); ++ii) {
			const Window& w = this->Windows[ii];
			if (w.fitdisplay and not w.layers.empty() and w.layers.front().name == refs.front().name) {
				target = ii;
			}
		}
		Window& w = this->Windows[target];
		if (w.layers.empty() or w.layers.front().name != refs.front().name) {
			this->ActiveWindow = target;
			this->LastDS = {refs.front()};
			this->Display({refs.front()}, false, false, true);
		}
		// zoomed in on the fit range, with a tenth of it on each side as DF does
		Window& shown = this->Windows[target];
		shown.showfit = true;
		shown.showpeak = 0;
		shown.hasview = true;
		const double margin = 0.1 * (r.hi - r.lo);
		shown.xlo = r.lo - margin;
		shown.xhi = r.hi + margin;
		this->ShowWindow(target, true);
	}

	void Session::ShowFit(int peak, std::optional<std::pair<double, double>> range) {
		const FitResult& r = this->Fit.last;
		if (not r.valid) {
			throw std::runtime_error("there is no fit yet");
		}
		if (peak < 0 or peak > static_cast<int>(r.peaks.size())) {
			throw std::runtime_error("the last fit has peaks 1 to " + std::to_string(r.peaks.size()));
		}
		Window& w = this->Windows[this->ActiveWindow];
		Ref ref{'N', r.hist, 1.0};
		if (not this->LastDS.empty() and this->LastDS.front().name == r.hist) {
			ref = this->LastDS.front();
		}
		auto his = this->FetchRef(ref);
		w.layers.clear();
		Layer l;
		l.code = ref.code;
		l.name = ref.name;
		if (peak > 0) {
			// DC : the peak and its residual, the data less the background and the other peaks
			const size_t k = static_cast<size_t>(peak - 1);
			for (int ii = 1; ii <= his->GetNbinsX(); ++ii) {
				const double x = his->GetBinCenter(ii);
				double others = r.Background(x) + r.Wood(x);
				for (size_t j = 0; j < r.peaks.size(); ++j) {
					if (j != k) {
						others += r.Peak(j, x);
					}
				}
				his->SetBinContent(ii, his->GetBinContent(ii) - others);
			}
			w.title = this->Describe(ref) + " peak " + std::to_string(peak) + " and residual";
		} else {
			w.title = this->Describe(ref) + " fit";
		}
		l.hist = std::move(his);
		w.layers.push_back(std::move(l));
		w.is2d = false;
		w.fitdisplay = true;
		w.showfit = true;
		w.showpeak = peak;
		w.hasview = true;
		const double pad = 0.1 * (r.hi - r.lo);
		w.xlo = range ? std::min(range->first, range->second) : r.lo - pad;
		w.xhi = range ? std::max(range->first, range->second) : r.hi + pad;
		this->Draw->DrawWindow(this->ActiveWindow, w, this->Settings, this->Bananas, this->Fit);
	}
} // namespace Viewer
