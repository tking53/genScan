#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <sstream>
#include <stdexcept>

#include "Render.hpp"
#include "Session.hpp"

namespace Viewer {
	namespace {
		/// the top of h in lo..hi, smoothed over k bins either side
		double Top(const TH1& h, double lo, double hi, int k) {
			const int b1 = std::max(1, h.FindFixBin(lo)), b2 = std::min(h.GetNbinsX(), h.FindFixBin(hi));
			double best = -1.0, at = 0.5 * (lo + hi);
			for (int b = b1 + k; b <= b2 - k; ++b) {
				double s = 0.0;
				for (int j = b - k; j <= b + k; ++j) {
					s += h.GetBinContent(j);
				}
				if (s > best) {
					best = s;
					at = h.GetBinCenter(b);
				}
			}
			return at;
		}

		std::string Full(double value) {
			std::ostringstream out;
			out << std::setprecision(10) << value;
			return out.str();
		}

		std::string MethodName(FitMethod m) {
			return m == FitMethod::FIT ? "FIT" : m == FitMethod::LFIT ? "LFIT" : "GFIT";
		}
	} // namespace

	void Session::MfitRun(const CommandLine& cmd) {
		FitSetup& f = this->Fit;
		std::optional<FitMethod> method;
		bool track = false;
		double minimum = 100.0;
		std::vector<std::string> args;
		for (size_t ii = 0; ii < cmd.args.size(); ++ii) {
			const std::string up = cmd.Upper(ii);
			if (up == "GFIT" or up == "FIT" or up == "LFIT") {
				method = up == "FIT" ? FitMethod::FIT : up == "LFIT" ? FitMethod::LFIT : FitMethod::GFIT;
			} else if (up == "TRACK") {
				track = true;
			} else if (up == "MIN") {
				if (ii + 1 >= cmd.args.size() or not this->Syms.Number(cmd.args[ii + 1], minimum)) {
					throw std::runtime_error("MIN N : the counts a plot needs in the region");
				}
				++ii;
			} else {
				args.push_back(cmd.args[ii]);
			}
		}
		// the region : the last two numbers, else the [ ] region
		double lo = 0.0, hi = 0.0, a = 0.0, b = 0.0;
		CommandLine idpart;
		idpart.args = args;
		if (args.size() >= 3 and this->Syms.Number(args[args.size() - 2], a) and this->Syms.Number(args.back(), b)) {
			lo = std::min(a, b);
			hi = std::max(a, b);
			idpart.args.resize(args.size() - 2);
		} else {
			if (not f.fitlo or not f.fithi) {
				throw std::runtime_error("MFIT IDS ILO,IHI : give the region as the last two numbers, or set it with the [ and ] keys");
			}
			lo = *f.fitlo;
			hi = *f.fithi;
		}
		if (idpart.args.empty()) {
			throw std::runtime_error("MFIT IDS ILO,IHI [GFIT|FIT] [TRACK] [MIN N] : the plots, as D takes them");
		}
		const auto refs = this->ResolveIDs(idpart, 0, 'N', false);
		if (refs.empty()) {
			throw std::runtime_error("no plots for " + idpart.args.front());
		}
		// the method of the last fit unless one is given (RFIT starts from the last fit, so FIT)
		FitMethod m = method.value_or(f.last.valid ? f.last.method : FitMethod::GFIT);
		if (m == FitMethod::RFIT) {
			m = FitMethod::FIT;
		}
		this->MfitLib.clear();
		for (size_t k = 0; k < f.peaks.size(); ++k) {
			if (f.peaks[k].on and f.peaks[k].x >= lo and f.peaks[k].x <= hi) {
				this->MfitLib.push_back(k);
			}
		}
		if (this->MfitLib.empty()) {
			throw std::runtime_error("no library peaks in " + FormatValue(lo, 6) + " to " + FormatValue(hi, 6) + " : PK X puts one there (PRP lists them)");
		}
		this->Mfit.clear();
		this->MfitLo = lo;
		this->MfitHi = hi;
		this->MfitMethod = m;
		this->MfitTrack = track;
		const std::vector<FitPeak> library = f.peaks;
		std::optional<double> reftop;
		for (const auto& ref : refs) {
			MfitRow row;
			row.code = ref.code;
			row.name = ref.name;
			std::unique_ptr<TH1> his;
			try {
				his = this->FetchRef(ref);
			} catch (const std::exception& e) {
				if (refs.size() == 1) {
					throw;
				}
				row.status = "not found";
				this->Mfit.push_back(row);
				continue;
			}
			if (his->GetDimension() != 1) {
				row.status = "not 1D";
				this->Mfit.push_back(row);
				continue;
			}
			// TRACK : the library and the region moved by how far the top of this plot is from the top of the first
			double shift = 0.0;
			if (track) {
				const int k = std::max(1, static_cast<int>(std::lround(0.25 * f.StdWidth(0.5 * (lo + hi)) / his->GetBinWidth(1))));
				const double top = Top(*his, lo, hi, k);
				if (not reftop) {
					reftop = top;
				}
				shift = top - *reftop;
			}
			row.shift = shift;
			const int b1 = std::max(1, his->FindFixBin(lo + shift)), b2 = std::min(his->GetNbinsX(), his->FindFixBin(hi + shift));
			row.counts = his->Integral(b1, b2);
			if (row.counts < minimum) {
				row.status = "empty";
				this->Mfit.push_back(row);
				continue;
			}
			FitSetup fs = f;
			for (auto& p : fs.peaks) {
				p.x += shift;
			}
			std::string message;
			const FitResult r = DoFit(*his, lo + shift, hi + shift, fs, m, message);
			if (not r.valid) {
				row.status = "fit failed";
				this->Mfit.push_back(row);
				continue;
			}
			row.chi2 = r.chi2;
			row.ndf = r.npoints - r.nfree;
			bool pinned = false, nopeak = false;
			for (const auto& q : r.peaks) {
				MfitPeak p;
				p.lib = q.lib;
				p.x = q.x;
				p.dx = q.dx;
				p.w = q.w;
				p.dw = q.dw;
				p.area = q.area;
				p.darea = q.darea;
				double pc = 0.0, dpc = 0.0;
				if (r.Step(static_cast<size_t>(&q - r.peaks.data()), pc, dpc)) {
					p.step = pc;
					p.dstep = dpc;
				}
				if (f.hasecal) {
					p.e = f.eco + f.eca * q.x + f.ecb * q.x * q.x;
				}
				// at a limit of the fit : the position DXMAX from its start, a width at WLIM (FIT starts from the library width)
				const FitPeak& start = fs.peaks[q.lib];
				const bool xfree = fs.vx != Vary::FIX and not start.fixx;
				const bool wfree = fs.vw != Vary::FIX and not start.fixw;
				if (xfree and std::fabs(q.x - start.x) >= 0.999 * fs.dxmax) {
					p.pinned = true;
				}
				if (wfree and m == FitMethod::FIT and start.w > 0.0 and (q.w <= 1.001 * fs.fwlo * start.w or q.w >= 0.999 * fs.fwhi * start.w)) {
					p.pinned = true;
				}
				pinned = pinned or p.pinned;
				// a peak that is not there : its area not above 3 errors
				nopeak = nopeak or not (p.area > 0.0 and p.area > 3.0 * p.darea);
				row.peaks.push_back(p);
			}
			double rel0 = 0.0, sig0 = 0.0, rel1 = 0.0, sig1 = 0.0;
			const bool bkgoff = r.BesideOff(0, rel0, sig0) or r.BesideOff(1, rel1, sig1);
			row.status = nopeak ? "no peak" : pinned ? "pinned" : bkgoff ? "bkg off" : (row.ndf > 0 and row.chi2 / row.ndf > 5.0) ? "poor fit" : "ok";
			this->Mfit.push_back(row);
		}
		f.peaks = library;
		std::map<std::string, int> counts;
		for (const auto& r : this->Mfit) {
			++counts[r.status];
		}
		std::ostringstream out;
		out << "MFIT : " << MethodName(m) << " of " << this->MfitLib.size() << (this->MfitLib.size() == 1 ? " peak" : " peaks") << " in " << FormatValue(lo, 6) << " to " << FormatValue(hi, 6) << (track ? " (TRACK)" : "") << ", " << this->Mfit.size() << " plots";
		for (const auto& [status, n] : counts) {
			out << ", " << n << " " << status;
		}
		if (counts.count("pinned")) {
			out << "\npinned : a position DXMAX (" << FormatValue(f.dxmax, 4) << ") from its start or a width at WLIM ; DPX STEP,DXMAX widens it, TRACK follows gain differences";
		}
		if (counts.count("bkg off")) {
			out << "\nbkg off : SB's SNIP background is off the data beside the peaks (an edge within ITER) ; SHOW N and DR give the side, a smaller SB ITER, SB ADD N or VB";
		}
		out << "\nMFIT shows the table, MFIT DRAW X the positions, MFIT SHOW N one plot";
		this->Out(out.str());
		this->ToLog(out.str());
		this->MfitTable();
	}

	void Session::MfitTable() {
		if (this->Mfit.empty()) {
			this->Out("no MFIT yet, MFIT IDS ILO,IHI fits the library peaks in each plot");
			return;
		}
		const bool energy = this->Fit.hasecal;
		bool steps = false;
		for (const auto& r : this->Mfit) {
			for (const auto& p : r.peaks) {
				steps = steps or p.step.has_value();
			}
		}
		std::ostringstream out;
		out << std::setw(4) << "#" << "  " << std::left << std::setw(22) << "plot" << std::right << std::setw(11) << "counts" << std::setw(10) << "chi2/ndf" << std::setw(4) << "pk" << std::setw(11) << "x" << std::setw(10) << "dx";
		if (energy) {
			out << std::setw(11) << "E";
		}
		out << std::setw(10) << "FWHM" << std::setw(10) << "dFWHM" << std::setw(13) << "area" << std::setw(9) << "darea" << (steps ? "   step %" : "") << "  status";
		for (size_t ii = 0; ii < this->Mfit.size(); ++ii) {
			const MfitRow& r = this->Mfit[ii];
			const std::string plot = (r.code == 'N' ? std::string() : std::string(1, r.code) + " ") + r.name;
			if (r.peaks.empty()) {
				out << "\n" << std::setw(4) << ii + 1 << "  " << std::left << std::setw(22) << plot << std::right << std::setw(11) << FormatValue(r.counts, 7) << std::setw(10) << "" << std::setw(4) << "-" << std::string((energy ? 84 : 73) + (steps ? 18 : 0), ' ') << "  " << r.status;
				continue;
			}
			for (size_t k = 0; k < r.peaks.size(); ++k) {
				const MfitPeak& p = r.peaks[k];
				out << "\n";
				if (k == 0) {
					out << std::setw(4) << ii + 1 << "  " << std::left << std::setw(22) << plot << std::right << std::setw(11) << FormatValue(r.counts, 7) << " " << std::setw(9) << (r.ndf > 0 ? FormatValue(r.chi2 / r.ndf, 4) : std::string("-"));
				} else {
					out << std::string(4 + 2 + 22 + 11 + 10, ' ');
				}
				out << std::setw(4) << k + 1 << std::setw(11) << FormatValue(p.x, 7) << " " << std::setw(9) << FormatValue(p.dx, 3);
				if (energy) {
					out << std::setw(11) << (p.e ? FormatValue(*p.e, 7) : std::string("-"));
				}
				out << " " << std::setw(9) << FormatValue(p.w, 5) << " " << std::setw(9) << FormatValue(p.dw, 3) << " " << std::setw(12) << FormatValue(p.area, 7) << " " << std::setw(8) << (p.area != 0.0 ? FormatValue(100.0 * p.darea / std::fabs(p.area), 3) + "%" : std::string("-"));
				if (steps) {
					out << " " << std::setw(17) << (p.step ? FormatValue(*p.step, 3) + " +- " + FormatValue(*p.dstep, 2) : std::string("-"));
				}
				if (k == 0) {
					out << "  " << r.status << (r.dropped ? " (dropped)" : "") << (r.shift != 0.0 ? " shift " + FormatValue(r.shift, 4) : std::string());
				} else if (p.pinned) {
					out << "  (this peak)";
				}
			}
		}
		this->Out(out.str());
	}

	void Session::MfitCommand(const CommandLine& cmd) {
		const std::string what = cmd.args.empty() ? std::string() : cmd.Upper(0);
		if (what.empty()) {
			this->MfitTable();
			return;
		}
		const bool sub = what == "DRAW" or what == "SHOW" or what == "DROP" or what == "CLR" or what == "WRITE";
		if (not sub) {
			this->MfitRun(cmd);
			return;
		}
		if (what == "CLR") {
			this->Mfit.clear();
			this->Out("the MFIT table is empty");
			return;
		}
		if (this->Mfit.empty()) {
			throw std::runtime_error("no MFIT yet");
		}
		auto row = [&](size_t ii) -> MfitRow& {
			double n = 0.0;
			if (ii >= cmd.args.size() or not this->Syms.Number(cmd.args[ii], n) or n < 1 or n > this->Mfit.size()) {
				throw std::runtime_error("MFIT " + what + " N : N is a plot of the table (MFIT lists them)");
			}
			return this->Mfit[static_cast<size_t>(n) - 1];
		};
		if (what == "DROP") {
			MfitRow& r = row(1);
			r.dropped = true;
			this->Out("MFIT : " + r.name + " left out of DRAW");
		} else if (what == "SHOW") {
			MfitRow& r = row(1);
			// the normal fit of that plot, the library moved as MFIT moved it
			FitSetup& f = this->Fit;
			const std::vector<FitPeak> library = f.peaks;
			for (auto& p : f.peaks) {
				p.x += r.shift;
			}
			CommandLine fit;
			fit.verb = MethodName(this->MfitMethod);
			fit.args = {std::string(1, r.code), r.name, Full(this->MfitLo + r.shift), Full(this->MfitHi + r.shift)};
			try {
				this->RunFit(fit, this->MfitMethod);
			} catch (...) {
				f.peaks = library;
				throw;
			}
			f.peaks = library;
		} else if (what == "DRAW") {
			std::string q = "X";
			size_t peak = 1;
			bool rel = false;
			for (size_t ii = 1; ii < cmd.args.size(); ++ii) {
				const std::string up = cmd.Upper(ii);
				double n = 0.0;
				if (up == "X" or up == "FWHM" or up == "AREA" or up == "CHI" or up == "E" or up == "STEP") {
					q = up;
				} else if (up == "REL") {
					rel = true;
				} else if (this->Syms.Number(cmd.args[ii], n) and n >= 1) {
					peak = static_cast<size_t>(n);
				} else {
					throw std::runtime_error("MFIT DRAW X|E|FWHM|AREA|CHI|STEP [N] [REL] : peak N (1), REL divided by the first plot");
				}
			}
			if (q == "E" and not this->Fit.hasecal) {
				throw std::runtime_error("MFIT DRAW E needs ECAL");
			}
			if (q == "STEP" and not this->Fit.wood) {
				throw std::runtime_error("MFIT DRAW STEP needs WOOD ON (the step under the peaks)");
			}
			RateCurve good, flagged;
			good.label = "ok";
			flagged.label = "flagged (MFIT lists why)";
			std::optional<double> first;
			for (size_t ii = 0; ii < this->Mfit.size(); ++ii) {
				const MfitRow& r = this->Mfit[ii];
				if (r.dropped) {
					continue;
				}
				double v = 0.0, dv = 0.0;
				if (q == "CHI") {
					if (r.ndf <= 0) {
						continue;
					}
					v = r.chi2 / r.ndf;
				} else {
					if (r.peaks.size() < peak) {
						continue;
					}
					const MfitPeak& p = r.peaks[peak - 1];
					if (q == "STEP" and not p.step) {
						continue;
					}
					v = q == "X" ? p.x : q == "E" ? p.e.value_or(0.0) : q == "FWHM" ? p.w : q == "STEP" ? *p.step : p.area;
					dv = q == "X" ? p.dx : q == "E" ? std::fabs(this->Fit.eca + 2.0 * this->Fit.ecb * p.x) * p.dx : q == "FWHM" ? p.dw : q == "STEP" ? *p.dstep : p.darea;
				}
				if (rel) {
					if (not first) {
						first = v;
					}
					if (*first == 0.0) {
						throw std::runtime_error("REL : the first value is 0");
					}
					v /= *first;
					dv /= std::fabs(*first);
				}
				RateCurve& c = r.status == "ok" ? good : flagged;
				c.t.push_back(static_cast<double>(ii + 1));
				c.r.push_back(v);
				c.dr.push_back(dv);
			}
			if (this->Windows.empty()) {
				this->Windows.resize(this->Draw->NumWindows() == 0 ? 1 : this->Draw->NumWindows());
			}
			Window& w = this->Windows[this->ActiveWindow];
			w = Window();
			w.graphs.push_back(good);
			if (not flagged.t.empty()) {
				w.graphs.push_back(flagged);
			}
			w.graphx = "plot (MFIT lists them)";
			w.graphy = (q == "CHI" ? std::string("chi2/ndf") : q == "STEP" ? "step % of peak " + std::to_string(peak) : q + " of peak " + std::to_string(peak)) + (rel ? " / the first" : "");
			w.title = "MFIT : " + w.graphy;
			this->ShowWindow(this->ActiveWindow, true);
		} else if (what == "WRITE") {
			if (cmd.args.size() < 2) {
				throw std::runtime_error("MFIT WRITE file.txt [REPL]");
			}
			const std::string path = cmd.args[1];
			if (std::filesystem::exists(path) and not (cmd.args.size() > 2 and cmd.Upper(2) == "REPL")) {
				throw std::runtime_error(path + " is there already, MFIT WRITE " + path + " REPL writes over it");
			}
			std::ofstream o(path);
			if (not o) {
				throw std::runtime_error("unable to write " + path);
			}
			o << "# MFIT " << MethodName(this->MfitMethod) << " in " << Full(this->MfitLo) << " " << Full(this->MfitHi) << (this->MfitTrack ? " TRACK" : "") << "\n";
			o << "# index code plot counts chi2 ndf shift peak x dx e w dw area darea pinned step dstep status (step : % of the peak height, WOOD ON)\n";
			for (size_t ii = 0; ii < this->Mfit.size(); ++ii) {
				const MfitRow& r = this->Mfit[ii];
				const std::string head = std::to_string(ii + 1) + " " + std::string(1, r.code) + " " + r.name + " " + Full(r.counts) + " " + Full(r.chi2) + " " + std::to_string(r.ndf) + " " + Full(r.shift);
				const std::string status = " \"" + r.status + (r.dropped ? " dropped" : "") + "\"";
				if (r.peaks.empty()) {
					o << head << " 0 nan nan nan nan nan nan nan 0 nan nan" << status << "\n";
				}
				for (size_t k = 0; k < r.peaks.size(); ++k) {
					const MfitPeak& p = r.peaks[k];
					o << head << " " << k + 1 << " " << Full(p.x) << " " << Full(p.dx) << " " << (p.e ? Full(*p.e) : std::string("nan")) << " " << Full(p.w) << " " << Full(p.dw) << " " << Full(p.area) << " " << Full(p.darea) << " " << (p.pinned ? 1 : 0) << " " << (p.step ? Full(*p.step) + " " + Full(*p.dstep) : std::string("nan nan")) << status << "\n";
				}
			}
			this->Out("MFIT : " + std::to_string(this->Mfit.size()) + " plots to " + path);
		}
	}
} // namespace Viewer
