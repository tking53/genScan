#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <sstream>
#include <stdexcept>

#include "TH2.h"

#include "Buffers.hpp"
#include "Render.hpp"
#include "Session.hpp"

namespace Viewer {
	namespace {
		struct PeakFit {
			bool ok = false;
			double x = 0.0, dx = 0.0, fwhm = 0.0, area = 0.0;
		};

		/// one gaussian on a line in lo..hi, started at x with width w
		PeakFit FitOne(const TH1D& h, double lo, double hi, double x, double w) {
			// the start : the top of the slice smoothed over half a width, inside the window
			{
				const int b1 = std::max(1, h.FindFixBin(lo)), b2 = std::min(h.GetNbinsX(), h.FindFixBin(hi));
				const int k = std::max(1, static_cast<int>(std::lround(0.25 * w / h.GetBinWidth(1))));
				double best = -1.0;
				for (int b = b1 + k; b <= b2 - k; ++b) {
					double s = 0.0;
					for (int j = b - k; j <= b + k; ++j) {
						s += h.GetBinContent(j);
					}
					if (s > best) {
						best = s;
						x = h.GetBinCenter(b);
					}
				}
			}
			// FIT, not GFIT : GFIT starts from the width of the tallest bin, a spike when a slice has few counts ;
			// the position may move over the whole window, the width from a quarter to four times the start
			FitSetup fs;
			FitPeak p;
			p.x = x;
			p.w = w;
			fs.peaks = {p};
			fs.dxmax = 0.5 * (hi - lo);
			fs.xstep = std::max(0.2, 0.02 * w);
			fs.fwlo = 0.25;
			fs.fwhi = 4.0;
			std::string message;
			const FitResult r = DoFit(h, lo, hi, fs, FitMethod::FIT, message);
			PeakFit out;
			if (not r.valid or r.peaks.empty()) {
				return out;
			}
			const auto& q = r.peaks.front();
			out.ok = q.dx > 0.0 and q.x > lo and q.x < hi and q.w > 0.0;
			out.x = q.x;
			out.dx = q.dx;
			out.fwhm = q.w;
			out.area = q.area;
			return out;
		}

		double Median(std::vector<double> v) {
			std::sort(v.begin(), v.end());
			const size_t n = v.size();
			return n == 0 ? 0.0 : (n % 2 ? v[n / 2] : 0.5 * (v[n / 2 - 1] + v[n / 2]));
		}

		std::string Full(double value) {
			std::ostringstream out;
			out << std::setprecision(10) << value;
			return out.str();
		}
	} // namespace

	std::unique_ptr<TH1D> Session::DriftProjection(const DriftSlice& s, const std::string& name) {
		auto his = this->Fetch(this->DriftCode, this->DriftPlot);
		auto* h2 = dynamic_cast<TH2*>(his.get());
		if (h2 == nullptr) {
			throw std::runtime_error(this->DriftPlot + " is not 2D any more");
		}
		std::unique_ptr<TH1D> p(this->DriftTimeX ? h2->ProjectionY(name.c_str(), s.blo, s.bhi) : h2->ProjectionX(name.c_str(), s.blo, s.bhi));
		p->SetDirectory(nullptr);
		return p;
	}

	void Session::DriftRun(const CommandLine& cmd) {
		size_t start = 0;
		char kf = 'N';
		if (not cmd.args.empty() and cmd.Upper(0).size() == 1 and std::string("NOPQRSMT").find(cmd.Upper(0)[0]) != std::string::npos) {
			kf = cmd.Upper(0)[0];
			start = 1;
		}
		const std::string usage = "DRIFT [kf] ID PEAK X [PEAK2 X2] [WIN LO,HI] [FWHM W] [MIN N | SLICE N] [REF E [E2] | FIRST | ALL] [TRACK] [X]";
		if (start >= cmd.args.size()) {
			throw std::runtime_error(usage);
		}
		CommandLine idpart;
		idpart.args = {std::string(1, kf), cmd.args[start]};
		const auto refs = this->ResolveIDs(idpart, 0, kf, false);
		if (refs.size() != 1) {
			throw std::runtime_error("DRIFT takes one 2D plot, " + cmd.args[start] + " is " + std::to_string(refs.size()));
		}
		std::optional<double> peak, peak2, wlo, whi, fwhm, minimum, slice, ref1, ref2;
		std::string refmode = "ALL";
		bool track = false, timex = false;
		auto number = [&](size_t ii, const std::string& what) {
			double v = 0.0;
			if (ii >= cmd.args.size() or not this->Syms.Number(cmd.args[ii], v)) {
				throw std::runtime_error(what);
			}
			return v;
		};
		for (size_t ii = start + 1; ii < cmd.args.size(); ++ii) {
			const std::string up = cmd.Upper(ii);
			if (up == "PEAK") {
				peak = number(ii + 1, "PEAK X : where the peak is, in x units");
				++ii;
			} else if (up == "PEAK2") {
				peak2 = number(ii + 1, "PEAK2 X : a second peak, for a gain and an offset");
				++ii;
			} else if (up == "WIN") {
				const double a = number(ii + 1, "WIN LO,HI : the fit window of PEAK");
				const double b = number(ii + 2, "WIN LO,HI : the fit window of PEAK");
				wlo = std::min(a, b);
				whi = std::max(a, b);
				ii += 2;
			} else if (up == "FWHM") {
				fwhm = number(ii + 1, "FWHM W : the width of the peak to start from, in x units");
				++ii;
			} else if (up == "MIN") {
				minimum = number(ii + 1, "MIN N : the counts a slice needs in the window");
				++ii;
			} else if (up == "SLICE") {
				slice = number(ii + 1, "SLICE N : N time bins a slice");
				if (*slice < 1) {
					throw std::runtime_error("SLICE N : 1 or more");
				}
				++ii;
			} else if (up == "REF") {
				if (ii + 1 < cmd.args.size() and (cmd.Upper(ii + 1) == "FIRST" or cmd.Upper(ii + 1) == "ALL")) {
					refmode = cmd.Upper(ii + 1);
					++ii;
				} else {
					ref1 = number(ii + 1, "REF E [E2], REF FIRST or REF ALL");
					refmode = "E";
					++ii;
					double v = 0.0;
					if (ii + 1 < cmd.args.size() and this->Syms.Number(cmd.args[ii + 1], v)) {
						ref2 = v;
						++ii;
					}
				}
			} else if (up == "FIRST" or up == "ALL") {
				refmode = up;
			} else if (up == "TRACK") {
				track = true;
			} else if (up == "X") {
				timex = true;
			} else if (up == "Y") {
				timex = false;
			} else {
				throw std::runtime_error(usage + ", not " + cmd.args[ii]);
			}
		}
		if (not peak) {
			throw std::runtime_error("DRIFT needs PEAK X, the peak to follow");
		}
		if (peak2 and refmode == "E" and not ref2) {
			throw std::runtime_error("with PEAK2, REF takes the two energies (REF E E2)");
		}
		if (not peak2 and ref2) {
			throw std::runtime_error("REF E E2 is for two peaks, PEAK2 X2");
		}
		auto his = this->FetchRef(refs.front());
		auto* h2 = dynamic_cast<TH2*>(his.get());
		if (h2 == nullptr or his->InheritsFrom("TH2Poly")) {
			throw std::runtime_error(refs.front().name + " is not a 2D plot with bins, DRIFT follows a peak through its time axis");
		}
		this->DriftPlot = refs.front().name;
		this->DriftCode = refs.front().code;
		this->DriftTimeX = timex;
		this->DriftTwo = peak2.has_value();
		const TAxis* ta = timex ? h2->GetXaxis() : h2->GetYaxis();
		const TAxis* ea = timex ? h2->GetYaxis() : h2->GetXaxis();
		const int nt = ta->GetNbins();
		// the whole plot first : where the peaks are and how wide
		std::unique_ptr<TH1D> all(timex ? h2->ProjectionY("__drift_all", 1, nt) : h2->ProjectionX("__drift_all", 1, nt));
		all->SetDirectory(nullptr);
		const double w0 = fwhm.value_or(this->Settings.findfwhm);
		auto whole = [&](double at, std::optional<double> lo, std::optional<double> hi, double& flo, double& fhi) {
			const double a = lo.value_or(at - 2.5 * w0), b = hi.value_or(at + 2.5 * w0);
			PeakFit f = FitOne(*all, a, b, at, w0);
			// a drifting peak is smeared in the whole plot : with TRACK, or a window given, start from PEAK and FWHM
			if (not f.ok and (track or lo)) {
				f.x = at;
				f.fwhm = w0;
				flo = a;
				fhi = b;
				return f;
			}
			if (not f.ok) {
				throw std::runtime_error("the peak at " + FormatValue(at, 6) + " could not be fitted in the whole of " + this->DriftPlot + " (" + FormatValue(a, 6) + " to " + FormatValue(b, 6) + ") : WIN LO,HI or FWHM W");
			}
			flo = lo.value_or(f.x - 2.5 * f.fwhm);
			fhi = hi.value_or(f.x + 2.5 * f.fwhm);
			return f;
		};
		const PeakFit sum1 = whole(*peak, wlo, whi, this->DriftLo, this->DriftHi);
		PeakFit sum2;
		if (peak2) {
			sum2 = whole(*peak2, std::nullopt, std::nullopt, this->DriftLo2, this->DriftHi2);
		}
		// the counts of time bin t in the window lo..hi of the energy axis
		auto window = [&](int t, double lo, double hi) {
			const int e1 = std::max(1, ea->FindFixBin(lo)), e2 = std::min(ea->GetNbins(), ea->FindFixBin(hi));
			double c = 0.0;
			for (int e = e1; e <= e2; ++e) {
				c += timex ? h2->GetBinContent(t, e) : h2->GetBinContent(e, t);
			}
			return c;
		};
		auto anywhere = [&](int t) { return window(t, ea->GetXmin(), ea->GetXmax()); };
		// the slices go from the first time bin with counts in the window to the last ; with TRACK the window moves,
		// so from the first to the last with counts anywhere
		int first = 0, last = 0;
		for (int t = 1; t <= nt; ++t) {
			const double c = track ? anywhere(t) : window(t, this->DriftLo, this->DriftHi);
			if (c > 0.0) {
				first = first == 0 ? t : first;
				last = t;
			}
		}
		if (first == 0) {
			throw std::runtime_error("no counts in the window " + FormatValue(this->DriftLo, 6) + " to " + FormatValue(this->DriftHi, 6) + " of " + this->DriftPlot);
		}
		const double need = minimum.value_or(slice ? 50.0 : 500.0);
		// the start width of the slice fits : FWHM when given, the whole plot smears a drifting peak
		const double sw1 = fwhm.value_or(sum1.fwhm), sw2 = fwhm.value_or(sum2.fwhm);
		const double half1 = 0.5 * (this->DriftHi - this->DriftLo), half2 = 0.5 * (this->DriftHi2 - this->DriftLo2);
		double at1 = track ? *peak : sum1.x, at2 = track ? peak2.value_or(0.0) : sum2.x;
		this->Drift.clear();
		DriftSlice cur;
		cur.blo = first;
		for (int t = first; t <= last; ++t) {
			const double lo1 = track ? at1 - half1 : this->DriftLo, hi1 = track ? at1 + half1 : this->DriftHi;
			cur.counts += window(t, lo1, hi1);
			const bool full = slice ? (t - cur.blo + 1 >= static_cast<int>(*slice)) : cur.counts >= need;
			if (not full and t != last) {
				continue;
			}
			cur.bhi = t;
			cur.tlo = ta->GetBinLowEdge(cur.blo);
			cur.thi = ta->GetBinUpEdge(cur.bhi);
			if (cur.counts < need) {
				cur.status = "low counts";
			} else {
				auto p = this->DriftProjection(cur, "__drift_slice");
				const PeakFit f1 = FitOne(*p, lo1, hi1, at1, sw1);
				PeakFit f2;
				if (peak2) {
					const double lo2 = track ? at2 - half2 : this->DriftLo2, hi2 = track ? at2 + half2 : this->DriftHi2;
					f2 = FitOne(*p, lo2, hi2, at2, sw2);
				}
				if (not f1.ok or (peak2 and not f2.ok)) {
					cur.status = "fit failed";
				} else {
					cur.fitted = true;
					cur.x = f1.x;
					cur.dx = f1.dx;
					cur.fwhm = f1.fwhm;
					cur.area = f1.area;
					cur.x2 = f2.x;
					cur.dx2 = f2.dx;
					cur.status = "ok";
					if (track) {
						at1 = f1.x;
						at2 = peak2 ? f2.x : at2;
					}
				}
			}
			this->Drift.push_back(cur);
			cur = DriftSlice();
			cur.blo = t + 1;
		}
		// the reference : an energy, the first good slice, or the whole plot
		double r1 = sum1.x, r2 = sum2.x;
		if (refmode == "ALL" and (not sum1.ok or (peak2 and not sum2.ok))) {
			throw std::runtime_error("the peak could not be fitted in the whole of " + this->DriftPlot + ", so REF ALL has nothing : REF FIRST or REF E");
		}
		if (refmode == "E") {
			r1 = *ref1;
			r2 = ref2.value_or(0.0);
		} else if (refmode == "FIRST") {
			auto it = std::find_if(this->Drift.begin(), this->Drift.end(), [](const DriftSlice& s) { return s.fitted; });
			if (it == this->Drift.end()) {
				throw std::runtime_error("no slice could be fitted, REF FIRST has nothing to start from");
			}
			r1 = it->x;
			r2 = it->x2;
		}
		this->DriftRef = r1;
		this->DriftRef2 = r2;
		for (auto& s : this->Drift) {
			if (not s.fitted) {
				continue;
			}
			if (peak2) {
				if (s.x2 == s.x) {
					s.status = "fit failed";
					s.fitted = false;
					continue;
				}
				s.factor = (r2 - r1) / (s.x2 - s.x);
				s.offset = r1 - s.factor * s.x;
				s.dfactor = std::fabs(s.factor) * std::sqrt(s.dx * s.dx + s.dx2 * s.dx2) / std::fabs(s.x2 - s.x);
			} else {
				s.factor = r1 / s.x;
				s.offset = 0.0;
				s.dfactor = std::fabs(s.factor) * s.dx / std::fabs(s.x);
			}
		}
		// a jump : one slice off both its neighbours the same way, by more than 3 errors and 3 spreads (MAD of the
		// steps from slice to slice) ; a real step in the gain moves the slices after it together and is not one
		std::vector<size_t> good;
		for (size_t ii = 0; ii < this->Drift.size(); ++ii) {
			if (this->Drift[ii].fitted) {
				good.push_back(ii);
			}
		}
		if (good.size() >= 5) {
			std::vector<double> steps;
			for (size_t k = 1; k < good.size(); ++k) {
				steps.push_back(std::fabs(this->Drift[good[k]].factor - this->Drift[good[k - 1]].factor));
			}
			const double spread = 1.4826 * Median(steps) / std::sqrt(2.0);
			for (size_t k = 1; k + 1 < good.size(); ++k) {
				DriftSlice& s = this->Drift[good[k]];
				const DriftSlice& a = this->Drift[good[k - 1]];
				const DriftSlice& b = this->Drift[good[k + 1]];
				const double da = s.factor - a.factor, db = s.factor - b.factor;
				const double ea = std::sqrt(s.dfactor * s.dfactor + a.dfactor * a.dfactor), eb = std::sqrt(s.dfactor * s.dfactor + b.dfactor * b.dfactor);
				if (da * db > 0.0 and std::fabs(da) > 3.0 * ea and std::fabs(db) > 3.0 * eb and std::fabs(da) > 3.0 * spread and std::fabs(db) > 3.0 * spread) {
					s.status = "jump";
				}
			}
		}
		std::map<std::string, int> counts;
		double flo = 0.0, fhi = 0.0;
		bool any = false;
		for (const auto& s : this->Drift) {
			++counts[s.status];
			if (s.fitted) {
				flo = any ? std::min(flo, s.factor) : s.factor;
				fhi = any ? std::max(fhi, s.factor) : s.factor;
				any = true;
			}
		}
		std::ostringstream out;
		out << "DRIFT " << this->DriftCode << " " << this->DriftPlot << " : the peak at " << FormatValue(sum1.x, 7) << (peak2 ? " and " + FormatValue(sum2.x, 7) : std::string()) << " (FWHM " << FormatValue(sum1.fwhm, 4) << " in the whole plot), window " << FormatValue(this->DriftLo, 6) << " to " << FormatValue(this->DriftHi, 6) << ", " << this->Drift.size() << " slices of " << ta->GetTitle();
		for (const auto& [status, n] : counts) {
			out << ", " << n << " " << status;
		}
		if (any) {
			out << "\nthe " << (peak2 ? "gains" : "factors") << " go from " << FormatValue(flo, 6) << " to " << FormatValue(fhi, 6) << " (reference " << (refmode == "E" ? "REF " + FormatValue(r1, 7) + (peak2 ? " " + FormatValue(r2, 7) : std::string()) : refmode == "FIRST" ? std::string("the first slice") : std::string("the whole plot")) << ")";
		}
		out << "\nDRIFT shows the table, DRIFT DRAW the factors, DRIFT FIX sums the slices corrected";
		this->Out(out.str());
		this->ToLog(out.str());
	}

	void Session::DriftTable() {
		if (this->Drift.empty()) {
			this->Out("no DRIFT yet, DRIFT [kf] ID PEAK X ... follows a peak through the time axis of a 2D plot");
			return;
		}
		std::ostringstream out;
		out << "DRIFT " << this->DriftCode << " " << this->DriftPlot << (this->DriftTwo ? " : x -> gain x + offset" : " : x -> factor x") << "\n";
		out << std::setw(5) << "#" << std::setw(12) << "t lo" << std::setw(12) << "t hi" << std::setw(11) << "counts" << std::setw(12) << "x" << std::setw(9) << "dx";
		if (this->DriftTwo) {
			out << std::setw(12) << "x2" << std::setw(9) << "dx2";
		}
		out << std::setw(10) << "FWHM" << std::setw(12) << (this->DriftTwo ? "gain" : "factor") << std::setw(10) << "error";
		if (this->DriftTwo) {
			out << std::setw(11) << "offset";
		}
		out << "  status";
		for (size_t ii = 0; ii < this->Drift.size(); ++ii) {
			const DriftSlice& s = this->Drift[ii];
			out << "\n" << std::setw(5) << ii + 1 << std::setw(12) << FormatValue(s.tlo, 7) << std::setw(12) << FormatValue(s.thi, 7) << std::setw(11) << FormatValue(s.counts, 7);
			if (s.fitted) {
				out << std::setw(12) << FormatValue(s.x, 7) << std::setw(9) << FormatValue(s.dx, 3);
				if (this->DriftTwo) {
					out << std::setw(12) << FormatValue(s.x2, 7) << std::setw(9) << FormatValue(s.dx2, 3);
				}
				out << std::setw(10) << FormatValue(s.fwhm, 4) << std::setw(12) << FormatValue(s.factor, 6) << std::setw(10) << FormatValue(s.dfactor, 3);
				if (this->DriftTwo) {
					out << std::setw(11) << FormatValue(s.offset, 5);
				}
			} else {
				out << std::setw(12) << "-" << std::setw(9) << "" << (this->DriftTwo ? std::string(21, ' ') : std::string()) << std::setw(10) << "" << std::setw(12) << "-" << std::setw(10) << "" << (this->DriftTwo ? std::string(11, ' ') : std::string());
			}
			out << "  " << s.status << (s.accepted ? " (accepted)" : "");
		}
		this->Out(out.str());
	}

	DriftSlice& Session::DriftFind(const CommandLine& cmd) {
		double n = 0.0;
		if (cmd.args.size() < 2 or not this->Syms.Number(cmd.args[1], n) or n < 1 or n > this->Drift.size()) {
			throw std::runtime_error("DRIFT " + cmd.Upper(0) + " N : N is a slice of the table (DRIFT lists them)");
		}
		return this->Drift[static_cast<size_t>(n) - 1];
	}

	void Session::DriftFix() {
		std::unique_ptr<TH1D> fixed, plain;
		int used = 0;
		double counts = 0.0, total = 0.0;
		for (const auto& s : this->Drift) {
			total += s.counts;
			if (not s.Good()) {
				continue;
			}
			auto p = this->DriftProjection(s, "__drift_fix");
			const double w = p->GetXaxis()->GetBinWidth(1), origin = p->GetXaxis()->GetXmin();
			// x -> factor x + offset in bins : c -> factor c + ((factor - 1) origin + offset) / w
			GainShift g;
			g.xi1 = 0.0;
			g.xi2 = 1.0;
			g.xf1 = ((s.factor - 1.0) * origin + s.offset) / w;
			g.xf2 = g.xf1 + s.factor;
			g.ncf = -1;
			auto shifted = ShiftGain(*p, g);
			if (not fixed) {
				fixed.reset(static_cast<TH1D*>(shifted->Clone((this->DriftPlot + "_fixed").c_str())));
				fixed->SetDirectory(nullptr);
				fixed->Reset();
				plain.reset(static_cast<TH1D*>(p->Clone((this->DriftPlot + "_sum").c_str())));
				plain->SetDirectory(nullptr);
				plain->Reset();
			}
			fixed->Add(shifted.get());
			plain->Add(p.get());
			++used;
			counts += s.counts;
		}
		if (not fixed) {
			throw std::runtime_error("no good slice to correct (DRIFT OK N takes a flagged one)");
		}
		const std::string fname = this->DriftPlot + "_fixed", sname = this->DriftPlot + "_sum";
		fixed->SetTitle((this->DriftPlot + " : " + std::to_string(used) + " slices corrected by DRIFT").c_str());
		plain->SetTitle((this->DriftPlot + " : the same " + std::to_string(used) + " slices as they are").c_str());
		// the peak in both, around where the reference puts it and where it was
		const double half = 0.5 * (this->DriftHi - this->DriftLo);
		double mean = 0.0, sw = 0.0;
		for (const auto& s : this->Drift) {
			if (s.Good()) {
				mean += s.x * s.counts;
				sw += s.counts;
			}
		}
		mean /= sw;
		const PeakFit a = FitOne(*plain, mean - half, mean + half, mean, half / 2.5);
		const PeakFit b = FitOne(*fixed, this->DriftRef - half, this->DriftRef + half, this->DriftRef, half / 2.5);
		this->Projections->Put(fname, *fixed);
		this->Projections->Put(sname, *plain);
		this->Display({{'P', fname, 1.0}, {'P', sname, 1.0}}, false, false, false);
		std::ostringstream out;
		out << "DRIFT FIX : " << used << " of " << this->Drift.size() << " slices (" << FormatValue(100.0 * counts / std::max(total, 1.0), 4) << "% of the counts in the window), P " << fname << " corrected and P " << sname << " as they are";
		if (a.ok and b.ok) {
			out << "\n  the peak : FWHM " << FormatValue(a.fwhm, 5) << " at " << FormatValue(a.x, 7) << " as they are, " << FormatValue(b.fwhm, 5) << " at " << FormatValue(b.x, 7) << " corrected";
		} else {
			out << "\n  the peak could not be fitted in " << (a.ok ? fname : sname) << ", GFIT it by hand";
		}
		this->Out(out.str());
		this->ToLog(out.str());
	}

	void Session::DriftCommand(const CommandLine& cmd) {
		const std::string what = cmd.args.empty() ? std::string() : cmd.Upper(0);
		if (what.empty()) {
			this->DriftTable();
			return;
		}
		const bool sub = what == "DRAW" or what == "SHOW" or what == "DROP" or what == "OK" or what == "FIX" or what == "WRITE" or what == "CLR";
		if (not sub) {
			this->DriftRun(cmd);
			return;
		}
		if (what == "CLR") {
			this->Drift.clear();
			this->Out("the DRIFT table is empty");
			return;
		}
		if (this->Drift.empty()) {
			throw std::runtime_error("no DRIFT yet");
		}
		if (what == "DROP" or what == "OK") {
			DriftSlice& s = this->DriftFind(cmd);
			if (what == "DROP") {
				s.dropped = true;
				s.status = "dropped";
			} else {
				if (not s.fitted) {
					throw std::runtime_error("slice " + cmd.args[1] + " has no fit to accept (" + s.status + ")");
				}
				s.accepted = true;
				s.dropped = false;
			}
			this->Out("DRIFT slice " + cmd.args[1] + (what == "DROP" ? " : left out of FIX" : " : accepted for FIX"));
		} else if (what == "SHOW") {
			DriftSlice& s = this->DriftFind(cmd);
			const std::string name = this->DriftPlot + "_t" + cmd.args[1];
			auto p = this->DriftProjection(s, name);
			this->Projections->Put(name, *p);
			this->Fit.peaks.clear();
			if (s.fitted) {
				this->Fit.AddPeak(s.x);
				if (this->DriftTwo) {
					this->Fit.AddPeak(s.x2);
				}
			}
			this->LastDS = {{'P', name, 1.0}};
			this->Display({{'P', name, 1.0}}, false, false, true);
			this->Out("DRIFT slice " + cmd.args[1] + " (" + FormatValue(s.tlo, 7) + " to " + FormatValue(s.thi, 7) + ") : " + s.status + (s.fitted ? ", the peak at " + FormatValue(s.x, 7) + " +- " + FormatValue(s.dx, 3) + ", FWHM " + FormatValue(s.fwhm, 4) : std::string()) + " ; GFIT P " + name + "," + FormatValue(this->DriftLo, 6) + "," + FormatValue(this->DriftHi, 6) + " fits it again");
		} else if (what == "DRAW") {
			const std::string q = cmd.args.size() > 1 ? cmd.Upper(1) : std::string("FACTOR");
			if (q != "X" and q != "FACTOR" and q != "FWHM") {
				throw std::runtime_error("DRIFT DRAW FACTOR (default), X (the centroid) or FWHM");
			}
			RateCurve good, flagged;
			good.label = "ok";
			flagged.label = "flagged (DRIFT lists why)";
			for (const auto& s : this->Drift) {
				if (not s.fitted) {
					continue;
				}
				RateCurve& c = s.Good() ? good : flagged;
				c.t.push_back(0.5 * (s.tlo + s.thi));
				c.r.push_back(q == "X" ? s.x : q == "FACTOR" ? s.factor : s.fwhm);
				c.dr.push_back(q == "X" ? s.dx : q == "FACTOR" ? s.dfactor : 0.0);
			}
			if (q == "FWHM") {
				good.dr.clear();
				flagged.dr.clear();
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
			auto his = this->Fetch(this->DriftCode, this->DriftPlot);
			const TAxis* ta = this->DriftTimeX ? his->GetXaxis() : his->GetYaxis();
			w.graphx = std::string(ta->GetTitle()).empty() ? std::string("time") : ta->GetTitle();
			w.graphy = q == "X" ? "centroid" : q == "FACTOR" ? (this->DriftTwo ? "gain" : "factor") : "FWHM";
			w.title = "DRIFT " + this->DriftPlot + " : " + w.graphy;
			this->ShowWindow(this->ActiveWindow, true);
		} else if (what == "FIX") {
			this->DriftFix();
		} else if (what == "WRITE") {
			if (cmd.args.size() < 2) {
				throw std::runtime_error("DRIFT WRITE file.txt [REPL]");
			}
			const std::string path = cmd.args[1];
			if (std::filesystem::exists(path) and not (cmd.args.size() > 2 and cmd.Upper(2) == "REPL")) {
				throw std::runtime_error(path + " is there already, DRIFT WRITE " + path + " REPL writes over it");
			}
			std::ofstream f(path);
			if (not f) {
				throw std::runtime_error("unable to write " + path);
			}
			f << "# DRIFT " << this->DriftCode << " " << this->DriftPlot << " : x -> factor x + offset, reference " << Full(this->DriftRef) << (this->DriftTwo ? " " + Full(this->DriftRef2) : std::string()) << "\n";
			f << "# t_lo t_hi counts x dx x2 dx2 fwhm factor dfactor offset good status\n";
			for (const auto& s : this->Drift) {
				f << Full(s.tlo) << " " << Full(s.thi) << " " << Full(s.counts);
				if (s.fitted) {
					f << " " << Full(s.x) << " " << Full(s.dx) << " " << Full(s.x2) << " " << Full(s.dx2) << " " << Full(s.fwhm) << " " << Full(s.factor) << " " << Full(s.dfactor) << " " << Full(s.offset);
				} else {
					f << " nan nan nan nan nan nan nan nan";
				}
				f << " " << (s.Good() ? "yes" : "no") << " \"" << s.status << "\"\n";
			}
			this->Out("DRIFT : " + std::to_string(this->Drift.size()) + " slices to " + path);
		}
	}
} // namespace Viewer
