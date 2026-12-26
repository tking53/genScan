#include <algorithm>
#include <cmath>
#include <ctime>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <set>
#include <sstream>
#include <stdexcept>

#include "TList.h"

#include "Render.hpp"
#include "Session.hpp"

namespace Viewer {
	namespace {
		/// a number written back in full, as a command reads it
		std::string Num(double value) {
			std::ostringstream out;
			out << std::setprecision(10) << value;
			return out.str();
		}

		/// a norm factor in an ID list needs its decimal point
		std::string Coef(double value) {
			std::string text = Num(value);
			if (text.find_first_of(".eE") == std::string::npos) {
				text += ".0";
			}
			return text;
		}

		/// solves the k x k system m a = v in place, m becomes its inverse ; false when singular
		bool Invert(std::vector<std::vector<double>>& m, std::vector<double>& v) {
			const size_t k = v.size();
			std::vector<std::vector<double>> inv(k, std::vector<double>(k, 0.0));
			for (size_t ii = 0; ii < k; ++ii) {
				inv[ii][ii] = 1.0;
			}
			for (size_t col = 0; col < k; ++col) {
				size_t pivot = col;
				for (size_t r = col + 1; r < k; ++r) {
					if (std::fabs(m[r][col]) > std::fabs(m[pivot][col])) {
						pivot = r;
					}
				}
				if (std::fabs(m[pivot][col]) < 1e-300) {
					return false;
				}
				std::swap(m[pivot], m[col]);
				std::swap(inv[pivot], inv[col]);
				std::swap(v[pivot], v[col]);
				const double d = m[col][col];
				for (size_t j = 0; j < k; ++j) {
					m[col][j] /= d;
					inv[col][j] /= d;
				}
				v[col] /= d;
				for (size_t r = 0; r < k; ++r) {
					if (r == col) {
						continue;
					}
					const double f = m[r][col];
					for (size_t j = 0; j < k; ++j) {
						m[r][j] -= f * m[col][j];
						inv[r][j] -= f * inv[col][j];
					}
					v[r] -= f * v[col];
				}
			}
			m = inv;
			return true;
		}

		/// the damm colour 1-7 (LAC, XYC) of a ROOT colour
		int Damm(int root) {
			for (int c = 1; c <= 7; ++c) {
				if (DammColor(c) == root) {
					return c;
				}
			}
			return 1;
		}

		/// a plot name that the command parser would split
		bool Splits(const std::string& name) {
			return name.find_first_of(" \t,();") != std::string::npos;
		}
	} // namespace

	void Session::AddCalPeaks(const FitResult& r) {
		std::vector<std::string> added, fixed;
		for (const auto& p : r.peaks) {
			if (not (p.dx > 0.0)) {
				fixed.push_back(FormatValue(p.x, 7));
				continue;
			}
			// the same peak fitted again : its entry takes the new position, the energy given stays
			auto it = std::find_if(this->CalPeaks.begin(), this->CalPeaks.end(), [&](const CalPeak& c) {
				return c.plot == r.hist and std::fabs(c.x - p.x) < std::max(0.5 * p.w, 3.0 * p.dx);
			});
			if (it != this->CalPeaks.end()) {
				it->x = p.x;
				it->dx = p.dx;
				it->fwhm = p.w;
			} else {
				this->CalPeaks.push_back({r.hist, p.x, p.dx, p.w, std::nullopt});
			}
			added.push_back(FormatValue(p.x, 7));
		}
		std::stable_sort(this->CalPeaks.begin(), this->CalPeaks.end(), [](const CalPeak& a, const CalPeak& b) { return a.x < b.x; });
		std::string text = "CALF list : " + std::to_string(this->CalPeaks.size()) + (this->CalPeaks.size() == 1 ? " peak" : " peaks") + " (CALF shows them)";
		if (not fixed.empty()) {
			text += ", the fixed positions " + fixed.front() + (fixed.size() > 1 ? " ..." : "") + " are not in it (no error)";
		}
		if (not added.empty() or not fixed.empty()) {
			this->Out(text);
		}
	}

	void Session::CalibrationFit() {
		std::vector<const CalPeak*> pts;
		for (const auto& c : this->CalPeaks) {
			if (c.energy) {
				pts.push_back(&c);
			}
		}
		const size_t k = static_cast<size_t>(this->CalDegree) + 1;
		if (pts.size() < k) {
			throw std::runtime_error("CALF DEG " + std::to_string(this->CalDegree) + " needs " + std::to_string(k) + " peaks with energies, " + std::to_string(pts.size()) + (pts.size() == 1 ? " has one" : " have one"));
		}
		for (size_t ii = 1; ii < pts.size(); ++ii) {
			if (not (*pts[ii]->energy > *pts[ii - 1]->energy)) {
				throw std::runtime_error("the energies must grow with the position : " + FormatValue(*pts[ii - 1]->energy, 8) + " at " + FormatValue(pts[ii - 1]->x, 7) + " and " + FormatValue(*pts[ii]->energy, 8) + " at " + FormatValue(pts[ii]->x, 7) + " (- skips a peak)");
			}
		}
		// t = x / scale keeps the sums of x^4 in range
		double scale = 0.0;
		for (const auto* p : pts) {
			scale = std::max(scale, std::fabs(p->x));
		}
		scale = scale > 0.0 ? scale : 1.0;
		// the error of each energy from the error of its position, through the slope of the calibration ;
		// the first pass takes the slope of the ends, the second the slope of the first fit
		const double slope0 = (*pts.back()->energy - *pts.front()->energy) / (pts.back()->x - pts.front()->x);
		std::vector<double> coef(k, 0.0);
		std::vector<std::vector<double>> cov;
		auto slopeAt = [&](double x, bool first) {
			if (first) {
				return slope0;
			}
			double s = coef[1] / scale;
			if (k > 2) {
				s += 2.0 * coef[2] * x / (scale * scale);
			}
			return s;
		};
		for (int pass = 0; pass < 2; ++pass) {
			std::vector<std::vector<double>> m(k, std::vector<double>(k, 0.0));
			std::vector<double> v(k, 0.0);
			for (const auto* p : pts) {
				const double se = std::fabs(slopeAt(p->x, pass == 0)) * p->dx;
				const double w = 1.0 / std::max(se * se, 1e-300);
				const double t = p->x / scale;
				std::vector<double> f(k, 1.0);
				for (size_t j = 1; j < k; ++j) {
					f[j] = f[j - 1] * t;
				}
				for (size_t a = 0; a < k; ++a) {
					v[a] += w * f[a] * *p->energy;
					for (size_t b = 0; b < k; ++b) {
						m[a][b] += w * f[a] * f[b];
					}
				}
			}
			if (not Invert(m, v)) {
				throw std::runtime_error("CALF : the peaks do not fix the calibration (two at the same position ?)");
			}
			coef = v;
			cov = m;
		}
		const double a = coef[0], b = coef[1] / scale, c = k > 2 ? coef[2] / (scale * scale) : 0.0;
		const double da = std::sqrt(std::max(cov[0][0], 0.0));
		const double db = std::sqrt(std::max(cov[1][1], 0.0)) / scale;
		const double dc = k > 2 ? std::sqrt(std::max(cov[2][2], 0.0)) / (scale * scale) : 0.0;
		auto energy = [&](double x) { return a + b * x + c * x * x; };
		double chi2 = 0.0;
		std::ostringstream out;
		out << "CALF : E = A + B x" << (k > 2 ? " + C x^2" : "") << " from " << pts.size() << " peaks\n";
		out << "  A = " << FormatValue(a, 8) << " +- " << FormatValue(da, 3) << "\n";
		out << "  B = " << FormatValue(b, 8) << " +- " << FormatValue(db, 3) << "\n";
		if (k > 2) {
			out << "  C = " << FormatValue(c, 8) << " +- " << FormatValue(dc, 3) << "\n";
		}
		std::ostringstream table;
		table << "     #  " << std::left << std::setw(20) << "plot" << std::right << std::setw(12) << "x" << std::setw(9) << "dx" << std::setw(12) << "E given" << std::setw(12) << "E fit" << std::setw(10) << "keV off" << std::setw(8) << "sigma" << std::setw(10) << "FWHM keV" << "\n";
		std::vector<std::string> far;
		for (size_t ii = 0; ii < this->CalPeaks.size(); ++ii) {
			const CalPeak& p = this->CalPeaks[ii];
			if (not p.energy) {
				continue;
			}
			const double fit = energy(p.x);
			const double slope = b + 2.0 * c * p.x;
			const double se = std::fabs(slope) * p.dx;
			const double off = *p.energy - fit;
			const double sig = se > 0.0 ? off / se : 0.0;
			chi2 += sig * sig;
			table << std::setw(6) << ii + 1 << "  " << std::left << std::setw(20) << p.plot << std::right << std::setw(12) << FormatValue(p.x, 7) << std::setw(9) << FormatValue(p.dx, 3) << std::setw(12) << FormatValue(*p.energy, 8) << std::setw(12) << FormatValue(fit, 8) << std::setw(10) << FormatValue(off, 3) << std::setw(8) << FormatValue(sig, 3) << std::setw(10) << FormatValue(std::fabs(slope) * p.fwhm, 4);
			if (std::fabs(sig) > 3.0) {
				table << "  <- more than 3 sigma off";
				far.push_back(std::to_string(ii + 1));
			}
			table << "\n";
		}
		const size_t ndf = pts.size() - k;
		if (ndf > 0) {
			out << "  chi2/ndf = " << FormatValue(chi2 / static_cast<double>(ndf), 4) << " (" << ndf << (ndf == 1 ? " degree" : " degrees") << " of freedom, the errors from the centroid errors)\n";
		} else {
			out << "  as many peaks as parameters : the line goes through them, nothing checks it\n";
		}
		out << table.str();
		std::set<std::string> plots;
		for (const auto* p : pts) {
			plots.insert(p->plot);
		}
		if (plots.size() > 1) {
			out << "warning : the peaks come from " << plots.size() << " plots (" << *plots.begin() << ", " << *std::next(plots.begin()) << (plots.size() > 2 ? " ..." : "") << "), one calibration for different channels is rarely right\n";
		}
		if (not far.empty()) {
			out << "warning : entr" << (far.size() == 1 ? "y " : "ies ") << far.front() << (far.size() > 1 ? " and more" : "") << " more than 3 sigma off the calibration\n";
		}
		const std::string abc = Num(a) + "," + Num(b) + "," + Num(c);
		out << "the commands, CAL and ECAL are not changed (CALF USE sets both) :\n";
		out << "CAL " << abc << "\n";
		out << "ECAL " << abc;
		this->CalResult = std::array<double, 3>{a, b, c};
		this->Out(out.str());
		this->ToLog(out.str());
	}

	void Session::ShownRange(size_t ii, double& xlo, double& xhi, double& ylo, double& yhi) {
		const Window& w = this->Windows[ii];
		xlo = w.xlo;
		xhi = w.xhi;
		ylo = w.ylo;
		yhi = w.yhi;
		if (this->Batch or not this->Draw->CanvasAlive()) {
			return;
		}
		TPad* pad = this->Draw->GetPad(ii);
		if (pad == nullptr or pad->GetListOfPrimitives() == nullptr) {
			return;
		}
		// a zoom made in the canvas by ROOT is on the axes of the plot drawn
		TIter next(pad->GetListOfPrimitives());
		while (TObject* o = next()) {
			auto* h = dynamic_cast<TH1*>(o);
			if (h == nullptr) {
				continue;
			}
			auto edges = [](const TAxis* ax, double& lo, double& hi) {
				const double plo = ax->GetBinLowEdge(ax->GetFirst()), phi = ax->GetBinUpEdge(ax->GetLast());
				const double bw = ax->GetBinWidth(std::max(1, ax->GetFirst()));
				if (std::fabs(plo - lo) > bw or std::fabs(phi - hi) > bw) {
					lo = plo;
					hi = phi;
				}
			};
			edges(h->GetXaxis(), xlo, xhi);
			if (w.is2d) {
				edges(h->GetYaxis(), ylo, yhi);
			}
			return;
		}
	}

	std::string Session::SaveText(std::vector<std::string>& warnings) {
		std::ostringstream f;
		const std::time_t now = std::time(nullptr);
		std::tm local{};
		localtime_r(&now, &local);
		char when[32];
		std::strftime(when, sizeof(when), "%Y-%m-%d %H:%M:%S", &local);
		f << "; GenViewer screen saved " << when << ", CMD this file builds it again\n";
		const DisplaySettings& s = this->Settings;
		const FitSetup& fit = this->Fit;
		// sources
		f << "; sources\n";
		for (char code : std::string("NQRS")) {
			auto it = this->Opened.find(code);
			if (it != this->Opened.end() and this->Sources.count(code) > 0) {
				f << it->second << "\n";
			}
		}
		if (not this->OutputPath.empty()) {
			f << "OU " << this->OutputPath << "\n";
		}
		if (not this->BananaPrefix.empty()) {
			f << "BAN " << this->BananaPrefix << "\n";
		}
		if (not this->XYPath.empty()) {
			f << "XYF " << this->XYPath << "\n";
		}
		if (not this->Syms.All().empty()) {
			f << "; symbols\n";
			for (const auto& [name, value] : this->Syms.All()) {
				f << name << "=" << Num(value) << "\n";
			}
		}
		// settings for every display
		f << "; display settings\n";
		f << (this->Draw->IsDark() ? "DARK" : "LIGHT") << "\n";
		f << (s.log ? "LOG" : "LIN") << "\n";
		f << (s.zlog ? "ZLOG" : "ZLIN") << "\n";
		f << (s.zscale ? "ZSON" : "ZSOF") << "\n";
		f << "ZLEV " << s.zlev << "\n";
		f << "ZINT " << s.palette << "\n";
		if (s.invert) {
			f << "ZINT INV\n";
		}
		if (s.centerx or s.centery or s.centerz) {
			f << "CTIT " << (s.centerx ? "X" : "") << (s.centery ? "Y" : "") << (s.centerz ? "Z" : "") << "\n";
		} else {
			f << "CTIT OFF\n";
		}
		if (s.xoffset or s.yoffset or s.zoffset) {
			f << "TOFS OFF\nTOFS";
			if (s.xoffset) {
				f << " X " << Num(*s.xoffset);
			}
			if (s.yoffset) {
				f << " Y " << Num(*s.yoffset);
			}
			if (s.zoffset) {
				f << " Z " << Num(*s.zoffset);
			}
			f << "\n";
		} else {
			f << "TOFS OFF\n";
		}
		f << (s.legend ? "LEG " + *s.legend : std::string("LEG OFF")) << "\n";
		f << (s.hascal ? "CAL " + Num(s.cal[0]) + "," + Num(s.cal[1]) + "," + Num(s.cal[2]) : std::string("CAL")) << "\n";
		f << "COL";
		for (size_t ii = 0; ii < s.colors.size(); ++ii) {
			f << (ii == 0 ? " " : ",") << s.colors[ii];
		}
		f << "\n";
		f << "GWID " << Num(s.gwid) << "\n";
		f << (s.dnor ? "DNOR " + Num(s.dnor->first) + "," + Num(s.dnor->second) : std::string("DNOR")) << "\n";
		f << (s.suml ? "SUML " + Num(s.suml->first) + "," + Num(s.suml->second) : std::string("SUML")) << "\n";
		f << (s.find ? "FIND " + Num(s.findbias) + "," + Num(s.findfwhm) : std::string("NOFI")) << "\n";
		f << (s.peaklog ? "PLON" : "PLOF") << "\n";
		if (this->GainX) {
			f << "GSX " << Num((*this->GainX)[0]) << "," << Num((*this->GainX)[1]) << " " << Num((*this->GainX)[2]) << "," << Num((*this->GainX)[3]) << "\n";
		} else {
			f << "GSXOF\n";
		}
		if (this->GainY) {
			f << "GSY " << Num((*this->GainY)[0]) << "," << Num((*this->GainY)[1]) << " " << Num((*this->GainY)[2]) << "," << Num((*this->GainY)[3]) << "\n";
		} else {
			f << "GSYOF\n";
		}
		// the ranges for new displays after the windows, the windows get their own views ; overlays while they are built
		f << "DL\nDMM\nXC\nYC\nZMM\nOV\n";
		// the fit setup
		f << "; fit setup\n";
		f << "PZOT\n";
		for (size_t ii = 0; ii < fit.peaks.size(); ++ii) {
			const FitPeak& p = fit.peaks[ii];
			f << "PK " << Num(p.x) << "," << Num(p.w) << "," << Num(p.aslo) << "," << Num(p.ashi) << "\n";
			if (p.reli) {
				f << "RELI " << Num(p.x) << "," << Num(*p.reli) << "\n";
			}
			if (p.fixx or p.fixw or p.fixl or p.fixh or not p.on) {
				f << "; peak " << ii + 1 << " had" << (p.fixx ? " its position fixed (X key)" : "") << (p.fixw ? " its width fixed (W)" : "") << (p.fixl or p.fixh ? " an asymmetry fixed (L H)" : "") << (p.on ? "" : " was off (O)") << ", the cursor keys set that again\n";
			}
		}
		f << "BZOT\n";
		if (not fit.bkgpoints.empty()) {
			f << "BACK";
			for (size_t ii = 0; ii < fit.bkgpoints.size(); ++ii) {
				f << (ii == 0 ? " " : ",") << Num(fit.bkgpoints[ii].first) << "," << Num(fit.bkgpoints[ii].second);
			}
			f << "\n";
		}
		f << "SKIP";
		for (size_t ii = 0; ii < fit.skip.size(); ++ii) {
			f << (ii == 0 ? " " : ",") << Num(fit.skip[ii].first) << "," << Num(fit.skip[ii].second);
		}
		f << "\n";
		f << "FW " << Num(fit.fwa) << "," << Num(fit.fwb) << "," << Num(fit.fwc) << "\n";
		f << "WLIM " << Num(fit.fwlo) << "," << Num(fit.fwhi) << "\n";
		f << "ASYM " << Num(fit.aslo) << "," << Num(fit.ashi) << "\n";
		f << "ALIM " << Num(fit.falo) << "," << Num(fit.fahi) << "\n";
		f << "NBC " << fit.nbc << "\n";
		f << "WOOD " << (fit.wood ? "ON" : "OFF") << "\n";
		if (fit.hasecal) {
			f << "ECAL " << Num(fit.eco) << "," << Num(fit.eca) << "," << Num(fit.ecb) << "\n";
		}
		f << "DPX " << Num(fit.xstep) << "," << Num(fit.dxmax) << "\n";
		f << "VX " << VaryName(fit.vx) << "\nVW " << VaryName(fit.vw) << "\nVALO " << VaryName(fit.valo) << "\nVAHI " << VaryName(fit.vahi) << "\n";
		f << (fit.fixedbkg ? "FB" : "VB") << "\n";
		f << (fit.markers ? "MON" : "MOF") << "\n";
		f << (fit.dispmode == 0 ? "DFI" : fit.dispmode == 1 ? "DPK" : "DPPB") << "\n";
		f << "PKBASE " << (fit.peaklow ? "LOW" : "ZERO") << "\n";
		f << "KPPL " << (fit.kppl == 0 ? "NONE" : fit.kppl == 2 ? "ALL" : "FITS") << "\n";
		f << "RELI " << (fit.relion ? "ON" : "OFF") << "\n";
		// live : the period and the rate monitors of a scan still running, before the windows that draw them
		std::map<int, int> rateids;
		f << "; live\n";
		f << (this->LiveSeconds > 0.0 ? "LIVE " + Num(this->LiveSeconds) : std::string("LIVE OFF")) << "\n";
		bool everyrate = false;
		for (const auto& m : this->Rates) {
			if (m.stopped or not this->Running(this->GetSource(m.code))) {
				warnings.push_back("RATE " + std::to_string(m.id) + " " + m.name + " : its scan is not running, it is left out");
				continue;
			}
			if (not everyrate) {
				f << "RATE EVERY " << Num(this->RateSeconds) << "\n";
				everyrate = true;
			}
			f << "RATE " << m.code << " " << m.name;
			if (not m.whole) {
				f << "," << Num(m.xlo) << "," << Num(m.xhi);
				if (m.twod) {
					f << "," << Num(m.ylo) << "," << Num(m.yhi);
				}
			}
			if (m.min) {
				f << " MIN " << Num(*m.min);
			}
			f << "\n";
			rateids[m.id] = static_cast<int>(rateids.size()) + 1;
		}
		// the windows
		f << "; windows\n";
		f << "FIG " << this->Fig << "\n";
		auto settext = [](const char* verb, const std::optional<std::string>& label) {
			return label ? std::string(verb) + (label->empty() ? "" : " " + *label) + "\n" : std::string();
		};
		std::vector<size_t> unlocked;
		for (size_t ii = 0; ii < this->Windows.size(); ++ii) {
			const Window& w = this->Windows[ii];
			if (not w.Shown()) {
				continue;
			}
			const std::string win = "WIN " + std::to_string(ii + 1) + "\n";
			if (not w.rates.empty()) {
				std::string ids;
				for (int id : w.rates) {
					if (rateids.count(id)) {
						ids += " " + std::to_string(rateids[id]);
					}
				}
				if (ids.empty()) {
					warnings.push_back("window " + std::to_string(ii + 1) + " : DRATE of monitors that are left out");
					continue;
				}
				f << win << "DRATE" << ids << "\n";
			} else {
				// plots made in the session can not be read again
				std::string made;
				for (const auto& l : w.layers) {
					if (l.code == 'M' or l.code == 'P' or l.code == 'T') {
						made = std::string(1, l.code) + " " + l.name;
					}
					if (Splits(l.name)) {
						warnings.push_back("window " + std::to_string(ii + 1) + " : the name " + l.name + " has blanks or , ( ) ; in it, the file can not name it");
					}
				}
				if (not made.empty()) {
					const std::string why = made[0] == 'T' ? "the snapshot (T) is made in the session, SNAP again" : made[0] == 'M' ? "the buffers (M) are made in the session, O1 / O2 them to the OU file and show them from O" : "the projections (P) are made in the session, they are in the OU file too (show them from O)";
					f << "; window " << ii + 1 << " showed " << made << " : " << why << "\n";
					warnings.push_back("window " + std::to_string(ii + 1) + " shows " + made + " : " + why);
					continue;
				}
				f << win;
				if (w.fitdisplay) {
					f << "DS " << w.layers.front().code << " " << w.layers.front().name << "\n";
					if (w.showfit) {
						f << "; the fit was shown, FIT it again (the fit setup is above)\n";
					}
				} else {
					f << (w.is2d ? "DD" : "D");
					char kf = 0;
					for (const auto& l : w.layers) {
						if (l.code != kf) {
							f << " " << l.code;
							kf = l.code;
						}
						if (l.coef != 1.0 and not w.is2d) {
							f << " " << Coef(l.coef);
						}
						f << " " << l.name;
					}
					f << "\n";
				}
				double xlo = 0, xhi = 0, ylo = 0, yhi = 0;
				this->ShownRange(ii, xlo, xhi, ylo, yhi);
				if (w.hasview) {
					f << "VIEW " << Num(xlo) << "," << Num(xhi);
					if (w.is2d) {
						f << "," << Num(ylo) << "," << Num(yhi);
					}
					f << "\n";
				}
				if (w.is2d and (w.krud != 1 or w.krudy != 1)) {
					f << "KRUD2 " << w.krud << "," << w.krudy << "\n";
				} else if (not w.is2d and w.krud != 1) {
					f << "KRUD " << w.krud << "\n";
				}
			}
			f << settext("XLAB", w.xlab) << settext("YLAB", w.ylab) << settext("ZLAB", w.zlab) << settext("TLAB", w.tlab);
			for (const auto& [n, text] : w.leglabels) {
				f << "LEGL " << n << " " << text << "\n";
			}
			if (w.legdx != 0.0 or w.legdy != 0.0) {
				f << "LEGM " << Num(w.legdx) << "," << Num(w.legdy) << "\n";
			}
			if (not w.axes) {
				f << "AXOF\n";
			}
			if (not w.rates.empty()) {
				continue;
			}
			for (const auto& p : w.pointers) {
				f << "LAC " << Damm(p.color) << "\nLAV";
				for (size_t k = 0; k < p.points.size(); ++k) {
					f << (k == 0 ? " " : ",") << Num(p.points[k].first) << "," << Num(p.points[k].second);
				}
				f << "\n";
			}
			// the locked labels with their own text, the others after the blocks are set back
			bool locked = false;
			for (const auto& n : w.notes) {
				if (not n.locked) {
					continue;
				}
				f << "LAZ" << n.block << "\n";
				for (const auto& line : n.lines) {
					f << "LA" << n.block << " " << line << "\n";
				}
				f << "LAC " << Damm(n.color) << "\nLAP " << n.block << " " << Num(n.x) << "," << Num(n.y) << "\nLAP 0\n";
				locked = true;
			}
			(void)locked;
			if (std::any_of(w.notes.begin(), w.notes.end(), [](const Note& n) { return not n.locked; })) {
				unlocked.push_back(ii);
			}
			for (const auto& xy : w.xy) {
				f << "XYC " << Damm(xy.color) << "\n" << (xy.points ? "XYP " : "XYD ") << xy.id << "\n";
			}
		}
		// the label blocks as they are, then the labels that follow them
		f << "; labels\n";
		for (int block = 7; block <= 9; ++block) {
			f << "LAZ" << block << "\n";
			for (const auto& line : this->LabelBlocks[static_cast<size_t>(block - 7)]) {
				f << "LA" << block << " " << line << "\n";
			}
		}
		for (size_t ii : unlocked) {
			f << "WIN " << ii + 1 << "\n";
			for (const auto& n : this->Windows[ii].notes) {
				if (not n.locked) {
					f << "LAC " << Damm(n.color) << "\nLAP " << n.block << " " << Num(n.x) << "," << Num(n.y) << "\n";
				}
			}
		}
		f << "LAC " << Damm(this->LabelColor) << "\nXYC " << Damm(this->XYColor) << "\n";
		// the ranges of the next displays
		f << "; ranges and settings for the next displays\n";
		if (s.dl) {
			f << "DL " << Num(s.dl->first) << "," << Num(s.dl->second) << "\n";
		}
		if (s.dmmlo or s.dmmhi) {
			f << "DMM " << (s.dmmlo ? Num(*s.dmmlo) : std::string("X")) << "," << (s.dmmhi ? Num(*s.dmmhi) : std::string("X")) << "\n";
		}
		if (s.xc) {
			f << "XC " << Num(s.xc->first) << "," << Num(s.xc->second) << "\n";
		}
		if (s.yc) {
			f << "YC " << Num(s.yc->first) << "," << Num(s.yc->second) << "\n";
		}
		if (s.zmmlo) {
			f << "ZMM " << Num(*s.zmmlo) << (s.zmmhi ? "," + Num(*s.zmmhi) : std::string()) << "\n";
		}
		if (s.zclo or s.zchi) {
			// ZC works on the active window : a 2D one
			for (size_t ii = 0; ii < this->Windows.size(); ++ii) {
				if (this->Windows[ii].is2d and not this->Windows[ii].layers.empty()) {
					f << "WIN " << ii + 1 << "\nZC " << (s.zclo ? Num(*s.zclo) : std::string("X")) << "," << (s.zchi ? Num(*s.zchi) : std::string("X")) << "\n";
					break;
				}
			}
		}
		if (s.stacked) {
			f << "ST\n";
		}
		f << "WIN " << this->ActiveWindow + 1 << "\n";
		// what a command file can not give back
		std::set<int> notes;
		for (const auto& w : this->Windows) {
			if (w.explo or w.exphi or w.sumlo or w.sumhi or not w.marks.empty()) {
				warnings.push_back("the expand and sum markers and the C / P marks are set with the cursor keys, they are not in the file");
				break;
			}
		}
		if (this->Snapshot and not this->Snapshot->Empty()) {
			warnings.push_back("the snapshot (T) is not in the file, SNAP again");
		}
		if (not this->Bananas.empty() and this->BananaPrefix.empty()) {
			warnings.push_back(std::to_string(this->Bananas.size()) + " bananas are only in memory, BAN prefix and R store them to a file");
		}
		return f.str();
	}

	bool Session::SaveCommand(const CommandLine& cmd) {
		const std::string& v = cmd.verb;
		if (v == "CALF") {
			if (cmd.args.empty()) {
				if (this->CalPeaks.empty()) {
					this->Out("the CALF list is empty, the peaks of each FIT or GFIT go to it");
					return true;
				}
				std::ostringstream out;
				out << "CALF list, DEG " << this->CalDegree << (this->CalDegree == 1 ? " (linear)" : " (quadratic)") << "\n";
				out << "     #  " << std::left << std::setw(20) << "plot" << std::right << std::setw(12) << "x" << std::setw(9) << "dx" << std::setw(10) << "FWHM" << std::setw(12) << "E";
				for (size_t ii = 0; ii < this->CalPeaks.size(); ++ii) {
					const CalPeak& p = this->CalPeaks[ii];
					out << "\n" << std::setw(6) << ii + 1 << "  " << std::left << std::setw(20) << p.plot << std::right << std::setw(12) << FormatValue(p.x, 7) << std::setw(9) << FormatValue(p.dx, 3) << std::setw(10) << FormatValue(p.fwhm, 4) << std::setw(12) << (p.energy ? FormatValue(*p.energy, 8) : std::string("-"));
				}
				this->Out(out.str());
				return true;
			}
			const std::string first = cmd.Upper(0);
			if (first == "CLR") {
				this->CalPeaks.clear();
				this->CalResult.reset();
				this->Out("the CALF list is empty");
				return true;
			}
			if (first == "DEL") {
				std::vector<size_t> drop;
				for (size_t ii = 1; ii < cmd.args.size(); ++ii) {
					double n = 0.0;
					if (not this->Syms.Number(cmd.args[ii], n) or n < 1 or n > static_cast<double>(this->CalPeaks.size()) or n != std::floor(n)) {
						throw std::runtime_error("CALF DEL N ... : entries of the list, 1 to " + std::to_string(this->CalPeaks.size()));
					}
					drop.push_back(static_cast<size_t>(n) - 1);
				}
				if (drop.empty()) {
					throw std::runtime_error("CALF DEL N ... : the entries to drop (CALF lists them)");
				}
				std::sort(drop.rbegin(), drop.rend());
				drop.erase(std::unique(drop.begin(), drop.end()), drop.end());
				for (size_t n : drop) {
					this->CalPeaks.erase(this->CalPeaks.begin() + static_cast<long>(n));
				}
				this->Out("CALF list : " + std::to_string(this->CalPeaks.size()) + " peaks");
				return true;
			}
			if (first == "USE") {
				if (not this->CalResult) {
					throw std::runtime_error("no calibration yet, CALF E1,E2,... fits one");
				}
				const auto& c = *this->CalResult;
				this->Settings.cal[0] = c[0];
				this->Settings.cal[1] = c[1];
				this->Settings.cal[2] = c[2];
				this->Settings.hascal = true;
				this->Fit.eco = c[0];
				this->Fit.eca = c[1];
				this->Fit.ecb = c[2];
				this->Fit.hasecal = true;
				this->Out("CAL and ECAL " + Num(c[0]) + "," + Num(c[1]) + "," + Num(c[2]));
				for (size_t ii = 0; ii < this->Windows.size(); ++ii) {
					if (not this->Windows[ii].is2d and not this->Windows[ii].layers.empty()) {
						this->ShowWindow(ii, true);
					}
				}
				return true;
			}
			if (this->CalPeaks.empty()) {
				throw std::runtime_error("the CALF list is empty, FIT or GFIT the peaks first");
			}
			// energies : in order of the list (- skips a peak) or N=E by entry ; DEG N anywhere
			std::vector<std::optional<double>> inorder;
			std::vector<std::pair<size_t, double>> byentry;
			std::optional<int> degree;
			for (size_t ii = 0; ii < cmd.args.size(); ++ii) {
				const std::string a = cmd.args[ii];
				if (cmd.Upper(ii) == "DEG") {
					double d = 0.0;
					if (ii + 1 >= cmd.args.size() or not this->Syms.Number(cmd.args[ii + 1], d) or (d != 1.0 and d != 2.0)) {
						throw std::runtime_error("CALF DEG 1 (linear) or DEG 2 (quadratic)");
					}
					degree = static_cast<int>(d);
					++ii;
					continue;
				}
				const auto eq = a.find('=');
				if (eq != std::string::npos) {
					double n = 0.0, e = 0.0;
					if (not this->Syms.Number(a.substr(0, eq), n) or n < 1 or n > static_cast<double>(this->CalPeaks.size()) or n != std::floor(n) or not this->Syms.Number(a.substr(eq + 1), e)) {
						throw std::runtime_error("CALF N=E : entry N (1 to " + std::to_string(this->CalPeaks.size()) + ") has energy E, not " + a);
					}
					byentry.push_back({static_cast<size_t>(n) - 1, e});
					continue;
				}
				if (a == "-") {
					inorder.push_back(std::nullopt);
					continue;
				}
				double e = 0.0;
				if (not this->Syms.Number(a, e)) {
					throw std::runtime_error("CALF E1,E2,... (- skips a peak), CALF N=E, DEG 1 / 2, USE, DEL N, CLR : not " + a);
				}
				inorder.push_back(e);
			}
			if (not inorder.empty() and not byentry.empty()) {
				throw std::runtime_error("CALF takes the energies in order (E1,E2,...) or by entry (N=E), not both");
			}
			if (not inorder.empty() and inorder.size() != this->CalPeaks.size()) {
				throw std::runtime_error("the CALF list has " + std::to_string(this->CalPeaks.size()) + " peaks and " + std::to_string(inorder.size()) + " energies came, give one for each (- skips a peak) or N=E");
			}
			if (degree) {
				this->CalDegree = *degree;
			}
			for (size_t ii = 0; ii < inorder.size(); ++ii) {
				this->CalPeaks[ii].energy = inorder[ii];
			}
			for (const auto& [n, e] : byentry) {
				this->CalPeaks[n].energy = e;
			}
			if (std::none_of(this->CalPeaks.begin(), this->CalPeaks.end(), [](const CalPeak& p) { return p.energy.has_value(); })) {
				this->Out("CALF DEG " + std::to_string(this->CalDegree) + ", no energies given yet");
				return true;
			}
			this->CalibrationFit();
			return true;
		}
		if (v == "VIEW") {
			if (this->Windows.empty() or this->Windows[this->ActiveWindow].layers.empty()) {
				throw std::runtime_error("VIEW needs a plot in the active window");
			}
			Window& w = this->Windows[this->ActiveWindow];
			if (cmd.args.empty()) {
				double xlo = 0, xhi = 0, ylo = 0, yhi = 0;
				this->ShownRange(this->ActiveWindow, xlo, xhi, ylo, yhi);
				this->Out("VIEW " + Num(xlo) + "," + Num(xhi) + (w.is2d ? "," + Num(ylo) + "," + Num(yhi) : std::string()));
				return true;
			}
			std::vector<double> vals;
			for (size_t ii = 0; ii < cmd.args.size(); ++ii) {
				double value = 0.0;
				if (not this->Syms.Number(cmd.args[ii], value)) {
					throw std::runtime_error("VIEW XLO,XHI (and YLO,YHI on a 2D window), not " + cmd.args[ii]);
				}
				vals.push_back(value);
			}
			if (w.is2d ? (vals.size() != 2 and vals.size() != 4) : vals.size() != 2) {
				throw std::runtime_error(w.is2d ? "VIEW XLO,XHI,YLO,YHI (or XLO,XHI : y kept) on a 2D window" : "VIEW XLO,XHI on a 1D window (DMM or ZC set its y)");
			}
			if (vals[0] == vals[1] or (vals.size() == 4 and vals[2] == vals[3])) {
				throw std::runtime_error("VIEW : the two ends of a range must differ");
			}
			w.xlo = std::min(vals[0], vals[1]);
			w.xhi = std::max(vals[0], vals[1]);
			if (vals.size() == 4) {
				w.ylo = std::min(vals[2], vals[3]);
				w.yhi = std::max(vals[2], vals[3]);
			}
			w.hasview = true;
			// a live plot still being read : the view waits for it
			bool waiting = false;
			for (auto& p : this->Pending) {
				if (p.window == this->ActiveWindow) {
					p.keepview = true;
					waiting = true;
				}
			}
			if (not waiting) {
				this->ShowWindow(this->ActiveWindow, true);
			}
			return true;
		}
		if (v == "SAVE") {
			bool replace = false;
			std::string path;
			for (size_t ii = 0; ii < cmd.args.size(); ++ii) {
				if (cmd.Upper(ii) == "REPL") {
					replace = true;
				} else if (path.empty()) {
					path = cmd.args[ii];
				} else {
					throw std::runtime_error("SAVE [file.cmd] [REPL] : one file");
				}
			}
			if (path.empty()) {
				const std::time_t now = std::time(nullptr);
				std::tm local{};
				localtime_r(&now, &local);
				char name[64];
				std::strftime(name, sizeof(name), "genviewer_%H%M%S.cmd", &local);
				path = name;
			} else if (std::filesystem::path(path).extension().empty()) {
				path += ".cmd";
			}
			if (std::filesystem::exists(path) and not replace) {
				throw std::runtime_error(path + " is there already, SAVE " + path + " REPL writes over it");
			}
			std::vector<std::string> warnings;
			const std::string text = this->SaveText(warnings);
			std::ofstream out(path);
			if (not out) {
				throw std::runtime_error("unable to write " + path);
			}
			out << text;
			out.close();
			size_t lines = static_cast<size_t>(std::count(text.begin(), text.end(), '\n'));
			this->Out("SAVE : " + std::to_string(lines) + " lines to " + path + ", CMD " + path + " builds this screen again");
			for (const auto& w : warnings) {
				this->Out("  not in it : " + w);
			}
			return true;
		}
		return false;
	}
} // namespace Viewer
