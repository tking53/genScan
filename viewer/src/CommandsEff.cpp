#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <set>
#include <sstream>
#include <stdexcept>

#include "Render.hpp"
#include "Session.hpp"

namespace Viewer {
	namespace {
		std::string Full(double value) {
			std::ostringstream out;
			out << std::setprecision(10) << value;
			return out.str();
		}

		std::string Percent(double rel) {
			return FormatValue(100.0 * rel, 3) + "%";
		}

		/// ln(E / 1000 keV)^i
		std::vector<double> Powers(double e, int degree) {
			std::vector<double> p;
			const double x = std::log(e / 1000.0);
			double v = 1.0;
			for (int i = 0; i <= degree; ++i) {
				p.push_back(v);
				v *= x;
			}
			return p;
		}

		/// the FWHM in keV of FWHM^2 = a + b E + c E^2
		double Resolution(const std::vector<double>& k, double e) {
			const double f2 = k[0] + k[1] * e + (k.size() > 2 ? k[2] * e * e : 0.0);
			return f2 > 0.0 ? std::sqrt(f2) : 0.0;
		}
	} // namespace

	//------------------------------------------------------------------ CALW

	void Session::CalwFitNow() {
		if (not this->CalResult) {
			throw std::runtime_error("CALW needs the energy calibration of the peaks : give them their energies with CALF (or CALF MATCH) first");
		}
		const auto& cal = *this->CalResult;
		struct P {
			const CalPeak* p;
			double e, f, df;
		};
		std::vector<P> pts;
		std::string skipped;
		for (size_t ii = 0; ii < this->CalPeaks.size(); ++ii) {
			const CalPeak& c = this->CalPeaks[ii];
			if (not c.energy) {
				continue;
			}
			if (not (c.fwhm > 0.0 and c.dfwhm > 0.0)) {
				skipped += " " + std::to_string(ii + 1);
				continue;
			}
			const double slope = std::fabs(cal[1] + 2.0 * cal[2] * c.x);
			pts.push_back({&c, *c.energy, slope * c.fwhm, slope * c.dfwhm});
		}
		const size_t k = static_cast<size_t>(this->CalwDegree);
		if (pts.size() < k) {
			throw std::runtime_error("CALW DEG " + std::to_string(this->CalwDegree) + " needs " + std::to_string(k) + " peaks with energies and fitted widths, there " + (pts.size() == 1 ? "is " : "are ") + std::to_string(pts.size()) + (skipped.empty() ? std::string() : " (entries" + skipped + " have a fixed width)"));
		}
		std::vector<std::vector<double>> rx, re;
		std::vector<double> yx, sx, ye, se;
		for (const auto& p : pts) {
			const double x = p.p->x;
			std::vector<double> r1 = {1.0, std::sqrt(std::max(x, 0.0)), x};
			std::vector<double> r2 = {1.0, p.e, p.e * p.e};
			r1.resize(k);
			r2.resize(k);
			rx.push_back(r1);
			yx.push_back(p.p->fwhm);
			sx.push_back(p.p->dfwhm);
			re.push_back(r2);
			ye.push_back(p.f * p.f);
			se.push_back(2.0 * p.f * p.df);
		}
		const LinearSolution fx = LinearFit(rx, yx, sx);
		const LinearSolution fe = LinearFit(re, ye, se);
		if (not fx.ok or not fe.ok) {
			throw std::runtime_error("CALW : " + (fx.ok ? fe.error : fx.error));
		}
		CalwFit r;
		r.degree = this->CalwDegree;
		r.fw = fx.coef;
		r.fw.resize(3, 0.0);
		r.kev = fe.coef;
		r.kev.resize(3, 0.0);
		r.kevcov = fe.cov;
		r.kevcov.resize(3);
		for (auto& row : r.kevcov) {
			row.resize(3, 0.0);
		}
		r.emin = std::numeric_limits<double>::max();
		r.emax = 0.0;
		for (const auto& p : pts) {
			r.emin = std::min(r.emin, p.e);
			r.emax = std::max(r.emax, p.e);
			r.e.push_back(p.e);
			r.f.push_back(p.f);
			r.df.push_back(p.df);
		}
		std::ostringstream out;
		out << "CALW : the widths of " << pts.size() << " peaks\n";
		out << "  damm's standard width, x units : W = A + B sqrt(x)" << (k > 2 ? " + C x" : "") << "\n    A = " << FormatValue(r.fw[0], 6) << " +- " << FormatValue(std::sqrt(fx.cov[0][0]), 3) << "   B = " << FormatValue(r.fw[1], 6) << " +- " << FormatValue(std::sqrt(fx.cov[1][1]), 3);
		if (k > 2) {
			out << "   C = " << FormatValue(r.fw[2], 6) << " +- " << FormatValue(std::sqrt(fx.cov[2][2]), 3);
		}
		out << (fx.ndf > 0 ? "   chi2/ndf = " + FormatValue(fx.chi2 / fx.ndf, 4) : std::string("   (as many peaks as parameters, nothing checks it)")) << "\n";
		out << "  in keV : FWHM = sqrt(a + b E" << (k > 2 ? " + c E^2" : "") << ")\n    a = " << FormatValue(r.kev[0], 6) << " +- " << FormatValue(std::sqrt(fe.cov[0][0]), 3) << "   b = " << FormatValue(r.kev[1], 6) << " +- " << FormatValue(std::sqrt(fe.cov[1][1]), 3);
		if (k > 2) {
			out << "   c = " << FormatValue(r.kev[2], 6) << " +- " << FormatValue(std::sqrt(fe.cov[2][2]), 3);
		}
		out << (fe.ndf > 0 ? "   chi2/ndf = " + FormatValue(fe.chi2 / fe.ndf, 4) : std::string("   (as many peaks as parameters, nothing checks it)")) << "\n";
		out << "     #  " << std::left << std::setw(20) << "plot" << std::right << std::setw(11) << "x" << std::setw(10) << "W x" << std::setw(9) << "dW" << std::setw(11) << "E" << std::setw(11) << "FWHM keV" << std::setw(9) << "dFWHM" << std::setw(10) << "W sigma" << std::setw(10) << "keV sigma" << "\n";
		size_t n = 0;
		for (size_t ii = 0; ii < this->CalPeaks.size(); ++ii) {
			if (n >= pts.size() or pts[n].p != &this->CalPeaks[ii]) {
				continue;
			}
			const auto& p = pts[n];
			const double s1 = (p.p->fwhm - fx.fit[n]) / p.p->dfwhm;
			const double s2 = (ye[n] - fe.fit[n]) / se[n];
			out << std::setw(6) << ii + 1 << "  " << std::left << std::setw(20) << p.p->plot << std::right << std::setw(11) << FormatValue(p.p->x, 7) << std::setw(10) << FormatValue(p.p->fwhm, 4) << std::setw(9) << FormatValue(p.p->dfwhm, 3) << std::setw(11) << FormatValue(p.e, 7) << std::setw(11) << FormatValue(p.f, 4) << std::setw(9) << FormatValue(p.df, 3) << std::setw(10) << FormatValue(fx.ndf > 0 ? s1 : 0.0, 3) << std::setw(10) << FormatValue(fe.ndf > 0 ? s2 : 0.0, 3) << (std::fabs(s1) > 3.0 or std::fabs(s2) > 3.0 ? "  <- more than 3 sigma off" : "") << "\n";
			++n;
		}
		out << "CALW AT E gives the FWHM at E, CALW USE sets FW " << FormatValue(r.fw[0], 6) << "," << FormatValue(r.fw[1], 6) << "," << FormatValue(r.fw[2], 6) << " (the start widths of new peaks, FW is not changed until then)";
		this->CalwResult = r;
		this->Out(out.str());
		this->ToLog(out.str());
	}

	void Session::CalwCommand(const CommandLine& cmd) {
		const std::string what = cmd.args.empty() ? std::string() : cmd.Upper(0);
		if (what.empty()) {
			this->CalwFitNow();
			return;
		}
		if (what == "DEG") {
			double d = 0.0;
			if (cmd.args.size() < 2 or not this->Syms.Number(cmd.args[1], d) or (d != 2.0 and d != 3.0)) {
				throw std::runtime_error("CALW DEG 2 (two terms) or 3 (three, the default)");
			}
			this->CalwDegree = static_cast<int>(d);
			this->CalwFitNow();
			return;
		}
		if (not this->CalwResult) {
			throw std::runtime_error("no CALW fit yet, CALW fits the widths of the CALF list");
		}
		const CalwFit& r = *this->CalwResult;
		if (what == "AT") {
			double e = 0.0;
			if (cmd.args.size() < 2 or not this->Syms.Number(cmd.args[1], e) or e <= 0.0) {
				throw std::runtime_error("CALW AT E : E in keV");
			}
			const double f = Resolution(r.kev, e);
			if (f <= 0.0) {
				throw std::runtime_error("the CALW curve has no width at " + cmd.args[1] + " keV");
			}
			const double df = std::sqrt(Variance(r.kevcov, {1.0, e, e * e})) / (2.0 * f);
			this->Out("CALW : FWHM at " + FormatValue(e, 7) + " keV = " + FormatValue(f, 5) + " +- " + FormatValue(df, 3) + " keV (" + Percent(f / e) + ")" + (e < r.emin or e > r.emax ? ", outside the peaks (" + FormatValue(r.emin, 6) + " to " + FormatValue(r.emax, 6) + " keV)" : std::string()));
		} else if (what == "USE") {
			this->Fit.fwa = r.fw[0];
			this->Fit.fwb = r.fw[1];
			this->Fit.fwc = r.fw[2];
			this->Out("FW " + FormatValue(r.fw[0], 7) + "," + FormatValue(r.fw[1], 7) + "," + FormatValue(r.fw[2], 7) + " : new peaks start with the CALW width");
		} else if (what == "DRAW") {
			RateCurve pts, curve;
			pts.label = "peaks";
			pts.t = r.e;
			pts.r = r.f;
			pts.dr = r.df;
			curve.label = "sqrt(a + b E" + std::string(r.degree > 2 ? " + c E^2)" : ")");
			curve.line = true;
			const double lo = 0.9 * r.emin, hi = 1.1 * r.emax;
			for (int i = 0; i <= 200; ++i) {
				const double e = lo + (hi - lo) * i / 200.0;
				const double f = Resolution(r.kev, e);
				if (f > 0.0) {
					curve.t.push_back(e);
					curve.r.push_back(f);
				}
			}
			if (this->Windows.empty()) {
				this->Windows.resize(this->Draw->NumWindows() == 0 ? 1 : this->Draw->NumWindows());
			}
			Window& w = this->Windows[this->ActiveWindow];
			w = Window();
			w.graphs = {pts, curve};
			w.graphx = "energy (keV)";
			w.graphy = "FWHM (keV)";
			w.title = "CALW : the resolution";
			this->ShowWindow(this->ActiveWindow, true);
		} else {
			throw std::runtime_error("CALW, CALW DEG 2|3, CALW AT E, CALW USE or CALW DRAW");
		}
	}

	//------------------------------------------------------------------ EFF

	void Session::EffAdd(const CommandLine& cmd) {
		if (cmd.args.size() < 2) {
			throw std::runtime_error("EFF ADD SOURCE [ACT A [BQ|KBQ|MBQ|UCI|NCI|MCI] [dA|dA%]] [DATE D MEAS D] LIVE T [REAL T]");
		}
		const std::string name = cmd.Upper(1);
		const auto& table = this->GammaTable();
		if (table.count(name) == 0) {
			throw std::runtime_error("no source " + cmd.args[1] + " in the sources (CALF MATCH SRC lists them)");
		}
		const auto& lines = table.at(name);
		EffSource src;
		src.name = name;
		double act = 0.0, actin = 0.0;
		std::optional<double> date, meas, real;
		auto number = [&](size_t ii, const std::string& what) {
			double v = 0.0;
			if (ii >= cmd.args.size() or not this->Syms.Number(cmd.args[ii], v)) {
				throw std::runtime_error(what);
			}
			return v;
		};
		for (size_t ii = 2; ii < cmd.args.size(); ++ii) {
			const std::string up = cmd.Upper(ii);
			if (up == "ACT") {
				actin = number(ii + 1, "ACT A [unit] [dA or dA%] : the activity at DATE");
				if (actin <= 0.0) {
					throw std::runtime_error("the activity is above 0");
				}
				++ii;
				static const std::map<std::string, double> units = {{"BQ", 1.0}, {"KBQ", 1e3}, {"MBQ", 1e6}, {"NCI", 37.0}, {"UCI", 3.7e4}, {"MCI", 3.7e7}};
				double unit = 1.0;
				if (ii + 1 < cmd.args.size() and units.count(cmd.Upper(ii + 1))) {
					unit = units.at(cmd.Upper(ii + 1));
					++ii;
				}
				act = actin * unit;
				src.hasact = true;
				if (ii + 1 < cmd.args.size()) {
					std::string next = cmd.args[ii + 1];
					const bool percent = not next.empty() and next.back() == '%';
					if (percent) {
						next.pop_back();
					}
					double d = 0.0;
					if (this->Syms.Number(next, d)) {
						src.dact = percent ? d / 100.0 : d / actin;
						++ii;
					}
				}
			} else if (up == "LIVE" or up == "REAL") {
				const double t = number(ii + 1, up + " T : seconds");
				if (t <= 0.0) {
					throw std::runtime_error(up + " is above 0 seconds");
				}
				(up == "LIVE" ? src.live : real.emplace()) = t;
				++ii;
			} else if (up == "DATE" or up == "MEAS") {
				double s = 0.0;
				if (ii + 1 >= cmd.args.size() or not ParseDate(cmd.args[ii + 1], s)) {
					throw std::runtime_error(up + " YYYY-MM-DD or YYYY-MM-DDTHH:MM");
				}
				(up == "DATE" ? date : meas) = s;
				++ii;
			} else {
				throw std::runtime_error("EFF ADD : " + cmd.args[ii] + " ? (ACT, LIVE, REAL, DATE, MEAS)");
			}
		}
		if (not (src.live > 0.0)) {
			throw std::runtime_error("EFF ADD needs LIVE T, the live time of the run in seconds (GenViewer does not know it, nor the dead time)");
		}
		if (date.has_value() != meas.has_value()) {
			throw std::runtime_error("DATE (of the activity) and MEAS (of the run) go together");
		}
		src.activity = act;
		const std::optional<double> half = lines.empty() ? std::nullopt : lines.front().halflife;
		if (date and src.hasact) {
			if (not half) {
				throw std::runtime_error(name + " has no HALFLIFE in the sources, so it cannot be decay corrected");
			}
			const double dt = *meas - *date;
			if (dt < 0.0) {
				throw std::runtime_error("MEAS is before DATE");
			}
			const double lambda = std::log(2.0) / *half;
			const double decay = std::exp(-lambda * dt);
			// the decays during the run : (1 - e^-lT) / lT of the activity at its start
			const double run = real.value_or(src.live);
			const double during = lambda * run > 1e-12 ? (1.0 - std::exp(-lambda * run)) / (lambda * run) : 1.0;
			src.activity = act * decay * during;
			src.decay = "x " + FormatValue(decay, 6) + " for " + FormatValue(dt / 86400.0, 6) + " days" + (during < 0.99999 ? ", x " + FormatValue(during, 6) + " during the run" : std::string());
		} else if (src.hasact) {
			src.decay = "not decay corrected (DATE and MEAS)";
		}
		// the peaks of the CALF list that are lines of the source
		std::vector<EffPoint> taken;
		std::string left;
		std::string plot;
		for (size_t ii = 0; ii < this->CalPeaks.size(); ++ii) {
			const CalPeak& p = this->CalPeaks[ii];
			if (not p.energy) {
				continue;
			}
			const GammaLine* line = nullptr;
			for (const auto& l : lines) {
				if (std::fabs(l.e - *p.energy) < std::max(0.05, 1e-5 * l.e)) {
					line = &l;
				}
			}
			const std::string which = "entry " + std::to_string(ii + 1) + " (" + FormatValue(*p.energy, 7) + ")";
			if (line == nullptr) {
				left += "\n  " + which + " : not a line of " + name;
				continue;
			}
			if (line->sum or not line->intensity) {
				left += "\n  " + which + " : no intensity (sum peaks are left out)";
				continue;
			}
			if (not (p.area > 0.0 and p.darea > 0.0)) {
				left += "\n  " + which + " : no area error";
				continue;
			}
			EffPoint e;
			e.source = this->EffSources.size();
			e.plot = p.plot;
			e.e = line->e;
			e.area = p.area;
			e.darea = p.darea;
			e.intensity = *line->intensity;
			e.dintensity = line->dintensity.value_or(0.0);
			const double emitted = e.intensity / 100.0 * (src.hasact ? src.activity : 1.0) * src.live;
			e.eff = e.area / emitted;
			e.deff = e.eff * std::sqrt(std::pow(e.darea / e.area, 2) + std::pow(e.dintensity / e.intensity, 2));
			taken.push_back(e);
			plot = p.plot;
		}
		if (taken.empty()) {
			throw std::runtime_error("EFF ADD : none of the CALF list is a line of " + name + " with an intensity" + left);
		}
		src.plot = plot;
		this->EffSources.push_back(src);
		for (auto& e : taken) {
			// the same line of the same plot again replaces it
			this->EffPoints.erase(std::remove_if(this->EffPoints.begin(), this->EffPoints.end(), [&](const EffPoint& o) { return o.plot == e.plot and std::fabs(o.e - e.e) < 1e-6; }), this->EffPoints.end());
			this->EffPoints.push_back(e);
		}
		std::sort(this->EffPoints.begin(), this->EffPoints.end(), [](const EffPoint& a, const EffPoint& b) { return a.e < b.e; });
		std::ostringstream out;
		out << "EFF ADD : " << taken.size() << " peaks of " << name << " (" << plot << "), ";
		if (src.hasact) {
			out << "activity " << FormatValue(src.activity, 6) << " Bq at the run" << (src.dact > 0.0 ? " +- " + Percent(src.dact) : std::string()) << ", " << src.decay;
		} else {
			out << "no activity (EFF REL)";
		}
		out << ", live " << FormatValue(src.live, 7) << " s";
		if (not left.empty()) {
			out << "\nleft out :" << left;
		}
		this->Out(out.str());
		this->ToLog(out.str());
		this->EffFitNow(true);
	}

	void Session::EffFitNow(bool quiet) {
		std::set<size_t> used;
		for (const auto& p : this->EffPoints) {
			used.insert(p.source);
		}
		if (not this->EffRelative) {
			for (size_t s : used) {
				if (not this->EffSources[s].hasact) {
					if (quiet) {
						this->Out("EFF : " + this->EffSources[s].name + " has no activity, EFF REL fits the relative efficiency");
						return;
					}
					throw std::runtime_error(this->EffSources[s].name + " has no activity : EFF REL fits the relative efficiency, or EFF ADD it again with ACT");
				}
			}
		}
		EffFit f;
		f.degree = this->EffDegree;
		f.relative = this->EffRelative;
		int column = this->EffDegree + 1;
		bool first = true;
		for (size_t s : used) {
			f.column[s] = (not f.relative or first) ? -1 : column++;
			first = false;
		}
		const size_t k = static_cast<size_t>(column);
		if (this->EffPoints.size() < k) {
			const std::string text = "EFF DEG " + std::to_string(this->EffDegree) + (f.relative and used.size() > 1 ? " REL with " + std::to_string(used.size()) + " sources" : std::string()) + " needs " + std::to_string(k) + " peaks, there " + (this->EffPoints.size() == 1 ? "is " : "are ") + std::to_string(this->EffPoints.size());
			if (quiet) {
				this->Out(text);
				return;
			}
			throw std::runtime_error(text);
		}
		std::vector<std::vector<double>> rows;
		std::vector<double> y, sig;
		f.emin = std::numeric_limits<double>::max();
		for (const auto& p : this->EffPoints) {
			std::vector<double> r = Powers(p.e, this->EffDegree);
			r.resize(k, 0.0);
			if (f.column.at(p.source) >= 0) {
				r[static_cast<size_t>(f.column.at(p.source))] = 1.0;
			}
			rows.push_back(r);
			y.push_back(std::log(p.eff));
			sig.push_back(p.deff / p.eff);
			f.emin = std::min(f.emin, p.e);
			f.emax = std::max(f.emax, p.e);
		}
		const LinearSolution ls = LinearFit(rows, y, sig);
		if (not ls.ok) {
			throw std::runtime_error("EFF : " + ls.error);
		}
		f.coef = ls.coef;
		f.cov = ls.cov;
		f.chi2 = ls.chi2;
		f.ndf = ls.ndf;
		this->EffResult = f;
		std::ostringstream out;
		out << "EFF : ln eff = sum a_i ln(E / 1000 keV)^i, DEG " << f.degree << ", " << this->EffPoints.size() << " peaks of " << used.size() << (used.size() == 1 ? " source" : " sources") << (f.relative ? ", REL : the shape, each source after the first with its own scale" : "") << "\n ";
		for (int i = 0; i <= f.degree; ++i) {
			out << " a" << i << " = " << FormatValue(f.coef[static_cast<size_t>(i)], 6) << " +- " << FormatValue(std::sqrt(f.cov[static_cast<size_t>(i)][static_cast<size_t>(i)]), 3);
		}
		out << "\n  " << (f.ndf > 0 ? "chi2/ndf = " + FormatValue(f.chi2 / f.ndf, 4) + " (" + std::to_string(f.ndf) + " degrees of freedom)" : std::string("as many peaks as parameters, nothing checks it")) << "\n";
		for (size_t s : used) {
			const EffSource& src = this->EffSources[s];
			out << "  source " << s + 1 << " " << src.name << " (" << src.plot << ") : ";
			if (src.hasact) {
				out << FormatValue(src.activity, 6) << " Bq" << (src.dact > 0.0 ? " +- " + Percent(src.dact) + " (not in the fit)" : std::string()) << ", " << src.decay;
			} else {
				out << "no activity";
			}
			out << ", live " << FormatValue(src.live, 7) << " s";
			if (f.column.at(s) >= 0) {
				out << ", scale " << FormatValue(std::exp(-f.coef[static_cast<size_t>(f.column.at(s))]), 6) << " of the first";
			}
			out << "\n";
		}
		out << "     #  " << std::left << std::setw(8) << "source" << std::right << std::setw(11) << "E" << std::setw(12) << "area" << std::setw(8) << "darea" << std::setw(9) << "I %" << std::setw(12) << (f.relative ? "eff (rel)" : "eff") << std::setw(8) << "deff" << std::setw(12) << "fit" << std::setw(8) << "sigma" << "  plot\n";
		for (size_t ii = 0; ii < this->EffPoints.size(); ++ii) {
			const EffPoint& p = this->EffPoints[ii];
			const double sg = (y[ii] - ls.fit[ii]) / sig[ii];
			const double shift = f.column.at(p.source) >= 0 ? f.coef[static_cast<size_t>(f.column.at(p.source))] : 0.0;
			out << std::setw(6) << ii + 1 << "  " << std::left << std::setw(8) << this->EffSources[p.source].name << std::right << std::setw(11) << FormatValue(p.e, 7) << std::setw(12) << FormatValue(p.area, 7) << std::setw(8) << Percent(p.darea / p.area) << std::setw(9) << FormatValue(p.intensity, 5) << std::setw(12) << FormatValue(p.eff * std::exp(-shift), 5) << std::setw(8) << Percent(p.deff / p.eff) << std::setw(12) << FormatValue(std::exp(ls.fit[ii] - shift), 5) << std::setw(8) << FormatValue(f.ndf > 0 ? sg : 0.0, 3) << "  " << p.plot << (f.ndf > 0 and std::fabs(sg) > 3.0 ? "  <- more than 3 sigma off" : "") << "\n";
		}
		out << "note : the summing of cascades (CO60, EU152, BA133 ...) is not corrected, in close geometry it lowers the single lines ; a near 4 pi detector (MTAS) has no single-line efficiency to speak of";
		this->Out(out.str());
		this->ToLog(out.str());
	}

	void Session::EffDraw() {
		if (not this->EffResult) {
			throw std::runtime_error("no EFF fit yet");
		}
		const EffFit& f = *this->EffResult;
		std::vector<RateCurve> curves;
		std::map<size_t, size_t> index;
		for (const auto& p : this->EffPoints) {
			if (index.count(p.source) == 0) {
				index[p.source] = curves.size();
				RateCurve c;
				c.label = this->EffSources[p.source].name + " (" + this->EffSources[p.source].plot + ")";
				curves.push_back(c);
			}
			RateCurve& c = curves[index[p.source]];
			const double shift = f.column.count(p.source) and f.column.at(p.source) >= 0 ? std::exp(-f.coef[static_cast<size_t>(f.column.at(p.source))]) : 1.0;
			c.t.push_back(p.e);
			c.r.push_back(p.eff * shift);
			c.dr.push_back(p.deff * shift);
		}
		RateCurve line;
		line.label = "DEG " + std::to_string(f.degree) + " fit";
		line.line = true;
		const double lo = f.emin / 1.2, hi = f.emax * 1.2;
		for (int i = 0; i <= 200; ++i) {
			const double e = lo * std::pow(hi / lo, i / 200.0);
			const auto g = Powers(e, f.degree);
			double v = 0.0;
			for (size_t j = 0; j < g.size(); ++j) {
				v += f.coef[j] * g[j];
			}
			line.t.push_back(e);
			line.r.push_back(std::exp(v));
		}
		curves.push_back(line);
		if (this->Windows.empty()) {
			this->Windows.resize(this->Draw->NumWindows() == 0 ? 1 : this->Draw->NumWindows());
		}
		Window& w = this->Windows[this->ActiveWindow];
		w = Window();
		w.graphs = curves;
		w.graphx = "energy (keV)";
		w.graphy = f.relative ? "relative efficiency" : "efficiency";
		w.graphlogx = true;
		w.graphlogy = true;
		w.title = "EFF : the efficiency";
		this->ShowWindow(this->ActiveWindow, true);
	}

	bool Session::EffCommand(const CommandLine& cmd) {
		const std::string what = cmd.args.empty() ? std::string() : cmd.Upper(0);
		if (what.empty()) {
			if (this->EffPoints.empty()) {
				this->Out("the EFF list is empty : fit the peaks of a source run, CALF MATCH SOURCE, then EFF ADD SOURCE ACT A KBQ DATE D MEAS D LIVE T");
				return true;
			}
			this->EffFitNow(false);
		} else if (what == "ADD") {
			this->EffAdd(cmd);
		} else if (what == "DEG") {
			double d = 0.0;
			if (cmd.args.size() < 2 or not this->Syms.Number(cmd.args[1], d) or d < 1.0 or d > 5.0 or d != std::floor(d)) {
				throw std::runtime_error("EFF DEG 1 to 5 (3 by default)");
			}
			this->EffDegree = static_cast<int>(d);
			if (not this->EffPoints.empty()) {
				this->EffFitNow(false);
			}
		} else if (what == "REL" or what == "ABS") {
			this->EffRelative = what == "REL";
			this->Out(std::string("EFF : ") + (this->EffRelative ? "the relative efficiency, each source after the first with its own scale" : "the efficiency from the activities"));
			if (not this->EffPoints.empty()) {
				this->EffFitNow(false);
			}
		} else if (what == "DEL") {
			double n = 0.0;
			if (cmd.args.size() < 2 or not this->Syms.Number(cmd.args[1], n) or n < 1 or n > this->EffPoints.size()) {
				throw std::runtime_error("EFF DEL N : N is a peak of the EFF table");
			}
			this->EffPoints.erase(this->EffPoints.begin() + static_cast<long>(n) - 1);
			this->EffResult.reset();
			this->Out("EFF : peak " + cmd.args[1] + " left out, " + std::to_string(this->EffPoints.size()) + " remain");
			if (not this->EffPoints.empty()) {
				this->EffFitNow(true);
			}
		} else if (what == "CLR") {
			this->EffPoints.clear();
			this->EffSources.clear();
			this->EffResult.reset();
			this->Out("the EFF list is empty");
		} else if (what == "AT") {
			double e = 0.0;
			if (cmd.args.size() < 2 or not this->Syms.Number(cmd.args[1], e) or e <= 0.0) {
				throw std::runtime_error("EFF AT E : E in keV");
			}
			if (not this->EffResult) {
				throw std::runtime_error("no EFF fit yet");
			}
			const EffFit& f = *this->EffResult;
			std::vector<double> g = Powers(e, f.degree);
			double v = 0.0;
			for (size_t j = 0; j < g.size(); ++j) {
				v += f.coef[j] * g[j];
			}
			g.resize(f.coef.size(), 0.0);
			const double rel = std::sqrt(Variance(f.cov, g));
			std::ostringstream out;
			out << "EFF : " << (f.relative ? "relative efficiency" : "efficiency") << " at " << FormatValue(e, 7) << " keV = " << FormatValue(std::exp(v), 5) << " +- " << Percent(rel) << " (the fit)";
			if (not f.relative) {
				std::string acts;
				for (const auto& [s, col] : f.column) {
					if (this->EffSources[s].dact > 0.0) {
						acts += (acts.empty() ? "" : ", ") + this->EffSources[s].name + " " + Percent(this->EffSources[s].dact);
					}
				}
				if (not acts.empty()) {
					out << ", the activities add " << acts << " (not in the fit)";
				}
			}
			if (e < f.emin or e > f.emax) {
				out << " ; outside the peaks (" << FormatValue(f.emin, 6) << " to " << FormatValue(f.emax, 6) << " keV) the curve is extrapolated";
			}
			this->Out(out.str());
			this->ToLog(out.str());
		} else if (what == "DRAW") {
			this->EffDraw();
		} else if (what == "WRITE") {
			if (cmd.args.size() < 2) {
				throw std::runtime_error("EFF WRITE file.txt [REPL]");
			}
			if (not this->EffResult) {
				throw std::runtime_error("no EFF fit yet");
			}
			const std::string path = cmd.args[1];
			if (std::filesystem::exists(path) and not (cmd.args.size() > 2 and cmd.Upper(2) == "REPL")) {
				throw std::runtime_error(path + " is there already, EFF WRITE " + path + " REPL writes over it");
			}
			std::ofstream o(path);
			if (not o) {
				throw std::runtime_error("unable to write " + path);
			}
			const EffFit& f = *this->EffResult;
			o << "# EFF : ln eff = sum a_i ln(E / 1000 keV)^i, DEG " << f.degree << (f.relative ? " REL" : "") << "\n# coefficients (a0 ... then the ln scales of the sources after the first, REL)\n";
			for (double c : f.coef) {
				o << Full(c) << " ";
			}
			o << "\n# covariance\n";
			for (const auto& row : f.cov) {
				for (double c : row) {
					o << Full(c) << " ";
				}
				o << "\n";
			}
			o << "# chi2 " << Full(f.chi2) << " ndf " << f.ndf << "\n# source E area darea intensity dintensity eff deff plot\n";
			for (const auto& p : this->EffPoints) {
				o << this->EffSources[p.source].name << " " << Full(p.e) << " " << Full(p.area) << " " << Full(p.darea) << " " << Full(p.intensity) << " " << Full(p.dintensity) << " " << Full(p.eff) << " " << Full(p.deff) << " " << p.plot << "\n";
			}
			this->Out("EFF : the fit and " + std::to_string(this->EffPoints.size()) + " peaks to " + path);
		} else {
			throw std::runtime_error("EFF, EFF ADD, DEG, REL, ABS, AT, DRAW, DEL, CLR or WRITE");
		}
		return true;
	}
} // namespace Viewer
