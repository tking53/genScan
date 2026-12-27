#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <limits>
#include <sstream>
#include <stdexcept>

#include "Calibration.hpp"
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

		/// a relative error in % for the table, below 0.01 % as <0.01
		std::string Pc(double rel) {
			return 100.0 * rel < 0.01 ? std::string("<0.01") : FormatValue(100.0 * rel, 3);
		}

		/// the derivatives of ln eff by the EFF parameters at E : ln(E / 1000)^i, 0 for the source scales (REL)
		std::vector<double> EffGradient(const EffFit& f, double e) {
			std::vector<double> g(f.coef.size(), 0.0);
			const double x = std::log(e / 1000.0);
			double v = 1.0;
			for (int i = 0; i <= f.degree and static_cast<size_t>(i) < g.size(); ++i) {
				g[static_cast<size_t>(i)] = v;
				v *= x;
			}
			return g;
		}

		double LnEff(const EffFit& f, const std::vector<double>& g) {
			double v = 0.0;
			for (int i = 0; i <= f.degree and static_cast<size_t>(i) < g.size(); ++i) {
				v += f.coef[static_cast<size_t>(i)] * g[static_cast<size_t>(i)];
			}
			return v;
		}
	} // namespace

	//------------------------------------------------------------------ PEAKS

	void Session::PeaksCommand(const CommandLine& cmd) {
		if (not cmd.args.empty() and cmd.Upper(0) == "WRITE") {
			this->PeaksWrite(cmd);
			return;
		}
		std::string plot;
		std::optional<double> refvalue, live;
		double scale = 100.0;
		for (size_t ii = 0; ii < cmd.args.size(); ++ii) {
			const std::string w = cmd.Upper(ii);
			double v = 0.0;
			if (w == "PLOT" and ii + 1 < cmd.args.size()) {
				plot = cmd.args[++ii];
			} else if (w == "REF" and ii + 1 < cmd.args.size() and this->Syms.Number(cmd.args[ii + 1], v)) {
				refvalue = v;
				++ii;
				if (ii + 1 < cmd.args.size() and this->Syms.Number(cmd.args[ii + 1], v)) {
					if (not (v > 0.0)) {
						throw std::runtime_error("PEAKS REF N|E SCALE : the scale is above 0");
					}
					scale = v;
					++ii;
				}
			} else if (w == "LIVE" and ii + 1 < cmd.args.size() and this->Syms.Number(cmd.args[ii + 1], v)) {
				if (not (v > 0.0)) {
					throw std::runtime_error("PEAKS LIVE T : the live time in s, above 0");
				}
				live = v;
				++ii;
			} else {
				throw std::runtime_error("PEAKS [PLOT name] [REF N|E [SCALE]] [LIVE T]  or  PEAKS WRITE file.txt [REPL]");
			}
		}
		if (not this->EffResult) {
			throw std::runtime_error("PEAKS needs an efficiency curve : EFF ADD the source peaks and EFF first");
		}
		if (this->CalPeaks.empty()) {
			throw std::runtime_error("the CALF list is empty : FIT or GFIT the peaks first, PEAKS takes their areas from it");
		}
		const EffFit& f = *this->EffResult;
		if (live and f.relative) {
			throw std::runtime_error("PEAKS LIVE needs the efficiency from the activities (EFF ABS) : with EFF REL its scale is that of the first source");
		}

		// the peaks : the energy given to the entry (CALF, CALF MATCH), or its position through ECAL or CAL
		std::vector<PeaksRow> rows;
		for (size_t ii = 0; ii < this->CalPeaks.size(); ++ii) {
			const CalPeak& c = this->CalPeaks[ii];
			if (not plot.empty() and c.plot != plot) {
				continue;
			}
			PeaksRow r;
			r.entry = ii + 1;
			r.plot = c.plot;
			r.x = c.x;
			if (c.energy) {
				r.e = *c.energy;
				r.given = true;
			} else if (this->Fit.hasecal) {
				r.e = this->Fit.eco + this->Fit.eca * c.x + this->Fit.ecb * c.x * c.x;
				r.de = std::fabs(this->Fit.eca + 2.0 * this->Fit.ecb * c.x) * c.dx;
			} else {
				r.e = this->Energy(c.x);
				r.de = std::fabs(this->Settings.cal[1] + 2.0 * this->Settings.cal[2] * c.x) * c.dx;
			}
			r.area = c.area;
			r.darea = c.darea;
			r.atlimit = c.atlimit;
			if (not (r.e > 0.0) or not (c.area > 0.0)) {
				r.skipped = true;
				rows.push_back(r);
				continue;
			}
			const std::vector<double> g = EffGradient(f, r.e);
			r.eff = std::exp(LnEff(f, g));
			r.deff = std::sqrt(Variance(f.cov, g));
			r.n = r.area / r.eff;
			r.dn = std::sqrt(std::pow(r.darea / r.area, 2) + r.deff * r.deff);
			if (live) {
				r.n /= *live;
			}
			r.extrapolated = r.e < f.emin or r.e > f.emax;
			rows.push_back(r);
		}
		if (rows.empty()) {
			throw std::runtime_error("no CALF peak is from plot " + plot);
		}

		// the reference : an entry of the CALF list, or the peak nearest an energy
		std::optional<size_t> ref;
		if (refvalue) {
			const double v = *refvalue;
			if (v == std::floor(v) and v >= 1.0 and v <= static_cast<double>(this->CalPeaks.size())) {
				for (size_t k = 0; k < rows.size(); ++k) {
					if (rows[k].entry == static_cast<size_t>(v)) {
						ref = k;
					}
				}
			} else {
				double best = std::numeric_limits<double>::max();
				for (size_t k = 0; k < rows.size(); ++k) {
					const double fw = this->CalPeaks[rows[k].entry - 1].fwhm;
					const double d = std::fabs(rows[k].e - v);
					if (not rows[k].skipped and d < best and d < std::max(3.0 * fw, 1.0)) {
						best = d;
						ref = k;
					}
				}
			}
			if (not ref or rows[*ref].skipped) {
				throw std::runtime_error("PEAKS REF " + FormatValue(v, 7) + " : no peak of the table is entry " + FormatValue(v, 7) + " or within 3 FWHM of " + FormatValue(v, 7) + " keV");
			}
			// I / I_ref : the efficiency curve's error mostly cancels, ln eff_i - ln eff_ref has (g_i - g_ref) C (g_i - g_ref)
			const PeaksRow& rr = rows[*ref];
			const std::vector<double> gref = EffGradient(f, rr.e);
			for (size_t k = 0; k < rows.size(); ++k) {
				PeaksRow& r = rows[k];
				if (r.skipped) {
					continue;
				}
				r.rel = scale * r.n / rr.n;
				if (k == *ref) {
					r.drel = 0.0;
					continue;
				}
				std::vector<double> d = EffGradient(f, r.e);
				for (size_t j = 0; j < d.size(); ++j) {
					d[j] -= gref[j];
				}
				r.drel = std::sqrt(std::pow(r.darea / r.area, 2) + std::pow(rr.darea / rr.area, 2) + Variance(f.cov, d));
			}
		}

		// the table
		std::ostringstream out;
		const std::string what = f.relative ? "N = area / eff (EFF REL : the scale of the first source, only the ratios mean something)" : (live ? "N = area / eff / LIVE, the gamma rays emitted per s" : "N = area / eff, the gamma rays emitted");
		out << "PEAKS : " << rows.size() << (rows.size() == 1 ? " peak" : " peaks") << (plot.empty() ? std::string() : " of " + plot) << ", EFF DEG " << f.degree << ", " << what << "\n";
		out << "  NR  plot                E         AREA      %        EFF      %            N      %";
		if (ref) {
			out << "          I      %  (" << FormatValue(scale, 6) << " for " << rows[*ref].entry << ")";
		}
		out << "\n";
		for (const auto& r : rows) {
			out << std::setw(4) << r.entry << "  " << std::left << std::setw(12) << r.plot.substr(0, 12) << std::right << std::setw(11) << FormatValue(r.e, 7) << std::setw(13) << FormatValue(r.area, 7) << std::setw(7) << Pc(r.area > 0.0 ? r.darea / r.area : 0.0);
			if (r.skipped) {
				out << "  " << (r.e > 0.0 ? "no area" : "no energy (CAL, ECAL or CALF E)") << "\n";
				continue;
			}
			out << std::setw(11) << FormatValue(r.eff, 5) << std::setw(7) << Pc(r.deff) << std::setw(13) << FormatValue(r.n, 7) << std::setw(7) << Pc(r.dn);
			if (r.rel) {
				out << std::setw(11) << FormatValue(*r.rel, 6) << std::setw(7) << (*r.drel > 0.0 ? Pc(*r.drel) : std::string("-"));
			}
			out << (r.given ? "  line E" : "") << (r.extrapolated ? "  extrapolated" : "") << (r.atlimit ? "  at a limit" : "") << (ref and &r == &rows[*ref] ? "  ref" : "") << "\n";
		}
		out << "% are the relative errors ; the EFF errors are those of its fit";
		if (not f.relative) {
			std::string acts;
			for (const auto& [s, col] : f.column) {
				if (this->EffSources[s].dact > 0.0) {
					acts += (acts.empty() ? "" : ", ") + this->EffSources[s].name + " " + Percent(this->EffSources[s].dact);
				}
			}
			if (not acts.empty()) {
				out << ", the activities add " << acts << " to N (not to I)";
			}
		}
		bool extra = false, limit = false;
		for (const auto& r : rows) {
			extra = extra or r.extrapolated;
			limit = limit or r.atlimit;
		}
		if (extra) {
			out << "\nwarning : extrapolated : outside the EFF peaks (" << FormatValue(f.emin, 6) << " to " << FormatValue(f.emax, 6) << " keV) the curve is a guess";
		}
		if (limit) {
			out << "\nwarning : at a limit : the fit of that peak ended at DXMAX, WLIM or ALIM, its area is not to be trusted";
		}
		this->PeaksTable = rows;
		this->PeaksText = out.str();
		this->PeaksLive = live.value_or(0.0);
		this->PeaksRelative = f.relative;
		this->Out(out.str());
		this->ToLog(out.str());
	}

	void Session::PeaksWrite(const CommandLine& cmd) {
		if (cmd.args.size() < 2) {
			throw std::runtime_error("PEAKS WRITE file.txt [REPL]");
		}
		if (this->PeaksTable.empty()) {
			throw std::runtime_error("no PEAKS table yet");
		}
		const std::string path = cmd.args[1];
		if (std::filesystem::exists(path) and not (cmd.args.size() > 2 and cmd.Upper(2) == "REPL")) {
			throw std::runtime_error(path + " is there already, PEAKS WRITE " + path + " REPL writes over it");
		}
		std::ofstream o(path);
		if (not o) {
			throw std::runtime_error("unable to write " + path);
		}
		const double nan = std::numeric_limits<double>::quiet_NaN();
		o << "# PEAKS : N = area / eff" << (this->PeaksLive > 0.0 ? " / " + Full(this->PeaksLive) + " s" : std::string()) << (this->PeaksRelative ? " (EFF REL : the scale of the first source)" : "") << "\n";
		o << "# entry plot x E dE area darea eff deff(rel) N dN(rel) I dI flags (line : the energy given, extrapolated, limit)\n";
		for (const auto& r : this->PeaksTable) {
			std::string flags = std::string(r.given ? "line," : "") + (r.extrapolated ? "extrapolated," : "") + (r.atlimit ? "limit," : "") + (r.skipped ? "skipped," : "");
			if (flags.empty()) {
				flags = "-";
			} else {
				flags.pop_back();
			}
			o << r.entry << " " << r.plot << " " << Full(r.x) << " " << Full(r.e) << " " << Full(r.de) << " " << Full(r.area) << " " << Full(r.darea) << " " << Full(r.skipped ? nan : r.eff) << " " << Full(r.skipped ? nan : r.deff) << " " << Full(r.skipped ? nan : r.n) << " " << Full(r.skipped ? nan : r.dn) << " " << Full(r.rel ? *r.rel : nan) << " " << Full(r.rel ? *r.drel * *r.rel : nan) << " " << flags << "\n";
		}
		this->Out("PEAKS : " + std::to_string(this->PeaksTable.size()) + " peaks to " + path);
	}
} // namespace Viewer
