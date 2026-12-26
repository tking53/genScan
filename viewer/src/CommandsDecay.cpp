#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <regex>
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

		/// the time unit of an axis title : (s) (ms) (us) (ns) (min) (h) (hr) (d)
		std::string UnitOf(const std::string& title) {
			static const std::regex unit(R"(\(\s*(ns|us|ms|s|sec|min|m|h|hr|hrs|d|days?)\s*\))", std::regex::icase);
			std::smatch m;
			if (std::regex_search(title, m, unit)) {
				return m[1].str();
			}
			return "";
		}
	} // namespace

	void Session::DecayReport() {
		if (not this->DecayLast) {
			this->Out("no DECAY yet, DECAY ID LO,HI [MODEL 1|2|PD|PDN] fits the half-lives of a time spectrum");
			return;
		}
		const DecayResult& r = *this->DecayLast;
		const std::string u = this->DecayUnit.empty() ? std::string(" (x units)") : " " + this->DecayUnit;
		std::ostringstream out;
		out << "DECAY " << this->DecayCode << " " << this->DecayPlot << " : MODEL " << r.model << ", " << (r.poisson ? "Poisson likelihood" : "chi2") << ", " << r.nbins << " bins " << FormatValue(r.lo, 7) << " to " << FormatValue(r.hi, 7) << u << ", " << FormatValue(r.counts, 8) << " counts";
		for (const auto& p : r.pars) {
			out << "\n  " << std::left << std::setw(3) << p.name << std::right << " = " << FormatValue(p.value, 7);
			if (p.fixed) {
				out << " (fixed)";
			} else {
				out << " +- " << FormatValue(p.error, 3);
				if (p.minos) {
					out << " (MINOS " << FormatValue(p.minos->first, 3) << " +" << FormatValue(p.minos->second, 3) << ")";
				}
			}
			if (p.name[0] == 'T') {
				out << u << (p.name == "T" ? " (half-life)" : "");
			} else if (p.name[0] == 'N') {
				out << " decays after " << FormatValue(r.lo, 6) << " (counted)";
			} else if (p.name == "B") {
				out << " per bin";
			} else if (p.name == "PN") {
				out << " (beta-n branch)";
			}
		}
		out << "\n  deviance/ndf = " << FormatValue(r.ndf > 0 ? r.deviance / r.ndf : 0.0, 4) << ", Pearson chi2/ndf = " << FormatValue(r.ndf > 0 ? r.pearson / r.ndf : 0.0, 4) << " (" << r.ndf << " degrees of freedom)";
		if (r.model == "PD" or r.model == "PDN") {
			out << "\n  the daughters are taken as none at " << FormatValue(r.lo, 6) << " (the start of the range) and their decays are counted with the parent's";
		}
		for (const auto& w : r.warnings) {
			out << "\nwarning : " << w;
		}
		this->Out(out.str());
		this->ToLog(out.str());
	}

	void Session::DecayCommand(const CommandLine& cmd) {
		const std::string what = cmd.args.empty() ? std::string() : cmd.Upper(0);
		if (what.empty()) {
			this->DecayReport();
			return;
		}
		if (what == "DRAW" or what == "WRITE") {
			if (not this->DecayLast) {
				throw std::runtime_error("no DECAY yet");
			}
			const DecayResult& r = *this->DecayLast;
			if (what == "WRITE") {
				if (cmd.args.size() < 2) {
					throw std::runtime_error("DECAY WRITE file.txt [REPL]");
				}
				const std::string path = cmd.args[1];
				if (std::filesystem::exists(path) and not (cmd.args.size() > 2 and cmd.Upper(2) == "REPL")) {
					throw std::runtime_error(path + " is there already, DECAY WRITE " + path + " REPL writes over it");
				}
				std::ofstream f(path);
				if (not f) {
					throw std::runtime_error("unable to write " + path);
				}
				f << "# DECAY " << this->DecayCode << " " << this->DecayPlot << " MODEL " << r.model << " " << (r.poisson ? "poisson" : "chi2") << " range " << Full(r.lo) << " " << Full(r.hi) << " unit " << (this->DecayUnit.empty() ? "x" : this->DecayUnit) << "\n";
				f << "# name value error fixed minos_down minos_up\n";
				for (const auto& p : r.pars) {
					f << p.name << " " << Full(p.value) << " " << Full(p.error) << " " << (p.fixed ? 1 : 0) << " " << (p.minos ? Full(p.minos->first) + " " + Full(p.minos->second) : std::string("nan nan")) << "\n";
				}
				f << "# deviance " << Full(r.deviance) << " pearson " << Full(r.pearson) << " ndf " << r.ndf << " counts " << Full(r.counts) << "\n";
				this->Out("DECAY : the fit to " + path);
				return;
			}
			auto his = this->Fetch(this->DecayCode, this->DecayPlot);
			if (cmd.args.size() > 1 and cmd.Upper(1) == "RES") {
				RateCurve res;
				res.label = "(data - fit) / sigma";
				const int b1 = std::max(1, his->FindFixBin(r.lo + 1e-9 * r.width)), b2 = std::min(his->GetNbinsX(), his->FindFixBin(r.hi - 1e-9 * r.width));
				for (int b = b1; b <= b2; ++b) {
					const double mu = r.Expected(his->GetXaxis()->GetBinLowEdge(b), his->GetXaxis()->GetBinUpEdge(b));
					const double e = r.poisson ? std::sqrt(std::max(mu, 1e-300)) : (his->GetBinError(b) > 0.0 ? his->GetBinError(b) : 1.0);
					res.t.push_back(his->GetBinCenter(b));
					res.r.push_back((his->GetBinContent(b) - mu) / e);
				}
				if (this->Windows.empty()) {
					this->Windows.resize(this->Draw->NumWindows() == 0 ? 1 : this->Draw->NumWindows());
				}
				Window& w = this->Windows[this->ActiveWindow];
				w = Window();
				w.graphs = {res};
				w.graphx = his->GetXaxis()->GetTitle();
				w.graphy = "(data - fit) / sigma";
				w.title = "DECAY " + this->DecayPlot + " : the residuals";
				this->ShowWindow(this->ActiveWindow, true);
				return;
			}
			// the plot, with the total, the parts and the background as counts per bin
			const Ref ref{this->DecayCode, this->DecayPlot, 1.0};
			this->LastDS = {ref};
			this->Display({ref}, false, false, false);
			Window& w = this->Windows[this->ActiveWindow];
			w.hasview = true;
			const double margin = 0.02 * (r.hi - r.lo);
			// not past the axis : the overflow bins would show
			w.xlo = std::max(r.lo - margin, his->GetXaxis()->GetXmin());
			w.xhi = std::min(r.hi + margin, his->GetXaxis()->GetXmax());
			const int steps = 400;
			std::vector<RateCurve> curves(1);
			curves[0].label = "fit";
			for (int i = 0; i <= steps; ++i) {
				const double t = r.lo + (r.hi - r.lo) * i / steps;
				const auto parts = r.Parts(t);
				double total = 0.0;
				for (const auto& [name, a] : parts) {
					total += a;
				}
				curves[0].t.push_back(t);
				curves[0].r.push_back(total * r.width);
				if (curves.size() == 1) {
					for (const auto& [name, a] : parts) {
						RateCurve c;
						c.label = name == "background" ? name : name + " " + FormatValue(r.Value(name.substr(name.rfind(' ') + 1)), 4) + (this->DecayUnit.empty() ? "" : " " + this->DecayUnit);
						curves.push_back(c);
					}
				}
				for (size_t k = 0; k < parts.size(); ++k) {
					curves[k + 1].t.push_back(t);
					curves[k + 1].r.push_back(parts[k].second * r.width);
				}
			}
			// one component alone is the fit less the background : not drawn twice
			if (r.model == "1") {
				curves.erase(curves.begin() + 1);
			}
			w.overlays = curves;
			this->ShowWindow(this->ActiveWindow, true);
			return;
		}
		// DECAY [kf] ID LO,HI options
		static const std::set<std::string> words = {"MODEL", "T", "T2", "T3", "PN", "N1", "N2", "FIX", "LIM", "BKG", "MINOS", "UNIT", "CHI2"};
		size_t k = 0;
		while (k < cmd.args.size() and words.count(cmd.Upper(k)) == 0) {
			++k;
		}
		std::vector<std::string> pre(cmd.args.begin(), cmd.args.begin() + static_cast<long>(k));
		double lo = 0.0, hi = 0.0, a = 0.0, b = 0.0;
		CommandLine idpart;
		if (pre.size() >= 3 and this->Syms.Number(pre[pre.size() - 2], a) and this->Syms.Number(pre.back(), b)) {
			lo = std::min(a, b);
			hi = std::max(a, b);
			pre.resize(pre.size() - 2);
		} else {
			if (not this->Fit.fitlo or not this->Fit.fithi) {
				throw std::runtime_error("DECAY ID LO,HI : give the time range, or set it with the [ and ] keys");
			}
			lo = *this->Fit.fitlo;
			hi = *this->Fit.fithi;
		}
		idpart.args = pre;
		const auto refs = this->ResolveIDs(idpart, 0, 'N', false);
		if (refs.size() != 1) {
			throw std::runtime_error("DECAY takes one 1D time plot" + std::string(refs.empty() ? "" : ", that is " + std::to_string(refs.size())));
		}
		DecaySpec spec;
		std::string unit;
		auto number = [&](size_t ii, const std::string& usage) {
			double v = 0.0;
			if (ii >= cmd.args.size() or not this->Syms.Number(cmd.args[ii], v)) {
				throw std::runtime_error(usage);
			}
			return v;
		};
		auto param = [&](size_t ii) {
			if (ii >= cmd.args.size()) {
				throw std::runtime_error("FIX and LIM take a parameter : T T2 T3 PN B N1 N2");
			}
			return cmd.Upper(ii);
		};
		for (size_t ii = k; ii < cmd.args.size(); ++ii) {
			const std::string up = cmd.Upper(ii);
			if (up == "MODEL") {
				if (ii + 1 >= cmd.args.size()) {
					throw std::runtime_error("MODEL 1, 2, PD or PDN");
				}
				spec.model = cmd.Upper(++ii);
			} else if (up == "T" or up == "T2" or up == "T3" or up == "PN" or up == "N1" or up == "N2") {
				spec.start[up] = number(ii + 1, up + " V : the start value of " + up);
				++ii;
			} else if (up == "FIX") {
				const std::string p = param(ii + 1);
				spec.fixed[p] = number(ii + 2, "FIX " + p + " V");
				ii += 2;
			} else if (up == "LIM") {
				const std::string p = param(ii + 1);
				const double l1 = number(ii + 2, "LIM " + p + " LO,HI"), l2 = number(ii + 3, "LIM " + p + " LO,HI");
				if (not (l2 > l1)) {
					throw std::runtime_error("LIM " + p + " LO,HI with LO below HI");
				}
				spec.limits[p] = {l1, l2};
				ii += 3;
			} else if (up == "BKG") {
				if (ii + 1 < cmd.args.size() and cmd.Upper(ii + 1) == "FREE") {
					++ii;
				} else if (ii + 1 < cmd.args.size() and cmd.Upper(ii + 1) == "FIX") {
					spec.fixed["B"] = number(ii + 2, "BKG FIX B : the background per bin");
					ii += 2;
				} else {
					const double r1 = number(ii + 1, "BKG FREE, BKG FIX B or BKG LO,HI (a region with no decay left)"), r2 = number(ii + 2, "BKG LO,HI");
					spec.bkgregion = std::make_pair(std::min(r1, r2), std::max(r1, r2));
					ii += 2;
				}
			} else if (up == "MINOS") {
				spec.minos = true;
			} else if (up == "CHI2") {
				spec.chi2 = true;
			} else if (up == "UNIT") {
				if (ii + 1 >= cmd.args.size()) {
					throw std::runtime_error("UNIT s|ms|us|min|h|d");
				}
				unit = cmd.args[++ii];
			}
		}
		auto his = this->FetchRef(refs.front());
		if (his->GetDimension() != 1) {
			throw std::runtime_error(refs.front().name + " is not 1D : project it first (PJ, GX, GY)");
		}
		std::vector<DecayBin> bins;
		for (int bb = 1; bb <= his->GetNbinsX(); ++bb) {
			const double c = his->GetBinCenter(bb);
			if (c >= lo and c <= hi) {
				bins.push_back({his->GetXaxis()->GetBinLowEdge(bb), his->GetXaxis()->GetBinUpEdge(bb), his->GetBinContent(bb), his->GetBinError(bb)});
			}
		}
		const DecayResult r = DecayFit(bins, spec);
		if (not r.ok) {
			throw std::runtime_error("DECAY : " + r.error);
		}
		this->DecayLast = r;
		this->DecayCode = refs.front().code;
		this->DecayPlot = refs.front().name;
		this->DecayUnit = unit.empty() ? UnitOf(his->GetXaxis()->GetTitle()) : unit;
		this->DecayReport();
	}
} // namespace Viewer
