#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <limits>
#include <set>
#include <sstream>
#include <stdexcept>

#include "TH2.h"

#include "Decay.hpp"
#include "Render.hpp"
#include "Session.hpp"

namespace Viewer {
	namespace {
		std::string Full(double value) {
			std::ostringstream out;
			out << std::setprecision(10) << value;
			return out.str();
		}

		const DecayParam* Param(const DecayResult& r, const std::string& name) {
			for (const auto& p : r.pars) {
				if (p.name == name) {
					return &p;
				}
			}
			return nullptr;
		}

		/// the time bins of a 1D spectrum in lo..hi (by bin centre, as DECAY), with the known part of each
		std::vector<DecayBin> TimeBins(const TH1& h, double lo, double hi, const TH1* extra, double scale) {
			std::vector<DecayBin> bins;
			for (int bb = 1; bb <= h.GetNbinsX(); ++bb) {
				const double c = h.GetBinCenter(bb);
				if (c >= lo and c <= hi) {
					bins.push_back({h.GetXaxis()->GetBinLowEdge(bb), h.GetXaxis()->GetBinUpEdge(bb), h.GetBinContent(bb), h.GetBinError(bb), extra != nullptr ? scale * extra->GetBinContent(bb) : 0.0});
				}
			}
			return bins;
		}
	} // namespace

	//------------------------------------------------------------------ DGATE

	void Session::DgateCommand(const CommandLine& cmd) {
		const std::string what = cmd.args.empty() ? std::string() : cmd.Upper(0);
		if (what.empty()) {
			this->DgateReport();
			return;
		}
		if (what == "CLR") {
			this->Dgate.clear();
			this->DgateJointResult.reset();
			this->Out("the DGATE table is empty");
			return;
		}
		const bool sub = what == "SHOW" or what == "DRAW" or what == "DROP" or what == "WRITE" or (what == "JOINT" and cmd.args.size() == 1);
		if (not sub) {
			this->DgateRun(cmd);
			return;
		}
		if (this->Dgate.empty()) {
			throw std::runtime_error("no DGATE yet");
		}
		auto row = [&](size_t ii) -> DgateRow& {
			double n = 0.0;
			if (ii >= cmd.args.size() or not this->Syms.Number(cmd.args[ii], n) or n < 1 or n > this->Dgate.size()) {
				throw std::runtime_error("DGATE " + what + " N : N is a gate of the table (DGATE lists them)");
			}
			return this->Dgate[static_cast<size_t>(n) - 1];
		};
		if (what == "JOINT") {
			this->DgateJointOn = true;
			this->DgateSummary();
			this->DgateReport();
		} else if (what == "DROP") {
			DgateRow& r = row(1);
			r.dropped = true;
			this->Out("DGATE : " + r.name + " left out of the mean and the joint fit");
			this->DgateSummary();
			this->DgateReport();
		} else if (what == "SHOW") {
			DgateRow& r = row(1);
			if (not r.result.ok) {
				throw std::runtime_error("DGATE SHOW : " + r.name + " has no fit (" + r.status + ")");
			}
			// its time spectrum to B1, then as DECAY DRAW
			std::vector<double> edges;
			for (const auto& b : r.bins) {
				edges.push_back(b.a);
			}
			edges.push_back(r.bins.back().b);
			auto h = std::make_unique<TH1D>("B1", ("DGATE " + r.name).c_str(), static_cast<int>(r.bins.size()), edges.data());
			h->SetDirectory(nullptr);
			h->Sumw2();
			for (size_t ii = 0; ii < r.bins.size(); ++ii) {
				h->SetBinContent(static_cast<int>(ii) + 1, r.bins[ii].n);
				h->SetBinError(static_cast<int>(ii) + 1, std::sqrt(std::max(r.bins[ii].n, 0.0)));
			}
			h->GetXaxis()->SetTitle(this->DgateUnit.empty() ? "time" : ("time (" + this->DgateUnit + ")").c_str());
			this->Buf.Set(1, std::move(h));
			this->SyncMemory();
			this->DecayLast = r.result;
			this->DecayCode = 'M';
			this->DecayPlot = "B1";
			this->DecayUnit = this->DgateUnit;
			this->Out("DGATE : " + r.name + " to B1, its fit is the DECAY one now");
			this->DecayReport();
			CommandLine draw;
			draw.verb = "DECAY";
			draw.args = {"DRAW"};
			this->DecayCommand(draw);
		} else if (what == "DRAW") {
			RateCurve good, flagged;
			good.label = "ok";
			flagged.label = "flagged (DGATE lists why)";
			double xlo = std::numeric_limits<double>::max(), xhi = -xlo;
			for (size_t ii = 0; ii < this->Dgate.size(); ++ii) {
				const DgateRow& r = this->Dgate[ii];
				const DecayParam* t = r.result.ok ? Param(r.result, "T") : nullptr;
				if (t == nullptr) {
					continue;
				}
				const double x = r.gate ? 0.5 * (r.glo + r.ghi) : static_cast<double>(ii + 1);
				RateCurve& c = (r.status == "ok" and not r.dropped) ? good : flagged;
				c.t.push_back(x);
				c.r.push_back(t->value);
				c.dr.push_back(t->error);
				xlo = std::min(xlo, x);
				xhi = std::max(xhi, x);
			}
			if (good.t.empty() and flagged.t.empty()) {
				throw std::runtime_error("DGATE DRAW : no gate has a fit");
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
			const double pad = xhi > xlo ? 0.05 * (xhi - xlo) : 0.5;
			auto line = [&](const std::string& label, double v) {
				RateCurve c;
				c.label = label;
				c.line = true;
				c.t = {xlo - pad, xhi + pad};
				c.r = {v, v};
				w.graphs.push_back(c);
			};
			if (this->DgateMean) {
				line("weighted mean " + FormatValue(this->DgateMean->first, 5), this->DgateMean->first);
				line("mean - error", this->DgateMean->first - this->DgateMean->second);
				line("mean + error", this->DgateMean->first + this->DgateMean->second);
			}
			if (this->DgateJointResult and this->DgateJointResult->ok) {
				line("joint fit " + FormatValue(this->DgateJointResult->shared[0].value, 5), this->DgateJointResult->shared[0].value);
			}
			w.graphx = this->Dgate.front().gate ? std::string("gate centre") : std::string("plot (DGATE lists them)");
			w.graphy = "T" + (this->DgateUnit.empty() ? std::string() : " (" + this->DgateUnit + ")");
			w.title = "DGATE : the half-life of each gate";
			this->ShowWindow(this->ActiveWindow, true);
		} else if (what == "WRITE") {
			if (cmd.args.size() < 2) {
				throw std::runtime_error("DGATE WRITE file.txt [REPL]");
			}
			const std::string path = cmd.args[1];
			if (std::filesystem::exists(path) and not (cmd.args.size() > 2 and cmd.Upper(2) == "REPL")) {
				throw std::runtime_error(path + " is there already, DGATE WRITE " + path + " REPL writes over it");
			}
			std::ofstream o(path);
			if (not o) {
				throw std::runtime_error("unable to write " + path);
			}
			const double nan = std::numeric_limits<double>::quiet_NaN();
			o << "# DGATE MODEL " << this->DgateSpec.model << " time " << Full(this->DgateLo) << " " << Full(this->DgateHi) << " unit " << (this->DgateUnit.empty() ? "x" : this->DgateUnit) << "\n";
			o << "# index name gate_lo gate_hi counts bg_scale T dT T2 dT2 deviance ndf status dropped\n";
			for (size_t ii = 0; ii < this->Dgate.size(); ++ii) {
				const DgateRow& r = this->Dgate[ii];
				const DecayParam* t = r.result.ok ? Param(r.result, "T") : nullptr;
				const DecayParam* t2 = r.result.ok ? Param(r.result, "T2") : nullptr;
				std::string status = r.status;
				std::replace(status.begin(), status.end(), ' ', '_');
				o << ii + 1 << " " << r.name << " " << Full(r.gate ? r.glo : nan) << " " << Full(r.gate ? r.ghi : nan) << " " << Full(r.counts) << " " << Full(r.bg.empty() ? nan : r.scale) << " " << Full(t ? t->value : nan) << " " << Full(t ? t->error : nan) << " " << Full(t2 ? t2->value : nan) << " " << Full(t2 ? t2->error : nan) << " " << Full(r.result.ok ? r.result.deviance : nan) << " " << (r.result.ok ? r.result.ndf : 0) << " " << status << " " << (r.dropped ? 1 : 0) << "\n";
			}
			if (this->DgateMean) {
				o << "# weighted mean T " << Full(this->DgateMean->first) << " " << Full(this->DgateMean->second) << " chi2 " << Full(this->DgateChi2) << " ndf " << this->DgateNdf << "\n";
			}
			if (this->DgateJointResult and this->DgateJointResult->ok) {
				for (const auto& p : this->DgateJointResult->shared) {
					o << "# joint " << p.name << " " << Full(p.value) << " " << Full(p.error) << (p.fixed ? " fixed" : "") << "\n";
				}
				o << "# joint deviance " << Full(this->DgateJointResult->deviance) << " ndf " << this->DgateJointResult->ndf << "\n";
			}
			this->Out("DGATE : " + std::to_string(this->Dgate.size()) + " gates to " + path);
		}
	}

	void Session::DgateRun(const CommandLine& cmd) {
		static const std::set<std::string> decaywords = {"MODEL", "T", "T2", "T3", "PN", "N1", "N2", "FIX", "LIM", "BKG", "MINOS", "UNIT", "CHI2"};
		static const std::set<std::string> ours = {"GATE", "BG", "TIME", "YE", "JOINT"};
		auto number = [&](size_t ii, double& v) {
			return ii < cmd.args.size() and this->Syms.Number(cmd.args[ii], v);
		};
		size_t k = 0;
		while (k < cmd.args.size() and decaywords.count(cmd.Upper(k)) == 0 and ours.count(cmd.Upper(k)) == 0) {
			++k;
		}
		std::vector<std::string> pre(cmd.args.begin(), cmd.args.begin() + static_cast<long>(k));
		struct GateSpec {
			double lo, hi;
			std::vector<std::pair<double, double>> bg;
		};
		std::vector<GateSpec> gates;
		std::optional<std::pair<double, double>> time;
		bool ye = false, joint = false;
		CommandLine opts;
		opts.verb = "DECAY";
		for (size_t ii = k; ii < cmd.args.size(); ++ii) {
			const std::string up = cmd.Upper(ii);
			double a = 0.0, b = 0.0;
			if (up == "GATE") {
				if (not number(ii + 1, a) or not number(ii + 2, b)) {
					throw std::runtime_error("GATE LO,HI : the window on the energy axis");
				}
				gates.push_back({std::min(a, b), std::max(a, b), {}});
				ii += 2;
			} else if (up == "BG") {
				if (gates.empty()) {
					throw std::runtime_error("BG LO,HI [LO,HI] comes after the GATE it belongs to");
				}
				if (not number(ii + 1, a) or not number(ii + 2, b)) {
					throw std::runtime_error("BG LO,HI [LO,HI] : one or two background windows");
				}
				gates.back().bg.push_back({std::min(a, b), std::max(a, b)});
				ii += 2;
				if (number(ii + 1, a) and number(ii + 2, b)) {
					gates.back().bg.push_back({std::min(a, b), std::max(a, b)});
					ii += 2;
				}
			} else if (up == "TIME") {
				if (not number(ii + 1, a) or not number(ii + 2, b)) {
					throw std::runtime_error("TIME LO,HI : the time range of the fits");
				}
				time = std::make_pair(std::min(a, b), std::max(a, b));
				ii += 2;
			} else if (up == "YE") {
				ye = true;
			} else if (up == "JOINT") {
				joint = true;
			} else {
				opts.args.push_back(cmd.args[ii]);
			}
		}
		DecaySpec spec;
		std::string unit;
		this->DecayOptions(opts, 0, spec, unit);
		const bool twod = not gates.empty();
		double lo = 0.0, hi = 0.0, a = 0.0, b = 0.0;
		if (twod) {
			if (not time) {
				throw std::runtime_error("DGATE [kf] ID GATE LO,HI [BG LO,HI [LO,HI]] ... TIME LO,HI : give the time range");
			}
			lo = time->first;
			hi = time->second;
		} else if (pre.size() >= 3 and this->Syms.Number(pre[pre.size() - 2], a) and this->Syms.Number(pre.back(), b)) {
			lo = std::min(a, b);
			hi = std::max(a, b);
			pre.resize(pre.size() - 2);
		} else {
			throw std::runtime_error("DGATE IDS LO,HI [DECAY options] or DGATE [kf] ID GATE LO,HI [BG LO,HI [LO,HI]] ... TIME LO,HI [YE] [JOINT]");
		}
		CommandLine idpart;
		idpart.args = pre;
		const auto refs = this->ResolveIDs(idpart, 0, 'N', false);
		if (refs.empty()) {
			throw std::runtime_error("DGATE : no plot");
		}
		std::vector<DgateRow> rows;
		std::string unitfrom;
		std::vector<std::string> warnings;
		if (twod) {
			if (refs.size() != 1) {
				throw std::runtime_error("DGATE with GATE takes one 2D plot, that is " + std::to_string(refs.size()));
			}
			auto his = this->FetchRef(refs.front());
			auto* h2 = dynamic_cast<TH2*>(his.get());
			if (h2 == nullptr) {
				throw std::runtime_error(refs.front().name + " is not 2D : GATE needs energy against time (energy on x, YE for energy on y)");
			}
			const TAxis* ea = ye ? h2->GetYaxis() : h2->GetXaxis();
			const TAxis* ta = ye ? h2->GetXaxis() : h2->GetYaxis();
			unitfrom = ta->GetTitle();
			auto binsof = [&](double glo, double ghi) {
				if (ghi < ea->GetXmin() or glo > ea->GetXmax()) {
					throw std::runtime_error("the gate " + FormatValue(glo, 6) + " to " + FormatValue(ghi, 6) + " is outside the energy axis (" + FormatValue(ea->GetXmin(), 6) + " to " + FormatValue(ea->GetXmax(), 6) + ")");
				}
				return std::make_pair(std::max(1, ea->FindFixBin(glo)), std::min(ea->GetNbins(), ea->FindFixBin(ghi)));
			};
			auto project = [&](std::pair<int, int> bb, const std::string& name) {
				std::unique_ptr<TH1D> p(ye ? h2->ProjectionX(name.c_str(), bb.first, bb.second) : h2->ProjectionY(name.c_str(), bb.first, bb.second));
				p->SetDirectory(nullptr);
				return p;
			};
			auto overlap = [](std::pair<int, int> x, std::pair<int, int> y) {
				return x.first <= y.second and y.first <= x.second;
			};
			std::vector<std::pair<int, int>> peakbins;
			for (const auto& g : gates) {
				peakbins.push_back(binsof(g.lo, g.hi));
			}
			for (size_t i = 0; i < peakbins.size(); ++i) {
				for (size_t j = i + 1; j < peakbins.size(); ++j) {
					if (overlap(peakbins[i], peakbins[j])) {
						throw std::runtime_error("the gates " + std::to_string(i + 1) + " and " + std::to_string(j + 1) + " overlap : the same counts would be in two of them");
					}
				}
			}
			for (size_t gi = 0; gi < gates.size(); ++gi) {
				const GateSpec& g = gates[gi];
				DgateRow r;
				r.code = refs.front().code;
				r.plot = refs.front().name;
				r.gate = true;
				r.glo = g.lo;
				r.ghi = g.hi;
				r.bg = g.bg;
				r.name = FormatValue(g.lo, 6) + "-" + FormatValue(g.hi, 6);
				auto peak = project(peakbins[gi], "__dgate_peak");
				std::unique_ptr<TH1D> bg;
				int nbg = 0;
				for (const auto& w : g.bg) {
					const auto bb = binsof(w.first, w.second);
					if (overlap(bb, peakbins[gi])) {
						throw std::runtime_error("the BG window " + FormatValue(w.first, 6) + " to " + FormatValue(w.second, 6) + " overlaps its gate " + r.name);
					}
					auto p = project(bb, "__dgate_bg");
					if (bg) {
						bg->Add(p.get());
					} else {
						bg = std::move(p);
					}
					nbg += bb.second - bb.first + 1;
				}
				const int npk = peakbins[gi].second - peakbins[gi].first + 1;
				r.scale = nbg > 0 ? static_cast<double>(npk) / nbg : 0.0;
				if (nbg > 0 and nbg <= npk) {
					warnings.push_back("gate " + std::to_string(gi + 1) + " : the BG windows (" + std::to_string(nbg) + " bins) are not wider than the gate (" + std::to_string(npk) + ") : their own noise, not in the fit, is as large as the gate's");
				}
				r.bins = TimeBins(*peak, lo, hi, bg.get(), r.scale);
				rows.push_back(std::move(r));
			}
		} else {
			for (const auto& ref : refs) {
				auto his = this->FetchRef(ref);
				if (his->GetDimension() != 1) {
					throw std::runtime_error(ref.name + " is not 1D : DGATE IDS takes time spectra, GATE takes a 2D plot");
				}
				if (unitfrom.empty()) {
					unitfrom = his->GetXaxis()->GetTitle();
				}
				DgateRow r;
				r.code = ref.code;
				r.plot = ref.name;
				r.name = ref.name;
				r.bins = TimeBins(*his, lo, hi, nullptr, 0.0);
				rows.push_back(std::move(r));
			}
		}
		// each gate its own DECAY
		for (auto& r : rows) {
			for (const auto& b : r.bins) {
				r.counts += b.n;
			}
			if (r.counts <= 0.0) {
				r.status = "empty";
				continue;
			}
			r.result = DecayFit(r.bins, spec);
			if (not r.result.ok) {
				r.status = "fit failed";
				r.note = r.result.error;
				continue;
			}
			const DecayParam* n1 = Param(r.result, "N1");
			bool limit = false;
			for (const auto& w : r.result.warnings) {
				limit = limit or w.find("LIM") != std::string::npos or w.find("bound") != std::string::npos;
			}
			if (limit) {
				r.status = "at a limit";
			} else if (n1 != nullptr and n1->value < 50.0) {
				r.status = "low counts";
			} else {
				r.status = "ok";
			}
			for (const auto& w : r.result.warnings) {
				r.note += (r.note.empty() ? "" : " ; ") + w;
			}
		}
		this->Dgate = std::move(rows);
		this->DgateSpec = spec;
		this->DgateLo = lo;
		this->DgateHi = hi;
		this->DgateUnit = unit.empty() ? DecayUnitOf(unitfrom) : unit;
		this->DgateJointOn = joint;
		this->DgateWarnings = warnings;
		this->DgateSummary();
		this->DgateReport();
	}

	void Session::DgateSummary() {
		this->DgateMean.reset();
		this->DgateJointResult.reset();
		this->DgateChi2 = 0.0;
		this->DgateNdf = 0;
		std::vector<size_t> use;
		double sw = 0.0, sv = 0.0;
		for (size_t ii = 0; ii < this->Dgate.size(); ++ii) {
			const DgateRow& r = this->Dgate[ii];
			const DecayParam* t = r.result.ok ? Param(r.result, "T") : nullptr;
			if (r.status != "ok" or r.dropped or t == nullptr or t->fixed or not (t->error > 0.0)) {
				continue;
			}
			use.push_back(ii);
			sw += 1.0 / (t->error * t->error);
			sv += t->value / (t->error * t->error);
		}
		if (use.empty()) {
			return;
		}
		const double mean = sv / sw;
		this->DgateMean = std::make_pair(mean, 1.0 / std::sqrt(sw));
		for (size_t ii : use) {
			const DecayParam* t = Param(this->Dgate[ii].result, "T");
			this->DgateChi2 += std::pow((t->value - mean) / t->error, 2);
		}
		this->DgateNdf = static_cast<int>(use.size()) - 1;
		if (this->DgateJointOn and use.size() >= 2) {
			std::vector<std::vector<DecayBin>> bins;
			std::vector<DecayResult> starts;
			for (size_t ii : use) {
				bins.push_back(this->Dgate[ii].bins);
				starts.push_back(this->Dgate[ii].result);
			}
			this->DgateJointResult = DecayJoint(bins, starts, this->DgateSpec);
		}
	}

	void Session::DgateReport() {
		if (this->Dgate.empty()) {
			this->Out("no DGATE yet : DGATE IDS LO,HI or DGATE [kf] ID GATE LO,HI [BG LO,HI [LO,HI]] ... TIME LO,HI");
			return;
		}
		const std::string u = this->DgateUnit.empty() ? std::string() : " " + this->DgateUnit;
		const bool two = this->DgateSpec.model != "1";
		const DgateRow& f = this->Dgate.front();
		std::ostringstream out;
		out << "DGATE : " << this->Dgate.size() << (this->Dgate.size() == 1 ? " gate" : " gates") << (f.gate ? " of " + f.plot : std::string()) << ", time " << FormatValue(this->DgateLo, 6) << " to " << FormatValue(this->DgateHi, 6) << u << ", MODEL " << this->DgateSpec.model << "\n";
		out << "  NR  " << std::left << std::setw(20) << (f.gate ? "gate" : "plot") << std::right << std::setw(12) << "counts" << std::setw(5) << "BG" << std::setw(13) << "T" << std::setw(10) << "+-";
		if (two) {
			out << std::setw(13) << "T2" << std::setw(10) << "+-";
		}
		out << std::setw(9) << "dev/ndf" << "  status\n";
		for (size_t ii = 0; ii < this->Dgate.size(); ++ii) {
			const DgateRow& r = this->Dgate[ii];
			out << std::setw(4) << ii + 1 << "  " << std::left << std::setw(20) << r.name.substr(0, 20) << std::right << std::setw(12) << FormatValue(r.counts, 8) << std::setw(5) << (r.bg.empty() ? std::string("-") : std::to_string(r.bg.size()));
			const DecayParam* t = r.result.ok ? Param(r.result, "T") : nullptr;
			const DecayParam* t2 = r.result.ok ? Param(r.result, "T2") : nullptr;
			out << std::setw(13) << (t ? FormatValue(t->value, 6) : std::string("-")) << std::setw(10) << (t ? (t->fixed ? std::string("fixed") : FormatValue(t->error, 3)) : std::string("-"));
			if (two) {
				out << std::setw(13) << (t2 ? FormatValue(t2->value, 6) : std::string("-")) << std::setw(10) << (t2 ? (t2->fixed ? std::string("fixed") : FormatValue(t2->error, 3)) : std::string("-"));
			}
			out << std::setw(9) << (r.result.ok and r.result.ndf > 0 ? FormatValue(r.result.deviance / r.result.ndf, 3) : std::string("-")) << "  " << r.status << (r.dropped ? ", dropped" : "") << "\n";
		}
		for (size_t ii = 0; ii < this->Dgate.size(); ++ii) {
			if (not this->Dgate[ii].note.empty()) {
				out << "  " << ii + 1 << " : " << this->Dgate[ii].note << "\n";
			}
		}
		if (this->DgateMean) {
			const auto& [m, dm] = *this->DgateMean;
			out << "weighted mean of the ok gates : T = " << FormatValue(m, 6) << " +- " << FormatValue(dm, 3) << u;
			if (this->DgateNdf > 0) {
				out << ", chi2/ndf = " << FormatValue(this->DgateChi2 / this->DgateNdf, 3) << " (" << this->DgateNdf << ")";
			}
			// the gates off the others : the worst against the mean of the rest, taken out while above 3 sigma
			std::vector<std::pair<size_t, const DecayParam*>> set;
			for (size_t ii = 0; ii < this->Dgate.size(); ++ii) {
				const DgateRow& r = this->Dgate[ii];
				const DecayParam* t = r.result.ok ? Param(r.result, "T") : nullptr;
				if (r.status == "ok" and not r.dropped and t and not t->fixed and t->error > 0.0) {
					set.push_back({ii, t});
				}
			}
			std::string far;
			while (set.size() >= 3) {
				size_t worst = 0;
				double pull = 0.0;
				for (size_t a = 0; a < set.size(); ++a) {
					double sw = 0.0, sv = 0.0;
					for (size_t b = 0; b < set.size(); ++b) {
						if (b != a) {
							const double w = 1.0 / (set[b].second->error * set[b].second->error);
							sw += w;
							sv += w * set[b].second->value;
						}
					}
					const double p = std::fabs(set[a].second->value - sv / sw) / std::sqrt(set[a].second->error * set[a].second->error + 1.0 / sw);
					if (p > pull) {
						pull = p;
						worst = a;
					}
				}
				if (pull <= 3.0) {
					break;
				}
				far += " " + std::to_string(set[worst].first + 1);
				set.erase(set.begin() + static_cast<long>(worst));
			}
			if (not far.empty()) {
				out << "\nwarning : gate" << far << " more than 3 sigma from the others : another decay or a background in the gate ? DGATE DROP N leaves one out";
			} else if (this->DgateNdf > 0 and this->DgateChi2 / this->DgateNdf > 2.0) {
				out << "\nwarning : the gates scatter more than their errors (chi2/ndf " << FormatValue(this->DgateChi2 / this->DgateNdf, 3) << ")";
			}
		} else {
			out << "no ok gate for the mean";
		}
		if (this->DgateJointResult) {
			const DecayJointResult& j = *this->DgateJointResult;
			if (not j.ok) {
				out << "\njoint fit : " << j.error;
			} else {
				out << "\njoint fit of the ok gates (T shared, B and N per gate) :";
				for (const auto& p : j.shared) {
					out << " " << p.name << " = " << FormatValue(p.value, 6) << (p.fixed ? std::string(" (fixed)") : " +- " + FormatValue(p.error, 3)) << u;
				}
				out << ", deviance/ndf = " << FormatValue(j.ndf > 0 ? j.deviance / j.ndf : 0.0, 3) << " (" << j.ndf << ")";
				for (const auto& w : j.warnings) {
					out << "\nwarning : joint fit : " << w;
				}
				if (this->DgateMean and not j.shared.empty() and j.shared[0].name == "T" and not j.shared[0].fixed) {
					const double d = std::fabs(j.shared[0].value - this->DgateMean->first);
					if (d > std::max(this->DgateMean->second, j.shared[0].error)) {
						out << "\nwarning : the weighted mean and the joint fit differ by " << FormatValue(d, 3) << u << ", more than their errors : a gate that one T does not describe (the 3 sigma warning), or weak gates (the mean of fits with few counts is biased, the joint fit uses all the counts in one likelihood)";
					}
				}
			}
		} else if (this->DgateMean and this->DgateNdf > 0) {
			out << "\nDGATE JOINT fits the ok gates with one T";
		}
		for (const auto& w : this->DgateWarnings) {
			out << "\nwarning : " << w;
		}
		this->Out(out.str());
		this->ToLog(out.str());
	}
} // namespace Viewer
