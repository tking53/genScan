#include "Decay.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <regex>

#include "Math/Functor.h"
#include "Minuit2/Minuit2Minimizer.h"

namespace Viewer {
	namespace {
		const double Ln2 = std::log(2.0);

		/// decays of N (after t0) with lambda l in a..b
		double ExpIn(double n, double l, double a, double b) {
			return n * (std::exp(-l * a) - std::exp(-l * b));
		}

		/// the daughter (l2) fed by N parent decays (l1) from t0, in a..b
		double DaughterIn(double n, double l1, double l2, double a, double b) {
			if (std::fabs(l2 - l1) < 1e-9 * l1) {
				l2 = l1 * (1.0 + 1e-6);
			}
			return n * (l2 / (l2 - l1) * (std::exp(-l1 * a) - std::exp(-l1 * b)) - l1 / (l2 - l1) * (std::exp(-l2 * a) - std::exp(-l2 * b)));
		}

		double DaughterRate(double n, double l1, double l2, double t) {
			if (std::fabs(l2 - l1) < 1e-9 * l1) {
				l2 = l1 * (1.0 + 1e-6);
			}
			return n * l1 * l2 / (l2 - l1) * (std::exp(-l1 * t) - std::exp(-l2 * t));
		}

		/// the counts of the model in a..b (times from lo), p in the order of DecayNames
		double Model(const std::string& m, const double* p, double a, double b, double width) {
			double mu = p[0] * (b - a) / width;
			const double l1 = Ln2 / p[2];
			mu += ExpIn(p[1], l1, a, b);
			if (m == "2") {
				mu += ExpIn(p[3], Ln2 / p[4], a, b);
			} else if (m == "PD") {
				mu += DaughterIn(p[1], l1, Ln2 / p[3], a, b);
			} else if (m == "PDN") {
				mu += DaughterIn(p[1] * (1.0 - p[5]), l1, Ln2 / p[3], a, b) + DaughterIn(p[1] * p[5], l1, Ln2 / p[4], a, b);
			}
			return mu;
		}

		double Dev(double n, double mu) {
			mu = std::max(mu, 1e-300);
			return 2.0 * (mu - n + (n > 0.0 ? n * std::log(n / mu) : 0.0));
		}

		/// a bin's share of the deviance (Poisson) or chi2 for the model a (the decay, B and a known extra) ; with BG
		/// windows their true counts are profiled (Poisson) or their variance added (chi2) ; fitted : the gate's mean,
		/// bgfit : the BG part of it, pearson : the bin's Pearson chi2
		double BinTerm(const DecayBin& b, double a, bool poisson, double* fitted = nullptr, double* bgfit = nullptr, double* pearson = nullptr) {
			a += b.extra;
			double mu = a, bg = 0.0, term = 0.0, pe = 0.0;
			if (poisson) {
				if (b.bgscale > 0.0) {
					const double beta = DecayBgProfile(std::max(a, 0.0), b.n, b.bgn, b.bgscale);
					bg = b.bgscale * beta;
					mu = a + bg;
					term = Dev(b.n, mu) + Dev(b.bgn, beta);
					pe = (b.n - mu) * (b.n - mu) / std::max(mu, 1e-300) + (beta > 0.0 ? (b.bgn - beta) * (b.bgn - beta) / beta : 0.0);
				} else {
					term = Dev(b.n, mu);
					pe = (b.n - mu) * (b.n - mu) / std::max(mu, 1e-300);
				}
			} else {
				double e2 = std::pow(b.err > 0.0 ? b.err : std::max(std::sqrt(std::fabs(b.n)), 1.0), 2);
				if (b.bgscale > 0.0) {
					bg = b.bgscale * b.bgn;
					mu = a + bg;
					e2 += b.bgscale * b.bgscale * (b.bgerr > 0.0 ? b.bgerr * b.bgerr : std::fabs(b.bgn));
				}
				term = (b.n - mu) * (b.n - mu) / e2;
				pe = term;
			}
			if (fitted) {
				*fitted = mu;
			}
			if (bgfit) {
				*bgfit = bg;
			}
			if (pearson) {
				*pearson = pe;
			}
			return term;
		}

		/// the half-life of the counts above b over the bins : a weighted line through ln(n - b)
		std::optional<double> Slope(const std::vector<DecayBin>& bins, size_t from, size_t to, double bkg, double lo) {
			double sw = 0, sx = 0, sy = 0, sxx = 0, sxy = 0;
			for (size_t ii = from; ii < to and ii < bins.size(); ++ii) {
				const double y = bins[ii].n - bkg;
				if (y <= 0.0) {
					continue;
				}
				const double t = 0.5 * (bins[ii].a + bins[ii].b) - lo;
				const double w = y;
				sw += w;
				sx += w * t;
				sy += w * std::log(y);
				sxx += w * t * t;
				sxy += w * t * std::log(y);
			}
			const double d = sw * sxx - sx * sx;
			if (sw <= 0.0 or d <= 0.0) {
				return std::nullopt;
			}
			const double s = (sw * sxy - sx * sy) / d;
			if (s >= 0.0) {
				return std::nullopt;
			}
			return -Ln2 / s;
		}
	} // namespace

	std::vector<std::string> DecayNames(const std::string& model) {
		if (model == "2") {
			return {"B", "N1", "T", "N2", "T2"};
		}
		if (model == "PD") {
			return {"B", "N1", "T", "T2"};
		}
		if (model == "PDN") {
			return {"B", "N1", "T", "T2", "T3", "PN"};
		}
		return {"B", "N1", "T"};
	}

	double DecayResult::Value(const std::string& name) const {
		for (const auto& p : this->pars) {
			if (p.name == name) {
				return p.value;
			}
		}
		return 0.0;
	}

	double DecayResult::Expected(double a, double b) const {
		std::vector<double> p;
		for (const auto& q : this->pars) {
			p.push_back(q.value);
		}
		double mu = Model(this->model, p.data(), a - this->lo, b - this->lo, this->width);
		const double c = 0.5 * (a + b);
		for (const auto& e : this->extra) {
			if (c >= e.a and c < e.b) {
				mu += e.extra * (b - a) / (e.b - e.a);
				break;
			}
		}
		return mu;
	}

	std::vector<std::pair<std::string, double>> DecayResult::Parts(double t) const {
		const double tt = t - this->lo;
		const double l1 = Ln2 / this->Value("T");
		const double n1 = this->Value("N1");
		std::vector<std::pair<std::string, double>> out;
		out.push_back({"T", n1 * l1 * std::exp(-l1 * tt)});
		if (this->model == "2") {
			const double l2 = Ln2 / this->Value("T2");
			out.push_back({"T2", this->Value("N2") * l2 * std::exp(-l2 * tt)});
		} else if (this->model == "PD") {
			out.push_back({"daughter T2", DaughterRate(n1, l1, Ln2 / this->Value("T2"), tt)});
		} else if (this->model == "PDN") {
			const double pn = this->Value("PN");
			out.push_back({"daughter T2", DaughterRate(n1 * (1.0 - pn), l1, Ln2 / this->Value("T2"), tt)});
			out.push_back({"beta-n daughter T3", DaughterRate(n1 * pn, l1, Ln2 / this->Value("T3"), tt)});
		}
		out.push_back({"background", this->Value("B") / this->width});
		if (not this->extra.empty()) {
			double g = 0.0;
			for (const auto& e : this->extra) {
				if (t >= e.a and t < e.b) {
					g = e.extra / (e.b - e.a);
					break;
				}
			}
			out.push_back({"background gates", g});
		}
		return out;
	}

	DecayResult DecayFit(const std::vector<DecayBin>& bins, const DecaySpec& spec) {
		DecayResult r;
		r.model = spec.model;
		if (spec.model != "1" and spec.model != "2" and spec.model != "PD" and spec.model != "PDN") {
			r.error = "MODEL 1, 2, PD or PDN";
			return r;
		}
		const auto names = DecayNames(spec.model);
		for (const auto& [name, v] : spec.start) {
			if (std::find(names.begin(), names.end(), name) == names.end()) {
				r.error = name + " is not a parameter of MODEL " + spec.model;
				return r;
			}
		}
		for (const auto& [name, v] : spec.fixed) {
			if (std::find(names.begin(), names.end(), name) == names.end()) {
				r.error = name + " is not a parameter of MODEL " + spec.model;
				return r;
			}
		}
		for (const auto& [name, v] : spec.limits) {
			if (std::find(names.begin(), names.end(), name) == names.end()) {
				r.error = name + " is not a parameter of MODEL " + spec.model;
				return r;
			}
		}
		if (bins.size() < names.size() + 2) {
			r.error = "the range has " + std::to_string(bins.size()) + " bins for " + std::to_string(names.size()) + " parameters";
			return r;
		}
		r.lo = bins.front().a;
		r.hi = bins.back().b;
		r.width = bins.front().b - bins.front().a;
		r.nbins = static_cast<int>(bins.size());
		const double span = r.hi - r.lo;
		// counts or not : contents that are not whole numbers (rates) get chi2 with the plot's errors
		bool counts = true;
		for (const auto& b : bins) {
			r.counts += b.n;
			if (std::fabs(b.n - std::round(b.n)) > 1e-6 or b.n < 0.0) {
				counts = false;
			}
		}
		r.poisson = counts and not spec.chi2;
		bool anyextra = false;
		for (const auto& b : bins) {
			anyextra = anyextra or b.extra != 0.0 or b.bgscale > 0.0;
		}
		// the start values come from the counts less the known part and the scaled BG windows
		std::vector<DecayBin> net = bins;
		for (auto& b : net) {
			b.n -= b.extra + b.bgscale * b.bgn;
		}
		if (not counts and not spec.chi2) {
			r.warnings.push_back("the contents are not counts (a rate ?) : chi2 with the plot's errors, not the Poisson likelihood");
		}
		// the start values
		std::map<std::string, double> v;
		double bkg = 0.0;
		if (spec.bkgregion) {
			double sum = 0.0;
			int n = 0;
			for (const auto& b : bins) {
				const double c = 0.5 * (b.a + b.b);
				if (c >= spec.bkgregion->first and c <= spec.bkgregion->second) {
					sum += b.n - b.extra - b.bgscale * b.bgn;
					++n;
				}
			}
			if (n == 0) {
				r.error = "no bins of the fit range in the BKG region";
				return r;
			}
			bkg = sum / n;
		} else {
			const size_t tail = std::max<size_t>(1, bins.size() / 10);
			double sum = 0.0;
			for (size_t ii = bins.size() - tail; ii < bins.size(); ++ii) {
				sum += net[ii].n;
			}
			bkg = std::max(sum / static_cast<double>(tail), 0.0);
		}
		v["B"] = bkg;
		double netcounts = 0.0;
		for (const auto& b : net) {
			netcounts += b.n;
		}
		const double above = std::max(1.0, netcounts - bkg * static_cast<double>(bins.size()));
		const size_t nb = bins.size();
		if (spec.model == "2") {
			v["T"] = Slope(net, 0, nb / 5, bkg, r.lo).value_or(span / 20.0);
			v["T2"] = Slope(net, nb / 3, nb, bkg, r.lo).value_or(span / 3.0);
			v["N1"] = 0.5 * above;
			v["N2"] = 0.5 * above;
		} else {
			v["T"] = Slope(net, 0, (7 * nb) / 10, bkg, r.lo).value_or(span / 3.0);
			v["N1"] = (spec.model == "1") ? above : 0.5 * above;
		}
		if (spec.model == "PDN") {
			v["PN"] = 0.1;
		}
		for (const auto& [name, value] : spec.start) {
			v[name] = value;
		}
		for (const auto& [name, value] : spec.fixed) {
			v[name] = value;
		}
		for (const auto& need : {std::string("T2"), std::string("T3")}) {
			if ((spec.model == "PD" and need == "T2") or (spec.model == "PDN")) {
				if (v.count(need) == 0) {
					r.error = "MODEL " + spec.model + " needs the daughter half-life " + need + " : FIX " + need + " V (known) or " + need + " V (a start)";
					return r;
				}
			}
		}
		// the fit : the Poisson deviance (or chi2), so errors at a change of 1
		const std::string model = spec.model;
		const double width = r.width;
		const bool poisson = r.poisson;
		const double lo = r.lo;
		auto fcn = [&](const double* p) {
			double s = 0.0;
			for (const auto& b : bins) {
				s += BinTerm(b, Model(model, p, b.a - lo, b.b - lo, width), poisson);
			}
			return s;
		};
		ROOT::Minuit2::Minuit2Minimizer m(ROOT::Minuit2::kMigrad);
		ROOT::Math::Functor functor(fcn, static_cast<unsigned int>(names.size()));
		m.SetFunction(functor);
		m.SetErrorDef(1.0);
		m.SetStrategy(1);
		m.SetMaxFunctionCalls(200000);
		m.SetTolerance(0.01);
		m.SetPrintLevel(0);
		const double big = std::max(1.0, 100.0 * r.counts);
		std::map<std::string, std::pair<double, double>> bounds;
		for (size_t ii = 0; ii < names.size(); ++ii) {
			const std::string& n = names[ii];
			const unsigned int k = static_cast<unsigned int>(ii);
			DecayParam p;
			p.name = n;
			if (spec.fixed.count(n) or (n == "B" and spec.bkgregion)) {
				m.SetFixedVariable(k, n, v[n]);
				p.fixed = true;
			} else {
				std::pair<double, double> lim;
				if (n == "B") {
					lim = {0.0, std::max(10.0, 10.0 * r.counts / static_cast<double>(nb))};
				} else if (n[0] == 'N') {
					lim = {0.0, big};
				} else if (n == "PN") {
					lim = {0.0, 1.0};
				} else {
					lim = {1e-4 * r.width, 1e4 * span};
				}
				if (spec.limits.count(n)) {
					lim = spec.limits.at(n);
					p.limit = lim;
				} else {
					bounds[n] = lim;
				}
				const double start = std::clamp(v[n], lim.first + 1e-9 * (lim.second - lim.first), lim.second - 1e-9 * (lim.second - lim.first));
				const double step = n[0] == 'T' ? 0.1 * start : n == "PN" ? 0.02 : std::max(0.1 * std::fabs(start), 1.0);
				m.SetLimitedVariable(k, n, start, step, lim.first, lim.second);
			}
			r.pars.push_back(p);
		}
		if (not m.Minimize()) {
			// once more from where it stopped
			m.SetStrategy(2);
			if (not m.Minimize()) {
				r.error = "the fit did not converge (Minuit2 status " + std::to_string(m.Status()) + ") : start values T, T2 ... or LIM";
				return r;
			}
		}
		m.Hesse();
		const double* x = m.X();
		const double* e = m.Errors();
		for (size_t ii = 0; ii < names.size(); ++ii) {
			r.pars[ii].value = x[ii];
			r.pars[ii].error = r.pars[ii].fixed ? 0.0 : e[ii];
		}
		if (spec.minos) {
			for (size_t ii = 0; ii < names.size(); ++ii) {
				if (r.pars[ii].fixed or names[ii][0] != 'T') {
					continue;
				}
				double down = 0.0, up = 0.0;
				if (m.GetMinosError(static_cast<unsigned int>(ii), down, up)) {
					r.pars[ii].minos = std::make_pair(down, up);
				} else {
					r.warnings.push_back("MINOS failed for " + names[ii] + ", the HESSE error is given");
				}
			}
		}
		// how good : the deviance and Pearson's chi2 over the degrees of freedom
		int free = 0;
		for (const auto& p : r.pars) {
			free += p.fixed ? 0 : 1;
		}
		r.ndf = static_cast<int>(bins.size()) - free;
		for (const auto& b : bins) {
			double mu = 0.0, bg = 0.0, pe = 0.0;
			const double a = Model(model, x, b.a - lo, b.b - lo, width);
			const double term = BinTerm(b, a, r.poisson, &mu, &bg, &pe);
			// the deviance : Poisson always (the chi2 fits too), as before
			r.deviance += r.poisson ? term : Dev(b.n, mu);
			r.pearson += pe;
			if (anyextra) {
				DecayBin e = b;
				e.extra = b.extra + bg;
				r.extra.push_back(e);
			}
		}
		for (const auto& p : r.pars) {
			if (p.limit and (std::fabs(p.value - p.limit->first) < 1e-3 * (p.limit->second - p.limit->first) or std::fabs(p.value - p.limit->second) < 1e-3 * (p.limit->second - p.limit->first))) {
				r.warnings.push_back(p.name + " ended at its LIM (" + std::to_string(p.limit->first) + " to " + std::to_string(p.limit->second) + ") : the limit decides it, not the data");
			}
			if (not p.fixed and not p.limit and bounds.count(p.name) and p.name != "B" and p.name != "PN") {
				const auto& bd = bounds.at(p.name);
				if (p.value < bd.first * 1.01 or p.value > bd.second * 0.99) {
					r.warnings.push_back(p.name + " = " + std::to_string(p.value) + " is at its bound (" + std::to_string(bd.first) + " to " + std::to_string(bd.second) + ") : a false minimum ; FIX or LIM it, or give start values");
				}
			}
			if (p.name == "PN" and not p.fixed and not p.limit and (p.value < 1e-4 or p.value > 1.0 - 1e-4)) {
				r.warnings.push_back("PN ended at " + std::to_string(p.value) + " : the beta-n branch is not held by the data");
			}
						if (p.name[0] == 'T' and not p.fixed and span < 1.5 * p.value) {
				r.warnings.push_back("the range is less than 1.5 times " + p.name + " : it is barely held by the data");
			}
		}
		if (spec.model == "2") {
			const DecayParam& a = r.pars[2];
			const DecayParam& b = r.pars[4];
			if (not a.fixed and not b.fixed and std::fabs(a.value - b.value) < 2.0 * std::hypot(a.error, b.error)) {
				r.warnings.push_back("T and T2 agree within their errors : one decay (MODEL 1) describes it as well");
			}
		}
		r.ok = true;
		return r;
	}
DecayJointResult DecayJoint(const std::vector<std::vector<DecayBin>>& gates, const std::vector<DecayResult>& starts, const DecaySpec& spec) {
		DecayJointResult r;
		r.model = spec.model;
		if (gates.size() < 2 or starts.size() != gates.size()) {
			r.error = "the joint fit needs two gates at least";
			return r;
		}
		const auto names = DecayNames(spec.model);
		// the shared parameters : the half-lives and PN ; per gate : B, N1, N2
		std::vector<size_t> sharedidx, gateidx;
		for (size_t ii = 0; ii < names.size(); ++ii) {
			(names[ii][0] == 'T' or names[ii] == "PN" ? sharedidx : gateidx).push_back(ii);
		}
		r.poisson = true;
		double minwidth = std::numeric_limits<double>::max(), maxspan = 0.0;
		for (const auto& s : starts) {
			r.poisson = r.poisson and s.poisson;
			minwidth = std::min(minwidth, s.width);
			maxspan = std::max(maxspan, s.hi - s.lo);
		}
		const size_t ns = sharedidx.size(), ng = gateidx.size();
		const size_t npar = ns + ng * gates.size();
		ROOT::Minuit2::Minuit2Minimizer m(ROOT::Minuit2::kMigrad);
		auto fcn = [&](const double* p) {
			double s = 0.0;
			std::vector<double> q(names.size());
			for (size_t g = 0; g < gates.size(); ++g) {
				for (size_t j = 0; j < ns; ++j) {
					q[sharedidx[j]] = p[j];
				}
				for (size_t j = 0; j < ng; ++j) {
					q[gateidx[j]] = p[ns + g * ng + j];
				}
				const DecayResult& st = starts[g];
				for (const auto& b : gates[g]) {
					s += BinTerm(b, Model(spec.model, q.data(), b.a - st.lo, b.b - st.lo, st.width), r.poisson);
				}
			}
			return s;
		};
		ROOT::Math::Functor functor(fcn, static_cast<unsigned int>(npar));
		m.SetFunction(functor);
		m.SetErrorDef(1.0);
		m.SetStrategy(1);
		m.SetMaxFunctionCalls(500000);
		m.SetTolerance(0.01);
		m.SetPrintLevel(0);
		// the shared start : the weighted mean of the gates' own values
		std::vector<std::pair<double, double>> sharedlim(ns);
		for (size_t j = 0; j < ns; ++j) {
			const std::string& n = names[sharedidx[j]];
			double sw = 0.0, sv = 0.0;
			for (const auto& st : starts) {
				const DecayParam& p = st.pars[sharedidx[j]];
				const double w = p.error > 0.0 ? 1.0 / (p.error * p.error) : 1.0;
				sw += w;
				sv += w * p.value;
			}
			const double start = sw > 0.0 ? sv / sw : starts[0].pars[sharedidx[j]].value;
			DecayParam dp;
			dp.name = n;
			const unsigned int k = static_cast<unsigned int>(j);
			if (spec.fixed.count(n)) {
				m.SetFixedVariable(k, n, spec.fixed.at(n));
				dp.fixed = true;
			} else {
				std::pair<double, double> lim = n == "PN" ? std::make_pair(0.0, 1.0) : std::make_pair(1e-4 * minwidth, 1e4 * maxspan);
				if (spec.limits.count(n)) {
					lim = spec.limits.at(n);
					dp.limit = lim;
				}
				sharedlim[j] = lim;
				const double s0 = std::clamp(start, lim.first + 1e-9 * (lim.second - lim.first), lim.second - 1e-9 * (lim.second - lim.first));
				m.SetLimitedVariable(k, n, s0, n == "PN" ? 0.02 : 0.1 * s0, lim.first, lim.second);
			}
			r.shared.push_back(dp);
		}
		r.gates.resize(gates.size());
		for (size_t g = 0; g < gates.size(); ++g) {
			const DecayResult& st = starts[g];
			for (size_t j = 0; j < ng; ++j) {
				const DecayParam& own = st.pars[gateidx[j]];
				const std::string& n = names[gateidx[j]];
				const unsigned int k = static_cast<unsigned int>(ns + g * ng + j);
				const std::string label = n + "_" + std::to_string(g + 1);
				DecayParam dp;
				dp.name = n;
				if (own.fixed) {
					m.SetFixedVariable(k, label, own.value);
					dp.fixed = true;
				} else {
					const double hi = n == "B" ? std::max(10.0, 10.0 * st.counts / std::max(1, st.nbins)) : std::max(1.0, 100.0 * st.counts);
					const double s0 = std::clamp(own.value, 1e-9 * hi, hi * (1.0 - 1e-9));
					m.SetLimitedVariable(k, label, s0, std::max(0.1 * std::fabs(s0), 1.0), 0.0, hi);
				}
				r.gates[g].push_back(dp);
			}
		}
		if (not m.Minimize()) {
			m.SetStrategy(2);
			if (not m.Minimize()) {
				r.error = "the joint fit did not converge (Minuit2 status " + std::to_string(m.Status()) + ")";
				return r;
			}
		}
		m.Hesse();
		const double* x = m.X();
		const double* e = m.Errors();
		for (size_t j = 0; j < ns; ++j) {
			r.shared[j].value = x[j];
			r.shared[j].error = r.shared[j].fixed ? 0.0 : e[j];
			const auto& lim = sharedlim[j];
			// at a LIM within 0.1 % of its range ; at a built-in bound (wide) within 1 % of it, as DECAY
			const bool atlim = r.shared[j].limit ? (x[j] - lim.first < 1e-3 * (lim.second - lim.first) or lim.second - x[j] < 1e-3 * (lim.second - lim.first)) : (r.shared[j].name != "PN" and (x[j] < 1.01 * lim.first or x[j] > 0.99 * lim.second));
			if (not r.shared[j].fixed and atlim) {
				r.warnings.push_back(r.shared[j].name + " ended at its " + (r.shared[j].limit ? "LIM" : "bound") + " : the limit decides it, not the data");
			}
		}
		int free = 0;
		for (const auto& p : r.shared) {
			free += p.fixed ? 0 : 1;
		}
		int nbins = 0;
		for (size_t g = 0; g < gates.size(); ++g) {
			for (size_t j = 0; j < ng; ++j) {
				const size_t k = ns + g * ng + j;
				r.gates[g][j].value = x[k];
				r.gates[g][j].error = r.gates[g][j].fixed ? 0.0 : e[k];
				free += r.gates[g][j].fixed ? 0 : 1;
			}
			nbins += static_cast<int>(gates[g].size());
		}
		r.deviance = fcn(x);
		r.ndf = nbins - free;
		r.ok = true;
		return r;
	}

	double DecayBgProfile(double a, double n, double m, double s) {
		if (not (s > 0.0)) {
			return m;
		}
		const double qa = (s + 1.0) * s;
		const double qb = (s + 1.0) * a - s * (n + m);
		const double qc = -m * a;
		const double d = std::sqrt(std::max(qb * qb - 4.0 * qa * qc, 0.0));
		// the positive root, written so that it does not lose digits
		const double beta = qb > 0.0 ? (-2.0 * qc) / (qb + d) : (-qb + d) / (2.0 * qa);
		return std::max(beta, 0.0);
	}

	std::string DecayUnitOf(const std::string& title) {
		static const std::regex unit(R"(\(\s*(ns|us|ms|s|sec|min|m|h|hr|hrs|d|days?)\s*\))", std::regex::icase);
		std::smatch m;
		if (std::regex_search(title, m, unit)) {
			return m[1].str();
		}
		return "";
	}
} // namespace Viewer
