#include "RichardsonLucy.hpp"

#include <algorithm>
#include <cmath>

#include <spdlog/spdlog.h>

#include "ResponseSet.hpp"

namespace Bayesian {
	RLOptions::RLOptions() :
		maxiterations(1000),
		tolerance(1.0e-6),
		historyevery(0) {
	}

	namespace {
		void Fold(const ResponseSet& set, const std::vector<double>& w, std::vector<double>& f) {
			f = set.GetBackground();
			const auto& states = set.GetStates();
			for (size_t j = 0; j < states.size(); ++j) {
				const State& s = states[j];
				const double wj = w[j];
				for (size_t i = s.first; i < s.last; ++i) {
					f[i] += wj * s.r[i];
				}
			}
		}

		double Chi2(const std::vector<double>& d, const std::vector<double>& f) {
			double c = 0.0;
			for (size_t i = 0; i < d.size(); ++i) {
				if (f[i] > 0.0) {
					c += (d[i] - f[i]) * (d[i] - f[i]) / f[i];
				}
			}
			return c;
		}
	}

	std::vector<double> SignedChi2(const std::vector<double>& data, const std::vector<double>& folded) {
		std::vector<double> c(data.size(), 0.0);
		for (size_t i = 0; i < data.size(); ++i) {
			if (folded[i] > 0.0) {
				const double r = data[i] - folded[i];
				c[i] = (r >= 0.0 ? 1.0 : -1.0) * r * r / folded[i];
			}
		}
		return c;
	}

	RLResult RichardsonLucy(const ResponseSet& set, const std::vector<double>& data, const RLOptions& o) {
		const auto& states = set.GetStates();
		const size_t m = states.size();
		const size_t n = data.size();
		RLResult r;
		// the sums of the responses, the bins nothing covers
		std::vector<bool> covered(n, false);
		double total = 0.0;
		for (const auto& s : states) {
			total += s.sum;
			for (size_t i = s.first; i < s.last; ++i) {
				covered[i] = covered[i] or s.r[i] > 0.0;
			}
		}
		double sumd = 0.0, sumb = 0.0;
		int used = 0;
		for (size_t i = 0; i < n; ++i) {
			sumd += data[i];
			sumb += set.GetBackground()[i];
			covered[i] = covered[i] or set.GetBackground()[i] > 0.0;
			if (covered[i]) {
				++used;
			} else if (data[i] > 0.0) {
				++r.uncovered;
			}
		}
		r.ndf = used - static_cast<int>(m);
		// the flat start : the folded sum is the data's (less the background)
		const double net = sumd - sumb > 0.0 ? sumd - sumb : sumd;
		r.weights.assign(m, total > 0.0 ? net / total : 1.0);
		r.historyevery = o.historyevery;
		if (r.historyevery == 0) {
			const double values = static_cast<double>(m) * (o.maxiterations + 1.0);
			r.historyevery = std::max(1, static_cast<int>(std::ceil(values / 2.0e6)));
			if (r.historyevery > 1) {
				spdlog::info("the weights of {} response functions over up to {} iterations : kept every {} iterations (History: Every: N sets it)", m, o.maxiterations, r.historyevery);
			}
		}
		auto keep = [&](int k) {
			if (r.historyevery > 0) {
				r.historyiterations.push_back(k);
				r.history.push_back(r.weights);
			}
		};
		std::vector<double> q(n, 0.0);
		Fold(set, r.weights, r.folded);
		r.chi2.push_back(Chi2(data, r.folded));
		keep(0);
		const int logevery = std::max(1, o.maxiterations / 20);
		r.stop = "the maximum of iterations";
		for (int k = 1; k <= o.maxiterations; ++k) {
			for (size_t i = 0; i < n; ++i) {
				q[i] = r.folded[i] > 0.0 ? data[i] / r.folded[i] : 0.0;
			}
			for (size_t j = 0; j < m; ++j) {
				const State& s = states[j];
				if (not (s.sum > 0.0)) {
					continue;
				}
				double a = 0.0;
				for (size_t i = s.first; i < s.last; ++i) {
					a += s.r[i] * q[i];
				}
				r.weights[j] *= a / s.sum;
			}
			Fold(set, r.weights, r.folded);
			r.chi2.push_back(Chi2(data, r.folded));
			r.iterations = k;
			const double c = r.chi2.back(), before = r.chi2[r.chi2.size() - 2];
			if (k % logevery == 0) {
				spdlog::info("iteration {} : chi2 {:.6g}{}", k, c, r.ndf > 0 ? fmt::format(", chi2/ndf {:.5g}", c / r.ndf) : std::string());
			} else {
				spdlog::debug("iteration {} : chi2 {:.8g}", k, c);
			}
			bool stop = false;
			if (o.tolerance > 0.0 and std::fabs(c - before) <= o.tolerance * std::max(before, 1e-300)) {
				r.stop = "the tolerance";
				stop = true;
			}
			if (o.chi2target and r.ndf > 0 and c / r.ndf <= *o.chi2target) {
				r.stop = "the chi2 target";
				stop = true;
			}
			if (stop or k == o.maxiterations or (r.historyevery > 0 and k % r.historyevery == 0)) {
				keep(k);
			}
			if (stop) {
				break;
			}
		}
		return r;
	}
}
