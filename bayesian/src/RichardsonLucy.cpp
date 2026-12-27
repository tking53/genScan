#include "RichardsonLucy.hpp"

#include <algorithm>
#include <cmath>

#include <spdlog/spdlog.h>

#include "Backend.hpp"
#include "ResponseSet.hpp"

namespace Bayesian {
	RLOptions::RLOptions() :
		maxiterations(1000),
		tolerance(1.0e-6),
		historyevery(0) {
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

	std::vector<double> SegmentChi2(const ResponseSet& set, const std::vector<double>& data, const std::vector<double>& folded) {
		std::vector<double> out;
		for (const auto& s : set.GetSegments()) {
			double c = 0.0;
			for (size_t i = s.offset; i < s.offset + s.Size(); ++i) {
				if (folded[i] > 0.0) {
					c += (data[i] - folded[i]) * (data[i] - folded[i]) / folded[i];
				}
			}
			out.push_back(c);
		}
		return out;
	}

	RLResult RichardsonLucy(const ResponseSet& set, const std::vector<double>& data, const RLOptions& o) {
		CpuBackend cpu(set);
		return RichardsonLucy(cpu, set, data, o);
	}

	RLResult RichardsonLucy(RLBackend& backend, const ResponseSet& set, const std::vector<double>& data, const RLOptions& o) {
		const auto& states = set.GetStates();
		const size_t m = states.size();
		const size_t n = data.size();
		RLResult r;
		// the sums of the responses, the bins nothing covers
		std::vector<bool> covered(n, false);
		double total = 0.0, scaled = 0.0;
		int fitted = 0;
		for (const auto& s : states) {
			if (s.scale) {
				scaled += s.start * s.sum;
				fitted += s.priorsigma > 0.0 ? 0 : 1;
			} else {
				total += s.sum;
				++fitted;
			}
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
		// the free scales without a prior are fitted parameters too (a prior is as a measurement of its scale)
		r.ndf = used - fitted;
		// the flat start : the folded sum is the data's (less the fixed background and the scales at their start)
		const double net = sumd - sumb - scaled > 0.0 ? sumd - sumb - scaled : (sumd - sumb > 0.0 ? sumd - sumb : sumd);
		r.weights.assign(m, total > 0.0 ? net / total : 1.0);
		for (size_t j = 0; j < m; ++j) {
			if (states[j].scale) {
				r.weights[j] = states[j].start;
			}
		}
		r.historyevery = o.historyevery;
		if (r.historyevery == 0) {
			const double values = static_cast<double>(m) * (o.maxiterations + 1.0);
			r.historyevery = std::max(1, static_cast<int>(std::ceil(values / 2.0e6)));
			if (r.historyevery > 1) {
				spdlog::info("the weights of {} response functions over up to {} iterations : kept every {} iterations (History: Every: N sets it)", m, o.maxiterations, r.historyevery);
			}
		}
		std::vector<double> fold;
		auto keep = [&](int k) {
			if (r.historyevery > 0) {
				backend.GetWeights(r.weights);
				r.historyiterations.push_back(k);
				r.history.push_back(r.weights);
				if (set.GetSegments().size() > 1) {
					backend.GetFolded(fold);
					r.historysegmentchi2.push_back(SegmentChi2(set, data, fold));
				}
			}
		};
		backend.SetData(data);
		r.chi2.push_back(backend.SetWeights(r.weights));
		keep(0);
		const int logevery = std::max(1, o.maxiterations / 20);
		r.stop = "the maximum of iterations";
		for (int k = 1; k <= o.maxiterations; ++k) {
			r.chi2.push_back(backend.Iterate());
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
		backend.GetWeights(r.weights);
		backend.GetFolded(r.folded);
		return r;
	}
}
