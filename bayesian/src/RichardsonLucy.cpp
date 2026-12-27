#include "RichardsonLucy.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

#include <spdlog/spdlog.h>

#include "Backend.hpp"
#include "ResponseSet.hpp"

namespace Bayesian {
	RLOptions::RLOptions() :
		maxiterations(1000),
		tolerance(1.0e-6),
		historyevery(0),
		deviance(false) {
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

	std::vector<double> HostFold(const ResponseSet& set, const std::vector<double>& w) {
		std::vector<double> f = set.GetBackground();
		const auto& states = set.GetStates();
		for (size_t j = 0; j < states.size() and j < w.size(); ++j) {
			const double wj = w[j];
			states[j].r.Each([&](size_t i, double v) { f[i] += wj * v; });
		}
		return f;
	}

	std::vector<TailBin> TailBins(const std::vector<double>& data, const std::vector<double>& fold, double below) {
		std::vector<TailBin> t;
		for (size_t i = 0; i < data.size(); ++i) {
			if (data[i] > 0.0 and fold[i] > 0.0 and fold[i] < below * data[i]) {
				t.push_back({i, data[i], fold[i]});
			}
		}
		std::sort(t.begin(), t.end(), [](const TailBin& a, const TailBin& b) { return a.d * b.f > b.d * a.f; });
		return t;
	}

	std::string BinWhere(const ResponseSet& set, size_t i) {
		for (const auto& s : set.GetSegments()) {
			if (i >= s.offset and i < s.offset + s.Size()) {
				const auto [ix, iy] = s.cells[i - s.offset];
				const double x = 0.5 * (s.xedges[static_cast<size_t>(ix)] + s.xedges[static_cast<size_t>(ix) + 1]);
				if (s.dim == 1) {
					return fmt::format("{} at {:g}", s.name, x);
				}
				const double y = 0.5 * (s.yedges[static_cast<size_t>(iy)] + s.yedges[static_cast<size_t>(iy) + 1]);
				return fmt::format("{} at ({:g}, {:g})", s.name, x, y);
			}
		}
		return fmt::format("cell {}", i);
	}

	std::string TailText(const ResponseSet& set, const std::vector<TailBin>& t, const std::vector<double>& data) {
		double counts = 0.0, all = 0.0;
		for (const auto& b : t) {
			counts += b.d;
		}
		for (double v : data) {
			all += v > 0.0 ? v : 0.0;
		}
		std::vector<std::string> named;
		for (size_t k = 0; k < t.size() and k < 5; ++k) {
			named.push_back(fmt::format("{} ({:.4g} counts, the fit {:.3g})", BinWhere(set, t[k].i), t[k].d, t[k].f));
		}
		return fmt::format("{} bin{} ({:.3g} % of the counts) : {}{}", t.size(), t.size() == 1 ? "" : "s", all > 0.0 ? 100.0 * counts / all : 0.0, fmt::join(named, ", "), t.size() > named.size() ? fmt::format(" and {} more", t.size() - named.size()) : std::string());
	}

	namespace {
		/// the error for a fit whose chi2 is no longer finite : the bins its start reached only by tails
		[[noreturn]] void NotFinite(const ResponseSet& set, const std::vector<double>& data, const std::vector<double>& start, int iteration, const std::string& who) {
			const auto fold = HostFold(set, start);
			auto t = TailBins(data, fold, TailBelow);
			std::string where;
			if (t.empty()) {
				// none below the threshold : the largest d / f
				t = TailBins(data, fold, std::numeric_limits<double>::infinity());
				t.resize(std::min<size_t>(t.size(), 5));
				where = t.empty() ? std::string(" ; no bin has data and a fit above 0") : " ; the largest data / fit at the start : " + TailText(set, t, data);
			} else {
				where = fmt::format(" ; at the start the fit was below {:g} of the counts in ", TailBelow) + TailText(set, t, data);
			}
			throw std::runtime_error(fmt::format("{}the fit is no longer finite at iteration {} (chi2 inf or NaN : data / fit overflowed where the response functions reach the data only by their tails){} ; leave those bins out with Range, or keep the response functions that feed them (ResponseRange)", who, iteration, where));
		}
	}

	std::vector<double> SignedDeviance(const std::vector<double>& data, const std::vector<double>& folded) {
		std::vector<double> c(data.size(), 0.0);
		for (size_t i = 0; i < data.size(); ++i) {
			if (folded[i] > 0.0) {
				c[i] = (data[i] >= folded[i] ? 1.0 : -1.0) * DevianceTerm(data[i], folded[i]);
			}
		}
		return c;
	}

	std::vector<double> SegmentChi2(const ResponseSet& set, const std::vector<double>& data, const std::vector<double>& folded, bool deviance) {
		std::vector<double> out;
		for (const auto& s : set.GetSegments()) {
			double c = 0.0;
			for (size_t i = s.offset; i < s.offset + s.Size(); ++i) {
				if (folded[i] > 0.0) {
					c += deviance ? DevianceTerm(data[i], folded[i]) : (data[i] - folded[i]) * (data[i] - folded[i]) / folded[i];
				}
			}
			out.push_back(c);
		}
		return out;
	}

	StartCoverage Coverage(const ResponseSet& set) {
		StartCoverage c;
		const size_t n = set.Size();
		c.covered.assign(n, false);
		for (const auto& s : set.GetStates()) {
			if (s.scale) {
				c.scaled += s.start * s.sum;
				c.fitted += s.priorsigma > 0.0 ? 0 : 1;
			} else {
				c.total += s.sum;
				++c.fitted;
			}
			s.r.Each([&](size_t i, double v) {
				if (v > 0.0) {
					c.covered[i] = true;
				}
			});
		}
		for (size_t i = 0; i < n; ++i) {
			c.sumb += set.GetBackground()[i];
			c.covered[i] = c.covered[i] or set.GetBackground()[i] > 0.0;
		}
		return c;
	}

	void StartWeights(const ResponseSet& set, const StartCoverage& c, const std::vector<double>& data, RLResult& r) {
		const auto& states = set.GetStates();
		const size_t m = states.size();
		double sumd = 0.0;
		int used = 0;
		for (size_t i = 0; i < data.size(); ++i) {
			sumd += data[i];
			if (c.covered[i]) {
				++used;
			} else if (data[i] > 0.0) {
				++r.uncovered;
			}
		}
		// the free scales without a prior are fitted parameters too (a prior is as a measurement of its scale)
		r.ndf = used - c.fitted;
		// the flat start : the folded sum is the data's (less the fixed background and the scales at their start)
		const double sumb = c.sumb, scaled = c.scaled, total = c.total;
		const double net = sumd - sumb - scaled > 0.0 ? sumd - sumb - scaled : (sumd - sumb > 0.0 ? sumd - sumb : sumd);
		r.weights.assign(m, total > 0.0 ? net / total : 1.0);
		for (size_t j = 0; j < m; ++j) {
			if (states[j].scale) {
				r.weights[j] = states[j].start;
			}
		}
	}

	void StartWeights(const ResponseSet& set, const std::vector<double>& data, RLResult& r) {
		StartWeights(set, Coverage(set), data, r);
	}

	namespace {
		/// the start given in RLOptions in place of the flat one, scaled to the flat start's folded sum
		void GivenStart(const ResponseSet& set, const std::vector<double>& start, RLResult& r) {
			const auto& states = set.GetStates();
			if (start.size() != states.size()) {
				throw std::runtime_error(fmt::format("the start has {} weights, the set {} states", start.size(), states.size()));
			}
			double flat = 0.0, given = 0.0;
			for (size_t j = 0; j < states.size(); ++j) {
				if (states[j].scale) {
					continue;
				}
				if (not (start[j] > 0.0) or not std::isfinite(start[j])) {
					throw std::runtime_error(fmt::format("the start of {} is {} : every weight must be above 0, a 0 stays 0", states[j].name, start[j]));
				}
				flat += r.weights[j] * states[j].sum;
				given += start[j] * states[j].sum;
			}
			const double factor = given > 0.0 ? flat / given : 1.0;
			for (size_t j = 0; j < states.size(); ++j) {
				if (not states[j].scale) {
					r.weights[j] = start[j] * factor;
				}
			}
		}
	}

	RLResult RichardsonLucy(const ResponseSet& set, const std::vector<double>& data, const RLOptions& o) {
		CpuBackend cpu(set);
		return RichardsonLucy(cpu, set, data, o);
	}

	RLResult RichardsonLucy(RLBackend& backend, const ResponseSet& set, const std::vector<double>& data, const RLOptions& o) {
		const size_t m = set.GetStates().size();
		RLResult r;
		StartWeights(set, data, r);
		if (not o.start.empty()) {
			GivenStart(set, o.start, r);
		}
		r.start = r.weights;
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
					r.historysegmentchi2.push_back(SegmentChi2(set, data, fold, o.deviance));
				}
			}
		};
		backend.SetDeviance(o.deviance);
		backend.SetData(data);
		r.chi2.push_back(backend.SetWeights(r.weights));
		if (not std::isfinite(r.chi2.back())) {
			NotFinite(set, data, r.start, 0, "");
		}
		keep(0);
		const int logevery = std::max(1, o.maxiterations / 20);
		r.stop = "the maximum of iterations";
		for (int k = 1; k <= o.maxiterations; ++k) {
			r.chi2.push_back(backend.Iterate());
			r.iterations = k;
			const double c = r.chi2.back(), before = r.chi2[r.chi2.size() - 2];
			if (not std::isfinite(c)) {
				NotFinite(set, data, r.start, k, "");
			}
			if (k % logevery == 0) {
				spdlog::info("iteration {} : {} {:.6g}{}", k, o.deviance ? "deviance" : "chi2", c, r.ndf > 0 ? fmt::format(", /ndf {:.5g}", c / r.ndf) : std::string());
			} else {
				spdlog::debug("iteration {} : {} {:.8g}", k, o.deviance ? "deviance" : "chi2", c);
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

	std::vector<RLResult> RichardsonLucyBatch(RLBatch& batch, const ResponseSet& set, const std::vector<std::vector<double>>& datas, const RLOptions& o, const std::vector<std::vector<double>>& starts) {
		const size_t kb = static_cast<size_t>(batch.BatchSize());
		const size_t used = std::min(kb, datas.size());
		std::vector<RLResult> rs(used);
		std::vector<std::vector<double>> w(kb);
		const StartCoverage cover = Coverage(set);
		batch.SetBatchDeviance(o.deviance);
		for (size_t k = 0; k < kb; ++k) {
			// the slots past the replicas given : a copy of the first, never active
			const auto& d = datas[k < used ? k : 0];
			batch.SetBatchData(static_cast<int>(k), d);
			RLResult start;
			StartWeights(set, cover, d, start);
			if (not starts.empty()) {
				GivenStart(set, starts[k < used ? k : 0], start);
			}
			w[k] = start.weights;
			start.start = start.weights;
			if (k < used) {
				rs[k] = start;
				rs[k].historyevery = -1;
				rs[k].stop = "the maximum of iterations";
			}
		}
		const std::vector<double> c0 = batch.SetBatchWeights(w);
		std::vector<int> active(kb, 0);
		for (size_t k = 0; k < used; ++k) {
			rs[k].chi2.push_back(c0[k]);
			active[k] = 1;
			if (not std::isfinite(c0[k])) {
				NotFinite(set, datas[k], rs[k].start, 0, fmt::format("replica {} of the batch : ", k + 1));
			}
		}
		size_t left = used;
		for (int it = 1; it <= o.maxiterations and left > 0; ++it) {
			const std::vector<double> c = batch.IterateBatch(active);
			for (size_t k = 0; k < used; ++k) {
				if (active[k] == 0) {
					continue;
				}
				RLResult& r = rs[k];
				const double before = r.chi2.back();
				r.chi2.push_back(c[k]);
				r.iterations = it;
				if (not std::isfinite(c[k])) {
					NotFinite(set, datas[k], r.start, it, fmt::format("replica {} of the batch : ", k + 1));
				}
				bool stop = it == o.maxiterations;
				if (o.tolerance > 0.0 and std::fabs(c[k] - before) <= o.tolerance * std::max(before, 1e-300)) {
					r.stop = "the tolerance";
					stop = true;
				}
				if (o.chi2target and r.ndf > 0 and c[k] / r.ndf <= *o.chi2target) {
					r.stop = "the chi2 target";
					stop = true;
				}
				if (stop) {
					active[k] = 0;
					--left;
				}
			}
		}
		batch.GetBatchWeights(w);
		for (size_t k = 0; k < used; ++k) {
			rs[k].weights = w[k];
		}
		return rs;
	}
}
