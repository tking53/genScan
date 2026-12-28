#include "Unfold.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <map>
#include <memory>
#include <random>
#include <set>
#include <sstream>
#include <stdexcept>

#include <spdlog/spdlog.h>
#include <spdlog/fmt/ranges.h>

#include <TArrayF.h>
#include <TDirectory.h>
#include <TFile.h>
#include <TGraph.h>
#include <TH1D.h>
#include <TH2D.h>
#include <THStack.h>
#include <TMacro.h>
#include <TParameter.h>
#include <TTree.h>

#include "Backend.hpp"

namespace Bayesian {
	namespace {
		/// the covariance is kept as a TH2 up to this many response functions (2000 : 32 MB)
		constexpr size_t MaxCovariance = 2000;
		/// response/ (the matrix as used) is written for a 1D spectrum up to this many values without WriteResponses
		constexpr double MaxResponseCells = 2.0e7;

		/// the y axis of the states : their edges (gaps between them as empty bins) when every state has edges and they
		/// do not overlap ; empty for an axis of the state number
		std::vector<double> StateEdges(const std::vector<State>& states, size_t m, std::vector<int>& bin) {
			std::vector<double> edges;
			bin.assign(m, 0);
			for (size_t j = 0; j < m; ++j) {
				const State& s = states[j];
				if (not s.hasedges or not (s.hi > s.lo)) {
					return {};
				}
				if (edges.empty()) {
					edges.push_back(s.lo);
				} else if (s.lo < edges.back() - 1e-9 * std::fabs(s.hi - s.lo)) {
					return {};
				} else if (s.lo > edges.back() + 1e-9 * std::fabs(s.hi - s.lo)) {
					edges.push_back(s.lo);
				}
				edges.push_back(s.hi);
				bin[j] = static_cast<int>(edges.size()) - 1;
			}
			return edges;
		}

		/// a TH1 or a TH2 of a segment from the measured vector (cells left out by Triangle stay 0)
		std::unique_ptr<TH1> SegmentHist(const Segment& s, const std::string& name, const std::string& title, const std::vector<double>& v) {
			std::unique_ptr<TH1> h;
			const int nx = static_cast<int>(s.xedges.size()) - 1;
			if (s.dim == 1) {
				h = std::make_unique<TH1D>(name.c_str(), title.c_str(), nx, s.xedges.data());
			} else {
				h = std::make_unique<TH2D>(name.c_str(), title.c_str(), nx, s.xedges.data(), static_cast<int>(s.yedges.size()) - 1, s.yedges.data());
			}
			h->SetDirectory(nullptr);
			for (size_t k = 0; k < s.Size(); ++k) {
				const auto [ix, iy] = s.cells[k];
				if (s.dim == 1) {
					h->SetBinContent(ix + 1, v[s.offset + k]);
				} else {
					h->SetBinContent(ix + 1, iy + 1, v[s.offset + k]);
				}
			}
			return h;
		}

		/// the spread over the replicas of a value each replica gives
		std::vector<double> Spread(const std::vector<std::vector<double>>& values) {
			if (values.size() < 2) {
				return {};
			}
			const size_t m = values.front().size();
			const double n = static_cast<double>(values.size());
			std::vector<double> mean(m, 0.0), var(m, 0.0);
			for (const auto& v : values) {
				for (size_t j = 0; j < m; ++j) {
					mean[j] += v[j] / n;
				}
			}
			for (const auto& v : values) {
				for (size_t j = 0; j < m; ++j) {
					var[j] += (v[j] - mean[j]) * (v[j] - mean[j]) / (n - 1.0);
				}
			}
			for (double& x : var) {
				x = std::sqrt(x);
			}
			return var;
		}
	}

	Levels FindLevels(const ResponseSet& set) {
		Levels l;
		const auto& states = set.GetStates();
		const size_t m = set.Responses();
		for (size_t j = 0; j < m; ++j) {
			l.energies.push_back(states[j].tag);
		}
		std::sort(l.energies.begin(), l.energies.end());
		l.energies.erase(std::unique(l.energies.begin(), l.energies.end()), l.energies.end());
		l.cascades.assign(l.energies.size(), 0);
		for (size_t j = 0; j < m; ++j) {
			const State& s = states[j];
			const size_t k = static_cast<size_t>(std::lower_bound(l.energies.begin(), l.energies.end(), s.tag) - l.energies.begin());
			l.of.push_back(k);
			++l.cascades[k];
		}
		return l;
	}

	Derived Derive(const ResponseSet& set, const Levels& levels, const std::vector<double>& w) {
		const auto& states = set.GetStates();
		const size_t m = set.Responses();
		Derived d;
		double wsum = 0.0, isum = 0.0;
		d.incident.assign(m, 0.0);
		for (size_t j = 0; j < m; ++j) {
			wsum += w[j];
			d.incident[j] = w[j] * states[j].norm * states[j].simulated;
			isum += d.incident[j];
		}
		d.fraction.assign(m, 0.0);
		d.feeding.assign(m, 0.0);
		d.levelincident.assign(levels.energies.size(), 0.0);
		d.levelfeeding.assign(levels.energies.size(), 0.0);
		for (size_t j = 0; j < m; ++j) {
			d.fraction[j] = wsum > 0.0 ? w[j] / wsum : 0.0;
			d.feeding[j] = isum > 0.0 ? d.incident[j] / isum : 0.0;
			d.levelincident[levels.of[j]] += d.incident[j];
			d.levelfeeding[levels.of[j]] += d.feeding[j];
		}
		return d;
	}

	std::vector<double> SumEdges(const Config::SumsConfig& s, double low, double top) {
		return WindowEdges(s, std::min(0.0, std::floor(low)), top);
	}

	namespace {
		/// the sums of one fit's derived values per window : incident (0 .. nw - 1), feeding (nw ..), fraction (2 nw ..)
		std::vector<double> WindowValues(const std::vector<size_t>& of, size_t nw, const Derived& d) {
			std::vector<double> v(3 * nw, 0.0);
			for (size_t j = 0; j < of.size(); ++j) {
				if (of[j] < nw) {
					v[of[j]] += d.incident[j];
					v[nw + of[j]] += d.feeding[j];
					v[2 * nw + of[j]] += d.fraction[j];
				}
			}
			return v;
		}

		/// the Sums windows : each window's levels summed, its errors from the replicas' own sums ; the neighbouring
		/// levels in different windows that the replicas anticorrelate below -0.5
		void SumWindows(const Config& c, const ResponseSet& set, UnfoldResult& u) {
			const auto& states = set.GetStates();
			const size_t m = set.Responses();
			const auto& le = u.levels.energies;
			u.sumedges = SumEdges(c.sums, le.front(), le.back());
			const auto& e = u.sumedges;
			const size_t nw = e.size() - 1;
			// the window of a level energy, nw outside
			auto window = [&e, nw](double x) {
				if (x < e.front() or x >= e.back()) {
					return nw;
				}
				return static_cast<size_t>(std::upper_bound(e.begin(), e.end(), x) - e.begin()) - 1;
			};
			std::vector<size_t> of(m);
			int outside = 0;
			for (size_t j = 0; j < m; ++j) {
				of[j] = window(states[j].tag);
				outside += of[j] == nw ? 1 : 0;
			}
			if (outside > 0) {
				spdlog::warn("Sums : {} response functions have levels outside the windows ({} to {} keV), they are in no sum", outside, e.front(), e.back());
			}
			u.sumof = of;
			auto sums = [&](const Derived& d) {
				return WindowValues(of, nw, d);
			};
			const std::vector<double> val = sums(u.values);
			std::vector<std::vector<double>> reps, lfeed;
			for (const auto& w : u.replicaweights) {
				const Derived d = Derive(set, u.levels, w);
				reps.push_back(sums(d));
				lfeed.push_back(d.levelfeeding);
			}
			const std::vector<double> err = reps.size() >= 2 ? Spread(reps) : std::vector<double>();
			std::vector<int> levels(nw, 0);
			for (double x : le) {
				const size_t q = window(x);
				if (q < nw) {
					++levels[q];
				}
			}
			u.sums.clear();
			for (size_t q = 0; q < nw; ++q) {
				if (levels[q] == 0) {
					continue;
				}
				WindowSum s;
				s.lo = e[q];
				s.hi = e[q + 1];
				s.levels = levels[q];
				s.incident = val[q];
				s.feeding = val[nw + q];
				s.fraction = val[2 * nw + q];
				if (not err.empty()) {
					s.incidenterror = err[q];
					s.feedingerror = err[nw + q];
					s.fractionerror = err[2 * nw + q];
				}
				u.sums.push_back(s);
			}
			// neighbouring levels in different windows : their correlation over the replicas
			u.sumwarnings.clear();
			if (lfeed.size() >= 2) {
				const double n = static_cast<double>(lfeed.size());
				for (size_t k = 0; k + 1 < le.size(); ++k) {
					if (window(le[k]) == window(le[k + 1]) or window(le[k]) == nw or window(le[k + 1]) == nw) {
						continue;
					}
					double ma = 0.0, mb = 0.0;
					for (const auto& r : lfeed) {
						ma += r[k] / n;
						mb += r[k + 1] / n;
					}
					double sab = 0.0, saa = 0.0, sbb = 0.0;
					for (const auto& r : lfeed) {
						sab += (r[k] - ma) * (r[k + 1] - mb);
						saa += (r[k] - ma) * (r[k] - ma);
						sbb += (r[k + 1] - mb) * (r[k + 1] - mb);
					}
					if (saa > 0.0 and sbb > 0.0) {
						const double corr = sab / std::sqrt(saa * sbb);
						if (corr < -0.5) {
							u.sumwarnings.push_back(fmt::format("Sums : the levels {} and {} keV are in different windows but anticorrelated by {:.2f} over the replicas, the data barely tell them apart ; a wider window or an edge moved off {} keV keeps them together", le[k], le[k + 1], corr, e[window(le[k + 1])]));
						}
					}
				}
			}
			spdlog::info("Sums : {} windows with levels{}", u.sums.size(), err.empty() ? " (no replicas : no errors)" : "");
			for (const auto& s : u.sums) {
				spdlog::info("  {:8.1f} to {:8.1f} keV, {:3d} levels : feeding {:.6g}{}, incident {:.6g}{}", s.lo, s.hi, s.levels, s.feeding, err.empty() ? std::string() : fmt::format(" +- {:.3g}", s.feedingerror), s.incident, err.empty() ? std::string() : fmt::format(" +- {:.3g}", s.incidenterror));
			}
			for (const auto& w : u.sumwarnings) {
				spdlog::warn("{}", w);
			}
		}
	}

	std::vector<std::vector<double>> StartFactors(unsigned int seed, double spread, int replicas, size_t states) {
		std::vector<std::vector<double>> f;
		if (not (spread > 1.0)) {
			return f;
		}
		// their own generator, so the Poisson copies are those without StartSpread ; replica by replica, state by state
		std::mt19937_64 startrng(static_cast<unsigned long long>(seed) ^ 0x9E3779B97F4A7C15ULL);
		std::normal_distribution<double> gauss(0.0, std::log(spread));
		for (int k = 0; k < replicas; ++k) {
			std::vector<double> s(states);
			for (double& v : s) {
				v = std::exp(gauss(startrng));
			}
			f.push_back(std::move(s));
		}
		return f;
	}

	std::string LevelsText(const Config& c, const ResponseSet& set) {
		if (not c.levels.given) {
			return std::string();
		}
		size_t discrete = 0, dropped = 0, inpseudo = 0, pseudos = 0;
		for (const auto& v : set.levelsused) {
			discrete += v.what == 0 ? 1 : 0;
			dropped += v.what == 1 ? 1 : 0;
			inpseudo += v.what == 2 ? 1 : 0;
		}
		for (size_t j = 0; j < set.Responses(); ++j) {
			pseudos += set.GetStates()[j].members.empty() ? 0 : 1;
		}
		return fmt::format(" ; Levels : {} discrete levels ({} response functions), {} pseudo-levels of {} from {:g} keV ({}), {} dropped", c.levels.discrete.size(), discrete, pseudos, inpseudo, c.levels.continuum ? c.levels.from : 0.0, c.levels.temperature > 0.0 ? fmt::format("e^(E / {:g})", c.levels.temperature) : std::string("flat"), dropped);
	}

	PriorStart PriorWeights(const Config& c, const ResponseSet& set, const Levels& levels) {
		const std::string& file = c.prior.ref.file;
		const std::string& hist = c.prior.ref.hist;
		std::unique_ptr<TFile> f(TFile::Open(file.c_str(), "READ"));
		if (not f or f->IsZombie()) {
			throw std::runtime_error("Prior : cannot open the ROOT file " + file);
		}
		TObject* o = f->Get(hist.c_str());
		if (o == nullptr) {
			throw std::runtime_error("Prior : there is no " + hist + " in " + file);
		}
		const TH1* h = dynamic_cast<const TH1*>(o);
		if (h == nullptr or h->GetDimension() != 1) {
			throw std::runtime_error("Prior : " + hist + " in " + file + " is a " + o->ClassName() + ", not a TH1 (the feeding per level, along x)");
		}
		const size_t nl = levels.energies.size();
		std::vector<double> value(nl, 0.0);
		std::vector<bool> off(nl, false);
		double sum = 0.0;
		size_t good = 0;
		// a pseudo-level (Levels.Continuum) : the prior summed over its levels
		const auto& all = set.GetStates();
		std::vector<const State*> pseudo(nl, nullptr);
		for (size_t j = 0; j < set.Responses(); ++j) {
			if (not all[j].members.empty()) {
				pseudo[levels.of[j]] = &all[j];
			}
		}
		auto at = [&](double e, bool& outside) {
			const int b = h->GetXaxis()->FindFixBin(e);
			outside = b < 1 or b > h->GetNbinsX();
			return outside ? 0.0 : h->GetBinContent(b);
		};
		for (size_t k = 0; k < nl; ++k) {
			if (pseudo[k] != nullptr) {
				double v = 0.0;
				bool any = false;
				for (const auto& [e, share] : pseudo[k]->members) {
					bool outside = false;
					const double x = at(e, outside);
					if (not outside and x > 0.0 and std::isfinite(x)) {
						v += x;
						any = true;
					}
				}
				off[k] = not any;
				value[k] = v;
			} else {
				bool outside = false;
				value[k] = at(levels.energies[k], outside);
				off[k] = outside;
			}
			if (value[k] > 0.0 and std::isfinite(value[k])) {
				sum += value[k];
				++good;
			}
		}
		if (good == 0) {
			throw std::runtime_error("Prior : " + hist + " in " + file + " is 0 or below at every level : nothing to start from");
		}
		PriorStart p;
		p.floor = c.prior.floor * sum / static_cast<double>(good);
		for (size_t k = 0; k < nl; ++k) {
			if (value[k] > 0.0 and std::isfinite(value[k])) {
				continue;
			}
			const std::string what = fmt::format("{:g} keV ({})", levels.energies[k], off[k] ? "off its axis" : fmt::format("{:g}", value[k]));
			if (c.prior.floor <= 0.0) {
				throw std::runtime_error("Prior : " + hist + " in " + file + " gives the level " + what + " : a weight that starts at 0 stays 0 ; Prior.Floor above 0 raises such levels");
			}
			value[k] = p.floor;
			++p.floored;
			p.outside += off[k] ? 1 : 0;
			if (p.named.size() < 5) {
				p.named.push_back(what);
			}
		}
		const auto& states = set.GetStates();
		const size_t m = set.Responses();
		p.weights.assign(states.size(), 1.0);
		for (size_t j = 0; j < m; ++j) {
			const size_t k = levels.of[j];
			p.weights[j] = value[k] / static_cast<double>(levels.cascades[k]) / (states[j].norm * states[j].simulated);
		}
		return p;
	}

	void Replicas(RLBackend& backend, const ResponseSet& set, const RLOptions& o, int n, unsigned int seed, UnfoldResult& u, int batch, double spread) {
		const size_t m = set.GetStates().size();
		std::mt19937_64 rng(seed);
		// the starts : one factor per state (the free scales' are drawn and not used), replica by replica
		u.replicastarts = StartFactors(seed, spread, n, m);
		size_t nextstart = 0;
		// with a Prior (o.start) : its start, times the factors with StartSpread
		auto startof = [&]() {
			std::vector<double> s = nextstart < u.replicastarts.size() ? u.replicastarts[nextstart++] : std::vector<double>();
			if (not o.start.empty()) {
				if (s.empty()) {
					return o.start;
				}
				for (size_t j = 0; j < s.size(); ++j) {
					s[j] *= o.start[j];
				}
			}
			return s;
		};
		if (spread > 1.0) {
			spdlog::info("each replica starts from its own start : the {} one times a factor per state within {} of 1 (one sigma, Errors.StartSpread), the errors include the start", o.start.empty() ? "flat" : "Prior's", spread);
		}
		std::vector<std::vector<double>> raws;
		bool resample = false;
		for (const auto& c : set.components) {
			raws.push_back(c.raw);
			resample = resample or c.resample;
		}
		auto poisson = [&](std::vector<double>& v) {
			for (double& x : v) {
				if (x > 0.0) {
					std::poisson_distribution<long long> p(x);
					x = static_cast<double>(p(rng));
				}
			}
		};
		std::vector<double> fixed;
		std::vector<std::vector<double>> rows;
		auto install = [&](const std::vector<std::vector<double>>& rs) {
			set.Backgrounds(rs, fixed, rows);
			backend.SetBackground(fixed);
			for (size_t q = 0; q < rows.size(); ++q) {
				double sum = 0.0;
				for (double v : rows[q]) {
					sum += v;
				}
				backend.SetResponse(set.Responses() + q, rows[q], sum);
			}
		};
		if (resample) {
			spdlog::info("the replicas resample the background histograms too (Resample: false leaves one out)");
		}
		RLOptions ro = o;
		ro.historyevery = -1;
		const auto level = spdlog::get_level();
		u.replicaweights.clear();
		u.replicaiterations.clear();
		u.replicachi2.clear();
		// the copies : the data, then the backgrounds resampled, replica by replica (the same draws batched or not)
		auto draw = [&](std::vector<double>& d, std::vector<std::vector<double>>& rs) {
			d = set.GetData();
			poisson(d);
			rs = raws;
			if (resample) {
				for (size_t c = 0; c < rs.size(); ++c) {
					if (set.components[c].resample) {
						poisson(rs[c]);
					}
				}
			}
		};
		RLBatch* b = batch > 1 and n > 1 ? MakeBatch(backend, std::min(batch, n)) : nullptr;
		if (b != nullptr) {
			const int kb = b->BatchSize();
			spdlog::info("the replicas run {} at once on the GPU (Errors.Batch)", kb);
			for (int k0 = 0; k0 < n; k0 += kb) {
				const int count = std::min(kb, n - k0);
				std::vector<std::vector<double>> datas(count), starts;
				for (int k = 0; k < count; ++k) {
					std::vector<std::vector<double>> rs;
					draw(datas[k], rs);
					std::vector<double> s = startof();
					if (not s.empty()) {
						starts.push_back(std::move(s));
					}
					set.Backgrounds(rs, fixed, rows);
					b->SetBatchBackground(k, fixed);
					b->SetBatchScaleRows(k, rows);
				}
				for (int k = count; k < kb; ++k) {
					b->SetBatchBackground(k, set.GetBackground());
					set.Backgrounds(raws, fixed, rows);
					b->SetBatchScaleRows(k, rows);
				}
				std::vector<RLResult> rs;
				try {
					rs = RichardsonLucyBatch(*b, set, datas, ro, starts);
				} catch (const std::runtime_error& e) {
					throw std::runtime_error(fmt::format("replicas {} to {} of {} : {}", k0 + 1, k0 + count, n, e.what()));
				}
				int lo = rs.front().iterations, hi = lo;
				for (const auto& r : rs) {
					u.replicaweights.push_back(r.weights);
					u.replicaiterations.push_back(r.iterations);
					u.replicachi2.push_back(r.chi2.empty() ? 0.0 : r.chi2.back());
					lo = std::min(lo, r.iterations);
					hi = std::max(hi, r.iterations);
				}
				spdlog::info("replicas {} to {} of {} : {} to {} iterations", k0 + 1, k0 + count, n, lo, hi);
			}
		} else {
			for (int k = 0; k < n; ++k) {
				std::vector<double> d;
				std::vector<std::vector<double>> rs;
				draw(d, rs);
				ro.start = startof();
				if (resample) {
					install(rs);
				}
				// the replicas quietly, one line each
				spdlog::set_level(spdlog::level::warn);
				RLResult r;
				try {
					r = RichardsonLucy(backend, set, d, ro);
				} catch (const std::runtime_error& e) {
					spdlog::set_level(level);
					throw std::runtime_error(fmt::format("replica {} of {} : {}", k + 1, n, e.what()));
				}
				spdlog::set_level(level);
				spdlog::info("replica {} of {} : {} iterations, stopped by {}", k + 1, n, r.iterations, r.stop);
				u.replicaweights.push_back(r.weights);
				u.replicaiterations.push_back(r.iterations);
				u.replicachi2.push_back(r.chi2.empty() ? 0.0 : r.chi2.back());
			}
		}
		if (resample) {
			install(raws);
		}
		u.replicas = n;
		u.startspread = spread;
		u.errors = Spread(u.replicaweights);
		if (m <= MaxCovariance) {
			// n >= 2 (the config's rule) : the divisions in double
			const double nd = static_cast<double>(n);
			std::vector<double> mean(m, 0.0);
			for (const auto& w : u.replicaweights) {
				for (size_t j = 0; j < m; ++j) {
					mean[j] += w[j] / nd;
				}
			}
			u.covariance.assign(m * m, 0.0);
			for (const auto& w : u.replicaweights) {
				for (size_t a = 0; a < m; ++a) {
					const double da = w[a] - mean[a];
					for (size_t b = 0; b < m; ++b) {
						u.covariance[a * m + b] += da * (w[b] - mean[b]) / (nd - 1.0);
					}
				}
			}
		} else {
			spdlog::warn("{} response functions : the covariance ({} values) is not kept, only the errors", m, m * m);
		}
		// each derived value from each replica's own weights, then its spread (the correlations are in it)
		std::vector<std::vector<double>> fr, inc, fe, linc, lfe;
		for (const auto& w : u.replicaweights) {
			const Derived d = Derive(set, u.levels, w);
			fr.push_back(d.fraction);
			inc.push_back(d.incident);
			fe.push_back(d.feeding);
			linc.push_back(d.levelincident);
			lfe.push_back(d.levelfeeding);
		}
		u.errorsof.fraction = Spread(fr);
		u.errorsof.incident = Spread(inc);
		u.errorsof.feeding = Spread(fe);
		u.errorsof.levelincident = Spread(linc);
		u.errorsof.levelfeeding = Spread(lfe);
	}

	void WriteOutput(const Config& c, const ResponseSet& set, const UnfoldResult& u, const std::string& path) {
		std::unique_ptr<TFile> f(TFile::Open(path.c_str(), "RECREATE"));
		if (not f or f->IsZombie()) {
			throw std::runtime_error("cannot write the output " + path);
		}
		const auto& states = set.GetStates();
		const auto& segs = set.GetSegments();
		const size_t m = set.Responses(), mall = states.size();
		const RLResult& r = u.fit;
		// the background as fitted : the fixed part and each free scale times its components
		std::vector<double> bgfit = set.GetBackground();
		for (size_t j = m; j < mall; ++j) {
			states[j].r.Each([&](size_t i, double v) { bgfit[i] += r.weights[j] * v; });
		}
		auto err = [](const std::vector<double>& e, size_t j) { return e.empty() ? 0.0 : e[j]; };
		auto dir = [&](const char* name) {
			TDirectory* d = f->GetDirectory(name);
			return d != nullptr ? d : f->mkdir(name);
		};
		// per spectrum : the data, the background, the fit, the signed chi2, the chi2 at the history points
		const auto signedchi2 = SignedChi2(set.GetData(), r.folded);
		const auto signeddev = SignedDeviance(set.GetData(), r.folded);
		for (size_t k = 0; k < segs.size(); ++k) {
			const Segment& s = segs[k];
			dir("data")->cd();
			auto d = SegmentHist(s, s.name, "the data " + s.name + " (its Range" + std::string(s.triangle ? ", y <= x" : "") + ")", set.GetData());
			d->Sumw2();
			d->Write();
			// the histograms as read, whole : every bin, the under- and overflow, the errors, the type
			if (c.originals) {
				auto original = [&](const TH1& h, const std::string& name, const std::string& hist, const std::string& file, const std::string& what) {
					std::unique_ptr<TH1> o(static_cast<TH1*>(h.Clone(name.c_str())));
					o->SetDirectory(nullptr);
					// no ; in the title : ROOT would read the rest as the axis titles
					const std::string title = h.GetTitle();
					o->SetTitle(fmt::format("{}{}({} of {}, as read, the whole histogram : {})", title, title.empty() ? "" : " ", hist, file, what).c_str());
					const double mb = static_cast<double>(o->GetNcells()) * (dynamic_cast<const TArrayF*>(o.get()) != nullptr ? 4.0 : 8.0) / 1.0e6;
					if (mb > 100.0) {
						spdlog::info("{} : {} cells, {:.0f} MB before compression (Output: {{Originals: false}} leaves the originals out)", name, o->GetNcells(), mb);
					}
					o->Write();
				};
				if (k < set.originals.size() and set.originals[k]) {
					dir("original")->cd();
					original(*set.originals[k], s.name, c.spectra[k].data.hist, c.spectra[k].data.file, "data/" + s.name + " is its Range");
				}
				size_t q = 0;
				for (const auto& comp : set.components) {
					if (comp.segment != k) {
						continue;
					}
					++q;
					if (comp.original) {
						TDirectory* od = dir("original_background");
						TDirectory* sd = od->GetDirectory(s.name.c_str()) != nullptr ? od->GetDirectory(s.name.c_str()) : od->mkdir(s.name.c_str());
						sd->cd();
						original(*comp.original, fmt::format("{}_{}", q, comp.hist), comp.hist, comp.file, fmt::format("background {} of {}", q, s.name));
					}
				}
			}
			if (set.backgrounds[k]) {
				dir("background")->cd();
				SegmentHist(s, s.name, "the background of " + s.name + " as fitted (the fixed components and the free scales)", bgfit)->Write();
				// each component, as fitted, when there are several
				std::vector<size_t> mine;
				for (size_t q = 0; q < set.components.size(); ++q) {
					if (set.components[q].segment == k) {
						mine.push_back(q);
					}
				}
				if (mine.size() > 1) {
					TDirectory* bd = dir("background_components");
					TDirectory* sd = bd->GetDirectory(s.name.c_str()) != nullptr ? bd->GetDirectory(s.name.c_str()) : bd->mkdir(s.name.c_str());
					sd->cd();
					for (size_t q = 0; q < mine.size(); ++q) {
						const BackgroundComponent& comp = set.components[mine[q]];
						const double f = comp.state < 0 ? comp.factor : r.weights[static_cast<size_t>(comp.state)];
						std::vector<double> v(set.Size(), 0.0);
						for (size_t i = 0; i < comp.raw.size(); ++i) {
							v[s.offset + i] = f * comp.raw[i];
						}
						SegmentHist(s, fmt::format("{}_{}", q + 1, comp.hist), fmt::format("{} of {} times {:.6g}{}", comp.hist, comp.file, f, comp.state < 0 ? " (fixed)" : " (its free scale)"), v)->Write();
					}
				}
			}
			dir("folded")->cd();
			SegmentHist(s, s.name, "the fit of " + s.name + " : the response functions times their weights, with the background", r.folded)->Write();
			dir("chi2_bins")->cd();
			SegmentHist(s, s.name, "signed chi2 per bin of " + s.name + " : sign(d - f) (d - f)^2 / f, > 0 where the data are above the fit", signedchi2)->Write();
			dir("deviance_bins")->cd();
			SegmentHist(s, s.name, "signed Poisson deviance per bin of " + s.name + " : sign(d - f) 2 (f - d + d ln(d / f)), > 0 where the data are above the fit", signeddev)->Write();
			if (not r.historysegmentchi2.empty()) {
				dir("chi2_iter_spectra")->cd();
				TGraph g(static_cast<int>(r.historyiterations.size()));
				g.SetName(s.name.c_str());
				g.SetTitle(((c.deviance ? "the Poisson deviance of " : "chi2 (Pearson) of ") + s.name + " against iteration;iteration;" + (c.deviance ? "deviance" : "chi2")).c_str());
				for (size_t h = 0; h < r.historyiterations.size(); ++h) {
					g.SetPoint(static_cast<int>(h), r.historyiterations[h], r.historysegmentchi2[h][k]);
				}
				g.Write();
			}
			// the matrix as used, for a 1D spectrum
			if (s.dim == 1 and (c.writeresponses or static_cast<double>(m) * s.Size() <= MaxResponseCells)) {
				dir("response")->cd();
				std::vector<int> bin;
				const std::vector<double> yedges = StateEdges(states, m, bin);
				const int nx = static_cast<int>(s.xedges.size()) - 1;
				std::unique_ptr<TH2D> resp = yedges.empty() ? std::make_unique<TH2D>(s.name.c_str(), ("the response functions of " + s.name + " as used, by number" + (c.statesx ? " (read from a TH2 with the states along x)" : "")).c_str(), nx, s.xedges.data(), static_cast<int>(m), 0.5, m + 0.5) : std::make_unique<TH2D>(s.name.c_str(), ("the response functions of " + s.name + " as used" + (c.statesx ? " (read from a TH2 with the states along x)" : "")).c_str(), nx, s.xedges.data(), static_cast<int>(yedges.size()) - 1, yedges.data());
				resp->SetDirectory(nullptr);
				for (size_t j = 0; j < m; ++j) {
					const int b = yedges.empty() ? static_cast<int>(j) + 1 : bin[j];
					for (size_t q = 0; q < s.Size(); ++q) {
						resp->SetBinContent(s.cells[q].first + 1, b, states[j].r.At(s.offset + q));
					}
				}
				resp->Write();
			} else if (s.dim == 1) {
				spdlog::info("response/{} ({} values) is not written : WriteResponses: true writes it", s.name, static_cast<double>(m) * s.Size());
			}
		}
		// each response times its weight
		if (c.writeresponses) {
			for (size_t j = 0; j < m; ++j) {
				TDirectory* rd = dir("responses");
				const std::string sub = "R_" + std::to_string(states[j].index);
				TDirectory* sd = rd->GetDirectory(sub.c_str()) != nullptr ? rd->GetDirectory(sub.c_str()) : rd->mkdir(sub.c_str());
				sd->cd();
				std::vector<double> v(set.Size(), 0.0);
				states[j].r.Each([&](size_t i, double x) { v[i] = x * r.weights[j]; });
				for (const auto& s : segs) {
					SegmentHist(s, s.name, states[j].name + " times its weight " + fmt::format("{:.6g}", r.weights[j]) + " in " + s.name, v)->Write();
				}
			}
		}
		f->cd();
		// the states : weights, fractions, incident counts, feeding
		std::vector<int> bin;
		const std::vector<double> yedges = StateEdges(states, m, bin);
		const bool edges = not yedges.empty();
		auto statehist = [&](const char* name, const std::string& title, const std::vector<double>& v, const std::vector<double>& e) {
			auto h = edges ? std::make_unique<TH1D>(name, title.c_str(), static_cast<int>(yedges.size()) - 1, yedges.data()) : std::make_unique<TH1D>(name, (title + " (by number, the names as labels)").c_str(), static_cast<int>(m), 0.5, m + 0.5);
			h->SetDirectory(nullptr);
			for (size_t j = 0; j < m; ++j) {
				const int b = edges ? bin[j] : static_cast<int>(j) + 1;
				h->SetBinContent(b, v[j]);
				h->SetBinError(b, err(e, j));
				if (not edges) {
					h->GetXaxis()->SetBinLabel(b, states[j].name.c_str());
				}
			}
			h->Write();
		};
		statehist("unfolded", "the weights of the response functions (raw, as fitted)", r.weights, u.errors);
		if (c.prior.given) {
			statehist("prior_start", "the weights the fit started from (Prior " + c.prior.ref.hist + " of " + c.prior.ref.file + ", scaled)", std::vector<double>(r.start.begin(), r.start.begin() + static_cast<long>(m)), {});
		}
		statehist("unfolded_fraction", "the weights as fractions of their sum, w_j / sum w", u.values.fraction, u.errorsof.fraction);
		statehist("unfolded_incident", "the incident counts, weight x norm x simulated", u.values.incident, u.errorsof.incident);
		statehist("unfolded_feeding", "the feeding of each response function, incident / sum incident", u.values.feeding, u.errorsof.feeding);
		// per feeding level, in 1 keV bins
		{
			const auto& le = u.levels.energies;
			const double top = std::floor(le.back()) + 1.0, low = std::min(0.0, std::floor(le.front()));
			const int nb = static_cast<int>(top - low);
			TH1D li("unfolded_levels", "the incident counts per feeding level (its cascades summed);level (keV)", nb, low, top);
			TH1D lf("unfolded_levels_feeding", "the feeding per level (its cascades summed), sum 1;level (keV)", nb, low, top);
			li.SetDirectory(nullptr);
			lf.SetDirectory(nullptr);
			for (size_t k = 0; k < le.size(); ++k) {
				const int b = li.FindBin(le[k]);
				li.SetBinContent(b, li.GetBinContent(b) + u.values.levelincident[k]);
				lf.SetBinContent(b, lf.GetBinContent(b) + u.values.levelfeeding[k]);
				li.SetBinError(b, std::hypot(li.GetBinError(b), err(u.errorsof.levelincident, k)));
				lf.SetBinError(b, std::hypot(lf.GetBinError(b), err(u.errorsof.levelfeeding, k)));
			}
			li.Write();
			lf.Write();
			if (c.levels.given) {
				// each pseudo-level's feeding spread over its levels by the assumed shares, the discrete levels as they are
				double ptop = top;
				for (size_t j = 0; j < m; ++j) {
					for (const auto& [e, share] : states[j].members) {
						ptop = std::max(ptop, std::floor(e) + 1.0);
					}
				}
				const int pb = static_cast<int>(ptop - low);
				TH1D ps("pseudo_feeding", "the feeding per level, each pseudo-level's spread over its levels as assumed (Levels.Density), sum 1;level (keV)", pb, low, ptop);
				ps.SetDirectory(nullptr);
				auto add = [&](double e, double v, double ev) {
					const int b = ps.FindBin(e);
					ps.SetBinContent(b, ps.GetBinContent(b) + v);
					ps.SetBinError(b, std::hypot(ps.GetBinError(b), ev));
				};
				for (size_t j = 0; j < m; ++j) {
					const double fe = u.values.feeding[j], ee = err(u.errorsof.feeding, j);
					if (states[j].members.empty()) {
						add(states[j].tag, fe, ee);
					} else {
						for (const auto& [e, share] : states[j].members) {
							add(e, share * fe, share * ee);
						}
					}
				}
				ps.Write();
				TTree lu("levels_used", "Levels : each response function as loaded, what = 0 a discrete level, 1 dropped, 2 in a pseudo-level (state : the one it is or is in, share : of its incident counts)");
				std::string name;
				double tag = 0.0, lo = 0.0, hi = 0.0, share = 0.0;
				int what = 0, state = 0;
				lu.Branch("name", &name);
				lu.Branch("tag", &tag, "tag/D");
				lu.Branch("lo", &lo, "lo/D");
				lu.Branch("hi", &hi, "hi/D");
				lu.Branch("what", &what, "what/I");
				lu.Branch("state", &state, "state/I");
				lu.Branch("share", &share, "share/D");
				for (const auto& v : set.levelsused) {
					name = v.name;
					tag = v.tag;
					lo = v.lo;
					hi = v.hi;
					what = v.what;
					state = v.state;
					share = v.share;
					lu.Fill();
				}
				lu.Write();
			}
			TTree t("levels", "the feeding per level, its cascades summed");
			double level = 0.0, inc = 0.0, incerr = 0.0, feed = 0.0, feederr = 0.0;
			int cascades = 0;
			t.Branch("level", &level, "level/D");
			t.Branch("cascades", &cascades, "cascades/I");
			t.Branch("incident", &inc, "incident/D");
			t.Branch("incident_error", &incerr, "incident_error/D");
			t.Branch("feeding", &feed, "feeding/D");
			t.Branch("feeding_error", &feederr, "feeding_error/D");
			for (size_t k = 0; k < le.size(); ++k) {
				level = le[k];
				cascades = u.levels.cascades[k];
				inc = u.values.levelincident[k];
				incerr = err(u.errorsof.levelincident, k);
				feed = u.values.levelfeeding[k];
				feederr = err(u.errorsof.levelfeeding, k);
				t.Fill();
			}
			t.Write();
		}
		// the Sums windows
		if (not u.sumedges.empty()) {
			const auto& e = u.sumedges;
			const int nb = static_cast<int>(e.size()) - 1;
			TH1D si("unfolded_sums", "the incident counts summed over each Sums window;level (keV)", nb, e.data());
			TH1D sf("unfolded_sums_feeding", "the feeding summed over each Sums window;level (keV)", nb, e.data());
			si.SetDirectory(nullptr);
			sf.SetDirectory(nullptr);
			TTree t("sums", "the feeding summed over each Sums window (the windows with levels)");
			WindowSum s;
			t.Branch("lo", &s.lo, "lo/D");
			t.Branch("hi", &s.hi, "hi/D");
			t.Branch("levels", &s.levels, "levels/I");
			t.Branch("incident", &s.incident, "incident/D");
			t.Branch("incident_error", &s.incidenterror, "incident_error/D");
			t.Branch("feeding", &s.feeding, "feeding/D");
			t.Branch("feeding_error", &s.feedingerror, "feeding_error/D");
			t.Branch("fraction", &s.fraction, "fraction/D");
			t.Branch("fraction_error", &s.fractionerror, "fraction_error/D");
			for (const auto& w : u.sums) {
				s = w;
				const int b = si.FindBin(0.5 * (w.lo + w.hi));
				si.SetBinContent(b, w.incident);
				si.SetBinError(b, w.incidenterror);
				sf.SetBinContent(b, w.feeding);
				sf.SetBinError(b, w.feedingerror);
				t.Fill();
			}
			si.Write();
			sf.Write();
			t.Write();
		}
		// every replica's values, one entry each : their spread is the errors
		if (c.replicatree and u.replicaweights.size() >= 2) {
			TTree t("replicas", "every replica's values (one entry each, the order of weights, levels and sums) : their spread is the errors");
			int replica = 0, iterations = 0;
			double chi2 = 0.0;
			std::vector<double> weight, fraction, incident, feeding, scale, linc, lfeed, sinc, sfeed, sfrac;
			t.Branch("replica", &replica, "replica/I");
			t.Branch("iterations", &iterations, "iterations/I");
			t.Branch("chi2", &chi2, "chi2/D");
			t.Branch("weight", &weight);
			t.Branch("fraction", &fraction);
			t.Branch("incident", &incident);
			t.Branch("feeding", &feeding);
			if (mall > m) {
				t.Branch("scale", &scale);
			}
			t.Branch("level_incident", &linc);
			t.Branch("level_feeding", &lfeed);
			std::vector<double> start;
			const bool starts = u.replicastarts.size() == u.replicaweights.size();
			if (starts) {
				t.Branch("start", &start);
			}
			const bool sums = not u.sumedges.empty();
			const size_t nw = sums ? u.sumedges.size() - 1 : 0;
			if (sums) {
				t.Branch("sum_incident", &sinc);
				t.Branch("sum_feeding", &sfeed);
				t.Branch("sum_fraction", &sfrac);
			}
			for (size_t k = 0; k < u.replicaweights.size(); ++k) {
				const auto& w = u.replicaweights[k];
				const Derived d = Derive(set, u.levels, w);
				replica = static_cast<int>(k);
				iterations = k < u.replicaiterations.size() ? u.replicaiterations[k] : 0;
				chi2 = k < u.replicachi2.size() ? u.replicachi2[k] : 0.0;
				weight.assign(w.begin(), w.begin() + static_cast<long>(m));
				scale.assign(w.begin() + static_cast<long>(m), w.end());
				fraction = d.fraction;
				incident = d.incident;
				feeding = d.feeding;
				linc = d.levelincident;
				lfeed = d.levelfeeding;
				if (starts) {
					start.assign(u.replicastarts[k].begin(), u.replicastarts[k].begin() + static_cast<long>(m));
				}
				if (sums) {
					const std::vector<double> v = WindowValues(u.sumof, nw, d);
					sinc.assign(v.begin(), v.begin() + static_cast<long>(nw));
					sfeed.assign(v.begin() + static_cast<long>(nw), v.begin() + static_cast<long>(2 * nw));
					sfrac.assign(v.begin() + static_cast<long>(2 * nw), v.end());
				}
				t.Fill();
			}
			// names for the values, so a plot needs no index : letters, digits and _ ; the first of a name kept
			std::set<std::string> taken;
			auto clean = [](std::string s) {
				for (char& ch : s) {
					if (not std::isalnum(static_cast<unsigned char>(ch))) {
						ch = ch == '.' ? 'p' : (ch == '-' ? 'm' : '_');
					}
				}
				return s;
			};
			auto alias = [&](const std::string& name, const std::string& formula) {
				const std::string n = clean(name);
				if (taken.insert(n).second) {
					t.SetAlias(n.c_str(), formula.c_str());
				}
			};
			for (size_t j = 0; j < m; ++j) {
				alias("weight_" + states[j].name, fmt::format("weight[{}]", j));
				alias("feeding_" + states[j].name, fmt::format("feeding[{}]", j));
				if (starts) {
					alias("start_" + states[j].name, fmt::format("start[{}]", j));
				}
			}
			for (size_t j = m; j < mall; ++j) {
				alias("scale_" + states[j].name, fmt::format("scale[{}]", j - m));
			}
			for (size_t q = 0; q < u.levels.energies.size(); ++q) {
				alias(fmt::format("level_feeding_{:g}", u.levels.energies[q]), fmt::format("level_feeding[{}]", q));
				alias(fmt::format("level_incident_{:g}", u.levels.energies[q]), fmt::format("level_incident[{}]", q));
			}
			for (size_t q = 0; q < nw; ++q) {
				const std::string w = fmt::format("{:g}_{:g}", u.sumedges[q], u.sumedges[q + 1]);
				alias("sum_feeding_" + w, fmt::format("sum_feeding[{}]", q));
				alias("sum_incident_" + w, fmt::format("sum_incident[{}]", q));
			}
			t.Write();
			spdlog::info("the tree replicas : {} entries of {} values each", t.GetEntries(), (starts ? 5 : 4) * m + (mall - m) + 2 * u.levels.energies.size() + 3 * nw);
		}
		// chi2 against iteration
		{
			TGraph g(static_cast<int>(r.chi2.size()));
			g.SetName("chi2_iter");
			g.SetTitle(c.deviance ? "the Poisson deviance (all the spectra) against iteration;iteration;deviance" : "chi2 (Pearson, all the spectra) against iteration;iteration;chi2");
			for (size_t k = 0; k < r.chi2.size(); ++k) {
				g.SetPoint(static_cast<int>(k), static_cast<double>(k), r.chi2[k]);
			}
			g.Write();
		}
		// the weights against iteration, one TH1 per state in a THStack (Draw("nostack l"))
		if (not r.historyiterations.empty()) {
			std::vector<double> it;
			for (int k : r.historyiterations) {
				it.push_back(k);
			}
			it.push_back(it.back() + 1.0);
			THStack stack("weights_history", "the weights against iteration;iteration;weight");
			std::vector<std::unique_ptr<TH1D>> keep;
			for (size_t j = 0; j < m; ++j) {
				auto h = std::make_unique<TH1D>(fmt::format("W_{}", states[j].index).c_str(), fmt::format("weight of {}", states[j].name).c_str(), static_cast<int>(it.size()) - 1, it.data());
				h->SetDirectory(nullptr);
				for (size_t k = 0; k < r.history.size(); ++k) {
					h->SetBinContent(static_cast<int>(k) + 1, r.history[k][j]);
				}
				h->SetLineColor(static_cast<Color_t>(1 + j % 9));
				stack.Add(h.get());
				keep.push_back(std::move(h));
			}
			stack.Write();
		}
		// one entry per state
		{
			TTree t("weights", "the weights of the response functions");
			int index = 0;
			std::string name, cascade;
			double tag = 0.0, lo = 0.0, hi = 0.0, norm = 0.0, sum = 0.0, weight = 0.0, error = 0.0, frac = 0.0, fracerror = 0.0, simulated = 0.0, inc = 0.0, incerror = 0.0, feed = 0.0, feederror = 0.0;
			std::vector<double> sums(segs.size(), 0.0);
			t.Branch("index", &index, "index/I");
			t.Branch("name", &name);
			t.Branch("cascade", &cascade);
			t.Branch("tag", &tag, "tag/D");
			t.Branch("level", &tag, "level/D");
			t.Branch("lo", &lo, "lo/D");
			t.Branch("hi", &hi, "hi/D");
			t.Branch("norm", &norm, "norm/D");
			t.Branch("sum", &sum, "sum/D");
			for (size_t k = 0; k < segs.size(); ++k) {
				t.Branch(("sum_" + segs[k].name).c_str(), &sums[k], ("sum_" + segs[k].name + "/D").c_str());
			}
			t.Branch("weight", &weight, "weight/D");
			t.Branch("error", &error, "error/D");
			t.Branch("fraction", &frac, "fraction/D");
			t.Branch("fraction_error", &fracerror, "fraction_error/D");
			t.Branch("simulated", &simulated, "simulated/D");
			t.Branch("incident", &inc, "incident/D");
			t.Branch("incident_error", &incerror, "incident_error/D");
			t.Branch("feeding", &feed, "feeding/D");
			t.Branch("feeding_error", &feederror, "feeding_error/D");
			for (size_t j = 0; j < m; ++j) {
				const State& s = states[j];
				index = s.index;
				name = s.name;
				cascade = s.cascade;
				tag = s.tag;
				lo = s.lo;
				hi = s.hi;
				norm = s.norm;
				sum = s.sum;
				for (size_t k = 0; k < segs.size(); ++k) {
					sums[k] = s.sums[k];
				}
				weight = r.weights[j];
				error = err(u.errors, j);
				frac = u.values.fraction[j];
				fracerror = err(u.errorsof.fraction, j);
				simulated = s.simulated;
				inc = u.values.incident[j];
				incerror = err(u.errorsof.incident, j);
				feed = u.values.feeding[j];
				feederror = err(u.errorsof.feeding, j);
				t.Fill();
			}
			t.Write();
		}
		if (not u.covariance.empty()) {
			TH2D cov("covariance", "the covariance of the weights (replicas), by number : the response functions, then the free background scales", static_cast<int>(mall), 0.5, mall + 0.5, static_cast<int>(mall), 0.5, mall + 0.5);
			cov.SetDirectory(nullptr);
			for (size_t a = 0; a < mall; ++a) {
				for (size_t b = 0; b < mall; ++b) {
					cov.SetBinContent(static_cast<int>(a) + 1, static_cast<int>(b) + 1, u.covariance[a * mall + b]);
				}
			}
			for (size_t a = m; a < mall; ++a) {
				cov.GetXaxis()->SetBinLabel(static_cast<int>(a) + 1, ("scale " + states[a].name).c_str());
				cov.GetYaxis()->SetBinLabel(static_cast<int>(a) + 1, ("scale " + states[a].name).c_str());
			}
			cov.Write();
		}
		// the free background scales
		if (mall > m) {
			TTree t("scales", "the free background scales");
			std::string name, components;
			double start = 0.0, scale = 0.0, error = 0.0, mean = 0.0, sigma = 0.0, pull = 0.0;
			t.Branch("name", &name);
			t.Branch("components", &components);
			t.Branch("start", &start, "start/D");
			t.Branch("scale", &scale, "scale/D");
			t.Branch("error", &error, "error/D");
			t.Branch("prior_mean", &mean, "prior_mean/D");
			t.Branch("prior_sigma", &sigma, "prior_sigma/D");
			t.Branch("pull", &pull, "pull/D");
			for (size_t j = m; j < mall; ++j) {
				name = states[j].name;
				components = states[j].cascade;
				start = states[j].start;
				scale = r.weights[j];
				error = err(u.errors, j);
				mean = states[j].priormean;
				sigma = states[j].priorsigma;
				pull = sigma > 0.0 ? (scale - mean) / sigma : 0.0;
				t.Fill();
				TParameter<double>(("scale_" + name).c_str(), scale).Write();
			}
			t.Write();
			if (not r.historyiterations.empty()) {
				std::vector<double> it;
				for (int k : r.historyiterations) {
					it.push_back(k);
				}
				it.push_back(it.back() + 1.0);
				THStack stack("scale_history", "the free background scales against iteration;iteration;scale");
				std::vector<std::unique_ptr<TH1D>> keep;
				for (size_t j = m; j < mall; ++j) {
					auto h = std::make_unique<TH1D>(("S_" + states[j].name).c_str(), ("scale " + states[j].name).c_str(), static_cast<int>(it.size()) - 1, it.data());
					h->SetDirectory(nullptr);
					for (size_t k = 0; k < r.history.size(); ++k) {
						h->SetBinContent(static_cast<int>(k) + 1, r.history[k][j]);
					}
					h->SetLineColor(static_cast<Color_t>(1 + (j - m) % 9));
					stack.Add(h.get());
					keep.push_back(std::move(h));
				}
				stack.Write();
			}
		}
		// info/ : the config, the command, the float warnings and the result, as text (TMacro : Print() shows them,
		// SaveSource() writes them out, info/config as a yaml that runs again)
		auto text = [&](const char* name, const char* title, const std::vector<std::string>& lines) {
			dir("info")->cd();
			TMacro t(name, title);
			for (const auto& l : lines) {
				t.AddLine(l.c_str());
			}
			t.Write();
		};
		{
			std::vector<std::string> lines;
			std::string line;
			std::istringstream in(c.text);
			while (std::getline(in, line)) {
				lines.push_back(line);
			}
			text("config", ("the yaml config as it was read (" + c.path + ")").c_str(), lines);
		}
		if (not c.command.empty()) {
			text("command", "the command line", {c.command});
		}
		if (not c.dataoverrides.empty()) {
			std::vector<std::string> lines;
			for (const auto& o : c.dataoverrides) {
				lines.push_back(o.what == "histogram" ? fmt::format("Data {} : Hist {} replaced by {} (-H)", o.spectrum, o.from, o.to) : fmt::format("Data {} : {} replaced by {} (-f)", o.spectrum, o.from, o.to));
			}
			text("overrides", "the Data files (-f) and histograms (-H) replaced (info/config is as read : give them again to run it)", lines);
		}
		if (not u.floatwarnings.empty()) {
			text("float_bins", "the counts a float cannot hold, one line per spectrum or background", u.floatwarnings);
		}
		std::string per;
		for (size_t k = 0; k < segs.size(); ++k) {
			per += fmt::format("{}{} {:.8g} ({} cells)", k == 0 ? (u.deviance ? " ; the deviance of each spectrum : " : " ; chi2 of each spectrum : ") : ", ", segs[k].name, u.segmentchi2[k], segs[k].Size());
		}
		for (size_t j = m; j < mall; ++j) {
			per += fmt::format("{}{} {:.6g}{}", j == m ? " ; background scales : " : ", ", states[j].name, r.weights[j], u.errors.empty() ? std::string() : fmt::format(" +- {:.3g}", u.errors[j]));
		}
		if (u.priorchi2 > 0.0) {
			per += fmt::format(" ; the priors add {:.6g} to chi2", u.priorchi2);
		}
		{
			// one line per part of the result (the parts of the one line it was, " ; " between them)
			const std::string result = (fmt::format("{} iterations, stopped by {} ; {} {:.8g}, ndf {} (at the end in double : Pearson chi2 {:.8g}, Poisson deviance {:.8g}) ; {} response functions, {} measured cells{}{}", r.iterations, r.stop, u.deviance ? "the Poisson deviance" : "chi2 (Pearson)", r.chi2.back(), r.ndf, u.pearsonchi2, u.poissondeviance, m, set.Size(), per, u.replicas > 0 ? fmt::format(" ; errors from {} replicas{}", u.replicas, u.startspread > 1.0 ? fmt::format(", each from its own start (StartSpread {})", u.startspread) : std::string()) : std::string()) + (c.prior.given ? fmt::format(" ; started from Prior {} of {}{}", c.prior.ref.hist, c.prior.ref.file, u.priorfloored > 0 ? fmt::format(", {} levels at its floor", u.priorfloored) : std::string()) : std::string()) + LevelsText(c, set));
			std::vector<std::string> parts;
			for (size_t from = 0;;) {
				const size_t at = result.find(" ; ", from);
				parts.push_back(result.substr(from, at == std::string::npos ? std::string::npos : at - from));
				if (at == std::string::npos) {
					break;
				}
				from = at + 3;
			}
			text("result", "the iterations, why it stopped, chi2 and ndf, per spectrum, the scales, the priors (the lines joined by \" ; \" are the one line of older outputs)", parts);
		}
		f->Close();
	}

	UnfoldResult RunUnfold(const Config& c) {
		if (c.output.empty()) {
			throw std::runtime_error(c.path + " : no Output in the config and no -o given");
		}
		CheckOutputs(c);
		const std::string rootfile = OutputPrefix(c.output) + ".root";
		const ResponseSet set = LoadResponses(c);
		spdlog::info("{} spectra, {} measured cells, {} response functions{}{}", set.GetSegments().size(), set.Size(), set.GetStates().size(), c.normalize ? ", each scaled so that its " + c.normalizeon + " sums to 1" : "", set.HasBackground() ? ", a fixed background" : "");
		if (set.GetSegments().size() > 1) {
			spdlog::info("several spectra are fitted together : when they are made from the same events those events count more than once, chi2/ndf and the replica errors are then optimistic");
		}
		RLOptions o;
		o.maxiterations = c.maxiterations;
		o.tolerance = c.tolerance;
		o.chi2target = c.chi2target;
		o.deviance = c.deviance;
		o.historyevery = c.historyevery;
		auto backend = MakeBackend(set, c.compute);
		spdlog::info("the iterations run on {}", backend->Name());
		if (backend->SinglePrecision() and o.tolerance > 0.0 and o.tolerance <= 1.0e-6) {
			spdlog::warn("Iterations.Tolerance {} : on the GPU (float) changes of chi2 this small are near its rounding, the iteration it stops at may differ from the CPU's by some %, or it may only stop at Max ; 1e-5 or Chi2Target is steadier", o.tolerance);
		}
		UnfoldResult u;
		// counts a float cannot hold : the GPU rounds them ; a TH1F / TH2F rounded them in its file already
		for (const auto& fb : FindFloatBins(set)) {
			const std::string bins = fmt::format("{} bin{} above 2^24 (16777216) counts, the largest {:.0f} : {}{}", fb.bins, fb.bins == 1 ? "" : "s", fb.largest, fmt::join(fb.named, ", "), fb.bins > fb.named.size() ? fmt::format(" and {} more", fb.bins - fb.named.size()) : std::string());
			if (backend->SinglePrecision()) {
				u.floatwarnings.push_back(fmt::format("{} : {} ; the GPU holds them in float, rounded by at most {:.0f} count{}, {:.2g} of their statistical error (the replicas' copies of these bins too) ; Compute: {{Device: cpu}} keeps them exact", fb.what, bins, fb.worstround, fb.worstround == 1.0 ? "" : "s", fb.worstfraction));
			}
			if (fb.storedfloat) {
				u.floatwarnings.push_back(fmt::format("{} : {} ; stored as float in the file (a TH1F / TH2F), so they were already rounded there, on any device", fb.what, bins));
			}
		}
		for (const auto& w : u.floatwarnings) {
			spdlog::warn("{}", w);
		}
		u.levels = FindLevels(set);
		if (c.prior.given) {
			const PriorStart p = PriorWeights(c, set, u.levels);
			o.start = p.weights;
			u.priorfloored = p.floored;
			spdlog::info("the fit starts from Prior {} of {} : its shape, scaled to the flat start's folded sum", c.prior.ref.hist, c.prior.ref.file);
			if (p.floored > 0) {
				spdlog::warn("Prior : {} of {} levels at 0, below or off its axis{} start at the floor {:.4g} (Prior.Floor {} times its mean) : {}{}", p.floored, u.levels.energies.size(), p.outside > 0 ? fmt::format(" ({} off its axis)", p.outside) : std::string(), p.floor, c.prior.floor, fmt::join(p.named, ", "), p.floored > p.named.size() ? fmt::format(" and {} more", p.floored - p.named.size()) : std::string());
			}
		}
		u.fit = RichardsonLucy(*backend, set, set.GetData(), o);
		const RLResult& r = u.fit;
		{
			const auto tails = TailBins(set.GetData(), HostFold(set, r.start), TailBelow);
			if (not tails.empty()) {
				u.tailwarning = fmt::format("at the start the fit is below {:g} of the counts in ", TailBelow) + TailText(set, tails, set.GetData()) + " : the response functions reach them only by their tails, so the fit pulls those states up to explain them ; leave them out with Range, or keep the response functions that feed them (ResponseRange)";
				spdlog::warn("{}", u.tailwarning);
			}
		}
		u.values = Derive(set, u.levels, r.weights);
		u.segmentchi2 = SegmentChi2(set, set.GetData(), r.folded, c.deviance);
		// both statistics at the end, in double on the host
		u.deviance = c.deviance;
		for (double v : SegmentChi2(set, set.GetData(), r.folded, false)) {
			u.pearsonchi2 += v;
		}
		for (double v : SegmentChi2(set, set.GetData(), r.folded, true)) {
			u.poissondeviance += v;
		}
		u.excludeddata = set.excludeddata;
		if (r.uncovered > 0) {
			spdlog::warn("{} bins have data but no response function and no background : they are not fitted", r.uncovered);
		}
		if (r.ndf <= 0) {
			spdlog::warn("{} response functions for {} cells : ndf {}, chi2/ndf means nothing", set.GetStates().size(), set.Size(), r.ndf);
		}
		spdlog::info("{} iterations, stopped by {} : {} {:.6g}{} ; at the end Pearson chi2 {:.6g}, Poisson deviance {:.6g}", r.iterations, r.stop, c.deviance ? "the deviance" : "chi2", r.chi2.back(), r.ndf > 0 ? fmt::format(", /ndf {:.5g}", r.chi2.back() / r.ndf) : std::string(), u.pearsonchi2, u.poissondeviance);
		for (size_t k = 0; k < set.GetSegments().size() and set.GetSegments().size() > 1; ++k) {
			spdlog::info("  {} : chi2 {:.6g} over {} cells", set.GetSegments()[k].name, u.segmentchi2[k], set.GetSegments()[k].Size());
		}
		if (r.stop == "the chi2 target" and r.iterations < 50) {
			spdlog::warn("the chi2 target stopped it after {} iterations : with many cells of few counts (a TH2) chi2/ndf falls below 1 early, the weights may be far from converged ; Iterations.Tolerance or Max is safer there", r.iterations);
		}
		if (c.replicas > 0) {
			Replicas(*backend, set, o, c.replicas, c.seed, u, c.batch, c.startspread);
		}
		if (c.sums.given) {
			SumWindows(c, set, u);
		}
		// the free background scales : the log, the priors' share, the correlations with the response functions
		{
			const auto& states = set.GetStates();
			const size_t m = set.Responses(), mall = states.size();
			for (size_t j = m; j < mall; ++j) {
				const State& s = states[j];
				const double w = r.weights[j];
				std::string prior;
				if (s.priorsigma > 0.0) {
					const double pull = (w - s.priormean) / s.priorsigma;
					u.priorchi2 += pull * pull;
					prior = fmt::format(", prior {:.5g} +- {:.3g} : {:+.2f} sigma", s.priormean, s.priorsigma, pull);
				}
				spdlog::info("background scale {} ({}) : {:.6g}{}{}", s.name, s.cascade, w, u.errors.empty() ? std::string() : fmt::format(" +- {:.3g}", u.errors[j]), prior);
				if (u.replicaweights.size() > 2) {
					const double nrep = static_cast<double>(u.replicaweights.size());
					auto column = [&](size_t q, double& mean, double& sd) {
						mean = 0.0;
						for (const auto& v : u.replicaweights) {
							mean += v[q] / nrep;
						}
						sd = 0.0;
						for (const auto& v : u.replicaweights) {
							sd += (v[q] - mean) * (v[q] - mean);
						}
						sd = std::sqrt(sd / (nrep - 1.0));
					};
					double mj = 0.0, sj = 0.0;
					column(j, mj, sj);
					double best = 0.0;
					size_t at = 0;
					for (size_t q = 0; q < mall and sj > 0.0; ++q) {
						if (q == j) {
							continue;
						}
						double mq = 0.0, sq = 0.0;
						column(q, mq, sq);
						if (not (sq > 0.0)) {
							continue;
						}
						double cov = 0.0;
						for (const auto& v : u.replicaweights) {
							cov += (v[j] - mj) * (v[q] - mq) / (nrep - 1.0);
						}
						const double rho = cov / (sj * sq);
						if (std::fabs(rho) > std::fabs(best)) {
							best = rho;
							at = q;
						}
					}
					u.scalecorrelation.push_back(best);
					if (std::fabs(best) > 0.9) {
						spdlog::warn("background scale {} and {} are correlated by {:.3f} over the replicas : they trade counts, the data barely tell them apart", s.name, states[at].scale ? "scale " + states[at].name : states[at].name, best);
					} else if (best != 0.0) {
						spdlog::info("  its strongest correlation : {:.3f} with {}", best, states[at].scale ? "scale " + states[at].name : states[at].name);
					}
				}
			}
			if (u.priorchi2 > 0.0) {
				spdlog::info("the priors on the scales add {:.4g} to chi2", u.priorchi2);
			}
		}
		// the feeding per level (Files : the cascades of a level summed)
		if (c.mode == ResponseMode::Files and u.levels.energies.size() <= 100) {
			for (size_t k = 0; k < u.levels.energies.size(); ++k) {
				spdlog::info("level {} : feeding {:.5g}{} ({} cascade{})", u.levels.energies[k], u.values.levelfeeding[k], u.errorsof.levelfeeding.empty() ? std::string() : fmt::format(" +- {:.3g}", u.errorsof.levelfeeding[k]), u.levels.cascades[k], u.levels.cascades[k] == 1 ? "" : "s");
			}
		} else if (c.mode == ResponseMode::Files) {
			spdlog::info("{} feeding levels : in unfolded_levels_feeding and the levels tree", u.levels.energies.size());
		}
		WriteOutput(c, set, u, rootfile);
		spdlog::info("wrote {}", rootfile);
		return u;
	}
}
