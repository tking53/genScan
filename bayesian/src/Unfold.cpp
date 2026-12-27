#include "Unfold.hpp"

#include <algorithm>
#include <cmath>
#include <memory>
#include <random>
#include <stdexcept>

#include <spdlog/spdlog.h>

#include <TDirectory.h>
#include <TFile.h>
#include <TGraph.h>
#include <TH1D.h>
#include <TH2D.h>
#include <THStack.h>
#include <TNamed.h>
#include <TTree.h>

#include "Backend.hpp"

namespace Bayesian {
	namespace {
		/// the covariance is kept as a TH2 up to this many response functions (2000 : 32 MB)
		constexpr size_t MaxCovariance = 2000;

		/// the y axis of the states : their edges (gaps between them as empty bins) when every state has edges and they
		/// do not overlap ; empty for an axis of the state number (List, or overlapping bins)
		std::vector<double> StateEdges(const std::vector<State>& states, std::vector<int>& bin) {
			std::vector<double> edges;
			bin.assign(states.size(), 0);
			for (size_t j = 0; j < states.size(); ++j) {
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

		/// a 1D histogram on the measured bins of segment 0 (the only one in this version)
		std::unique_ptr<TH1D> Measured(const ResponseSet& set, const std::string& name, const std::string& title, const std::vector<double>& v) {
			const Segment& s = set.GetSegments().front();
			auto h = std::make_unique<TH1D>(name.c_str(), title.c_str(), static_cast<int>(s.edges.size()) - 1, s.edges.data());
			h->SetDirectory(nullptr);
			for (size_t i = 0; i + 1 < s.edges.size(); ++i) {
				h->SetBinContent(static_cast<int>(i) + 1, v[s.offset + i]);
			}
			return h;
		}
	}

	void Replicas(RLBackend& backend, const ResponseSet& set, const RLOptions& o, int n, unsigned int seed, UnfoldResult& u) {
		const size_t m = set.GetStates().size();
		std::mt19937_64 rng(seed);
		std::vector<double> mean(m, 0.0);
		std::vector<std::vector<double>> all;
		RLOptions ro = o;
		ro.historyevery = -1;
		const auto level = spdlog::get_level();
		for (int k = 0; k < n; ++k) {
			std::vector<double> d = set.GetData();
			for (double& v : d) {
				if (v > 0.0) {
					std::poisson_distribution<long long> p(v);
					v = static_cast<double>(p(rng));
				}
			}
			// the replicas quietly, one line each
			spdlog::set_level(spdlog::level::warn);
			const RLResult r = RichardsonLucy(backend, set, d, ro);
			spdlog::set_level(level);
			spdlog::info("replica {} of {} : {} iterations, stopped by {}", k + 1, n, r.iterations, r.stop);
			for (size_t j = 0; j < m; ++j) {
				mean[j] += r.weights[j] / n;
			}
			all.push_back(r.weights);
		}
		u.replicas = n;
		u.errors.assign(m, 0.0);
		const bool cov = m <= MaxCovariance;
		if (cov) {
			u.covariance.assign(m * m, 0.0);
		}
		for (const auto& w : all) {
			for (size_t a = 0; a < m; ++a) {
				const double da = w[a] - mean[a];
				u.errors[a] += da * da / (n - 1);
				if (cov) {
					for (size_t b = 0; b < m; ++b) {
						u.covariance[a * m + b] += da * (w[b] - mean[b]) / (n - 1);
					}
				}
			}
		}
		for (double& e : u.errors) {
			e = std::sqrt(e);
		}
		// the fractions w_j / sum w of each replica, their spread
		std::vector<double> fmean(m, 0.0);
		std::vector<std::vector<double>> fr;
		for (const auto& w : all) {
			double total = 0.0;
			for (double v : w) {
				total += v;
			}
			std::vector<double> f(m, 0.0);
			for (size_t j = 0; j < m; ++j) {
				f[j] = total > 0.0 ? w[j] / total : 0.0;
				fmean[j] += f[j] / n;
			}
			fr.push_back(f);
		}
		u.fractionerrors.assign(m, 0.0);
		for (const auto& f : fr) {
			for (size_t j = 0; j < m; ++j) {
				u.fractionerrors[j] += (f[j] - fmean[j]) * (f[j] - fmean[j]) / (n - 1);
			}
		}
		for (double& e : u.fractionerrors) {
			e = std::sqrt(e);
		}
		if (not cov) {
			spdlog::warn("{} response functions : the covariance ({} values) is not kept, only the errors", m, m * m);
		}
	}

	void WriteOutput(const Config& c, const ResponseSet& set, const UnfoldResult& u, const std::string& path) {
		std::unique_ptr<TFile> f(TFile::Open(path.c_str(), "RECREATE"));
		if (not f or f->IsZombie()) {
			throw std::runtime_error("cannot write the output " + path);
		}
		const auto& states = set.GetStates();
		const size_t m = states.size();
		const RLResult& r = u.fit;
		const Segment& seg = set.GetSegments().front();
		const size_t n = seg.edges.size() - 1;
		// the data, the background, the folded spectrum, the signed chi2
		auto data = Measured(set, "data", "the data (Range)", set.GetData());
		data->Sumw2();
		data->Write();
		if (set.HasBackground()) {
			Measured(set, "background", "the fixed background", set.GetBackground())->Write();
		}
		Measured(set, "folded", "the folded spectrum (the response functions times their weights, with the background)", r.folded)->Write();
		Measured(set, "chi2_bins", "signed chi2 per bin : sign(d - f) (d - f)^2 / f, > 0 where the data are above the fit", SignedChi2(set.GetData(), r.folded))->Write();
		// the states' axis
		std::vector<int> bin;
		std::vector<double> yedges = StateEdges(states, bin);
		const bool edges = not yedges.empty();
		auto unfolded = edges ? std::make_unique<TH1D>("unfolded", "the weights of the response functions", static_cast<int>(yedges.size()) - 1, yedges.data()) : std::make_unique<TH1D>("unfolded", "the weights of the response functions (by number, the tags as labels)", static_cast<int>(m), 0.5, m + 0.5);
		unfolded->SetDirectory(nullptr);
		auto response = edges ? std::make_unique<TH2D>("response", "the response functions as used (Range, ResponseRange, Normalize)", static_cast<int>(n), seg.edges.data(), static_cast<int>(yedges.size()) - 1, yedges.data()) : std::make_unique<TH2D>("response", "the response functions as used (Range, ResponseRange, Normalize), by number", static_cast<int>(n), seg.edges.data(), static_cast<int>(m), 0.5, m + 0.5);
		response->SetDirectory(nullptr);
		for (size_t j = 0; j < m; ++j) {
			const int b = edges ? bin[j] : static_cast<int>(j) + 1;
			unfolded->SetBinContent(b, r.weights[j]);
			unfolded->SetBinError(b, u.errors.empty() ? 0.0 : u.errors[j]);
			if (not edges) {
				unfolded->GetXaxis()->SetBinLabel(b, fmt::format("{:g}", states[j].tag).c_str());
				response->GetYaxis()->SetBinLabel(b, fmt::format("{:g}", states[j].tag).c_str());
			}
			for (size_t i = 0; i < n; ++i) {
				response->SetBinContent(static_cast<int>(i) + 1, b, states[j].r[seg.offset + i]);
			}
		}
		unfolded->Write();
		// the weights as fractions of their sum (feeding, when the weights are incident counts : Normalize false)
		double total = 0.0;
		for (double v : r.weights) {
			total += v;
		}
		std::unique_ptr<TH1D> fraction(static_cast<TH1D*>(unfolded->Clone("unfolded_fraction")));
		fraction->SetDirectory(nullptr);
		fraction->SetTitle("the weights as fractions of their sum, w_j / sum w");
		for (size_t j = 0; j < m; ++j) {
			const int b = edges ? bin[j] : static_cast<int>(j) + 1;
			fraction->SetBinContent(b, total > 0.0 ? r.weights[j] / total : 0.0);
			fraction->SetBinError(b, u.fractionerrors.empty() ? 0.0 : u.fractionerrors[j]);
		}
		fraction->Write();
		response->Write();
		// each response times its weight
		TDirectory* rd = f->mkdir("responses");
		rd->cd();
		for (size_t j = 0; j < m; ++j) {
			std::vector<double> v(set.Size(), 0.0);
			for (size_t i = states[j].first; i < states[j].last; ++i) {
				v[i] = states[j].r[i] * r.weights[j];
			}
			Measured(set, fmt::format("R_{}", states[j].index), fmt::format("response {} (tag {:g}) times its weight {:.6g}", states[j].index, states[j].tag, r.weights[j]), v)->Write();
		}
		f->cd();
		// chi2 against iteration
		{
			TGraph g(static_cast<int>(r.chi2.size()));
			g.SetName("chi2_iter");
			g.SetTitle("chi2 against iteration;iteration;chi2");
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
				auto h = std::make_unique<TH1D>(fmt::format("W_{}", states[j].index).c_str(), fmt::format("weight of response {} (tag {:g})", states[j].index, states[j].tag).c_str(), static_cast<int>(it.size()) - 1, it.data());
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
			double tag = 0.0, lo = 0.0, hi = 0.0, norm = 0.0, weight = 0.0, error = 0.0, sum = 0.0, frac = 0.0, fracerror = 0.0;
			t.Branch("index", &index, "index/I");
			t.Branch("tag", &tag, "tag/D");
			t.Branch("lo", &lo, "lo/D");
			t.Branch("hi", &hi, "hi/D");
			t.Branch("norm", &norm, "norm/D");
			t.Branch("sum", &sum, "sum/D");
			t.Branch("weight", &weight, "weight/D");
			t.Branch("error", &error, "error/D");
			t.Branch("fraction", &frac, "fraction/D");
			t.Branch("fraction_error", &fracerror, "fraction_error/D");
			for (size_t j = 0; j < m; ++j) {
				index = states[j].index;
				tag = states[j].tag;
				lo = states[j].lo;
				hi = states[j].hi;
				norm = states[j].norm;
				sum = states[j].sum;
				weight = r.weights[j];
				error = u.errors.empty() ? 0.0 : u.errors[j];
				frac = total > 0.0 ? r.weights[j] / total : 0.0;
				fracerror = u.fractionerrors.empty() ? 0.0 : u.fractionerrors[j];
				t.Fill();
			}
			t.Write();
		}
		if (not u.covariance.empty()) {
			TH2D cov("covariance", "the covariance of the weights (replicas), by number", static_cast<int>(m), 0.5, m + 0.5, static_cast<int>(m), 0.5, m + 0.5);
			cov.SetDirectory(nullptr);
			for (size_t a = 0; a < m; ++a) {
				for (size_t b = 0; b < m; ++b) {
					cov.SetBinContent(static_cast<int>(a) + 1, static_cast<int>(b) + 1, u.covariance[a * m + b]);
				}
			}
			cov.Write();
		}
		TNamed("config", c.text.c_str()).Write();
		TNamed("result", fmt::format("{} iterations, stopped by {} ; chi2 {:.8g}, ndf {} ; {} response functions, {} measured bins{}", r.iterations, r.stop, r.chi2.back(), r.ndf, m, n, u.replicas > 0 ? fmt::format(" ; errors from {} replicas", u.replicas) : std::string()).c_str()).Write();
		f->Close();
	}

	UnfoldResult RunUnfold(const Config& c) {
		if (c.output.empty()) {
			throw std::runtime_error(c.path + " : no Output in the config and no -o given");
		}
		CheckOutputs(c);
		const std::string rootfile = OutputPrefix(c.output) + ".root";
		const ResponseSet set = LoadResponses(c);
		spdlog::info("{} : {} measured bins ({} to {}), {} response functions{}{}", c.data.hist, set.Size(), set.GetSegments().front().edges.front(), set.GetSegments().front().edges.back(), set.GetStates().size(), c.normalize ? ", each scaled to a sum of 1" : "", set.HasBackground() ? ", a fixed background" : "");
		RLOptions o;
		o.maxiterations = c.maxiterations;
		o.tolerance = c.tolerance;
		o.chi2target = c.chi2target;
		o.historyevery = c.historyevery;
		auto backend = MakeBackend(set, c.compute);
		spdlog::info("the iterations run on {}", backend->Name());
		if (backend->SinglePrecision() and o.tolerance > 0.0 and o.tolerance <= 1.0e-6) {
			spdlog::warn("Iterations.Tolerance {} : on the GPU (float) changes of chi2 this small are near its rounding, the iteration it stops at may differ from the CPU's by some %, or it may only stop at Max ; 1e-5 or Chi2Target is steadier", o.tolerance);
		}
		UnfoldResult u;
		u.fit = RichardsonLucy(*backend, set, set.GetData(), o);
		const RLResult& r = u.fit;
		if (r.uncovered > 0) {
			spdlog::warn("{} bins have data but no response function and no background : they are not fitted", r.uncovered);
		}
		if (r.ndf <= 0) {
			spdlog::warn("{} response functions for {} bins : ndf {}, chi2/ndf means nothing", set.GetStates().size(), set.Size(), r.ndf);
		}
		spdlog::info("{} iterations, stopped by {} : chi2 {:.6g}{}", r.iterations, r.stop, r.chi2.back(), r.ndf > 0 ? fmt::format(", chi2/ndf {:.5g}", r.chi2.back() / r.ndf) : std::string());
		if (c.replicas > 0) {
			Replicas(*backend, set, o, c.replicas, c.seed, u);
		}
		WriteOutput(c, set, u, rootfile);
		spdlog::info("wrote {}", rootfile);
		return u;
	}
}
