// GenBayesBench : the time of an iteration on the CPU and the GPU at a size given on the command line (not installed,
// not in ctest) : GenBayesBench [states 4000] [cpu iterations 20] [gpu iterations 1000] [packed]
// packed : the two 2D spectra as their lower triangles (Triangle: lower), 14365 cells each instead of 28672
// GenBayesBench states 0 iterations packed batch K1,K2,... : the replicas, K at once, against one by one on the GPU
// GENBAYES_SUPPORT=1 : each level's response stops at its energy plus 4 sigma (1D, and both axes of the 2D parts),
// as real responses do ; otherwise every bin has counts (the worst case for the sparse layout)
// GENBAYES_WIDTH=w (with GENBAYES_SUPPORT) : the responses reach w of the range further (0 to 1), for a sweep of the
// share of the (state, block of 256 bins) pairs the folds' lists hold ; the counts are printed
// Storage from GENBAYES_STORAGE (auto, dense, sparse). The spectra are three segments (a TH1, two TH2 with the cells in
// the order GenBayesUnfold flattens them, MakeSegment2D), so the rows of the runs are those of a real fit
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <random>
#include <string>
#include <vector>

#include <spdlog/spdlog.h>

#include "Backend.hpp"
#include "ResponseSet.hpp"
#include "RichardsonLucy.hpp"

namespace {
	int n1default() {
		return 8192;
	}
}

int main(int argc, char* argv[]) {
	const int m = argc > 1 ? std::atoi(argv[1]) : 4000;
	const int cpuit = argc > 2 ? std::max(1, std::atoi(argv[2])) : 20;
	const int gpuit = argc > 3 ? std::atoi(argv[3]) : 1000;
	spdlog::set_level(spdlog::level::warn);
	const bool packed = argc > 4 and std::string(argv[4]) == "packed";
	// one 1D spectrum of 8192 bins and two 2D of 169 x 169 cells, flattened ; packed : only y <= x of each, 169 x 170 / 2
	// cells
	const int n1 = n1default(), side = 169;
	const int n2 = packed ? side * (side + 1) / 2 : side * side;
	const int n = n1 + 2 * n2;
	const bool support = std::getenv("GENBAYES_SUPPORT") != nullptr;
	const double width = std::getenv("GENBAYES_WIDTH") != nullptr ? std::atof(std::getenv("GENBAYES_WIDTH")) : 0.0;
	Bayesian::ResponseSet set;
	std::vector<double> edges1, edges2;
	for (int i = 0; i <= n1; ++i) {
		edges1.push_back(i);
	}
	for (int i = 0; i <= side; ++i) {
		edges2.push_back(i);
	}
	const Bayesian::Segment seg1 = Bayesian::MakeSegment1D("total", edges1);
	const Bayesian::Segment seg2 = Bayesian::MakeSegment2D("2d", edges2, edges2, packed);
	if (static_cast<int>(seg2.Size()) != n2) {
		std::cerr << "the 2D segment has " << seg2.Size() << " cells, not " << n2 << std::endl;
		return EXIT_FAILURE;
	}
	std::mt19937_64 rng(1);
	std::vector<double> truth(m, 0.0);
	for (int j = 0; j < m; j += 97) {
		truth[j] = 1.0e5;
	}
	std::vector<Bayesian::State> states(m);
	std::vector<std::vector<double>> rows;
	std::vector<double> mu(n, 1.0);
	for (int j = 0; j < m; ++j) {
		auto& s = states[j];
		s.index = j + 1;
		s.tag = j;
		std::vector<double> r(n, 0.0);
		const double e = (j + 0.5) / m;
		// the detector's resolution : sigma 0.003 of the range at the top, growing as the root of the energy
		const double sigma = 0.003 * std::sqrt(std::max(e, 0.01));
		const double top = e + 4.0 * sigma + width;
		for (int i = 0; i < n1; ++i) {
			const double x = (i + 0.5) / n1;
			if (support and x > top) {
				continue;
			}
			r[i] = (x < e ? 0.3 : 0.0) / n1 + 0.6 * std::exp(-0.5 * std::pow((x - e) / sigma, 2)) / (sigma * n1 * 2.5066);
		}
		// the 2D parts : cells (x, y) as GenBayesUnfold flattens them (rows of y, x fastest ; packed y <= x) ; with
		// support only x, y below top
		for (int part = 0; part < 2; ++part) {
			const int off = n1 + part * n2;
			for (int c = 0; c < n2; ++c) {
				if (support) {
					const auto [a, b] = seg2.cells[static_cast<size_t>(c)];
					if ((a + 0.5) / side > top or (b + 0.5) / side > top) {
						continue;
					}
				}
				r[off + c] = 1.0e-6 * (1.0 + std::sin(0.001 * c * (j + 1) + part));
			}
		}
		for (int i = 0; i < n; ++i) {
			mu[i] += truth[j] * r[i];
		}
		rows.push_back(std::move(r));
	}
	std::vector<double> data(n);
	for (int i = 0; i < n; ++i) {
		std::poisson_distribution<long long> p(mu[i]);
		data[i] = static_cast<double>(p(rng));
	}
	set.AddSegment(seg1, std::vector<double>(data.begin(), data.begin() + n1), {});
	set.AddSegment(seg2, std::vector<double>(data.begin() + n1, data.begin() + n1 + n2), {});
	set.AddSegment(seg2, std::vector<double>(data.begin() + n1 + n2, data.end()), {});
	for (int j = 0; j < m; ++j) {
		set.AddState(std::move(states[j]), rows[j]);
		std::vector<double>().swap(rows[j]);
	}
	std::cout << set.Rows() << " rows : " << 100.0 * Bayesian::EmptyFraction(set) << " % of the values outside the runs" << std::endl;
	{
		// what the folds' lists hold : the (state, block) pairs, the bins they visit, those in runs (R read) and not 0
		const size_t fb = 256, blocks = (static_cast<size_t>(n) + fb - 1) / fb;
		size_t pairs = 0, visited = 0, inruns = 0, nonzero = 0;
		for (const auto& st : set.GetStates()) {
			std::vector<char> hit(blocks, 0);
			for (const auto& run : st.r.Runs()) {
				for (size_t b = run.lo / fb; b <= (run.hi - 1) / fb; ++b) {
					hit[b] = 1;
				}
			}
			for (size_t b = 0; b < blocks; ++b) {
				if (hit[b] != 0) {
					++pairs;
					visited += std::min(fb, static_cast<size_t>(n) - b * fb);
				}
			}
			inruns += st.r.Stored();
			st.r.Each([&](size_t, double v) { nonzero += v != 0.0 ? 1 : 0; });
		}
		std::cout << "lists : " << pairs << " pairs of " << blocks * set.GetStates().size() << " (" << 100.0 * static_cast<double>(pairs) / static_cast<double>(blocks * set.GetStates().size()) << " %), " << visited << " bins visited, " << inruns << " in runs, " << nonzero << " not 0" << std::endl;
	}
	std::cout << m << " states x " << n << " bins (" << static_cast<double>(m) * n * 4 / 1048576.0 << " MB as float)" << std::endl;
	auto run = [&](Bayesian::RLBackend& b, int iterations, const char* what) {
		Bayesian::RLOptions o;
		o.maxiterations = iterations;
		o.tolerance = 0.0;
		o.historyevery = -1;
		const auto t0 = std::chrono::steady_clock::now();
		const auto r = Bayesian::RichardsonLucy(b, set, set.GetData(), o);
		const double s = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
		std::cout << what << " : " << iterations << " iterations in " << s << " s, " << 1000.0 * s / iterations << " ms per iteration (with the setup), chi2 " << r.chi2.back() << std::endl;
		return r;
	};
	Bayesian::CpuBackend cpu(set);
	const auto rc = run(cpu, cpuit, "CPU");
	auto t0 = std::chrono::steady_clock::now();
	Bayesian::ComputeOptions co;
	co.device = "gpu";
	if (const char* st = std::getenv("GENBAYES_STORAGE")) {
		co.storage = st;
	}
	auto gpu = Bayesian::MakeBackend(set, co);
	std::cout << "GPU setup (upload) " << std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count() << " s" << std::endl;
	const auto rg = run(*gpu, cpuit, "GPU");
	double worst = 0.0;
	for (int j = 0; j < m; ++j) {
		if (truth[j] > 0.0) {
			worst = std::max(worst, std::fabs(rg.weights[j] - rc.weights[j]) / rc.weights[j]);
		}
	}
	std::cout << "after " << cpuit << " iterations the GPU weights are within " << worst << " of the CPU's" << std::endl;
	if (argc > 6 and std::string(argv[5]) == "batch") {
		// the replicas : one by one, then K at once, gpuit iterations each (Tolerance 0)
		std::vector<int> ks;
		for (std::string s = argv[6]; not s.empty();) {
			const size_t c = s.find(',');
			ks.push_back(std::atoi(s.substr(0, c).c_str()));
			s = c == std::string::npos ? "" : s.substr(c + 1);
		}
		Bayesian::RLOptions o;
		o.maxiterations = gpuit;
		o.tolerance = 0.0;
		o.historyevery = -1;
		auto copy = [&]() {
			std::vector<double> d = set.GetData();
			for (double& v : d) {
				if (v > 0.0) {
					std::poisson_distribution<long long> p(v);
					v = static_cast<double>(p(rng));
				}
			}
			return d;
		};
		const int single = 2;
		auto t1 = std::chrono::steady_clock::now();
		for (int k = 0; k < single; ++k) {
			Bayesian::RichardsonLucy(*gpu, set, copy(), o);
		}
		const double one = std::chrono::duration<double>(std::chrono::steady_clock::now() - t1).count() / single;
		std::cout << "one by one : " << 1000.0 * one / gpuit << " ms per iteration per replica" << std::endl;
		for (int k : ks) {
			auto* b = Bayesian::MakeBatch(*gpu, k);
			if (b == nullptr) {
				std::cout << "K " << k << " : no batch" << std::endl;
				continue;
			}
			std::vector<std::vector<double>> datas;
			for (int q = 0; q < k; ++q) {
				datas.push_back(copy());
				b->SetBatchBackground(q, set.GetBackground());
			}
			auto t2 = std::chrono::steady_clock::now();
			const auto rs = Bayesian::RichardsonLucyBatch(*b, set, datas, o);
			const double s = std::chrono::duration<double>(std::chrono::steady_clock::now() - t2).count();
			std::cout << "K " << k << " : " << 1000.0 * s / gpuit << " ms per iteration for all " << k << ", " << 1000.0 * s / gpuit / k << " per replica : " << one * k / s << " x one by one" << std::endl;
		}
	} else {
		run(*gpu, gpuit, "GPU");
	}
	return EXIT_SUCCESS;
}
