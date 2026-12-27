// GenBayesBench : the time of an iteration on the CPU and the GPU at a size given on the command line (not installed,
// not in ctest) : GenBayesBench [states 4000] [cpu iterations 20] [gpu iterations 1000] [packed]
// packed : the two 2D spectra as their lower triangles (Triangle: lower), 14365 cells each instead of 28672
// GenBayesBench states 0 iterations packed batch K1,K2,... : the replicas, K at once, against one by one on the GPU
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
	// one 1D spectrum of 8192 bins and two 2D of 28672 cells (about 169 x 169), flattened ; packed : only y <= x of
	// each, 169 x 170 / 2 cells
	const int n1 = n1default(), side = 169;
	const int n2 = packed ? side * (side + 1) / 2 : 28672;
	const int n = n1 + 2 * n2;
	Bayesian::ResponseSet set;
	std::vector<double> edges;
	for (int i = 0; i <= n; ++i) {
		edges.push_back(i);
	}
	Bayesian::Segment seg = Bayesian::MakeSegment1D("bench", edges);
	std::mt19937_64 rng(1);
	std::vector<double> truth(m, 0.0);
	for (int j = 0; j < m; j += 97) {
		truth[j] = 1.0e5;
	}
	std::vector<Bayesian::State> states(m);
	std::vector<double> mu(n, 1.0);
	for (int j = 0; j < m; ++j) {
		auto& s = states[j];
		s.index = j + 1;
		s.tag = j;
		s.r.assign(n, 0.0);
		const double e = (j + 0.5) / m;
		for (int i = 0; i < n1; ++i) {
			const double x = (i + 0.5) / n1;
			s.r[i] = (x < e ? 0.3 : 0.0) / n1 + 0.6 * std::exp(-0.5 * std::pow((x - e) / 0.003, 2)) / (0.003 * n1 * 2.5066);
		}
		// the 2D parts : cells (a, b) with b <= a, the response spread over all of them (dense : the worst case)
		for (int part = 0; part < 2; ++part) {
			const int off = n1 + part * n2;
			for (int c = 0; c < n2; ++c) {
				s.r[off + c] = 1.0e-6 * (1.0 + std::sin(0.001 * c * (j + 1) + part));
			}
		}
		for (int i = 0; i < n; ++i) {
			mu[i] += truth[j] * s.r[i];
		}
	}
	std::vector<double> data(n);
	for (int i = 0; i < n; ++i) {
		std::poisson_distribution<long long> p(mu[i]);
		data[i] = static_cast<double>(p(rng));
	}
	set.AddSegment(seg, data, {});
	for (auto& s : states) {
		set.AddState(std::move(s));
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
