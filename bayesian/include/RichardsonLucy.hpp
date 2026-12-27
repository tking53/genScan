#ifndef __RICHARDSON_LUCY_HPP__
#define __RICHARDSON_LUCY_HPP__

#include <optional>
#include <string>
#include <vector>

namespace Bayesian {
	class ResponseSet;
	class RLBackend;

	struct RLOptions {
		RLOptions();

		int maxiterations;
		/// stop when chi2 changes by less than this (relative), 0 never
		double tolerance;
		/// stop when chi2/ndf reaches this
		std::optional<double> chi2target;
		/// keep the weights every this many iterations, 0 : automatic (about 2 million values at most), -1 : none
		int historyevery;
	};

	struct RLResult {
		/// the weights, the folded spectrum (with the background)
		std::vector<double> weights;
		std::vector<double> folded;
		/// chi2 (Pearson, (d - f)^2 / f over the bins with f > 0) after each iteration, [0] at the start
		std::vector<double> chi2;
		/// the iterations the weights were kept at, and the weights then
		std::vector<int> historyiterations;
		std::vector<std::vector<double>> history;
		/// the chi2 of each segment (spectrum) at the iterations the weights were kept at
		std::vector<std::vector<double>> historysegmentchi2;
		int historyevery = 1;
		int iterations = 0;
		/// why it stopped : "the maximum of iterations", "the tolerance", "the chi2 target"
		std::string stop;
		int ndf = 0;
		/// bins with data but no response and no background : left out of the fit
		int uncovered = 0;
	};

	/// Richardson-Lucy from a flat start (scaled so that the folded sum is the data's) :
	/// w_j <- w_j / sum_i R_ij * sum_i R_ij d_i / f_i,  f = R w + background ; the iterations run on the backend, the
	/// stop rules, the history and the log stay here
	RLResult RichardsonLucy(RLBackend& backend, const ResponseSet& set, const std::vector<double>& data, const RLOptions& o);
	/// the same on the CPU
	RLResult RichardsonLucy(const ResponseSet& set, const std::vector<double>& data, const RLOptions& o);

	/// the signed chi2 of each bin : sign(d - f) (d - f)^2 / f, positive where the data are above the fit, 0 where f is 0
	std::vector<double> SignedChi2(const std::vector<double>& data, const std::vector<double>& folded);
	/// chi2 of each segment of the set (Pearson, over the cells with f > 0)
	std::vector<double> SegmentChi2(const ResponseSet& set, const std::vector<double>& data, const std::vector<double>& folded);
}

#endif
