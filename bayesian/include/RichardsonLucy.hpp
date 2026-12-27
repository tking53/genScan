#ifndef __RICHARDSON_LUCY_HPP__
#define __RICHARDSON_LUCY_HPP__

#include <optional>
#include <string>
#include <vector>

namespace Bayesian {
	class RLBatch;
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
		/// the statistic of the fit, its tolerance and target : the Poisson deviance (Iterations.Chi2: deviance) or
		/// Pearson's chi2 (false, the default)
		bool deviance;
		/// the start, one weight per state (empty : the flat start) : scaled so the folded sum is the flat start's,
		/// the free background scales keep their own start ; every weight must be above 0 (a 0 stays 0). The replicas
		/// of RunUnfold start flat.
		std::vector<double> start;
	};

	struct RLResult {
		/// the weights, the folded spectrum (with the background)
		std::vector<double> weights;
		std::vector<double> folded;
		/// the weights it started from (flat, or the given start scaled)
		std::vector<double> start;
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
	/// the fit of these weights on the host (in double), the fixed background included
	std::vector<double> HostFold(const ResponseSet& set, const std::vector<double>& w);
	/// a bin with data the fit reaches only by tails : f below TailBelow of its counts at the start
	constexpr double TailBelow = 1.0e-9;
	struct TailBin {
		size_t i;
		double d, f;
	};
	/// the bins with d > 0 and 0 < f < below x d, the largest d / f first
	std::vector<TailBin> TailBins(const std::vector<double>& data, const std::vector<double>& fold, double below);
	/// where a cell of the measured vector is : its spectrum and bin centres
	std::string BinWhere(const ResponseSet& set, size_t i);
	/// "N bins (P % of the counts) : the first five, where and how much"
	std::string TailText(const ResponseSet& set, const std::vector<TailBin>& t, const std::vector<double>& data);
	/// each bin's Poisson deviance (DevianceTerm), signed as d - f, 0 where f is 0
	std::vector<double> SignedDeviance(const std::vector<double>& data, const std::vector<double>& folded);
	/// what the start of a fit needs from the set alone (not the data) : the bins covered, the sums
	struct StartCoverage {
		std::vector<bool> covered;
		double total = 0.0, scaled = 0.0, sumb = 0.0;
		int fitted = 0;
	};
	StartCoverage Coverage(const ResponseSet& set);
	/// the start of a fit : the flat weights (the free scales at their Start), ndf and the bins nothing covers
	void StartWeights(const ResponseSet& set, const StartCoverage& c, const std::vector<double>& data, RLResult& r);
	void StartWeights(const ResponseSet& set, const std::vector<double>& data, RLResult& r);
	/// up to K fits of other data (the replicas) together on a batch, each with the start, stop rules and ndf of
	/// RichardsonLucy alone (no history, no log) ; a fit that has stopped keeps its weights while the others go on.
	/// starts : one start per fit as RLOptions::start (empty : every fit flat ; o.start is not used here)
	std::vector<RLResult> RichardsonLucyBatch(RLBatch& batch, const ResponseSet& set, const std::vector<std::vector<double>>& datas, const RLOptions& o, const std::vector<std::vector<double>>& starts = {});
	/// chi2 of each segment of the set (Pearson, over the cells with f > 0)
	std::vector<double> SegmentChi2(const ResponseSet& set, const std::vector<double>& data, const std::vector<double>& folded, bool deviance = false);
}

#endif
