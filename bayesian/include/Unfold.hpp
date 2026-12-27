#ifndef __BAYES_UNFOLD_HPP__
#define __BAYES_UNFOLD_HPP__

#include <string>
#include <vector>

#include "BayesConfig.hpp"
#include "ResponseSet.hpp"
#include "RichardsonLucy.hpp"

namespace Bayesian {
	/// a whole run : the fit, the errors from the replicas, the output file
	struct UnfoldResult {
		RLResult fit;
		/// the spread of the weights over the replicas (empty without), their covariance (m x m, row major)
		std::vector<double> errors;
		std::vector<double> covariance;
		/// the spread over the replicas of each fraction w_j / sum w (each replica's fractions from its own weights)
		std::vector<double> fractionerrors;
		int replicas = 0;
	};

	/// the weights' spread over N Poisson copies of the data, each unfolded as the data were (on the same backend)
	void Replicas(RLBackend& backend, const ResponseSet& set, const RLOptions& o, int n, unsigned int seed, UnfoldResult& u);
	/// writes the output ROOT file (see the README for what is in it)
	void WriteOutput(const Config& c, const ResponseSet& set, const UnfoldResult& u, const std::string& path);
	/// loads, unfolds and writes prefix.root (the config's Output) ; throws with a message on any problem
	UnfoldResult RunUnfold(const Config& c);
}

#endif
