#ifndef __BAYES_UNFOLD_HPP__
#define __BAYES_UNFOLD_HPP__

#include <string>
#include <vector>

#include "BayesConfig.hpp"
#include "ResponseSet.hpp"
#include "RichardsonLucy.hpp"

namespace Bayesian {
	/// what is reported from a set of weights : the fractions, the incident counts (w norm N), the feeding (incident /
	/// sum), and the same summed per feeding level
	struct Derived {
		std::vector<double> fraction, incident, feeding;
		std::vector<double> levelincident, levelfeeding;
	};

	/// the feeding levels of the states (sorted) and the level of each state
	struct Levels {
		std::vector<double> energies;
		std::vector<int> cascades;
		std::vector<size_t> of;
	};

	Levels FindLevels(const ResponseSet& set);
	Derived Derive(const ResponseSet& set, const Levels& levels, const std::vector<double>& w);

	/// a whole run : the fit, the errors from the replicas, the output file
	struct UnfoldResult {
		RLResult fit;
		Levels levels;
		Derived values;
		/// the spread over the replicas (empty without) of the weights and of each derived value ; the covariance of the
		/// weights (m x m, row major, up to 2000 states)
		std::vector<double> errors, covariance;
		Derived errorsof;
		std::vector<std::vector<double>> replicaweights;
		int replicas = 0;
		/// the chi2 of each spectrum at the end
		std::vector<double> segmentchi2;
		/// per spectrum : the data counts above the diagonal left out (Triangle)
		std::vector<double> excludeddata;
	};

	/// the weights of N Poisson copies of the data, each unfolded as the data were (on the same backend), and their spread
	void Replicas(RLBackend& backend, const ResponseSet& set, const RLOptions& o, int n, unsigned int seed, UnfoldResult& u);
	/// writes the output ROOT file (see the README for what is in it)
	void WriteOutput(const Config& c, const ResponseSet& set, const UnfoldResult& u, const std::string& path);
	/// loads, unfolds and writes prefix.root (the config's Output) ; throws with a message on any problem
	UnfoldResult RunUnfold(const Config& c);
}

#endif
