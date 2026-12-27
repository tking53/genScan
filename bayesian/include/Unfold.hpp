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
		/// the weights (fit.weights) and their errors hold the response functions, then the free background scales
		/// (set.Responses() on) ; the spread over the replicas (empty without) of the weights and of each derived value ;
		/// the covariance of all the weights (row major, up to 2000)
		std::vector<double> errors, covariance;
		Derived errorsof;
		std::vector<std::vector<double>> replicaweights;
		/// the iterations each replica took
		std::vector<int> replicaiterations;
		int replicas = 0;
		/// Errors.StartSpread the replicas started with (1 : flat)
		double startspread = 1.0;
		/// the chi2 of each spectrum at the end
		std::vector<double> segmentchi2;
		/// per spectrum : the data counts above the diagonal left out (Triangle)
		std::vector<double> excludeddata;
		/// the priors' share of chi2, sum ((s - mean) / sigma)^2 ; each free scale's strongest correlation (replicas)
		double priorchi2 = 0.0;
		std::vector<double> scalecorrelation;
		/// the warnings about counts a float cannot hold (bins above 2^24 on the GPU, or rounded in a TH1F / TH2F file),
		/// also written as float_bins
		std::vector<std::string> floatwarnings;
	};

	/// the weights of N Poisson copies of the data (and of the background histograms with Resample), each unfolded as the
	/// data were (on the same backend), and their spread
	/// on a GPU backend batch (2 or more) replicas at once share each read of the matrix, the same copies
	void Replicas(RLBackend& backend, const ResponseSet& set, const RLOptions& o, int n, unsigned int seed, UnfoldResult& u, int batch = 1, double spread = 1.0);
	/// writes the output ROOT file (see the README for what is in it)
	void WriteOutput(const Config& c, const ResponseSet& set, const UnfoldResult& u, const std::string& path);
	/// loads, unfolds and writes prefix.root (the config's Output) ; throws with a message on any problem
	UnfoldResult RunUnfold(const Config& c);
}

#endif
