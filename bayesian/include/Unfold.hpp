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

	/// one window of Sums : the levels from lo up to hi (not included) summed
	struct WindowSum {
		double lo = 0.0, hi = 0.0;
		int levels = 0;
		double incident = 0.0, feeding = 0.0, fraction = 0.0;
		double incidenterror = 0.0, feedingerror = 0.0, fractionerror = 0.0;
	};

	/// the edges of the Sums windows to cover the levels up to top : Width from 0 (or the lowest level below 0), Edges
	/// as given, FWHM from 0 with each window Factor x the FWHM at its middle (one correction step)
	std::vector<double> SumEdges(const Config::SumsConfig& s, double low, double top);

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
		/// the chi2 each replica stopped at
		std::vector<double> replicachi2;
		/// with StartSpread : each replica's start factor per state (all states ; the free scales' unused), empty without
		std::vector<std::vector<double>> replicastarts;
		int replicas = 0;
		/// Errors.StartSpread the replicas started with (1 : flat)
		double startspread = 1.0;
		/// the fit's statistic of each spectrum at the end (Pearson's chi2, or the deviance with Iterations.Chi2)
		std::vector<double> segmentchi2;
		/// the statistic the fit used (the Poisson deviance, or Pearson's chi2), and both at the end in double
		bool deviance = false;
		double pearsonchi2 = 0.0, poissondeviance = 0.0;
		/// Prior : the levels raised to its floor
		size_t priorfloored = 0;
		/// the bins the fit's start reaches only by tails (below TailBelow of their counts), empty when none
		std::string tailwarning;
		/// per spectrum : the data counts above the diagonal left out (Triangle)
		std::vector<double> excludeddata;
		/// the priors' share of chi2, sum ((s - mean) / sigma)^2 ; each free scale's strongest correlation (replicas)
		double priorchi2 = 0.0;
		std::vector<double> scalecorrelation;
		/// the warnings about counts a float cannot hold (bins above 2^24 on the GPU, or rounded in a TH1F / TH2F file),
		/// also written as float_bins
		std::vector<std::string> floatwarnings;
		/// Sums : its edges and the windows with levels in them ; the neighbouring levels in different windows the
		/// replicas anticorrelate below -0.5
		std::vector<double> sumedges;
		std::vector<WindowSum> sums;
		/// the window of each response function (sumedges.size() - 1 : none)
		std::vector<size_t> sumof;
		std::vector<std::string> sumwarnings;
	};

	/// the weights of N Poisson copies of the data (and of the background histograms with Resample), each unfolded as the
	/// data were (on the same backend), and their spread
	/// on a GPU backend batch (2 or more) replicas at once share each read of the matrix, the same copies
	void Replicas(RLBackend& backend, const ResponseSet& set, const RLOptions& o, int n, unsigned int seed, UnfoldResult& u, int batch = 1, double spread = 1.0);
	/// the start factors of Errors.StartSpread : per replica (in order) one per state, exp of a gaussian of width
	/// ln spread, from their own generator of the seed ; empty for spread 1
	std::vector<std::vector<double>> StartFactors(unsigned int seed, double spread, int replicas, size_t states);
	/// the start from Prior : each level's value (the bin of its energy) shared equally by its cascades, divided by
	/// norm x simulated (incident = weight x norm x simulated), so a feeding gives weights ; levels at 0, below or off
	/// the axis raised to Floor times the mean of the others (Floor 0 : refused) ; the free scales 1 (their Start kept)
	struct PriorStart {
		std::vector<double> weights;
		/// the levels raised to the floor (named : up to 5), and of them those off the prior's axis
		size_t floored = 0, outside = 0;
		std::vector<std::string> named;
		double floor = 0.0;
	};
	PriorStart PriorWeights(const Config& c, const ResponseSet& set, const Levels& levels);
	/// the result's words on Levels (empty without it)
	std::string LevelsText(const Config& c, const ResponseSet& set);
	/// writes the output ROOT file (see the README for what is in it)
	void WriteOutput(const Config& c, const ResponseSet& set, const UnfoldResult& u, const std::string& path);
	/// loads, unfolds and writes prefix.root (the config's Output) ; throws with a message on any problem
	UnfoldResult RunUnfold(const Config& c);
}

#endif
