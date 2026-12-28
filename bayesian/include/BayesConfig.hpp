#ifndef __BAYES_CONFIG_HPP__
#define __BAYES_CONFIG_HPP__

#include <map>
#include <optional>
#include <string>
#include <utility>
#include <vector>

#include "Backend.hpp"

namespace Bayesian {
	/// a histogram in a ROOT file
	struct HistRef {
		std::string file;
		std::string hist;
	};

	/// how the response functions are given
	enum class ResponseMode {
		/// a TH2, each y bin one response function (its x distribution), tagged by the y bin (one 1D spectrum only)
		Matrix2D,
		/// a list of histograms, each one response function (one per spectrum), tagged by the value given
		List,
		/// one ROOT file per cascade (a glob), named NUCLEUS_E1L_E2L_..._0L, a histogram per spectrum in each
		Files
	};

	/// one background component of a spectrum : fixed (times a factor) or with a free scale
	struct BackgroundConfig {
		BackgroundConfig();

		HistRef ref;
		/// Scale: free
		bool free;
		/// Scale: a number (1 without Scale) ; a fixed component is factor x its histogram
		double factor;
		/// the free scale's start (1 without)
		std::optional<double> start;
		/// the free scale it shares with the components of the same Group ; its own (<spectrum>_bg<N>) without
		std::string group;
		/// Prior: {Mean, Sigma} : a gaussian constraint on the free scale
		std::optional<std::pair<double, double>> prior;
		/// the replicas Poisson-sample its histogram (counts) too
		bool resample;
	};

	/// one measured spectrum : a TH1 or a TH2, its cut, its backgrounds
	struct SpectrumConfig {
		SpectrumConfig();

		/// how the spectrum is called in the config and the output (its Hist by default)
		std::string name;
		HistRef data;
		/// the bins used, by bin centre : x, and y for a TH2 ; all without
		std::optional<std::pair<double, double>> xrange, yrange;
		std::vector<BackgroundConfig> backgrounds;
		/// a TH2 whose cells above the diagonal (y > x, by bin centre) are 0 : only y <= x is used
		bool triangle;
		/// the name of this spectrum's histogram in the response files (Files, Matrix2D) : the data's Hist by default
		std::string responsehist;
	};

	/// one response function of a List : one histogram, or one per spectrum
	struct ListEntry {
		HistRef ref;
		/// spectrum name to histogram, for several spectra
		std::map<std::string, std::string> hists;
		std::optional<double> tag;
		std::string name;
	};

	/// the number of events simulated for each response function : by name, a default, or an object in each file
	struct SimulatedConfig {
		bool given = false;
		double fallback = 0.0;
		std::map<std::string, double> byname;
		/// a TParameter (or a TTree, its entries) of this name in each response file
		std::string object;
	};

	/// the settings of a run, from the yaml config
	struct Config {
		Config();

		std::vector<SpectrumConfig> spectra;
		ResponseMode mode;
		/// Matrix2D : the matrix
		HistRef matrix;
		/// Matrix2D with States: x : the states along the TH2's x axis, the measured energy along y
		bool statesx;
		/// List : the response functions
		std::vector<ListEntry> list;
		/// Files : the glob of the cascade files
		std::string files;
		/// the response functions used, by their level (Files) or tag
		std::optional<std::pair<double, double>> responserange;
		/// each response function scaled by one factor so that its histogram of NormalizeOn sums to 1 (before the cuts)
		bool normalize;
		std::string normalizeon;
		SimulatedConfig simulated;
		int maxiterations;
		/// stop when chi2 changes by less than this (relative) from one iteration to the next, 0 never
		double tolerance;
		/// stop when chi2/ndf reaches this, unset never
		std::optional<double> chi2target;
		/// Iterations.Chi2 : the fit's statistic, deviance (the Poisson deviance) or pearson (the default)
		bool deviance = false;
		/// Poisson replicas of the data for the errors of the weights, 0 none
		int replicas;
		/// the replicas fitted at once on a GPU (Errors.Batch, 64 by default, a multiple of 4 ; 1 one by one) ; the CPU fits one by one
		int batch;
		unsigned int seed;
		/// Errors.StartSpread : each replica starts from the flat start times a random factor per state, exp of a
		/// gaussian of width ln StartSpread ; 1 (the default) : every replica starts flat
		double startspread;
		/// Errors.Tree : the tree replicas (every replica's values) in the output, on by default
		bool replicatree;
		/// Sums : windows in level energy whose feedings are summed (Width, Edges or an FWHM table times Factor)
		struct SumsConfig {
			bool given = false;
			double width = 0.0;
			std::vector<double> edges;
			/// (energy, FWHM) in keV, linear between, constant beyond
			std::vector<std::pair<double, double>> fwhm;
			double factor = 1.0;
		} sums;
		/// Levels : the known discrete levels (Discrete, a list or a text file, keV) are fitted as themselves and the
		/// other states below Continuum.From dropped ; the states from From up are summed into pseudo-levels of the
		/// windows Width, Edges or FWHM x Factor (as Sums), their levels in a fixed ratio : equal incident counts
		/// (Density flat) or e^(E / Temperature) ; a level's cascades share its part equally
		struct LevelsConfig {
			bool given = false;
			std::vector<double> discrete;
			/// Discrete: {File} : read when the config is parsed
			std::string discretefile;
			bool continuum = false;
			double from = 0.0;
			SumsConfig windows;
			/// 0 : flat
			double temperature = 0.0;
		} levels;
		/// Prior : {File, Hist} a TH1 of the feeding per level (any units) the fit and the replicas start from, its
		/// shape only ; levels where it is 0, negative or off its axis start at Floor times its mean (0 : refused)
		struct PriorConfig {
			bool given = false;
			HistRef ref;
			double floor = 1.0e-3;
		} prior;
		/// the weights are kept every this many iterations, 0 : every one up to about 2 million values, thinned past it
		int historyevery;
		/// responses/ (each response times its weight) in the output, and response/ for any size
		bool writeresponses;
		/// where the iterations run (Compute: {Device, Platform, Index})
		ComputeOptions compute;
		/// the prefix of the output : prefix.root and prefix.log (a .root given is taken off)
		std::string output;
		/// Output.Originals : each data spectrum and background histogram as read, whole, in original/ and
		/// original_background/ (on by default)
		bool originals = true;
		/// the command line GenBayesUnfold was started with, for info/command (empty : not written)
		std::string command;
		/// the Data files and histograms -f/--file and -H/--histogram replaced : the spectrum, what ("file" or
		/// "histogram"), that of the config, that read instead
		struct DataOverride {
			std::string spectrum, what, from, to;
		};
		std::vector<DataOverride> dataoverrides;
		/// the config as it was read
		std::string text;
		std::string path;
	};

	/// reads a config ; a missing or wrong key throws naming it and the file, a key not known is a warning
	Config LoadConfig(const std::string& path);
	/// the same from yaml text (path only names it in the messages)
	Config ParseConfig(const std::string& text, const std::string& path);
	/// the prefix of an output name : run7.root and run7 both give run7
	std::string OutputPrefix(const std::string& name);
	/// the files of a glob (* and ? in the file name, not in the directories), sorted ; a name without them as it is
	std::vector<std::string> ExpandGlob(const std::string& pattern);
	/// throws when prefix.root or prefix.log is one of the inputs (the data, a response, a background, the config),
	/// as the same file on disk (links and ./ included), before anything is written
	void CheckOutputs(const Config& c);
	/// -f/--file : each given as file (the Data file of every spectrum not named, which must all share one file) or
	/// spectrum=file (that spectrum's) ; -H/--histogram the same for the Data Hist, a bare one only for a single
	/// spectrum not named. The Names, ResponseHists, Ranges and Backgrounds stay as the config gives them. Throws on a
	/// spectrum not known, a spectrum given twice, two bare values, a bare file over spectra of different files, a
	/// bare histogram over several spectra, or a file that does not exist ; the replacements are logged and kept in
	/// c.dataoverrides
	void OverrideData(Config& c, const std::vector<std::string>& files, const std::vector<std::string>& hists = {});
	/// the windows of s (Width, FWHM x Factor ; Edges as given) from first to past top
	std::vector<double> WindowEdges(const Config::SumsConfig& s, double first, double top);
	/// the energies of a text file : numbers separated by blanks, commas or new lines, # to the end of a line a comment
	std::vector<double> ReadEnergies(const std::string& file);
}

#endif
