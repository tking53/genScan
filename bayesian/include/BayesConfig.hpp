#ifndef __BAYES_CONFIG_HPP__
#define __BAYES_CONFIG_HPP__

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
		/// a TH2, each y bin one response function (its x distribution), tagged by the y bin
		Matrix2D,
		/// a list of TH1, each one response function, tagged by the value given (or its place in the list)
		List
	};

	/// one response function of a List
	struct ListEntry {
		HistRef ref;
		std::optional<double> tag;
	};

	/// the settings of a run, from the yaml config
	struct Config {
		Config();

		HistRef data;
		ResponseMode mode;
		/// Matrix2D : the matrix
		HistRef matrix;
		/// List : the response functions
		std::vector<ListEntry> list;
		/// the measured (x) bins used, by bin centre ; all without
		std::optional<std::pair<double, double>> range;
		/// the response functions used, by their tag (the y bin centre for Matrix2D) ; all without
		std::optional<std::pair<double, double>> responserange;
		/// each response function scaled to a sum of 1 over the whole response (before the cut)
		bool normalize;
		int maxiterations;
		/// stop when chi2 changes by less than this (relative) from one iteration to the next, 0 never
		double tolerance;
		/// stop when chi2/ndf reaches this, unset never
		std::optional<double> chi2target;
		/// a fixed background added to the folded spectrum
		std::optional<HistRef> background;
		/// Poisson replicas of the data for the errors of the weights, 0 none
		int replicas;
		unsigned int seed;
		/// the weights are kept every this many iterations, 0 : every one up to about 2 million values, thinned past it
		int historyevery;
		/// where the iterations run (Compute: {Device, Platform, Index})
		ComputeOptions compute;
		/// the prefix of the output : prefix.root and prefix.log (a .root given is taken off)
		std::string output;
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
	/// throws when prefix.root or prefix.log is one of the inputs (the data, a response, the background, the config),
	/// as the same file on disk (links and ./ included), before anything is written
	void CheckOutputs(const Config& c);
}

#endif
