#ifndef __GENVIEWER_DECAY_HPP__
#define __GENVIEWER_DECAY_HPP__

#include <map>
#include <optional>
#include <string>
#include <utility>
#include <vector>

namespace Viewer {
	/// one bin of a time spectrum : from a to b, n counts, err its error (from the plot)
	struct DecayBin {
		double a = 0.0, b = 0.0, n = 0.0, err = 0.0;
	};

	/// MODEL 1 : B + N1 decays of half-life T ; 2 : + N2 of T2 ; PD : the parent N1, T and its daughter T2 grown
	/// from it (Bateman, no daughter at the start) ; PDN : the daughter T2 from 1 - PN, the beta-n daughter T3 from PN
	struct DecaySpec {
		std::string model = "1";
		/// start values, fixed values and limits by parameter name (B N1 T N2 T2 T3 PN)
		std::map<std::string, double> start, fixed;
		std::map<std::string, std::pair<double, double>> limits;
		/// the background from the mean of a region with no decay left (fixed then)
		std::optional<std::pair<double, double>> bkgregion;
		bool minos = false;
		/// chi2 instead of the Poisson likelihood (also when the contents are not counts)
		bool chi2 = false;
	};

	struct DecayParam {
		std::string name;
		double value = 0.0, error = 0.0;
		bool fixed = false;
		std::optional<std::pair<double, double>> limit, minos;
	};

	struct DecayResult {
		bool ok = false;
		std::string error, model;
		/// the fit range, t = lo is the start of the decay (no daughter there for PD, PDN)
		double lo = 0.0, hi = 0.0, width = 1.0;
		std::vector<DecayParam> pars;
		bool poisson = true;
		double deviance = 0.0, pearson = 0.0, counts = 0.0;
		int ndf = 0, nbins = 0;
		std::vector<std::string> warnings;

		double Value(const std::string& name) const;
		/// the counts expected in a..b
		double Expected(double a, double b) const;
		/// the activity (decays per time unit) of each part at t : the components then the background per time unit
		std::vector<std::pair<std::string, double>> Parts(double t) const;
	};

	/// the parameter names of a model, in order
	std::vector<std::string> DecayNames(const std::string& model);
	DecayResult DecayFit(const std::vector<DecayBin>& bins, const DecaySpec& spec);
} // namespace Viewer

#endif
