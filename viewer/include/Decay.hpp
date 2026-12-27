#ifndef __GENVIEWER_DECAY_HPP__
#define __GENVIEWER_DECAY_HPP__

#include <map>
#include <optional>
#include <string>
#include <utility>
#include <vector>

namespace Viewer {
	/// one bin of a time spectrum : from a to b, n counts, err its error (from the plot), extra a known part of the
	/// counts added to the model ; DGATE's BG windows : bgn counts (bgerr their error), bgscale the ratio of the widths,
	/// the gate then has bgscale beta more, beta the true counts of the BG windows (fitted with them, profiled)
	struct DecayBin {
		double a = 0.0, b = 0.0, n = 0.0, err = 0.0, extra = 0.0;
		double bgn = 0.0, bgerr = 0.0, bgscale = 0.0;
	};

	/// the beta that maximises Pois(n | a + s beta) Pois(m | beta) : the positive root of
	/// (s+1) s beta^2 + ((s+1) a - s (n + m)) beta - m a = 0 (as Barlow and Beeston for a template of few counts)
	double DecayBgProfile(double a, double n, double m, double s);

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
		/// the bins with a known or fitted extra part (DGATE BG windows : bgscale times the fitted beta), empty without
		std::vector<DecayBin> extra;

		double Value(const std::string& name) const;
		/// the counts expected in a..b
		double Expected(double a, double b) const;
		/// the activity (decays per time unit) of each part at t : the components then the background per time unit
		std::vector<std::pair<std::string, double>> Parts(double t) const;
	};

	/// DGATE JOINT : one likelihood over several gates, the half-lives (and PN) shared, B and N per gate
	struct DecayJointResult {
		bool ok = false;
		std::string error, model;
		bool poisson = true;
		std::vector<DecayParam> shared;
		std::vector<std::vector<DecayParam>> gates;
		double deviance = 0.0;
		int ndf = 0;
		std::vector<std::string> warnings;
	};

	/// the parameter names of a model, in order
	std::vector<std::string> DecayNames(const std::string& model);
	DecayResult DecayFit(const std::vector<DecayBin>& bins, const DecaySpec& spec);
	/// the gates fitted together, from the values of their own fits (starts) ; FIX and LIM of spec apply to the shared ones
	DecayJointResult DecayJoint(const std::vector<std::vector<DecayBin>>& gates, const std::vector<DecayResult>& starts, const DecaySpec& spec);
	/// the time unit of an axis title : (s) (ms) (us) (ns) (min) (h) (hr) (d), empty without
	std::string DecayUnitOf(const std::string& title);
} // namespace Viewer

#endif
