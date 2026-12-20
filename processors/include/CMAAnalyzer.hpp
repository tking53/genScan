#ifndef __CMA_ANALYZER_HPP__
#define __CMA_ANALYZER_HPP__

#include <vector>

#include "SubAnalyzer.hpp"

/// CMA node : makes the baseline subtracted trace with a conditional moving average instead of the mean of the Baseline node.
/// The average follows a baseline that moves, samples further away than rejectThreshold (the pulse) are left out.
class CMAAnalyzer : public SubAnalyzer {
public:
	CMAAnalyzer(const std::string&);
	virtual ~CMAAnalyzer() = default;

	virtual size_t AddSettings(const pugi::xml_node&);
	virtual size_t GetMinLength(size_t) const;
	virtual void Analyze(PhysicsData&, size_t, PLOTS::PlotRegistry*);

private:
	struct CMASettings {
		size_t halfwidth;
		float rejectthreshold;
		size_t minlength;
	};
	std::vector<CMASettings> Settings;
};

#endif
