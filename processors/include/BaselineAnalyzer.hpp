#ifndef __BASELINE_ANALYZER_HPP__
#define __BASELINE_ANALYZER_HPP__

#include <utility>
#include <vector>

#include "SubAnalyzer.hpp"

/// Baseline node : mean and standard deviation of the trace before the pulse, and the largest sample.
/// It also makes the baseline subtracted trace for the other components, except when there is a CMA node.
class BaselineAnalyzer : public SubAnalyzer {
public:
	BaselineAnalyzer(const std::string&);
	virtual ~BaselineAnalyzer() = default;

	virtual size_t AddSettings(const pugi::xml_node&);
	virtual size_t GetMinLength(size_t) const;
	virtual void Analyze(PhysicsData&, size_t, PLOTS::PlotRegistry*);

private:
	struct BaselineSettings {
		std::pair<size_t, size_t> region;
		int polarity; ///< +1, -1 or 0 (sign of the largest deviation)
		bool subtract; ///< false when the CMAAnalyzer makes the baseline subtracted trace
	};
	std::vector<BaselineSettings> Settings;
};

#endif
