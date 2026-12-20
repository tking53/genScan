#ifndef __POST_BASELINE_ANALYZER_HPP__
#define __POST_BASELINE_ANALYZER_HPP__

#include <utility>
#include <vector>

#include "SubAnalyzer.hpp"

/// PostBaseline node : mean and standard deviation of the trace after the pulse.
class PostBaselineAnalyzer : public SubAnalyzer {
public:
	PostBaselineAnalyzer(const std::string&);
	virtual ~PostBaselineAnalyzer() = default;

	virtual size_t AddSettings(const pugi::xml_node&);
	virtual size_t GetMinLength(size_t) const;
	virtual void Analyze(PhysicsData&, size_t, PLOTS::PlotRegistry*);

private:
	std::vector<std::pair<size_t, size_t>> Settings;
};

#endif
