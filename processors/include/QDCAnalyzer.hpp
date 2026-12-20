#ifndef __QDC_ANALYZER_HPP__
#define __QDC_ANALYZER_HPP__

#include <vector>

#include "SubAnalyzer.hpp"

/// QDC node : sums of the trace between neighbouring bounds.
class QDCAnalyzer : public SubAnalyzer {
public:
	QDCAnalyzer(const std::string&);
	virtual ~QDCAnalyzer() = default;

	virtual size_t AddSettings(const pugi::xml_node&);
	virtual size_t GetMinLength(size_t) const;
	virtual bool NeedsBaseline(size_t) const;
	virtual void Analyze(PhysicsData&, size_t, PLOTS::PlotRegistry*);

private:
	std::vector<std::vector<size_t>> Settings;
};

#endif
