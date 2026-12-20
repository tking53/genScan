#ifndef __DERIVATIVE_ANALYZER_HPP__
#define __DERIVATIVE_ANALYZER_HPP__

#include "SubAnalyzer.hpp"

/// Derivative node : differences between neighbouring samples, of the raw and of the baseline subtracted trace.
class DerivativeAnalyzer : public SubAnalyzer {
public:
	DerivativeAnalyzer(const std::string&);
	virtual ~DerivativeAnalyzer() = default;

	virtual size_t AddSettings(const pugi::xml_node&);
	virtual bool NeedsBaseline(size_t) const;
	virtual void Analyze(PhysicsData&, size_t, PLOTS::PlotRegistry*);

private:
	size_t NumSettings;
};

#endif
