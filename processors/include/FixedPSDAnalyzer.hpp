#ifndef __FIXED_PSD_ANALYZER_HPP__
#define __FIXED_PSD_ANALYZER_HPP__

#include <vector>

#include "SubAnalyzer.hpp"

/// FixedPSD node : integrals of the baseline subtracted trace from begin to middle (head) and from middle to end (tail).
/// The gates are at the same samples for every hit. For gates relative to the pulse and for weights see PSDAnalyzer.
class FixedPSDAnalyzer : public SubAnalyzer {
public:
	FixedPSDAnalyzer(const std::string&);
	virtual ~FixedPSDAnalyzer() = default;

	virtual size_t AddSettings(const pugi::xml_node&);
	virtual size_t GetMinLength(size_t) const;
	virtual bool NeedsBaseline(size_t) const;
	virtual void Analyze(PhysicsData&, size_t, PLOTS::PlotRegistry*);

private:
	struct FixedPSDSettings {
		size_t begin;
		size_t middle;
		size_t end;
	};
	std::vector<FixedPSDSettings> Settings;
};

#endif
