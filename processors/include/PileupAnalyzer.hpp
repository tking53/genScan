#ifndef __PILEUP_ANALYZER_HPP__
#define __PILEUP_ANALYZER_HPP__

#include <string>
#include <vector>

#include "PileupFinder.hpp"
#include "SubAnalyzer.hpp"

/// Pileup node : other pulses in the trace, before and after the main pulse (PileupFinder.hpp).
/// The result is stored in the hit for the processors (PhysicsData::GetTracePileup), hits are only flagged.
/// With shape="file" the settings and the expected shape after the main pulse come from GenPileupTester,
/// otherwise from the attributes (without a shape, reflections and undershoots of every pulse are found as pulses).
/// Needs the Baseline node, saturated hits are not searched. The baseline is always the mean of the Baseline node,
/// also with a CMA node, as in GenPileupTester.
class PileupAnalyzer : public SubAnalyzer {
public:
	PileupAnalyzer(const std::string&);
	virtual ~PileupAnalyzer();

	virtual size_t AddSettings(const pugi::xml_node&);
	virtual size_t GetMinLength(size_t) const;
	virtual bool NeedsBaseline(size_t) const;
	virtual void Analyze(PhysicsData&, size_t, PLOTS::PlotRegistry*);

private:
	std::vector<PileupFinder> Finders;
	std::vector<bool> WithCMA; ///< the shared trace has the CMA subtracted, the mean baseline is subtracted here
	std::vector<float> Subtracted;
	unsigned long long NumSearched;
	unsigned long long NumSaturated;
	unsigned long long NumNoMain;
	unsigned long long NumAfter;
	unsigned long long NumBefore;
};

#endif
