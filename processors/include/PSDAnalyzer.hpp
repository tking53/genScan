#ifndef __PSD_ANALYZER_HPP__
#define __PSD_ANALYZER_HPP__

#include <vector>

#include "TracePSD.hpp"
#include "SubAnalyzer.hpp"

/// TracePSD node : pulse shape discrimination from the trace (TracePSD.hpp), with a gate or with weights.
/// The gates are relative to the half height point of each pulse.
/// The value is stored in the hit (PhysicsData::GetTracePSD) for the processors.
/// When the weight file has the bands the neutron likelihood is stored as well (PhysicsData::GetTraceLLR).
/// Hits without a usable trace keep -999. GenPSDOptimizer finds the settings and makes the weight file.
/// Without a baseline attribute the trace from the Baseline or CMA node is used. A weight file only fits to the
/// baseline it was made with, when that is a different one the baseline is calculated here.
class PSDAnalyzer : public SubAnalyzer {
public:
	PSDAnalyzer(const std::string&);
	virtual ~PSDAnalyzer();

	virtual size_t AddSettings(const pugi::xml_node&);
	virtual void Analyze(PhysicsData&, size_t, PLOTS::PlotRegistry*);

private:
	struct PSDSettings {
		TracePSD psd;
		bool shared; ///< use the baseline subtracted trace of the Baseline or CMA node
	};

	enum Reject {
		SATURATED = 0,
		NO_TRACE = 1,
		NO_PULSE = 2, ///< nothing above the noise in the peak window
		OUTSIDE = 3, ///< the gates don't fit in the trace
		NUM_REJECT = 4
	};

	std::vector<PSDSettings> Settings;
	std::vector<unsigned long long> Rejected;
	unsigned long long NumPSD;
	bool HasBands; ///< at least one weight file has the bands for the neutron likelihood (llr)
	unsigned long long NumLLR;
	unsigned long long NumNoLLR; ///< PSD but no llr : pulse too small, in neither band, or no bands for the channel
};

#endif
