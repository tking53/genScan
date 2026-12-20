#ifndef __TIMING_ANALYZER_HPP__
#define __TIMING_ANALYZER_HPP__

#include <map>
#include <set>
#include <utility>
#include <vector>

#include "DigitalCFD.hpp"
#include "SubAnalyzer.hpp"

/// Timing node : sub-sample timing from the trace with a fraction of peak digital CFD (DigitalCFD.hpp).
/// The event timestamp is replaced by the absolute time of the crossing :
///   timestamp - TraceDelay + crossing * ns/sample + offset
/// TraceDelay comes from the channel map (Channel TraceDelay attribute, else the Module one).
/// Events that can't be timed (saturated, no trace, no crossing) keep their timestamp.
/// Without a baseline attribute the trace from the Baseline or CMA node is used.
class TimingAnalyzer : public SubAnalyzer {
public:
	TimingAnalyzer(const std::string&);
	virtual ~TimingAnalyzer();

	virtual size_t AddSettings(const pugi::xml_node&);
	virtual void Analyze(PhysicsData&, size_t, PLOTS::PlotRegistry*);

private:
	struct TimingSettings {
		DigitalCFD<float> cfd;
		size_t lo; ///< peak search window [lo, hi) in samples
		size_t hi;
		double threshold; ///< minimum peak height above the baseline (ADC)
		double offset; ///< added to the time (ns), per channel alignment
		bool shared; ///< use the baseline subtracted trace of the Baseline or CMA node
	};

	enum Reject {
		SATURATED = 0,
		NO_TRACE = 1,
		NO_TRACE_DELAY = 2,
		NO_CROSSING = 3,
		NUM_REJECT = 4
	};

	std::vector<TimingSettings> Settings;
	std::set<int> BannedGCID;
	std::vector<unsigned long long> Rejected;
	unsigned long long NumTimed;

	/// first crossings (samples) and trace delays per global channel, for the summary at the end
	std::map<int, std::vector<float>> Crossings;
	std::map<int, std::pair<double, double>> ChannelSampling; ///< ns per sample, trace delay
	static constexpr size_t MaxStoredCrossings = 10000;
};

#endif
