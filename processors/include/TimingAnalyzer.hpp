#ifndef __TIMING_ANALYZER_HPP__
#define __TIMING_ANALYZER_HPP__

#include <map>
#include <set>
#include <vector>

#include "Analyzer.hpp"
#include "DigitalCFD.hpp"

/// Sub-sample timing from the trace with a fraction of peak digital CFD (DigitalCFD.hpp).
/// The event timestamp is replaced by the absolute time of the crossing :
///   timestamp - TraceDelay + crossing * ns/sample + offset
/// TraceDelay comes from the channel map (Channel TraceDelay attribute, else the Module one).
/// Events that can't be timed (saturated, no trace, no crossing) keep their timestamp.
class TimingAnalyzer : public Analyzer {
public:
	TimingAnalyzer(const std::string&);
	virtual ~TimingAnalyzer();

	virtual bool PreProcess(EventHistoryManager*, PLOTS::PlotRegistry*, CUTS::CutRegistry*);
	virtual bool Process(EventHistoryManager*, PLOTS::PlotRegistry*, CUTS::CutRegistry*);
	virtual bool PostProcess(EventHistoryManager*, PLOTS::PlotRegistry*, CUTS::CutRegistry*);

	virtual void Init([[maybe_unused]] const pugi::xml_node&);

	virtual void Finalize();

	virtual void DeclarePlots([[maybe_unused]] PLOTS::PlotRegistry*) const;

private:
	virtual boost::regex GenerateRegex(const std::string&, const std::string&, const std::string&);

	void InsertAdditionalTypes(const std::string&);

	struct TimingSettings {
		boost::regex re;
		DigitalCFD<float> cfd;
		size_t lo; ///< peak search window [lo, hi) in samples
		size_t hi;
		double threshold; ///< minimum peak height above the baseline (ADC)
		double offset; ///< added to the time (ns), per channel alignment
	};

	enum Reject {
		SATURATED = 0,
		NO_TRACE = 1,
		NO_TRACE_DELAY = 2,
		NO_CROSSING = 3,
		NUM_REJECT = 4
	};

	std::set<boost::regex> KnownSettings;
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
