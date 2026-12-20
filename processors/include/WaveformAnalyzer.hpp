#ifndef __WAVEFORM_ANALYZER_HPP__
#define __WAVEFORM_ANALYZER_HPP__

#include <functional>
#include <map>
#include <memory>
#include <set>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

#include "Analyzer.hpp"
#include "SubAnalyzer.hpp"

/// Everything that is done with the traces. Each node inside of a settings node loads the component it belongs to :
///   Baseline, CMA, PostBaseline, Derivative, QDC, FixedPSD, TracePSD, Timing, Fit
/// The components run in this order, no matter how the nodes are ordered in the xml.
/// The first settings node that matches the crate, module and channel of a hit is used.
class WaveformAnalyzer : public Analyzer {
public:
	WaveformAnalyzer(const std::string&);
	virtual ~WaveformAnalyzer();

	virtual bool PreProcess(EventHistoryManager*, PLOTS::PlotRegistry*, CUTS::CutRegistry*);
	virtual bool Process(EventHistoryManager*, PLOTS::PlotRegistry*, CUTS::CutRegistry*);
	virtual bool PostProcess(EventHistoryManager*, PLOTS::PlotRegistry*, CUTS::CutRegistry*);

	virtual void Init([[maybe_unused]] const pugi::xml_node&);

	virtual void Finalize();

	virtual void DeclarePlots([[maybe_unused]] PLOTS::PlotRegistry*) const;

	/// @brief run the components for one hit
	void AnalyzeHit(PhysicsData&, PLOTS::PlotRegistry*);

private:
	/// a component and the node in the xml it belongs to
	struct Component {
		std::string node;
		std::function<std::unique_ptr<SubAnalyzer>()> create;
		std::unique_ptr<SubAnalyzer> analyzer; ///< nullptr until the first node is found
	};

	/// one component with the number of its settings for a channel
	struct Step {
		SubAnalyzer* analyzer;
		size_t setting;
		size_t minlength;
		bool needsbaseline;
	};

	struct ChannelSettings {
		boost::regex re;
		std::vector<Step> steps;
	};

	void InsertAdditionalTypes(const std::string&);
	void CheckNodes(const pugi::xml_node&) const;
	void AddSettings(const pugi::xml_node&);
	void LoadHistograms(const pugi::xml_node&);
	const ChannelSettings* FindSettings(const PhysicsData&);
	void Skip(const PhysicsData&, const Step&);

	/// @brief log the message and throw it
	[[noreturn]] void Error(const std::string&) const;

	std::vector<Component> Components; ///< in the order they run
	std::vector<ChannelSettings> Settings;
	std::set<std::string> KnownSettings;
	std::unordered_map<int, const ChannelSettings*> SettingsOfChannel; ///< by the global channel id, nullptr when there are none
	std::map<std::pair<int, std::string>, unsigned long long> Skipped; ///< hits with a trace that is too short, by channel and component
};

#endif
