#ifndef __SUB_ANALYZER_HPP__
#define __SUB_ANALYZER_HPP__

#include <initializer_list>
#include <map>
#include <memory>
#include <string>

#include <spdlog/spdlog.h>

#include <pugixml.hpp>

#include "HistogramManager.hpp"
#include "PhysicsData.hpp"

/// One component of the WaveformAnalyzer, it handles one kind of node inside of the settings.
/// The WaveformAnalyzer makes a component when its node is in the xml, AddSettings is called for each of the nodes.
/// To add a new component derive from this class and add it to the list in the constructor of the WaveformAnalyzer.
class SubAnalyzer {
public:
	SubAnalyzer(const std::string&, const std::string&);
	virtual ~SubAnalyzer() = default;

	/// @brief read one node
	/// @return number of these settings, Analyze gets it back for the hits they are for
	virtual size_t AddSettings(const pugi::xml_node&) = 0;

	/// @brief samples a trace needs at least, hits with a shorter trace are skipped
	virtual size_t GetMinLength(size_t) const;

	/// @brief does Analyze need the baseline subtracted trace, hits without it are skipped
	virtual bool NeedsBaseline(size_t) const;

	virtual void Analyze(PhysicsData&, size_t, PLOTS::PlotRegistry*) = 0;

	const std::string& GetName() const;

	/// @brief change the binning of a plot with a Histogram node
	/// @return false when the plot is not from this component
	bool SetHistogram(const std::string&, const pugi::xml_node&);
	void DeclarePlots(PLOTS::PlotRegistry*) const;

protected:
	struct Plot {
		std::string title;
		PLOTS::HisHelper2D bins;
	};

	/// @brief error when the node has an attribute that is not in one of the lists, or when a required one is missing
	void CheckAttributes(const pugi::xml_node&, std::initializer_list<const char*> required, std::initializer_list<const char*> optional) const;

	/// @brief read the attributes min and max, error when min is not below max
	std::pair<size_t, size_t> ReadRegion(const pugi::xml_node&) const;

	/// @brief read the attribute polarity
	/// @return +1 positive, -1 negative, 0 auto
	int ReadPolarity(const pugi::xml_node&) const;

	/// @brief log the message and throw it
	[[noreturn]] void Error(const std::string&) const;

	std::string Name;
	std::shared_ptr<spdlog::logger> console;
	std::map<std::string, Plot> Plots; ///< by the name of the plot
};

#endif
