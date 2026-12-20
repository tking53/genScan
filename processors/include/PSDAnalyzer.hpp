#ifndef __PSD_ANALYZER_HPP__
#define __PSD_ANALYZER_HPP__

#include <set>
#include <string>
#include <vector>

#include "Analyzer.hpp"
#include "TracePSD.hpp"

/// Pulse shape discrimination from the trace (TracePSD.hpp), with a gate or with weights.
/// The value is stored in the hit (PhysicsData::GetTracePSD) for the processors.
/// When the weight file has the bands the neutron likelihood is stored as well (PhysicsData::GetTraceLLR).
/// Hits without a usable trace keep -999. GenPSDOptimizer finds the settings and makes the weight file.
/// Only the raw trace is used, the WaveformAnalyzer is not needed.
class PSDAnalyzer : public Analyzer {
public:
	PSDAnalyzer(const std::string&);
	virtual ~PSDAnalyzer();

	virtual bool PreProcess(EventHistoryManager*, PLOTS::PlotRegistry*, CUTS::CutRegistry*);
	virtual bool Process(EventHistoryManager*, PLOTS::PlotRegistry*, CUTS::CutRegistry*);
	virtual bool PostProcess(EventHistoryManager*, PLOTS::PlotRegistry*, CUTS::CutRegistry*);

	virtual void Init([[maybe_unused]] const pugi::xml_node&);

	virtual void Finalize();

	virtual void DeclarePlots([[maybe_unused]] PLOTS::PlotRegistry*) const;

private:
	virtual boost::regex GenerateRegex(const std::string&, const std::string&, const std::string&);

	void InsertAdditionalTypes(const std::string&);

	struct PSDSettings {
		boost::regex re;
		TracePSD psd;
	};

	enum Reject {
		SATURATED = 0,
		NO_TRACE = 1,
		NO_PULSE = 2, ///< nothing above the noise in the peak window
		OUTSIDE = 3, ///< the gates don't fit in the trace
		NUM_REJECT = 4
	};

	std::set<boost::regex> KnownSettings;
	std::vector<PSDSettings> Settings;
	std::vector<unsigned long long> Rejected;
	unsigned long long NumPSD;
	bool HasBands; ///< at least one weight file has the bands for the neutron likelihood (llr)
	unsigned long long NumLLR;
	unsigned long long NumNoLLR; ///< PSD but no llr : pulse too small, in neither band, or no bands for the channel
};

#endif
