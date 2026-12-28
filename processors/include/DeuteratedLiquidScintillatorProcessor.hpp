#ifndef __DEUTERATED_LIQUID_SCINTILLATOR_PROCESSOR_HPP__
#define __DEUTERATED_LIQUID_SCINTILLATOR_PROCESSOR_HPP__

#include "Processor.hpp"
#include "DeuteratedLiquidScintStruct.hpp"

class DeuteratedLiquidScintillatorProcessor : public Processor {
public:
	DeuteratedLiquidScintillatorProcessor(const std::string&);
	virtual ~DeuteratedLiquidScintillatorProcessor();
	[[maybe_unused]] virtual bool PreProcess([[maybe_unused]] EventHistoryManager*, [[maybe_unused]] PLOTS::PlotRegistry*, [[maybe_unused]] CUTS::CutRegistry*) final;
	[[maybe_unused]] virtual bool Process(EventHistoryManager*, [[maybe_unused]] PLOTS::PlotRegistry*, [[maybe_unused]] CUTS::CutRegistry*) final;
	[[maybe_unused]] virtual bool PostProcess([[maybe_unused]] EventHistoryManager*, [[maybe_unused]] PLOTS::PlotRegistry*, [[maybe_unused]] CUTS::CutRegistry*) final;

	virtual void Finalize() final;

	virtual void Init(const pugi::xml_node&);

	virtual void DeclarePlots(PLOTS::PlotRegistry*);
	virtual void RegisterTree([[maybe_unused]] std::unordered_map<std::string, TTree*>&) final;
	virtual void CleanupTree() final;

	/// @brief all hits of the current event, DLS::det is the detector number
	const std::vector<ProcessorStruct::DLS>& GetHits() const;
	int GetNumScintillators() const;

private:
	std::vector<ProcessorStruct::DLS> data; ///< one entry per hit, the branch of the tree points to it
	int NumScintillator;
	size_t psd_idx;
	bool UseTracePSD; ///< psd_source="trace" : PSD from the PSDAnalyzer, otherwise 1 - QDC/Energy of the digitizer
	unsigned long long NumTracePSD;
	unsigned long long NumNoTracePSD;
	std::vector<bool> NeutronPSDCutExists;
};

#endif
