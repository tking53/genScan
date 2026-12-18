#ifndef __PROCESSOR_LIST_HPP__
#define __PROCESSOR_LIST_HPP__

#include <random>
#include <vector>
#include <string>
#include <memory>

#include <spdlog/common.h>
#include <spdlog/spdlog.h>
#include <spdlog/cfg/env.h>
#include <spdlog/fmt/ostr.h>
#include <spdlog/sinks/basic_file_sink.h>
#include <spdlog/sinks/stdout_color_sinks.h>

#include "ChannelMap.hpp"
#include "CutManager.hpp"
#include "EventHistoryManager.hpp"
#include "EventSummary.hpp"
#include "HistogramManager.hpp"
#include "PhysicsData.hpp"
#include "RootFileManager.hpp"
#include "ConfigParser.hpp"

#include "Processor.hpp"
#include "Analyzer.hpp"
#include "boost/container/devector.hpp"

class ProcessorList {
public:
	ProcessorList(const std::string&, PLOTS::PlotRegistry*);
	~ProcessorList() = default;

	void InitializeProcessors(ConfigParser*, bool);
	void InitializeAnalyzers(ConfigParser*);

	void PreAnalyze(EventHistoryManager*, PLOTS::PlotRegistry*, CUTS::CutRegistry*);
	void PreProcess(EventHistoryManager*, PLOTS::PlotRegistry*, CUTS::CutRegistry*);

	void Analyze(EventHistoryManager*, PLOTS::PlotRegistry*, CUTS::CutRegistry*);
	void Process(EventHistoryManager*, PLOTS::PlotRegistry*, CUTS::CutRegistry*);

	void PostAnalyze(EventHistoryManager*, PLOTS::PlotRegistry*, CUTS::CutRegistry*);
	void PostProcess(EventHistoryManager*, PLOTS::PlotRegistry*, CUTS::CutRegistry*);

	void RegisterCuts(CUTS::CutRegistry*);
	void RegisterOutputTrees(RootFileManager*);
	void DeclarePlots(PLOTS::PlotRegistry*) const;

	void ThreshAndCal(boost::container::devector<PhysicsData>&, ChannelMap*);
	void ProcessRaw(EventHistoryManager*, PLOTS::PlotRegistry*);
	/// add the per event plot contents that are only known at the end of the scan, call before writing the plots.
	/// Until then the zero bin of Channel_Hits is missing the events in which each channel had no hits, so the
	/// live view (GenScanor -p) shows it low during the scan.
	void FinalizeRawPlots(PLOTS::PlotRegistry*);

	void Finalize();

	/// fix the seed of the random number used to alias the raw energies, so two scans give identical output
	void SetRandomSeed(unsigned long long);

	void CleanupTrees();

	const std::vector<std::shared_ptr<Processor>>& GetProcessors() const;
	const std::vector<std::shared_ptr<Analyzer>>& GetAnalyzers() const;

private:
	void CreateProc(const std::string&);
	void CreateAnal(const std::string&);

	std::string LogName;
	std::shared_ptr<spdlog::logger> console;
	std::vector<std::shared_ptr<Processor>> known_processors;
	std::vector<std::shared_ptr<Analyzer>> known_analyzers;
	// whether each processor / analyzer has a detector type in the current event, set by PreProcess / PreAnalyze
	std::vector<char> ActiveProcessors;
	std::vector<char> ActiveAnalyzers;

	std::mt19937_64 randGen;
	std::uniform_real_distribution<double> randNum;
	double FirstTimeStamp;
	unsigned long long EventStamp;
	std::vector<std::string> QDCHisNames;
	std::vector<double> QDCAlias; ///< random aliases for the QDC sums of one hit, reused between hits
	std::vector<int> Hits; ///< hits per global channel in the current event
	std::vector<int> HitChannels; ///< global channels with hits in the current event
	std::vector<unsigned long long> EventsWithHits; ///< per global channel, number of events in which it had hits
	unsigned long long RawEventCount; ///< number of events seen by ProcessRaw
	/// raw plots filled every event by ProcessRaw, looked up by name once (CacheRawPlots)
	struct RawPlotPointers {
		TH1* Event_Size = nullptr;
		TH1* Event_Width = nullptr;
		TH1* Event_Delta = nullptr;
		TH1* Event_Spacing = nullptr;
		TH1* History_Width = nullptr;
		PLOTS::LazyPlot2D* Event_Scale = nullptr;
		PLOTS::LazyPlot2D* Raw = nullptr;
		PLOTS::LazyPlot2D* InternalRaw = nullptr;
		PLOTS::LazyPlot2D* IntegralRaw = nullptr;
		PLOTS::LazyPlot2D* Scalar = nullptr;
		PLOTS::LazyPlot2D* Scalar_M = nullptr;
		PLOTS::LazyPlot2D* Scalar_5M = nullptr;
		PLOTS::LazyPlot2D* Cal = nullptr;
		PLOTS::LazyPlot2D* InternalCal = nullptr;
		PLOTS::LazyPlot2D* IntegralCal = nullptr;
		PLOTS::LazyPlot2D* Event_Mult = nullptr;
		PLOTS::LazyPlot2D* Event_TDiff = nullptr;
		PLOTS::LazyPlot2D* Trace_Size = nullptr;
		PLOTS::LazyPlot2D* Total_Rate = nullptr;
		PLOTS::LazyPlot2D* Total_Rate_M = nullptr;
		PLOTS::LazyPlot2D* Total_Rate_5M = nullptr;
		PLOTS::LazyPlot2D* Total_Pileup = nullptr;
		PLOTS::LazyPlot2D* Total_Saturate = nullptr;
		PLOTS::LazyPlot2D* Total_Hits = nullptr;
		PLOTS::LazyPlot2D* Channel_Hits = nullptr;
		std::vector<PLOTS::LazyPlot2D*> QDCs;
	};
	RawPlotPointers RawPlots;
	bool RawPlotsCached = false;
	void CacheRawPlots(PLOTS::PlotRegistry*);
};

#endif
