#include <random>
#include <set>
#include <stdexcept>
#include <sstream>

#include "ProcessorList.hpp"

#include "EventSummary.hpp"

#include "GenericProcessor.hpp"
#include "GenericAnalyzer.hpp"

#include "anl2021Processor.hpp"
#include "BSMExpProcessor.hpp"
#include "e21069b_fp2Processor.hpp"
#include "e21027Processor.hpp"
#include "TKEProcessor.hpp"
#include "KClComptonProcessor.hpp"
#include "ribf168Processor.hpp"
#include "YAPProcessor.hpp"

#include "BSMProcessor.hpp"
#include "DeuteratedLiquidScintillatorProcessor.hpp"
#include "EBSSProcessor.hpp"
#include "HagridProcessor.hpp"
#include "IonizationChamberProcessor.hpp"
#include "DSSDProcessor.hpp"
#include "Super3HenProcessor.hpp"
#include "MusesProcessor.hpp"
#include "MtasProcessor.hpp"
#include "MtasImplantProcessor.hpp"
#include "MtasSSDProcessor.hpp"
#include "MtasTapeProcessor.hpp"
#include "PidProcessor.hpp"
#include "PSPMTProcessor.hpp"
#include "PuckProcessor.hpp"
#include "RIKENIonizationChamberProcessor.hpp"
#include "RIKENPidProcessor.hpp"
#include "RootDevProcessor.hpp"
#include "SimpleHPGeProcessor.hpp"
#include "CloverProcessor.hpp"
#include "SingleGroverProcessor.hpp"
#include "VetoProcessor.hpp"

#include "WaveformAnalyzer.hpp"

ProcessorList::ProcessorList(const std::string& log, PLOTS::PlotRegistry* HistogramManager) {
	this->LogName = log;
	this->console = spdlog::get(this->LogName)->clone("ProcessorList");
	std::random_device rd;
	this->randGen = std::mt19937_64(rd());
	this->randNum = std::uniform_real_distribution<double>(0.0, 1.0);
	this->FirstTimeStamp = -1;
	this->EventStamp = 0;
	this->QDCHisNames = {"QDC_0", "QDC_1", "QDC_2", "QDC_3", "QDC_4", "QDC_5", "QDC_6", "QDC_7"};
	this->Hits = std::vector<int>(HistogramManager->GetChannelBins(), 0);
	this->EventsWithHits = std::vector<unsigned long long>(HistogramManager->GetChannelBins(), 0);
	this->RawEventCount = 0;
}

void ProcessorList::SetRandomSeed(unsigned long long seed) {
	this->randGen.seed(seed);
	this->console->info("Random seed for energy aliasing fixed to {}", seed);
}

void ProcessorList::PreAnalyze(EventHistoryManager* History, PLOTS::PlotRegistry* HistogramManager, CUTS::CutRegistry* CutManager) {
	// the types of an event don't change while it is processed, so check them once here and keep the answers
	const auto& knowntypes = History->GetCurrentEventSummary()->GetKnownTypes();
	this->ActiveAnalyzers.resize(this->known_analyzers.size());
	for (size_t i = 0; i < this->known_analyzers.size(); ++i) {
		this->ActiveAnalyzers[i] = this->known_analyzers[i]->ContainsAnyType(knowntypes);
		if (this->ActiveAnalyzers[i]) {
			this->known_analyzers[i]->PreProcess(History, HistogramManager, CutManager);
		}
	}
}

void ProcessorList::Analyze(EventHistoryManager* History, PLOTS::PlotRegistry* HistogramManager, CUTS::CutRegistry* CutManager) {
	// ActiveAnalyzers was filled for this event by PreAnalyze
	for (size_t i = 0; i < this->known_analyzers.size(); ++i) {
		if (this->ActiveAnalyzers[i]) {
			this->known_analyzers[i]->Process(History, HistogramManager, CutManager);
		}
	}
}

void ProcessorList::PostAnalyze(EventHistoryManager* History, PLOTS::PlotRegistry* HistogramManager, CUTS::CutRegistry* CutManager) {
	// ActiveAnalyzers was filled for this event by PreAnalyze
	for (size_t i = 0; i < this->known_analyzers.size(); ++i) {
		if (this->ActiveAnalyzers[i]) {
			this->known_analyzers[i]->PostProcess(History, HistogramManager, CutManager);
		}
	}
}

void ProcessorList::PreProcess(EventHistoryManager* History, PLOTS::PlotRegistry* HistogramManager, CUTS::CutRegistry* CutManager) {
	// the types of an event don't change while it is processed, so check them once here and keep the answers
	const auto& knowntypes = History->GetCurrentEventSummary()->GetKnownTypes();
	this->ActiveProcessors.resize(this->known_processors.size());
	for (size_t i = 0; i < this->known_processors.size(); ++i) {
		this->ActiveProcessors[i] = this->known_processors[i]->ContainsAnyType(knowntypes);
		if (this->ActiveProcessors[i]) {
			this->known_processors[i]->PreProcess(History, HistogramManager, CutManager);
		}
	}
}

void ProcessorList::Process(EventHistoryManager* History, PLOTS::PlotRegistry* HistogramManager, CUTS::CutRegistry* CutManager) {
	// ActiveProcessors was filled for this event by PreProcess
	for (size_t i = 0; i < this->known_processors.size(); ++i) {
		if (this->ActiveProcessors[i]) {
			this->known_processors[i]->Process(History, HistogramManager, CutManager);
		}
	}
}

void ProcessorList::PostProcess(EventHistoryManager* History, PLOTS::PlotRegistry* HistogramManager, CUTS::CutRegistry* CutManager) {
	// ActiveProcessors was filled for this event by PreProcess
	for (size_t i = 0; i < this->known_processors.size(); ++i) {
		if (this->ActiveProcessors[i]) {
			this->known_processors[i]->PostProcess(History, HistogramManager, CutManager);
		}
	}
	++(this->EventStamp);
}

void ProcessorList::CreateProc(const std::string& name) {
	if (name.compare("GenericProcessor") == 0) {
		this->known_processors.push_back(std::make_shared<GenericProcessor>(this->LogName));
	} else if (name.compare("anl2021Processor") == 0) {
		known_processors.push_back(std::make_shared<anl2021Processor>(this->LogName));
	} else if (name.compare("BSMExpProcessor") == 0) {
		known_processors.push_back(std::make_shared<BSMExpProcessor>(this->LogName));
	} else if (name.compare("e21027Processor") == 0) {
		known_processors.push_back(std::make_shared<e21027Processor>(this->LogName));
	} else if (name.compare("e21069b_fp2Processor") == 0) {
		known_processors.push_back(std::make_shared<e21069b_fp2Processor>(this->LogName));
	} else if (name.compare("TKEProcessor") == 0) {
		known_processors.push_back(std::make_shared<TKEProcessor>(this->LogName));
	} else if (name.compare("EBSSProcessor") == 0) {
		known_processors.push_back(std::make_shared<EBSSProcessor>(this->LogName));
	} else if (name.compare("KClComptonProcessor") == 0) {
		known_processors.push_back(std::make_shared<KClComptonProcessor>(this->LogName));
	} else if (name.compare("ribf168Processor") == 0) {
		known_processors.push_back(std::make_shared<ribf168Processor>(this->LogName));
	} else if (name.compare("BSMProcessor") == 0) {
		known_processors.push_back(std::make_shared<BSMProcessor>(this->LogName));
	} else if (name.compare("DeuteratedLiquidScintillatorProcessor") == 0) {
		known_processors.push_back(std::make_shared<DeuteratedLiquidScintillatorProcessor>(this->LogName));
	} else if (name.compare("HagridProcessor") == 0) {
		known_processors.push_back(std::make_shared<HagridProcessor>(this->LogName));
	} else if (name.compare("DSSDProcessor") == 0) {
		known_processors.push_back(std::make_shared<DSSDProcessor>(this->LogName));
	} else if (name.compare("Super3HenProcessor") == 0) {
		known_processors.push_back(std::make_shared<Super3HenProcessor>(this->LogName));
	} else if (name.compare("IonizationChamberProcessor") == 0) {
		known_processors.push_back(std::make_shared<IonizationChamberProcessor>(this->LogName));
	} else if (name.compare("MusesProcessor") == 0) {
		known_processors.push_back(std::make_shared<MusesProcessor>(this->LogName));
	} else if (name.compare("MtasProcessor") == 0) {
		known_processors.push_back(std::make_shared<MtasProcessor>(this->LogName));
	} else if (name.compare("MtasImplantProcessor") == 0) {
		known_processors.push_back(std::make_shared<MtasImplantProcessor>(this->LogName));
	} else if (name.compare("MtasSSDProcessor") == 0) {
		known_processors.push_back(std::make_shared<MtasSSDProcessor>(this->LogName));
	} else if (name.compare("MtasTapeProcessor") == 0) {
		known_processors.push_back(std::make_shared<MtasTapeProcessor>(this->LogName));
	} else if (name.compare("PidProcessor") == 0) {
		known_processors.push_back(std::make_shared<PidProcessor>(this->LogName));
	} else if (name.compare("PSPMTProcessor") == 0) {
		known_processors.push_back(std::make_shared<PSPMTProcessor>(this->LogName));
	} else if (name.compare("PuckProcessor") == 0) {
		known_processors.push_back(std::make_shared<PuckProcessor>(this->LogName));
	} else if (name.compare("RIKENIonizationChamberProcessor") == 0) {
		known_processors.push_back(std::make_shared<RIKENIonizationChamberProcessor>(this->LogName));
	} else if (name.compare("RIKENPidProcessor") == 0) {
		known_processors.push_back(std::make_shared<RIKENPidProcessor>(this->LogName));
	} else if (name.compare("RootDevProcessor") == 0) {
		known_processors.push_back(std::make_shared<RootDevProcessor>(this->LogName));
	} else if (name.compare("SimpleHPGeProcessor") == 0) {
		known_processors.push_back(std::make_shared<SimpleHPGeProcessor>(this->LogName));
	} else if (name.compare("CloverProcessor") == 0) {
		known_processors.push_back(std::make_shared<CloverProcessor>(this->LogName));
	} else if (name.compare("SingleGroverProcessor") == 0) {
		known_processors.push_back(std::make_shared<SingleGroverProcessor>(this->LogName));
	} else if (name.compare("VetoProcessor") == 0) {
		known_processors.push_back(std::make_shared<VetoProcessor>(this->LogName));
	} else if (name.compare("YAPProcessor") == 0) {
		known_processors.push_back(std::make_shared<YAPProcessor>(this->LogName));
	} else {
		std::stringstream ss;
		ss << "ProcessorList::InitializeProcessors() Unknown processor named \""
		   << name
		   << "\"";
		throw std::runtime_error(ss.str());
	}
}

void ProcessorList::CreateAnal(const std::string& name) {
	if (name.compare("GenericAnalyzer") == 0) {
		known_analyzers.push_back(std::make_shared<GenericAnalyzer>(this->LogName));
	} else if (name.compare("PSDAnalyzer") == 0 or name.compare("TimingAnalyzer") == 0) {
		const std::string node = name.compare("PSDAnalyzer") == 0 ? "TracePSD" : "Timing";
		throw std::runtime_error("The " + name + " is now part of the WaveformAnalyzer. Use a " + node + " node inside of its settings, with the attributes of the Parameters node");
	} else if (name.compare("WaveformAnalyzer") == 0) {
		known_analyzers.push_back(std::make_shared<WaveformAnalyzer>(this->LogName));
	} else {
		std::stringstream ss;
		ss << "ProcessorList::InitializeAnalyzers() Unknown analyzer named \""
		   << name
		   << "\"";
		throw std::runtime_error(ss.str());
	}
}

void ProcessorList::InitializeProcessors(ConfigParser* cmap, bool enabletree) {
	auto procnames = cmap->GetProcessorNames();
	for (auto& name : procnames) {
		if (not enabletree and name.compare("RootDevProcessor") == 0) {
			this->console->critical("tree output is disabled, but RootDevProcessor is declared, skipping it");
			continue;
		}
		this->CreateProc(name);
		known_processors.back()->Init(cmap->GetProcessorXMLInfo(name));
	}
}

void ProcessorList::InitializeAnalyzers(ConfigParser* cmap) {
	auto analnames = cmap->GetAnalyzerNames();
	for (auto& name : analnames) {
		this->CreateAnal(name);
		known_analyzers.back()->Init(cmap->GetAnalyzerXMLInfo(name));
	}
}

void ProcessorList::RegisterCuts(CUTS::CutRegistry* CutManager) {
	for (auto& proc : this->known_processors)
		proc->RegisterCuts(CutManager);
}

void ProcessorList::RegisterOutputTrees(RootFileManager* rootnamager) {
	for (auto& proc : this->known_processors)
		rootnamager->RegisterProcessor(proc.get());
}

void ProcessorList::DeclarePlots(PLOTS::PlotRegistry* hismanager) const {
	for (auto& proc : this->known_processors)
		proc->DeclarePlots(hismanager);
	for (auto& anal : this->known_analyzers)
		anal->DeclarePlots(hismanager);
}

void ProcessorList::ThreshAndCal(boost::container::devector<PhysicsData>& RawEvents, ChannelMap* cmap) {
	if (this->FirstTimeStamp < 0) {
		this->FirstTimeStamp = RawEvents.front().GetTimeStamp();
	}

	for (auto& evt : RawEvents) {
		auto alias = this->randNum(this->randGen);
		evt.SetAliasValue(alias);
		auto raw = evt.GetRawEnergy();
		auto erg = raw + alias;
		// trace sampling (ns per sample from the board frequency) and the channel's trace delay,
		// used by the TimingAnalyzer to turn a trace crossing into an absolute time
		auto freq = cmap->GetBoardFrequency(evt.GetCrate(), evt.GetModule());
		evt.SetNSPerSample(1000.0 / static_cast<double>(freq));
		evt.SetTraceDelayNS(cmap->GetChannelTraceDelay(evt.GetCrate(), evt.GetModule(), evt.GetChannel()));
		try {
			const auto [cal, iraw, ical, iiraw, iical] = cmap->GetCalibratedEnergy(evt.GetCrate(), evt.GetModule(), evt.GetChannel(), erg, alias, evt.GetRawTrace());
			evt.SetFilterEnergy(erg, cal);
			evt.SetInternalFilterEnergy(iraw, ical);
			evt.SetInternalIntegralEnergy(iiraw, iical);
		} catch (const boost::container::out_of_range& e) {
			this->console->error("Invalid channel map for event {}. Next message is description from boost", evt);
			throw std::runtime_error(e.what());
		}

		// calibrating the QDCS can throw two different errors
		try {
			// most hits have no QDC sums, skip the copies then (same random draws : one per QDC sum)
			if (not evt.GetQDCSums().empty() or not evt.GetRawQDCSums().empty()) {
				auto qdcs = evt.GetQDCSums();
				this->QDCAlias.clear();
				for (size_t ii = 0; ii < qdcs.size(); ++ii) {
					this->QDCAlias.push_back(this->randNum(this->randGen));
				}
				cmap->GetCalibratedQDCSums(evt.GetCrate(), evt.GetModule(), evt.GetChannel(), evt.GetRawQDCSums(), qdcs, this->QDCAlias);
				evt.SetQDCSums(std::move(qdcs));
			}
		} catch (const boost::container::out_of_range& e) {
			this->console->error("Invalid channel map for event {}. Next message is description from boost", evt);
			throw std::runtime_error(e.what());
		} catch (const std::runtime_error& e) {
			this->console->error("QDCS size does not match Raw QDCS for event {}", evt);
			throw std::runtime_error(e.what());
		}

		try {
			cmap->SetChanConfigInfo(evt);
		} catch (const boost::container::out_of_range& e) {
			this->console->error("Invalid channel map for event {}. Next message is description from boost", evt);
			throw std::runtime_error(e.what());
		}
#ifdef PROCESSOR_DEBUG
#ifndef NDEBUG
		this->console->info("raw : {}, rand : {}, cal : {}, cr : {}, mod : {} chan : {}, gchan : {}", raw, erg, cal, evt.GetCrate(), evt.GetModule(), evt.GetChannel(), evt.GetGlobalChannelID());
#endif
#endif
	}
	for (const auto& gcid : this->HitChannels) {
		this->Hits[gcid] = 0;
	}
	this->HitChannels.clear();
}

void ProcessorList::CacheRawPlots(PLOTS::PlotRegistry* HistogramManager) {
	// look the raw plots up by name once, the registry keeps them at fixed addresses for the whole scan
	this->RawPlots.Event_Size = HistogramManager->GetPlot<TH1*>("Event_Size");
	this->RawPlots.Event_Width = HistogramManager->GetPlot<TH1*>("Event_Width");
	this->RawPlots.Event_Delta = HistogramManager->GetPlot<TH1*>("Event_Delta");
	this->RawPlots.Event_Spacing = HistogramManager->GetPlot<TH1*>("Event_Spacing");
	this->RawPlots.History_Width = HistogramManager->GetPlot<TH1*>("History_Width");
	this->RawPlots.Event_Scale = HistogramManager->GetLazyPlot("Event_Scale");
	this->RawPlots.Raw = HistogramManager->GetLazyPlot("Raw");
	this->RawPlots.InternalRaw = HistogramManager->GetLazyPlot("InternalRaw");
	this->RawPlots.IntegralRaw = HistogramManager->GetLazyPlot("IntegralRaw");
	this->RawPlots.Scalar = HistogramManager->GetLazyPlot("Scalar");
	this->RawPlots.Scalar_M = HistogramManager->GetLazyPlot("Scalar_M");
	this->RawPlots.Scalar_5M = HistogramManager->GetLazyPlot("Scalar_5M");
	this->RawPlots.Cal = HistogramManager->GetLazyPlot("Cal");
	this->RawPlots.InternalCal = HistogramManager->GetLazyPlot("InternalCal");
	this->RawPlots.IntegralCal = HistogramManager->GetLazyPlot("IntegralCal");
	this->RawPlots.Event_Mult = HistogramManager->GetLazyPlot("Event_Mult");
	this->RawPlots.Event_TDiff = HistogramManager->GetLazyPlot("Event_TDiff");
	this->RawPlots.Trace_Size = HistogramManager->GetLazyPlot("Trace_Size");
	this->RawPlots.Total_Rate = HistogramManager->GetLazyPlot("Total_Rate");
	this->RawPlots.Total_Rate_M = HistogramManager->GetLazyPlot("Total_Rate_M");
	this->RawPlots.Total_Rate_5M = HistogramManager->GetLazyPlot("Total_Rate_5M");
	this->RawPlots.Total_Pileup = HistogramManager->GetLazyPlot("Total_Pileup");
	this->RawPlots.Total_Saturate = HistogramManager->GetLazyPlot("Total_Saturate");
	this->RawPlots.Total_Hits = HistogramManager->GetLazyPlot("Total_Hits");
	this->RawPlots.Channel_Hits = HistogramManager->GetLazyPlot("Channel_Hits");
	this->RawPlots.QDCs.clear();
	for (const auto& name : this->QDCHisNames) {
		this->RawPlots.QDCs.push_back(HistogramManager->GetLazyPlot(name));
	}
	this->RawPlotsCached = true;
}

void ProcessorList::ProcessRaw(EventHistoryManager* History, PLOTS::PlotRegistry* HistogramManager) {
	const auto& RawEvents = History->GetCurrentEventSummary()->GetRawEvents();
	if (not this->RawPlotsCached) {
		this->CacheRawPlots(HistogramManager);
	}
	auto evtsize = RawEvents.size();
	double deltats = 0.0;
	double historyts = 0.0;
	double historydelta = 0.0;
	double historyspacing = 0.0;
	auto scalarsize = HistogramManager->GetScalarBins();

	if (evtsize > 1) {
		deltats = RawEvents.back().GetTimeStamp() - RawEvents.front().GetTimeStamp();
	}
	auto evtcnt = History->GetEventCount();
	// got the first event ever in the scan, use it for all offsets
	if (evtcnt == 1) {
		History->SetVeryFirstTime(RawEvents.front().GetTimeStamp());
	}

	if (evtcnt > 1) {
		const auto& OldEvents = History->GetOldestEventSummary()->GetRawEvents();
		historyts = RawEvents.front().GetTimeStamp() - OldEvents.front().GetTimeStamp();

		const auto& PrevEvent = History->GetPreviousEventSummary(1)->GetRawEvents();
		historydelta = RawEvents.front().GetTimeStamp() - PrevEvent.front().GetTimeStamp();
		historyspacing = RawEvents.front().GetTimeStamp() - PrevEvent.back().GetTimeStamp();
	}

	HistogramManager->Fill(this->RawPlots.Event_Size, evtsize);
	HistogramManager->Fill(this->RawPlots.Event_Width, deltats);
	HistogramManager->Fill(this->RawPlots.Event_Scale->Get(), deltats, evtsize);
	HistogramManager->Fill(this->RawPlots.Event_Delta, historydelta);
	HistogramManager->Fill(this->RawPlots.Event_Spacing, historyspacing);
	HistogramManager->Fill(this->RawPlots.History_Width, historyts * 1.0e-3);

	auto Raw = this->RawPlots.Raw;
	auto InternalRaw = this->RawPlots.InternalRaw;
	auto IntegralRaw = this->RawPlots.IntegralRaw;

	auto Scalar = this->RawPlots.Scalar;
	auto Scalar_M = this->RawPlots.Scalar_M;
	auto Scalar_5M = this->RawPlots.Scalar_5M;

	auto Cal = this->RawPlots.Cal;
	auto InternalCal = this->RawPlots.InternalCal;
	auto IntegralCal = this->RawPlots.IntegralCal;

	auto Event_Mult = this->RawPlots.Event_Mult;
	auto Event_TDiff = this->RawPlots.Event_TDiff;

	auto Trace_Size = this->RawPlots.Trace_Size;

	auto Total_Rate = this->RawPlots.Total_Rate;
	auto Total_Rate_M = this->RawPlots.Total_Rate_M;
	auto Total_Rate_5M = this->RawPlots.Total_Rate_5M;

	auto Total_Pileup = this->RawPlots.Total_Pileup;

	auto Total_Saturate = this->RawPlots.Total_Saturate;

	auto Total_Hits = this->RawPlots.Total_Hits;

	const auto& QDCs = this->RawPlots.QDCs;

	for (const auto& evt : RawEvents) {
		auto gChanID = evt.GetGlobalChannelID();
		auto gBoardID = evt.GetGlobalBoardID();

		if ((this->Hits[gChanID])++ == 0) {
			this->HitChannels.push_back(gChanID);
		}

		auto scalartime = 1.0e-9 * (evt.GetTimeStamp() - this->FirstTimeStamp);
		auto scalartime_m = scalartime / 60.0;
		auto scalartime_5m = scalartime_m / 5.0;

		int rate_y = scalartime / scalarsize;
		int rate_x = static_cast<int>(scalartime) % scalarsize;
		int rate_m_y = scalartime_m / scalarsize;
		int rate_m_x = static_cast<int>(scalartime_m) % scalarsize;
		int rate_5m_y = scalartime_5m / scalarsize;
		int rate_5m_x = static_cast<int>(scalartime_5m) % scalarsize;

		Raw->Get()->Fill(evt.GetRawEnergyWRandom(), gChanID);
		InternalRaw->Get()->Fill(evt.GetInternalFilterRaw(), gChanID);
		IntegralRaw->Get()->Fill(evt.GetInternalIntegralRaw(), gChanID);

		Scalar->Get()->Fill(scalartime, gChanID);
		Scalar_M->Get()->Fill(scalartime_m, gChanID);
		Scalar_5M->Get()->Fill(scalartime_5m, gChanID);

		Event_TDiff->Get()->Fill(gChanID, evt.GetTimeStamp() - RawEvents.front().GetTimeStamp());

		Cal->Get()->Fill(evt.GetEnergy(), gChanID);
		InternalCal->Get()->Fill(evt.GetInternalFilterEnergy(), gChanID);
		IntegralCal->Get()->Fill(evt.GetInternalIntegralEnergy(), gChanID);

		Event_Mult->Get()->Fill(gChanID, evtsize);

		Trace_Size->Get()->Fill(gChanID, evt.GetRawTrace().size());

		Total_Rate->Get()->Fill(rate_x, rate_y);
		Total_Rate_M->Get()->Fill(rate_m_x, rate_m_y);
		Total_Rate_5M->Get()->Fill(rate_5m_x, rate_5m_y);

		if (evt.GetPileup()) {
			Total_Pileup->Get()->Fill(gBoardID, evt.GetChannel());
		}

		if (evt.GetSaturation()) {
			Total_Saturate->Get()->Fill(gBoardID, evt.GetChannel());
		}

		Total_Hits->Get()->Fill(gBoardID, evt.GetChannel());

		const auto& qdcs = evt.GetRawQDCSums();
		for (size_t ii = 0; ii < qdcs.size(); ++ii) {
			QDCs[ii]->Get()->Fill(qdcs[ii], gChanID);
		}
	}

	// only the channels that fired are filled here, the events in which a channel had no hits are added to
	// its zero bin once at the end of the scan by FinalizeRawPlots (filling every channel every event was
	// one ROOT fill per channel in the map per event)
	auto Channel_Hits = this->RawPlots.Channel_Hits;
	for (const auto& gcid : this->HitChannels) {
		Channel_Hits->Get()->Fill(gcid, this->Hits[gcid]);
		++(this->EventsWithHits[gcid]);
	}
	++(this->RawEventCount);
}

void ProcessorList::FinalizeRawPlots(PLOTS::PlotRegistry* HistogramManager) {
	// equivalent to calling Channel_Hits->Fill(channel, 0) once for every event in which the channel had no hits,
	// bin contents, statistics and entries are updated as unit weight fills would do
	auto Channel_Hits = HistogramManager->GetPlot<TH2*>("Channel_Hits");
	double stats[TH1::kNstat] = {0.0};
	Channel_Hits->GetStats(stats);
	double entries = Channel_Hits->GetEntries();
	for (size_t ii = 0; ii < this->EventsWithHits.size(); ++ii) {
		double zeros = static_cast<double>(this->RawEventCount - this->EventsWithHits[ii]);
		if (zeros <= 0.0) {
			continue;
		}
		double x = static_cast<double>(ii);
		Channel_Hits->AddBinContent(Channel_Hits->FindBin(x, 0.0), zeros);
		stats[0] += zeros;         // sum of weights
		stats[1] += zeros;         // sum of weights squared
		stats[2] += zeros * x;     // sum of w*x
		stats[3] += zeros * x * x; // sum of w*x*x, the y = 0 terms add nothing
		entries += zeros;
	}
	Channel_Hits->PutStats(stats);
	Channel_Hits->SetEntries(entries);
}

void ProcessorList::Finalize() {
	std::set<std::string> names;
	for (const auto& proc : this->known_processors) {
		names.insert(proc->GetProcessorName());
	}
	bool HasRootDev = names.find("RootDevProcessor") != names.end();
	bool EXPMode = true;
	if (this->known_processors.size() == 2 and HasRootDev) {
		this->console->critical("Found RootDevProcessor and one other, staying in experiment processor mode");
	} else if (this->known_processors.size() != 1) {
		EXPMode = false;
		this->console->critical("Found Multiple Processors other than RootDev, disabling experiment processor mode");
	} else {
		this->console->critical("Found exactly 1 processor, staying in experiment processor mode");
		EXPMode = true;
	}
	if (not EXPMode) {
		this->console->critical("Not in experiment processor mode, notifying all processors declared");
		for (auto& proc : this->known_processors) {
			proc->ToggleExpProcessorMode();
		}
	}
	for (auto& anal : this->known_analyzers) {
		anal->Finalize();
	}
	for (auto& proc : this->known_processors) {
		proc->Finalize();
	}
}

void ProcessorList::CleanupTrees() {
	for (auto& proc : this->known_processors)
		proc->CleanupTree();
}

const std::vector<std::shared_ptr<Processor>>& ProcessorList::GetProcessors() const {
	return this->known_processors;
}

const std::vector<std::shared_ptr<Analyzer>>& ProcessorList::GetAnalyzers() const {
	return this->known_analyzers;
}
