#include "DeuteratedLiquidScintillatorProcessor.hpp"
#include "CutManager.hpp"
#include "DeuteratedLiquidScintStruct.hpp"
#include "EventSummary.hpp"
#include "HistogramManager.hpp"
#include <TTree.h>
#include <stdexcept>
#include <string>

DeuteratedLiquidScintillatorProcessor::DeuteratedLiquidScintillatorProcessor(const std::string& log)
	: Processor(log, "DeuteratedLiquidScintillatorProcessor", {"dls"}) {

	this->h1dsettings = {
		{9000, {1000, 0.0, 5000.0}},
		{9001, {1000, 0.0, 5000.0}},
	};

	this->h2dsettings = {
		// Energy plots (we ignore the yaxis limits)
		{1000, {4096, 0, 4096, -1, -1, -1}},
		// PSD plots (we ignore the yaxis limits)
		{1001, {1000, 0, 1.0, -1, -1, -1}},
		// Trace Max plots (we ignore the yaxis limits)
		{1002, {16384,0, 16384, -1, -1, -1}},
		// LLR plots (we ignore the yaxis limits)
		{1003, {2000, -10, 10, -1, -1, -1}},
		// rawEnergy/TraceMax (we ignore the yaxis limits)
		{1004, {1000, 0, 1, -1, -1, -1}},
		// Trace Max vs rawEnergy 
		{2000, {16384,0, 16384, 4096, 0, 4096}},
		// PSD vs Energy plots
		{3000, {8192, 0, 8192, 1000, 0, 1.0}},
		// PSD vs rawEnergy/TraceMax 
		{4000, {1000, 0, 1.0, 1000, 0, 1.0}},
		// LLR vs Energy plots 
		{5000, {8192, 0, 8192, 2000, -10, 10}},
		// LLR vs PSD plots
		{6000, {1000, 0, 1.0, 2000, -10, 10}},
		// LLR vs PSD plots
		{7000, {1000, 0, 1.0, 2000, -10, 10}},
		};

	this->UseTracePSD = false;
	this->NumTracePSD = 0;
	this->NumNoTracePSD = 0;
}

DeuteratedLiquidScintillatorProcessor::~DeuteratedLiquidScintillatorProcessor() {
	if (this->UseTracePSD) {
		this->console->info("Hits with a PSD from the trace : {}, without (not in the PSD plots) : {}", this->NumTracePSD, this->NumNoTracePSD);
		if (this->NumTracePSD == 0 and this->NumNoTracePSD > 0) {
			this->console->error("psd_source is \"trace\" but no hit has a PSD, the xml needs a WaveformAnalyzer with a TracePSD node for these channels");
		}
	}
}

[[maybe_unused]] bool DeuteratedLiquidScintillatorProcessor::PreProcess(EventHistoryManager* eventhistory, [[maybe_unused]] PLOTS::PlotRegistry* hismanager, [[maybe_unused]] CUTS::CutRegistry* cutmanager) {
	Processor::PreProcess();

	auto summary = eventhistory->GetCurrentEventSummary();
	summary->GetDetectorSummary(this->AllDefaultRegex["dls"], this->SummaryData);
	for (const auto& evt : this->SummaryData) {
		auto detpos = std::stoi(evt->GetGroup());
		if (detpos < 0 or detpos >= this->NumScintillator) {
			throw std::runtime_error("DeuteratedLiquidScintillatorProcessor found a hit with group " + std::to_string(detpos) + " but only has " + std::to_string(this->NumScintillator) + " detectors, check number in the xml");
		}
		// no fall back to the digitizer for hits without a trace PSD, the two are on different scales
		double psd;
		if (this->UseTracePSD) {
			psd = evt->GetTracePSD();
			if (psd == -999.0) {
				++(this->NumNoTracePSD);
			} else {
				++(this->NumTracePSD);
			}
		} else {
			psd = 1.0 - evt->GetQDC(this->psd_idx) / evt->GetEnergy();
		}
		const double energy = evt->GetEnergy();
		const double rawenergy = evt->GetRawEnergyWRandom();
		const double tmax = std::abs(evt->GetBaselineSubtractedPSDBoundedMaxValue());
		const double llr = this->UseTracePSD ? evt->GetTraceLLR() : -999.0;
		hismanager->Fill("DLS_1000", energy, detpos);
		hismanager->Fill("DLS_1001", psd, detpos);
		hismanager->Fill("DLS_1002", tmax, detpos);
		hismanager->Fill("DLS_1003", llr, detpos);
		hismanager->Fill("DLS_1004", rawenergy/tmax, detpos);
		hismanager->Fill("DLS_2000_" + std::to_string(detpos), tmax, rawenergy);
		hismanager->Fill("DLS_3000_" + std::to_string(detpos), energy, psd);
		hismanager->Fill("DLS_4000_" + std::to_string(detpos), rawenergy/tmax, psd);
		hismanager->Fill("DLS_5000_" + std::to_string(detpos), energy, llr);
		hismanager->Fill("DLS_6000_" + std::to_string(detpos), psd, llr);
		hismanager->Fill("DLS_7000_" + std::to_string(detpos), rawenergy/tmax, llr);
		const auto& pileup = evt->GetTracePileup();
		this->data.push_back({psd, energy, evt->GetTimeStamp(), tmax, evt->GetSaturation(), evt->GetPileup(), evt->GetSubType(), evt->GetGroup(), evt->GetTags(), detpos, llr, pileup.Total(), pileup.after > 0 ? pileup.distance[0] : -1.0f});

		if (this->NeutronPSDCutExists[detpos]) {
			std::string currcutid = "NeutronPSD_"+std::to_string(detpos);
			if (cutmanager->IsWithin(currcutid, energy, psd)) {
				hismanager->Fill("DLS_9000_" + std::to_string(detpos), energy);
			} else {
				hismanager->Fill("DLS_9001_" + std::to_string(detpos), energy);
			}
		}
	}

	Processor::EndProcess();
	return true;
}

[[maybe_unused]] bool DeuteratedLiquidScintillatorProcessor::Process([[maybe_unused]] EventHistoryManager* eventhistory, [[maybe_unused]] PLOTS::PlotRegistry* hismanager, [[maybe_unused]] CUTS::CutRegistry* cutmanager) {
	return true;
}

[[maybe_unused]] bool DeuteratedLiquidScintillatorProcessor::PostProcess([[maybe_unused]] EventHistoryManager* eventhistory, [[maybe_unused]] PLOTS::PlotRegistry* hismanager, [[maybe_unused]] CUTS::CutRegistry* cutmanager) {
	// the tree is filled after this, CleanupTree clears the hits
	return true;
}

void DeuteratedLiquidScintillatorProcessor::Init(const pugi::xml_node& config) {
	this->console->info("Init called with pugi::xml_node");

	this->NumScintillator = config.attribute("number").as_int(1);
	this->psd_idx = config.attribute("psd_idx").as_ullong(0);
	std::string source = config.attribute("psd_source").as_string("digitizer");
	if (source != "digitizer" and source != "trace") {
		throw std::runtime_error("DeuteratedLiquidScintillatorProcessor psd_source must be digitizer or trace, got " + source);
	}
	this->UseTracePSD = source == "trace";
	this->console->info("PSD from the {}", this->UseTracePSD ? "trace (PSDAnalyzer)" : "digitizer (1 - QDC/Energy)");

	this->LoadHistogramSettings(config);
	this->LoadCustomCuts(config);

	for (int ii = 0; ii < this->NumScintillator; ++ii) {
		this->NeutronPSDCutExists.push_back(this->customcuts.find("NeutronPSD_"+std::to_string(ii)) != this->customcuts.end());
	}
}

void DeuteratedLiquidScintillatorProcessor::Finalize() {
	this->console->info("{} has been finalized", this->ProcessorName);
}

void DeuteratedLiquidScintillatorProcessor::DeclarePlots(PLOTS::PlotRegistry* hismanager) {

	auto override_settings = [](auto& settings, const auto& ns) {
		settings.nbinsy = ns;
		settings.ylow = 0;
		settings.yhigh = ns;
	};

	override_settings(this->h2dsettings.at(1000), this->NumScintillator);
	override_settings(this->h2dsettings.at(1001), this->NumScintillator);
	override_settings(this->h2dsettings.at(1002), this->NumScintillator);
	override_settings(this->h2dsettings.at(1003), this->NumScintillator);
	override_settings(this->h2dsettings.at(1004), this->NumScintillator);

	// DeuteratedLiquidScintillator diagnostic plots, always want these no matter what
	hismanager->RegisterPlot<TH2D>("DLS_1000", "Scintillator Energies; Energy (keV); Scintillator number (arb.)", this->h2dsettings.at(1000));
	hismanager->RegisterPlot<TH2D>("DLS_1001", "Scintillator PSDs; PSD (arb.); Scintillator number (arb.)", this->h2dsettings.at(1001));
	hismanager->RegisterPlot<TH2D>("DLS_1002", "Scintillator Trace Max; Trace Max (arb.); Scintillator number (arb.)", this->h2dsettings.at(1002));
	hismanager->RegisterPlot<TH2D>("DLS_1003", "Scintillator LLR; LLR (arb.); Scintillator number (arb.)", this->h2dsettings.at(1003));
	hismanager->RegisterPlot<TH2D>("DLS_1004", "Scintillator rawEnergy/TraceMax; rawEnergy/TraceMax (arb.); Scintillator number (arb.)", this->h2dsettings.at(1004));
	for ( int ii = 0; ii < this->NumScintillator; ++ii ) {
		std::string name = "DLS_2000_"+std::to_string(ii);
		std::string title = "Scintillator " + std::to_string(ii) + " raw Energy v Trace Max; Trace Max (arb.); Energy (arb.)";
		hismanager->RegisterPlot<TH2D>(name,title,this->h2dsettings.at(2000));
		
		name = "DLS_3000_"+std::to_string(ii);
		title = "Scintillator " + std::to_string(ii) + " PSD v Energy; Energy (keV); PSD (arb.)";
		hismanager->RegisterPlot<TH2D>(name,title,this->h2dsettings.at(3000));
		
		name = "DLS_4000_"+std::to_string(ii);
		title = "Scintillator " + std::to_string(ii) + " PSD v rawEnergy/TraceMax; TPSD (arb.); PSD (arb.)";
		hismanager->RegisterPlot<TH2D>(name,title,this->h2dsettings.at(4000));
		
		name = "DLS_5000_"+std::to_string(ii);
		title = "Scintillator " + std::to_string(ii) + " LLR v Energy; Energy (keV); LLR (arb.)";
		hismanager->RegisterPlot<TH2D>(name,title,this->h2dsettings.at(5000));

		name = "DLS_6000_"+std::to_string(ii);
		title = "Scintillator " + std::to_string(ii) + " LLR v PSD; PSD (arb.); LLR (arb.)";
		hismanager->RegisterPlot<TH2D>(name,title,this->h2dsettings.at(6000));

		name = "DLS_7000_"+std::to_string(ii);
		title = "Scintillator " + std::to_string(ii) + " LLR v rawEnergy/TraceMax; TPSD (arb.); LLR (arb.)";
		hismanager->RegisterPlot<TH2D>(name,title,this->h2dsettings.at(7000));
	
		name = "DLS_9000_"+std::to_string(ii);
		title = "Scintillator " + std::to_string(ii) + " Neutron Energy; Energy (keVee)";
		hismanager->RegisterPlot<TH1D>(name,title,this->h1dsettings.at(9000)); 
	
		name = "DLS_9001_"+std::to_string(ii);
		title = "Scintillator " + std::to_string(ii) + " Not Neutron Energy; Energy (keVee)";
		hismanager->RegisterPlot<TH1D>(name,title,this->h1dsettings.at(9001)); 
	}
	this->console->info("Finished Declaring Plots");
}

void DeuteratedLiquidScintillatorProcessor::RegisterTree([[maybe_unused]] std::unordered_map<std::string, TTree*>& outputtrees) {
	this->OutputTree = new TTree("DeutLS", "DeuteratedLiquidScintillator Processor output");
	this->OutputTree->Branch("arr", &(this->data));
	outputtrees[this->ProcessorName] = this->OutputTree;
}

void DeuteratedLiquidScintillatorProcessor::CleanupTree() {
	this->data.clear();
}

const std::vector<ProcessorStruct::DLS>& DeuteratedLiquidScintillatorProcessor::GetHits() const {
	return this->data;
}

int DeuteratedLiquidScintillatorProcessor::GetNumScintillators() const {
	return this->NumScintillator;
}
