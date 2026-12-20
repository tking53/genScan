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

	this->h2dsettings = {
		// Energy plots (we ignore the yaxis limits)
		{1000, {4096, 0, 4096, -1, -1, -1}},
		// PSD plots (we ignore the yaxis limits)
		{2000, {1000, 0, 1.0, -1, -1, -1}},
		// Trace Max plots (we ignore the yaxis limits)
		{4000, {16384,0, 16384, -1, -1, -1}},
		// PSD plots
		{3000, {8192, 0, 8192, 1000, 0, 1.0}},
		};

	this->UseTracePSD = false;
	this->NumTracePSD = 0;
	this->NumNoTracePSD = 0;
}

DeuteratedLiquidScintillatorProcessor::~DeuteratedLiquidScintillatorProcessor() {
	if (this->UseTracePSD) {
		this->console->info("Hits with a PSD from the trace : {}, without (not in the PSD plots) : {}", this->NumTracePSD, this->NumNoTracePSD);
		if (this->NumTracePSD == 0 and this->NumNoTracePSD > 0) {
			this->console->error("psd_source is \"trace\" but no hit has a PSD, the xml needs a PSDAnalyzer with settings for these channels");
		}
	}
}

[[maybe_unused]] bool DeuteratedLiquidScintillatorProcessor::PreProcess(EventHistoryManager* eventhistory, [[maybe_unused]] PLOTS::PlotRegistry* hismanager, [[maybe_unused]] CUTS::CutRegistry* cutmanager) {
	Processor::PreProcess();

	auto summary = eventhistory->GetCurrentEventSummary();
	summary->GetDetectorSummary(this->AllDefaultRegex["dls"], this->SummaryData);
	for (const auto& evt : this->SummaryData) {
		auto detpos = std::stoi(evt->GetGroup());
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
		// every hit goes into the plots, the tree and the getters keep the last one of each detector
		const double energy = evt->GetEnergy();
		const double tmax = std::abs(evt->GetBaselineSubtractedPSDBoundedMaxValue());
		hismanager->Fill("DLS_1000", energy, detpos);
		hismanager->Fill("DLS_2000", psd, detpos);
		hismanager->Fill("DLS_4000", tmax, detpos);
		hismanager->Fill("DLS_3000_" + std::to_string(detpos), energy, psd);
		this->data[detpos] = {psd, energy, evt->GetTimeStamp(), tmax, evt->GetSaturation(), evt->GetPileup(), evt->GetSubType(), evt->GetGroup(), evt->GetTags()};
	}

	// quick transfer to root
	for (const auto& e : this->data) {
		this->rdata.push_back(e);
	}

	Processor::EndProcess();
	return true;
}

[[maybe_unused]] bool DeuteratedLiquidScintillatorProcessor::Process([[maybe_unused]] EventHistoryManager* eventhistory, [[maybe_unused]] PLOTS::PlotRegistry* hismanager, [[maybe_unused]] CUTS::CutRegistry* cutmanager) {
	return true;
}

[[maybe_unused]] bool DeuteratedLiquidScintillatorProcessor::PostProcess([[maybe_unused]] EventHistoryManager* eventhistory, [[maybe_unused]] PLOTS::PlotRegistry* hismanager, [[maybe_unused]] CUTS::CutRegistry* cutmanager) {
	this->Reset();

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
	this->rdata = std::vector<ProcessorStruct::DLS>(this->NumScintillator,ProcessorStruct::DEFAULT_DLS_STRUCT);

	this->LoadHistogramSettings(config);
	this->LoadCustomCuts(config);
}

void DeuteratedLiquidScintillatorProcessor::Finalize() {
	this->data = std::vector<ProcessorStruct::DLS>(this->NumScintillator,ProcessorStruct::DEFAULT_DLS_STRUCT);
	this->console->info("{} has been finalized", this->ProcessorName);
}

void DeuteratedLiquidScintillatorProcessor::DeclarePlots(PLOTS::PlotRegistry* hismanager) {

	auto override_settings = [](auto& settings, const auto& ns) {
		settings.nbinsy = ns;
		settings.ylow = 0;
		settings.yhigh = ns;
	};

	override_settings(this->h2dsettings.at(1000), this->NumScintillator);
	override_settings(this->h2dsettings.at(2000), this->NumScintillator);
	override_settings(this->h2dsettings.at(4000), this->NumScintillator);

	// DeuteratedLiquidScintillator diagnostic plots, always want these no matter what
	hismanager->RegisterPlot<TH2D>("DLS_1000", "Scintillator Energies; Energy (keV); Scintillator number (arb.)", this->h2dsettings.at(1000));
	hismanager->RegisterPlot<TH2D>("DLS_2000", "Scintillator PSDs; PSD (arb.); Scintillator number (arb.)", this->h2dsettings.at(2000));
	hismanager->RegisterPlot<TH2D>("DLS_4000", "Scintillator Trace Max; Trace Max (arb.); Scintillator number (arb.)", this->h2dsettings.at(4000));
	for ( int ii = 0; ii < this->NumScintillator; ++ii ) {
		std::string name = "DLS_3000_"+std::to_string(ii);
		std::string title = "Scintillator " + std::to_string(ii) + " PSD v Energy; Energy (keV); PSD (arb.)";
		hismanager->RegisterPlot<TH2D>(name,title,this->h2dsettings.at(3000));
	}
	this->console->info("Finished Declaring Plots");
}

void DeuteratedLiquidScintillatorProcessor::RegisterTree([[maybe_unused]] std::unordered_map<std::string, TTree*>& outputtrees) {
	this->OutputTree = new TTree("DeutLS", "DeuteratedLiquidScintillator Processor output");
	this->OutputTree->Branch("arr", &(this->rdata));
	outputtrees[this->ProcessorName] = this->OutputTree;
}

void DeuteratedLiquidScintillatorProcessor::CleanupTree() {
	this->rdata.clear();
}

void DeuteratedLiquidScintillatorProcessor::Reset() {
	for (int ii = 0; ii < this->NumScintillator; ++ii) {
		this->data[ii] = {-999.0,0.0,-1.0,-1.0,false,false};
	}
}

double DeuteratedLiquidScintillatorProcessor::GetPSD(int idx) const {
	return this->data[idx].psd;
}

double DeuteratedLiquidScintillatorProcessor::GetEnergy(int idx) const {
	return this->data[idx].energy;
}

double DeuteratedLiquidScintillatorProcessor::GetScintillatorFireTime(int idx) const {
	return this->data[idx].ts;
}

double DeuteratedLiquidScintillatorProcessor::GetTraceMax(int idx) const {
	return this->data[idx].tmax;
}

bool DeuteratedLiquidScintillatorProcessor::DidScintillatorPileup(int idx) const {
	return this->data[idx].pileup;
}

bool DeuteratedLiquidScintillatorProcessor::DidScintillatorSaturate(int idx) const {
	return this->data[idx].saturate;
}

int DeuteratedLiquidScintillatorProcessor::GetNumScintillators() const {
	return this->NumScintillator;
}
