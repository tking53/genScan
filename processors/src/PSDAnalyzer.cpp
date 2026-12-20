#include "PSDAnalyzer.hpp"

#include <stdexcept>
#include <utility>

PSDAnalyzer::PSDAnalyzer(const std::string& log)
	: Analyzer(log, "PSDAnalyzer", {}) {
	this->h2dsettings = {
		{1000, {1000, 0.0, 1.0, 512, 0, 512.0}},
		{1001, {16384, 0.0, 131072.0, 512, 0, 512.0}},
		{1002, {NUM_REJECT, 0.0, static_cast<double>(NUM_REJECT), 512, 0, 512.0}},
		{1003, {800, -20.0, 20.0, 512, 0, 512.0}},
	};
	this->Rejected.assign(NUM_REJECT, 0);
	this->NumPSD = 0;
	this->HasBands = false;
	this->NumLLR = 0;
	this->NumNoLLR = 0;
}

PSDAnalyzer::~PSDAnalyzer() {
	this->console->info("Hits with a PSD : {}", this->NumPSD);
	this->console->info("Hits without a PSD : saturated {}, no trace {}, no pulse in the peak window {}, gates outside of the trace {}",
			    this->Rejected[SATURATED], this->Rejected[NO_TRACE], this->Rejected[NO_PULSE], this->Rejected[OUTSIDE]);
	if (this->HasBands) {
		this->console->info("Hits with a neutron likelihood (llr) : {}, with a PSD but without llr : {}", this->NumLLR, this->NumNoLLR);
	}
}

[[maybe_unused]] bool PSDAnalyzer::PreProcess([[maybe_unused]] EventHistoryManager* eventhistory, [[maybe_unused]] PLOTS::PlotRegistry* hismanager, [[maybe_unused]] CUTS::CutRegistry* cutmanager) {
	Analyzer::PreProcess();

	auto PSD_1000 = hismanager->GetPlot<TH2*>("PSD_1000");
	auto PSD_1001 = hismanager->GetPlot<TH2*>("PSD_1001");
	auto PSD_1002 = hismanager->GetPlot<TH2*>("PSD_1002");
	auto PSD_1003 = hismanager->GetPlot<TH2*>("PSD_1003");

	for (const auto& key : this->Types) {
		eventhistory->GetCurrentEventSummary()->GetDetectorSummary(this->AllDefaultRegex[key], this->SummaryData);
		for (auto& evt : this->SummaryData) {
			for (auto& s : this->Settings) {
				boost::smatch cmapmatch;
				if (not boost::regex_match(evt->GetCMapID(), cmapmatch, s.re, boost::regex_constants::match_continuous)) {
					continue;
				}
				// the first matching settings node is used
				auto gcid = evt->GetGlobalChannelID();
				int reason = -1;
				if (evt->GetSaturation()) {
					reason = SATURATED;
				} else {
					switch (s.psd.Run(evt->GetRawTrace())) {
						case TracePSD::NO_TRACE:
							reason = NO_TRACE;
							break;
						case TracePSD::NO_CROSSING:
							reason = NO_PULSE;
							break;
						case TracePSD::OUTSIDE:
							reason = OUTSIDE;
							break;
						default:
							break;
					}
				}
				if (reason >= 0) {
					++(this->Rejected[reason]);
					PSD_1002->Fill(reason, gcid);
					break;
				}
				evt->SetTracePSD(s.psd.GetPSD());
				++(this->NumPSD);
				PSD_1000->Fill(s.psd.GetPSD(), gcid);
				PSD_1001->Fill(s.psd.GetTotal(), gcid);
				if (s.psd.GetLLR() > -999.0) {
					evt->SetTraceLLR(s.psd.GetLLR());
					++(this->NumLLR);
					PSD_1003->Fill(s.psd.GetLLR(), gcid);
				} else {
					++(this->NumNoLLR);
				}
				break;
			}
		}
	}
	Analyzer::EndProcess();
	return true;
}

[[maybe_unused]] bool PSDAnalyzer::Process([[maybe_unused]] EventHistoryManager* eventhistory, [[maybe_unused]] PLOTS::PlotRegistry* hismanager, [[maybe_unused]] CUTS::CutRegistry* cutmanager) {
	return true;
}

[[maybe_unused]] bool PSDAnalyzer::PostProcess([[maybe_unused]] EventHistoryManager* eventhistory, [[maybe_unused]] PLOTS::PlotRegistry* hismanager, [[maybe_unused]] CUTS::CutRegistry* cutmanager) {
	return true;
}

void PSDAnalyzer::Init(const pugi::xml_node& config) {
	console->info("Init called with pugi::xml_node");

	std::string additional_types = config.attribute("included_types").as_string("");
	if (additional_types.empty()) {
		this->console->error("Missing included_types tag in xml tag for PSDAnalyzer");
		throw std::runtime_error("Missing included_types tag in xml tag for PSDAnalyzer");
	} else {
		this->InsertAdditionalTypes(additional_types);
	}

	for (pugi::xml_node settings = config.child("settings"); settings; settings = settings.next_sibling("settings")) {
		auto re = this->GenerateRegex(settings.attribute("Crate").as_string("[\\d]"), settings.attribute("Module").as_string("[\\d]"), settings.attribute("Channel").as_string("[\\d]"));
		this->console->info("Found settings node regex:{}", re.str());

		// everything except for the channel is in the Parameters node
		for (const char* name : {"baseline", "min", "max", "begin", "tail", "end", "step", "weights", "threshold", "polarity"}) {
			if (not settings.attribute(name).empty()) {
				this->console->error("The {} attribute has to be in a Parameters node inside of the PSDAnalyzer settings, not in the settings tag", name);
				throw std::runtime_error(std::string("PSDAnalyzer settings : ") + name + " has to be in the Parameters node");
			}
		}
		const pugi::xml_node parameters = settings.child("Parameters");
		if (parameters.empty()) {
			this->console->error("Missing Parameters node in PSDAnalyzer settings, GenPSDOptimizer prints the whole node");
			throw std::runtime_error("Missing Parameters node in PSDAnalyzer settings");
		}

		double threshold = parameters.attribute("threshold").as_double(0.0);
		std::string polstr = parameters.attribute("polarity").as_string("auto");
		int polarity = 0;
		if (polstr == "positive" or polstr == "+1" or polstr == "1") {
			polarity = 1;
		} else if (polstr == "negative" or polstr == "-1") {
			polarity = -1;
		} else if (polstr != "auto") {
			throw std::runtime_error("PSDAnalyzer polarity must be auto, positive or negative, got " + polstr);
		}

		PSDWeights weights;
		PSDWeights::FileSettings pulse;
		std::string weightfile = parameters.attribute("weights").as_string("");
		if (weightfile.empty()) {
			for (const char* name : {"baseline", "min", "max", "begin", "tail", "end"}) {
				if (parameters.attribute(name).empty()) {
					this->console->error("Missing {} attribute in the Parameters node of the PSDAnalyzer settings, GenPSDOptimizer prints the whole node", name);
					throw std::runtime_error(std::string("Missing ") + name + " attribute in the Parameters node of the PSDAnalyzer settings");
				}
			}
			pulse.step = parameters.attribute("step").as_int(1);
			pulse.baseline = parameters.attribute("baseline").as_int();
			pulse.min = parameters.attribute("min").as_uint();
			pulse.max = parameters.attribute("max").as_uint();
			weights = PSDWeights::Gate(parameters.attribute("begin").as_double(), parameters.attribute("tail").as_double(), parameters.attribute("end").as_double());
			this->console->info("Gate : begin {} tail {} end {}", parameters.attribute("begin").as_double(), parameters.attribute("tail").as_double(), parameters.attribute("end").as_double());
		} else {
			// the weights only fit to the settings they were made with, so these come from the file as well
			weights = PSDWeights::Read(weightfile, pulse);
			auto compare = [&](const char* name, double infile) {
				auto attribute = parameters.attribute(name);
				if (not attribute.empty() and attribute.as_double() != infile) {
					this->console->warn("{}=\"{}\" in the xml is not used, {} was made with {}", name, attribute.as_string(), weightfile, infile);
				}
			};
			compare("step", pulse.step);
			compare("baseline", pulse.baseline);
			compare("min", pulse.min);
			compare("max", pulse.max);
			compare("begin", weights.begin);
			compare("end", weights.end);
			this->console->info("Weights : {} slices for {} pulse sizes from {}", weights.edges.size() - 1, weights.integrals.size(), weightfile);
			if (weights.bands.empty()) {
				this->console->info("{} has no bands, there is no neutron likelihood (llr) for these channels", weightfile);
			} else {
				this->console->info("Neutron likelihood (llr) : {} bands, for pulses with a total integral above {}", weights.bands.size(), weights.llrmin);
				this->HasBands = true;
			}
		}
		this->console->info("baseline {} peak window [{}, {}) step {} threshold {} polarity {}", pulse.baseline, pulse.min, pulse.max, pulse.step, threshold, polstr);
		this->Settings.push_back(PSDSettings{re, TracePSD(weights, pulse.baseline, pulse.min, pulse.max, pulse.step, threshold, polarity)});
	}

	if (this->Settings.empty()) {
		this->console->error("Missing settings node");
		throw std::runtime_error("Missing settings node in PSDAnalyzer");
	}

	this->LoadHistogramSettings(config);
}

void PSDAnalyzer::Finalize() {
	this->console->info("{} has been finalized", this->AnalyzerName);
}

void PSDAnalyzer::DeclarePlots(PLOTS::PlotRegistry* hismanager) const {
	hismanager->RegisterPlot<TH2D>("PSD_1000", "PSD from the trace; PSD (arb.); Global Channel Number (arb.)", this->h2dsettings.at(1000));
	hismanager->RegisterPlot<TH2D>("PSD_1001", "Total integral; Integral (ADC * samples); Global Channel Number (arb.)", this->h2dsettings.at(1001));
	hismanager->RegisterPlot<TH2D>("PSD_1002", "Hits without PSD; Reason (0 saturated, 1 no trace, 2 no pulse, 3 gates outside of trace); Global Channel Number (arb.)", this->h2dsettings.at(1002));
	hismanager->RegisterPlot<TH2D>("PSD_1003", "Neutron likelihood from the trace; ln(neutron / gamma); Global Channel Number (arb.)", this->h2dsettings.at(1003));
	console->info("Finished Declaring Plots");
}

void PSDAnalyzer::InsertAdditionalTypes(const std::string& typestring) {
	std::set<std::string> typelist = {};
	std::regex word_regex("(\\w+)");
	auto words_begin = std::sregex_iterator(typestring.begin(), typestring.end(), word_regex);
	auto words_end = std::sregex_iterator();
	for (std::sregex_iterator i = words_begin; i != words_end; ++i) {
		std::smatch match = *i;
		typelist.insert(match.str());
	}
	for (const auto& t : typelist) {
		this->AssociateType(t);
	}
}

boost::regex PSDAnalyzer::GenerateRegex(const std::string& cratestr, const std::string& modstr, const std::string& channelstr) {
	auto re = Analyzer::GenerateRegex(cratestr, modstr, channelstr);
	auto result = this->KnownSettings.insert(re);
	if (not result.second) {
		this->console->error("duplicate settings tag found for Crate=\"{}\" Module=\"{}\" Channel=\"{}\"", cratestr, modstr, channelstr);
		throw std::runtime_error("duplicate settings found in PSDAnalyzer settings tag");
	}
	return re;
}
