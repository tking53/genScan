#include "WaveformAnalyzer.hpp"

#include <algorithm>
#include <regex>
#include <stdexcept>

#include "BaselineAnalyzer.hpp"
#include "CMAAnalyzer.hpp"
#include "DerivativeAnalyzer.hpp"
#include "FitAnalyzer.hpp"
#include "FixedPSDAnalyzer.hpp"
#include "PostBaselineAnalyzer.hpp"
#include "PSDAnalyzer.hpp"
#include "QDCAnalyzer.hpp"
#include "TimingAnalyzer.hpp"
#include "PileupAnalyzer.hpp"

namespace {
	/// nodes and attributes of older xmls, and what to write now
	const std::map<std::string, std::string> OldNames = {
		{"PreTrigger", "<Baseline min=\"..\" max=\"..\" polarity=\"positive\" />"},
		{"PostTrigger", "<PostBaseline min=\"..\" max=\"..\" />"},
		{"PSD", "<FixedPSD begin=\"..\" middle=\"..\" end=\"..\" />, or <TracePSD ... /> for gates relative to the pulse"},
		{"FitSettings", "<Fit name=\"..\" min=\"..\" max=\"..\">"},
		{"Parameters", "<TracePSD ... /> or <Timing ... /> with the same attributes"},
		{"CalcDerivative", "a <Derivative /> node inside of the settings"},
		{"InvertTrace", "polarity=\"negative\" in the Baseline node"},
		{"max_save", "max_save in the Fit node"},
	};

	std::string Hint(const std::string& name) {
		auto it = OldNames.find(name);
		return it == OldNames.end() ? "" : ", it is now " + it->second;
	}
} // namespace

WaveformAnalyzer::WaveformAnalyzer(const std::string& log)
	: Analyzer(log, "WaveformAnalyzer", {}) {
	// They run in this order. The baseline has to be first, the CMA second.
	this->Components.push_back({"Baseline", [log]() { return std::make_unique<BaselineAnalyzer>(log); }, nullptr});
	this->Components.push_back({"CMA", [log]() { return std::make_unique<CMAAnalyzer>(log); }, nullptr});
	this->Components.push_back({"PostBaseline", [log]() { return std::make_unique<PostBaselineAnalyzer>(log); }, nullptr});
	this->Components.push_back({"Derivative", [log]() { return std::make_unique<DerivativeAnalyzer>(log); }, nullptr});
	this->Components.push_back({"QDC", [log]() { return std::make_unique<QDCAnalyzer>(log); }, nullptr});
	this->Components.push_back({"FixedPSD", [log]() { return std::make_unique<FixedPSDAnalyzer>(log); }, nullptr});
	this->Components.push_back({"TracePSD", [log]() { return std::make_unique<PSDAnalyzer>(log); }, nullptr});
	this->Components.push_back({"Timing", [log]() { return std::make_unique<TimingAnalyzer>(log); }, nullptr});
	this->Components.push_back({"Pileup", [log]() { return std::make_unique<PileupAnalyzer>(log); }, nullptr});
	this->Components.push_back({"Fit", [log]() { return std::make_unique<FitAnalyzer>(log); }, nullptr});
}

WaveformAnalyzer::~WaveformAnalyzer() {
	for (const auto& [key, hits] : this->Skipped) {
		this->console->error("Global channel {} : {} hits without {}, their trace is too short or missing", key.first, hits, key.second);
	}
}

[[maybe_unused]] bool WaveformAnalyzer::PreProcess([[maybe_unused]] EventHistoryManager* eventhistory, [[maybe_unused]] PLOTS::PlotRegistry* hismanager, [[maybe_unused]] CUTS::CutRegistry* cutmanager) {
	Analyzer::PreProcess();

	eventhistory->GetCurrentEventSummary()->GetDetectorSummary(this->GetDefaultRegex(), this->SummaryData);
	for (auto& evt : this->SummaryData) {
		this->AnalyzeHit(*evt, hismanager);
	}

	Analyzer::EndProcess();
	return true;
}

[[maybe_unused]] bool WaveformAnalyzer::Process([[maybe_unused]] EventHistoryManager* eventhistory, [[maybe_unused]] PLOTS::PlotRegistry* hismanager, [[maybe_unused]] CUTS::CutRegistry* cutmanager) {
	return true;
}

[[maybe_unused]] bool WaveformAnalyzer::PostProcess([[maybe_unused]] EventHistoryManager* eventhistory, [[maybe_unused]] PLOTS::PlotRegistry* hismanager, [[maybe_unused]] CUTS::CutRegistry* cutmanager) {
	return true;
}

void WaveformAnalyzer::AnalyzeHit(PhysicsData& evt, PLOTS::PlotRegistry* hismanager) {
	const ChannelSettings* settings = this->FindSettings(evt);
	if (settings == nullptr) {
		return;
	}
	const size_t length = evt.GetRawTrace().size();
	for (const auto& step : settings->steps) {
		if (length < step.minlength or (step.needsbaseline and evt.GetBaselineSubtractedTrace().empty())) {
			this->Skip(evt, step);
			continue;
		}
		step.analyzer->Analyze(evt, step.setting, hismanager);
	}
}

const WaveformAnalyzer::ChannelSettings* WaveformAnalyzer::FindSettings(const PhysicsData& evt) {
	// the regular expressions are slow, so they are only used for the first hit of a channel
	const auto gcid = evt.GetGlobalChannelID();
	auto it = this->SettingsOfChannel.find(gcid);
	if (it != this->SettingsOfChannel.end()) {
		return it->second;
	}
	const ChannelSettings* found = nullptr;
	for (const auto& s : this->Settings) {
		if (boost::regex_match(evt.GetCMapID(), s.re)) {
			found = &s;
			break;
		}
	}
	if (found == nullptr) {
		this->console->info("No settings for channel {} ({})", gcid, evt.GetCMapID());
	}
	this->SettingsOfChannel[gcid] = found;
	return found;
}

void WaveformAnalyzer::Skip(const PhysicsData& evt, const Step& step) {
	auto& hits = this->Skipped[{evt.GetGlobalChannelID(), step.analyzer->GetName()}];
	if (hits == 0) {
		this->console->error("Channel {} : a hit with {} trace samples is too short for the {}, further ones are only counted", evt.GetCMapID(), evt.GetRawTrace().size(), step.analyzer->GetName());
	}
	++hits;
}

void WaveformAnalyzer::Init(const pugi::xml_node& config) {
	console->info("Init called with pugi::xml_node");

	std::string additional_types = config.attribute("included_types").as_string("");
	if (additional_types.empty()) {
		this->Error("Missing included_types attribute in the Analyzer node");
	}
	this->InsertAdditionalTypes(additional_types);
	for (const auto& attribute : config.attributes()) {
		const std::string name = attribute.name();
		if (name != "name" and name != "included_types") {
			this->Error("Unknown attribute " + name + " in the Analyzer node" + Hint(name));
		}
	}
	for (const auto& node : config.children()) {
		const std::string name = node.name();
		if (node.type() == pugi::node_element and name != "settings" and name != "Histogram") {
			this->Error("Unknown node " + name + " in the Analyzer node, only settings and Histogram are allowed");
		}
	}

	for (const auto& settings : config.children("settings")) {
		this->AddSettings(settings);
	}
	if (this->Settings.empty()) {
		this->Error("Missing settings node");
	}
	this->LoadHistograms(config);
}

void WaveformAnalyzer::CheckNodes(const pugi::xml_node& settings) const {
	for (const auto& attribute : settings.attributes()) {
		const std::string name = attribute.name();
		if (name != "Crate" and name != "Module" and name != "Channel") {
			this->Error("Unknown attribute " + name + " in the settings node" + Hint(name));
		}
	}
	std::set<std::string> found;
	for (const auto& node : settings.children()) {
		if (node.type() != pugi::node_element) {
			continue;
		}
		const std::string name = node.name();
		if (std::none_of(this->Components.begin(), this->Components.end(), [&name](const Component& c) { return c.node == name; })) {
			this->Error("Unknown node " + name + " in the settings" + Hint(name));
		}
		if (not found.insert(name).second) {
			this->Error("There can only be one " + name + " node in each settings node");
		}
	}
	if (found.empty()) {
		this->Error("The settings node is empty");
	}
}

void WaveformAnalyzer::AddSettings(const pugi::xml_node& settings) {
	ChannelSettings channel;
	channel.re = this->GenerateRegex(settings.attribute("Crate").as_string("[\\d]"), settings.attribute("Module").as_string("[\\d]"), settings.attribute("Channel").as_string("[\\d]"));
	this->console->info("Found settings node regex:{}", channel.re.str());
	if (not this->KnownSettings.insert(channel.re.str()).second) {
		this->Error("There are two settings nodes for " + channel.re.str());
	}
	this->CheckNodes(settings);

	for (auto& component : this->Components) {
		const auto node = settings.child(component.node.c_str());
		if (node.empty()) {
			continue;
		}
		if (component.analyzer == nullptr) {
			component.analyzer = component.create();
		}
		SubAnalyzer* analyzer = component.analyzer.get();
		const size_t number = analyzer->AddSettings(node);
		if (analyzer->NeedsBaseline(number) and settings.child("Baseline").empty()) {
			this->Error("The " + component.node + " node needs a Baseline node in the same settings");
		}
		channel.steps.push_back({analyzer, number, analyzer->GetMinLength(number), analyzer->NeedsBaseline(number)});
	}
	this->Settings.push_back(channel);
}

void WaveformAnalyzer::LoadHistograms(const pugi::xml_node& config) {
	for (const auto& histogram : config.children("Histogram")) {
		const std::string name = histogram.attribute("name").as_string("");
		if (name.empty()) {
			this->Error("The Histogram node needs the name of the plot, for example name=\"WAVE_1022\" and not id=\"1022\"");
		}
		const bool known = std::any_of(this->Components.begin(), this->Components.end(), [&](const Component& c) {
			return c.analyzer != nullptr and c.analyzer->SetHistogram(name, histogram);
		});
		if (not known) {
			this->Error("Unknown plot " + name + " in a Histogram node, or the node that makes it is not in the settings");
		}
	}
}

void WaveformAnalyzer::Error(const std::string& message) const {
	this->console->error(message);
	throw std::runtime_error("WaveformAnalyzer : " + message);
}

void WaveformAnalyzer::Finalize() {
	this->console->info("{} has been finalized", this->AnalyzerName);
}

void WaveformAnalyzer::DeclarePlots(PLOTS::PlotRegistry* hismanager) const {
	for (const auto& component : this->Components) {
		if (component.analyzer != nullptr) {
			component.analyzer->DeclarePlots(hismanager);
		}
	}
	console->info("Finished Declaring Plots");
}

void WaveformAnalyzer::InsertAdditionalTypes(const std::string& typestring) {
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
