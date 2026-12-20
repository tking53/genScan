#include "SubAnalyzer.hpp"

#include <algorithm>
#include <stdexcept>
#include <utility>

#include <spdlog/fmt/ostr.h>

SubAnalyzer::SubAnalyzer(const std::string& log, const std::string& name) {
	this->Name = name;
	this->console = spdlog::get(log)->clone(name);
	this->console->info("Created component {} of the WaveformAnalyzer", name);
}

size_t SubAnalyzer::GetMinLength([[maybe_unused]] size_t setting) const {
	return 0;
}

bool SubAnalyzer::NeedsBaseline([[maybe_unused]] size_t setting) const {
	return false;
}

const std::string& SubAnalyzer::GetName() const {
	return this->Name;
}

bool SubAnalyzer::SetHistogram(const std::string& plotname, const pugi::xml_node& node) {
	auto it = this->Plots.find(plotname);
	if (it == this->Plots.end()) {
		return false;
	}
	auto& bins = it->second.bins;
	this->console->info("Found different settings for {}, original X: {} {} {} Y: {} {} {}", plotname, bins.nbinsx, bins.xlow, bins.xhigh, bins.nbinsy, bins.ylow, bins.yhigh);
	bins.nbinsx = node.attribute("nbinsx").as_int(bins.nbinsx);
	bins.xlow = node.attribute("xlow").as_double(bins.xlow);
	bins.xhigh = node.attribute("xhigh").as_double(bins.xhigh);
	bins.nbinsy = node.attribute("nbinsy").as_int(bins.nbinsy);
	bins.ylow = node.attribute("ylow").as_double(bins.ylow);
	bins.yhigh = node.attribute("yhigh").as_double(bins.yhigh);
	this->console->info("New settings for {}, X: {} {} {} Y: {} {} {}", plotname, bins.nbinsx, bins.xlow, bins.xhigh, bins.nbinsy, bins.ylow, bins.yhigh);
	return true;
}

void SubAnalyzer::DeclarePlots(PLOTS::PlotRegistry* hismanager) const {
	for (const auto& [plotname, plot] : this->Plots) {
		hismanager->RegisterPlot<TH2D>(plotname, plot.title, plot.bins);
	}
}

void SubAnalyzer::CheckAttributes(const pugi::xml_node& node, std::initializer_list<const char*> required, std::initializer_list<const char*> optional) const {
	for (const char* name : required) {
		if (node.attribute(name).empty()) {
			this->Error(std::string("Missing attribute ") + name + " in the " + node.name() + " node");
		}
	}
	for (const auto& attribute : node.attributes()) {
		auto same = [&attribute](const char* name) { return std::string(attribute.name()) == name; };
		if (std::none_of(required.begin(), required.end(), same) and std::none_of(optional.begin(), optional.end(), same)) {
			this->Error(std::string("Unknown attribute ") + attribute.name() + " in the " + node.name() + " node");
		}
	}
}

std::pair<size_t, size_t> SubAnalyzer::ReadRegion(const pugi::xml_node& node) const {
	const int lo = node.attribute("min").as_int(-1);
	const int hi = node.attribute("max").as_int(-1);
	if (lo < 0 or hi <= lo) {
		this->Error(std::string("The ") + node.name() + " node needs 0 <= min < max");
	}
	return {static_cast<size_t>(lo), static_cast<size_t>(hi)};
}

int SubAnalyzer::ReadPolarity(const pugi::xml_node& node) const {
	const std::string value = node.attribute("polarity").as_string("auto");
	if (value == "positive" or value == "+1" or value == "1") {
		return 1;
	} else if (value == "negative" or value == "-1") {
		return -1;
	} else if (value != "auto") {
		this->Error(std::string("The polarity in the ") + node.name() + " node must be auto, positive or negative, got " + value);
	}
	return 0;
}

void SubAnalyzer::Error(const std::string& message) const {
	this->console->error(message);
	throw std::runtime_error(this->Name + " : " + message);
}
