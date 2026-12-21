#include "PileupAnalyzer.hpp"

#include <algorithm>
#include <stdexcept>

PileupAnalyzer::PileupAnalyzer(const std::string& log)
	: SubAnalyzer(log, "PileupAnalyzer") {
	this->Plots = {
		{"PILE_1000", {"Other pulses after the main one; Number (-1 no main pulse, -2 saturated); Global Channel Number (arb.)", {12, -2.0, 10.0, 512, 0, 512.0}}},
		{"PILE_1001", {"Distance of the other pulses after the main one; Samples; Global Channel Number (arb.)", {1024, 0.0, 1024.0, 512, 0, 512.0}}},
		{"PILE_1002", {"Other pulses after the main one; Distance (samples); Height / the one of the main pulse", {512, 0.0, 1024.0, 200, 0.0, 2.0}}},
		{"PILE_1003", {"Other pulses before the main one; Number; Global Channel Number (arb.)", {10, 0.0, 10.0, 512, 0, 512.0}}},
	};
	this->NumSearched = 0;
	this->NumSaturated = 0;
	this->NumNoMain = 0;
	this->NumAfter = 0;
	this->NumBefore = 0;
}

PileupAnalyzer::~PileupAnalyzer() {
	this->console->info("Hits searched : {}, saturated not searched : {}, without a main pulse : {}", this->NumSearched, this->NumSaturated, this->NumNoMain);
	this->console->info("Hits with other pulses after the main one : {}, before it : {}", this->NumAfter, this->NumBefore);
}

size_t PileupAnalyzer::AddSettings(const pugi::xml_node& node) {
	this->CheckAttributes(node, {}, {"shape", "k", "rise", "gap", "step", "min", "max", "noise", "photon"});
	const auto baselinenode = node.parent().child("Baseline");
	if (baselinenode.empty()) {
		this->Error("The Pileup node needs a Baseline node in the same settings");
	}
	PileupShape settings;
	const std::string shapefile = node.attribute("shape").as_string("");
	if (not shapefile.empty()) {
		for (const char* name : {"rise", "gap", "step", "min", "max", "noise", "photon"}) {
			if (not node.attribute(name).empty()) {
				this->Error(std::string("The ") + name + " of the Pileup node comes from the shape file " + shapefile + ", only k can be changed");
			}
		}
		try {
			settings = PileupShape::Read(shapefile);
		} catch (const std::exception& e) {
			this->Error(e.what());
		}
		this->console->info("Shape from {}, {} samples after the main pulse", shapefile, settings.mean.size() * settings.step);
	} else {
		const int rise = node.attribute("rise").as_int(2);
		const int gap = node.attribute("gap").as_int(2);
		const int step = node.attribute("step").as_int(1);
		const int lo = node.attribute("min").as_int(baselinenode.attribute("max").as_int(0));
		const int hi = node.attribute("max").as_int(1000000);
		if (rise < 1 or gap < 0 or step < 1 or lo < 0 or hi <= lo) {
			this->Error("The Pileup node needs rise >= 1, gap >= 0, step >= 1 and 0 <= min < max");
		}
		settings.rise = static_cast<size_t>(rise);
		settings.gap = static_cast<size_t>(gap);
		settings.step = static_cast<size_t>(step);
		settings.lo = static_cast<size_t>(lo);
		settings.hi = static_cast<size_t>(hi);
		settings.noise = node.attribute("noise").as_double(0.0);
		settings.photon = node.attribute("photon").as_double(0.0);
		this->console->info("No shape file, reflections and undershoots of the pulses are found as other pulses");
	}
	settings.k = node.attribute("k").as_double(settings.k);
	try {
		this->Finders.emplace_back(settings);
	} catch (const std::exception& e) {
		this->Error(e.what());
	}
	this->console->info("rise {} gap {} step {} k {} noise {} photon {}, main pulse starts in [{}, {})", settings.rise, settings.gap, settings.step, settings.k, settings.noise, settings.photon, settings.lo, settings.hi);
	this->WithCMA.push_back(not node.parent().child("CMA").empty());
	return this->Finders.size() - 1;
}

size_t PileupAnalyzer::GetMinLength(size_t setting) const {
	return this->Finders[setting].GetMinLength();
}

bool PileupAnalyzer::NeedsBaseline([[maybe_unused]] size_t setting) const {
	return true;
}

void PileupAnalyzer::Analyze(PhysicsData& evt, size_t setting, PLOTS::PlotRegistry* hismanager) {
	const auto gcid = evt.GetGlobalChannelID();
	if (evt.GetSaturation()) {
		++(this->NumSaturated);
		hismanager->Fill("PILE_1000", -2, gcid);
		return;
	}
	const auto& [mean, sigma] = evt.GetTracePreTriggerBaseline();
	if (this->WithCMA[setting]) {
		const auto& raw = evt.GetRawTrace();
		const float polarity = static_cast<float>(evt.GetTracePolarity());
		this->Subtracted.resize(raw.size());
		for (size_t ii = 0; ii < raw.size(); ++ii) {
			this->Subtracted[ii] = polarity * (static_cast<float>(raw[ii]) - mean);
		}
	}
	const auto& res = this->Finders[setting].Run(this->WithCMA[setting] ? this->Subtracted : evt.GetBaselineSubtractedTrace(), sigma);
	evt.SetTracePileup(res);
	++(this->NumSearched);
	hismanager->Fill("PILE_1000", res.after, gcid);
	if (not res.Found()) {
		++(this->NumNoMain);
		return;
	}
	if (res.after > 0) {
		++(this->NumAfter);
	}
	if (res.before > 0) {
		++(this->NumBefore);
	}
	hismanager->Fill("PILE_1003", res.before, gcid);
	for (size_t ii = 0; ii < std::min<size_t>(res.after, PileupResult::MaxStored); ++ii) {
		hismanager->Fill("PILE_1001", res.distance[ii], gcid);
		hismanager->Fill("PILE_1002", res.distance[ii], res.ratio[ii]);
	}
}
