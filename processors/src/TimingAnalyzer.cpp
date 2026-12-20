#include "TimingAnalyzer.hpp"

#include <algorithm>
#include <string>

TimingAnalyzer::TimingAnalyzer(const std::string& log)
	: SubAnalyzer(log, "TimingAnalyzer") {
	this->Plots = {
		{"TIME_1000", {"CFD crossing; Trace position (samples); Global Channel Number (arb.)", {2048, 0.0, 1024.0, 512, 0, 512.0}}},
		{"TIME_1001", {"Timestamp change; New - old timestamp (ns); Global Channel Number (arb.)", {4000, -200.0, 200.0, 512, 0, 512.0}}},
		{"TIME_1002", {"CFD peak height; Peak above baseline (ADC); Global Channel Number (arb.)", {16384, 0.0, 16384.0, 512, 0, 512.0}}},
		{"TIME_1003", {"Events not timed; Reason (0 saturated, 1 no trace, 2 no TraceDelay, 3 no crossing); Global Channel Number (arb.)", {NUM_REJECT, 0.0, static_cast<double>(NUM_REJECT), 512, 0, 512.0}}},
	};
	this->Rejected.assign(NUM_REJECT, 0);
	this->NumTimed = 0;
}

TimingAnalyzer::~TimingAnalyzer() {
	this->console->info("Events timed : {}", this->NumTimed);
	this->console->info("Events not timed : saturated {}, no trace {}, channel without TraceDelay {}, no crossing {}",
			    this->Rejected[SATURATED], this->Rejected[NO_TRACE], this->Rejected[NO_TRACE_DELAY], this->Rejected[NO_CROSSING]);
	for (const auto& gcid : this->BannedGCID) {
		this->console->error("Global channel {} was not timed because it has no TraceDelay in the channel map", gcid);
	}
	// median crossing per channel, to check TraceDelay and set the per channel offsets
	for (auto& [gcid, vals] : this->Crossings) {
		if (vals.empty()) {
			continue;
		}
		std::nth_element(vals.begin(), vals.begin() + vals.size() / 2, vals.end());
		double median = vals[vals.size() / 2];
		const auto& [nsps, delay] = this->ChannelSampling[gcid];
		this->console->info("Global channel {} : median crossing {:.2f} samples, median timestamp change (crossing * {} ns - TraceDelay {} ns) {:.2f} ns, from {} events",
				    gcid, median, nsps, delay, median * nsps - delay, vals.size());
	}
}

size_t TimingAnalyzer::AddSettings(const pugi::xml_node& node) {
	this->CheckAttributes(node, {"min", "max"}, {"baseline", "fraction", "average", "polarity", "threshold", "offset"});
	const auto [lo, hi] = this->ReadRegion(node);
	const double fraction = node.attribute("fraction").as_double(0.5);
	const int average = node.attribute("average").as_int(2);
	const bool shared = node.attribute("baseline").empty();
	const int baseline = node.attribute("baseline").as_int(1);
	const int polarity = this->ReadPolarity(node);
	const double threshold = node.attribute("threshold").as_double(0.0);
	const double offset = node.attribute("offset").as_double(0.0);
	if (not(fraction > 0.0 and fraction < 1.0)) {
		this->Error("The fraction in the Timing node must be between 0 and 1, got " + std::to_string(fraction));
	}
	if (average < 1 or baseline < 1) {
		this->Error("average and baseline in the Timing node must be at least 1 sample");
	}
	if (shared) {
		if (node.parent().child("Baseline").empty()) {
			this->Error("The Timing node needs a Baseline node in the same settings, or its own baseline attribute");
		}
		if (not node.attribute("polarity").empty()) {
			this->Error("The polarity is in the Baseline node, the Timing node only has one together with its own baseline attribute");
		}
		this->console->info("Baseline of the {} node", node.parent().child("CMA").empty() ? "Baseline" : "CMA");
	} else {
		this->console->info("Own baseline from the first {} samples, polarity {}", baseline, node.attribute("polarity").as_string("auto"));
	}
	this->console->info("CFD fraction {} average {} window [{}, {}) threshold {} offset {} ns", fraction, average, lo, hi, threshold, offset);
	this->Settings.push_back(TimingSettings{DigitalCFD<float>(fraction, average, baseline, polarity), lo, hi, threshold, offset, shared});
	return this->Settings.size() - 1;
}

void TimingAnalyzer::Analyze(PhysicsData& evt, size_t setting, PLOTS::PlotRegistry* hismanager) {
	const auto gcid = evt.GetGlobalChannelID();
	if (this->BannedGCID.find(gcid) != this->BannedGCID.end()) {
		++(this->Rejected[NO_TRACE_DELAY]);
		return;
	}
	auto& s = this->Settings[setting];
	auto run = [&s, &evt]() {
		return s.shared ? s.cfd.RunSubtracted(evt.GetBaselineSubtractedTrace(), evt.GetTracePreTriggerBaseline().second, s.lo, s.hi, s.threshold)
				: s.cfd.RunFilter(evt.GetRawTrace(), s.lo, s.hi, s.threshold);
	};
	int reason = -1;
	if (evt.GetSaturation()) {
		reason = SATURATED;
	} else if (s.shared ? evt.GetBaselineSubtractedTrace().empty() : evt.GetRawTrace().empty()) {
		reason = NO_TRACE;
	} else if (evt.GetTraceDelayNS() < 0.0) {
		this->console->error("Channel {} ({}) has no TraceDelay (Channel or Module attribute) in the channel map, it will not be timed", gcid, evt.GetCMapID());
		this->BannedGCID.insert(gcid);
		reason = NO_TRACE_DELAY;
	} else if (not run()) {
		reason = NO_CROSSING;
	}
	if (reason >= 0) {
		++(this->Rejected[reason]);
		hismanager->Fill("TIME_1003", reason, gcid);
		return;
	}
	const double nsps = evt.GetNSPerSample();
	const double delay = evt.GetTraceDelayNS();
	const double oldts = evt.GetTimeStamp();
	const double newts = CFDCorrectedTime(oldts, delay, nsps, s.cfd.crossing, s.offset);
	evt.SetTimeStamp(newts);
	++(this->NumTimed);

	hismanager->Fill("TIME_1000", s.cfd.crossing, gcid);
	hismanager->Fill("TIME_1001", newts - oldts, gcid);
	hismanager->Fill("TIME_1002", s.cfd.peak, gcid);
	auto& stored = this->Crossings[gcid];
	if (stored.size() < MaxStoredCrossings) {
		stored.push_back(static_cast<float>(s.cfd.crossing));
		this->ChannelSampling[gcid] = {nsps, delay};
	}
}
