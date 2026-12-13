#include "TimingAnalyzer.hpp"

#include <algorithm>
#include <stdexcept>
#include <utility>

TimingAnalyzer::TimingAnalyzer(const std::string& log)
	: Analyzer(log, "TimingAnalyzer", {}) {
	this->h2dsettings = {
		{1000, {2048, 0.0, 1024.0, 512, 0, 512.0}},
		{1001, {4000, -200.0, 200.0, 512, 0, 512.0}},
		{1002, {16384, 0.0, 16384.0, 512, 0, 512.0}},
		{1003, {NUM_REJECT, 0.0, static_cast<double>(NUM_REJECT), 512, 0, 512.0}},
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

[[maybe_unused]] bool TimingAnalyzer::PreProcess([[maybe_unused]] EventHistoryManager* eventhistory, [[maybe_unused]] PLOTS::PlotRegistry* hismanager, [[maybe_unused]] CUTS::CutRegistry* cutmanager) {
	Analyzer::PreProcess();

	auto TIME_1000 = hismanager->GetPlot<TH2*>("TIME_1000");
	auto TIME_1001 = hismanager->GetPlot<TH2*>("TIME_1001");
	auto TIME_1002 = hismanager->GetPlot<TH2*>("TIME_1002");
	auto TIME_1003 = hismanager->GetPlot<TH2*>("TIME_1003");

	for (const auto& key : this->Types) {
		eventhistory->GetCurrentEventSummary()->GetDetectorSummary(this->AllDefaultRegex[key], this->SummaryData);
		for (auto& evt : this->SummaryData) {
			auto gcid = evt->GetGlobalChannelID();
			if (this->BannedGCID.find(gcid) != this->BannedGCID.end()) {
				++(this->Rejected[NO_TRACE_DELAY]);
				continue;
			}
			for (auto& s : this->Settings) {
				boost::smatch cmapmatch;
				if (not boost::regex_match(evt->GetCMapID(), cmapmatch, s.re, boost::regex_constants::match_continuous)) {
					continue;
				}
				// the first matching settings node is used
				const auto& trace = evt->GetRawTrace();
				int reason = -1;
				if (evt->GetSaturation()) {
					reason = SATURATED;
				} else if (trace.empty()) {
					reason = NO_TRACE;
				} else if (evt->GetTraceDelayNS() < 0.0) {
					this->console->error("Channel {} ({}) has no TraceDelay (Channel or Module attribute) in the channel map, it will not be timed", gcid, evt->GetCMapID());
					this->BannedGCID.insert(gcid);
					reason = NO_TRACE_DELAY;
				} else if (not s.cfd.RunFilter(trace, s.lo, s.hi, s.threshold)) {
					reason = NO_CROSSING;
				}
				if (reason >= 0) {
					++(this->Rejected[reason]);
					TIME_1003->Fill(reason, gcid);
					break;
				}
				double nsps = evt->GetNSPerSample();
				double delay = evt->GetTraceDelayNS();
				double oldts = evt->GetTimeStamp();
				double newts = CFDCorrectedTime(oldts, delay, nsps, s.cfd.crossing, s.offset);
				evt->SetTimeStamp(newts);
				++(this->NumTimed);

				TIME_1000->Fill(s.cfd.crossing, gcid);
				TIME_1001->Fill(newts - oldts, gcid);
				TIME_1002->Fill(s.cfd.peak, gcid);
				auto& stored = this->Crossings[gcid];
				if (stored.size() < MaxStoredCrossings) {
					stored.push_back(static_cast<float>(s.cfd.crossing));
					this->ChannelSampling[gcid] = {nsps, delay};
				}
				break;
			}
		}
	}
	Analyzer::EndProcess();
	return true;
}

[[maybe_unused]] bool TimingAnalyzer::Process([[maybe_unused]] EventHistoryManager* eventhistory, [[maybe_unused]] PLOTS::PlotRegistry* hismanager, [[maybe_unused]] CUTS::CutRegistry* cutmanager) {
	return true;
}

[[maybe_unused]] bool TimingAnalyzer::PostProcess([[maybe_unused]] EventHistoryManager* eventhistory, [[maybe_unused]] PLOTS::PlotRegistry* hismanager, [[maybe_unused]] CUTS::CutRegistry* cutmanager) {
	return true;
}

void TimingAnalyzer::Init(const pugi::xml_node& config) {
	console->info("Init called with pugi::xml_node");

	std::string additional_types = config.attribute("included_types").as_string("");
	if (additional_types.empty()) {
		this->console->error("Missing included_types tag in xml tag for TimingAnalyzer");
		throw std::runtime_error("Missing included_types tag in xml tag for TimingAnalyzer");
	} else {
		this->InsertAdditionalTypes(additional_types);
	}

	auto check_node_attribute = [this](const auto& settings, const char* name) {
		if (settings.attribute(name).empty()) {
			this->console->error("Missing {} attribute in TimingAnalyzer settings", name);
			throw std::runtime_error(std::string("Missing ") + name + " attribute in TimingAnalyzer settings");
		}
	};

	for (pugi::xml_node settings = config.child("settings"); settings; settings = settings.next_sibling("settings")) {
		auto re = this->GenerateRegex(settings.attribute("Crate").as_string("[\\d]"), settings.attribute("Module").as_string("[\\d]"), settings.attribute("Channel").as_string("[\\d]"));
		this->console->info("Found settings node regex:{}", re.str());

		for (const char* old : {"length", "gap", "tau"}) {
			if (not settings.attribute(old).empty()) {
				this->console->error("TimingAnalyzer settings attribute {} is no longer used, the trapezoid timing was replaced by a digital CFD (fraction, average, baseline)", old);
				throw std::runtime_error(std::string("obsolete TimingAnalyzer settings attribute ") + old);
			}
		}
		check_node_attribute(settings, "baseline");
		check_node_attribute(settings, "min");
		check_node_attribute(settings, "max");

		double fraction = settings.attribute("fraction").as_double(0.5);
		int average = settings.attribute("average").as_int(2);
		int baseline = settings.attribute("baseline").as_int();
		std::string polstr = settings.attribute("polarity").as_string("auto");
		int polarity = 0;
		if (polstr == "positive" or polstr == "+1" or polstr == "1") {
			polarity = 1;
		} else if (polstr == "negative" or polstr == "-1") {
			polarity = -1;
		} else if (polstr != "auto") {
			throw std::runtime_error("TimingAnalyzer polarity must be auto, positive or negative, got " + polstr);
		}
		if (not(fraction > 0.0 and fraction < 1.0)) {
			throw std::runtime_error("TimingAnalyzer fraction must be between 0 and 1, got " + std::to_string(fraction));
		}
		if (average < 1 or baseline < 1) {
			throw std::runtime_error("TimingAnalyzer average and baseline must be at least 1 sample");
		}
		auto lo = settings.attribute("min").as_uint();
		auto hi = settings.attribute("max").as_uint();
		if (hi <= lo) {
			throw std::runtime_error("TimingAnalyzer settings need min < max");
		}
		double threshold = settings.attribute("threshold").as_double(0.0);
		double offset = settings.attribute("offset").as_double(0.0);
		this->console->info("CFD fraction {} average {} baseline {} polarity {} window [{}, {}) threshold {} offset {} ns", fraction, average, baseline, polstr, lo, hi, threshold, offset);
		this->Settings.push_back(TimingSettings{re, DigitalCFD<float>(fraction, average, baseline, polarity), lo, hi, threshold, offset});
	}

	if (this->Settings.empty()) {
		this->console->error("Missing settings node");
		throw std::runtime_error("Missing settings node in TimingAnalyzer");
	}

	this->LoadHistogramSettings(config);
}

void TimingAnalyzer::Finalize() {
	this->console->info("{} has been finalized", this->AnalyzerName);
}

void TimingAnalyzer::DeclarePlots(PLOTS::PlotRegistry* hismanager) const {
	hismanager->RegisterPlot<TH2F>("TIME_1000", "CFD crossing; Trace position (samples); Global Channel Number (arb.)", this->h2dsettings.at(1000));
	hismanager->RegisterPlot<TH2F>("TIME_1001", "Timestamp change; New - old timestamp (ns); Global Channel Number (arb.)", this->h2dsettings.at(1001));
	hismanager->RegisterPlot<TH2F>("TIME_1002", "CFD peak height; Peak above baseline (ADC); Global Channel Number (arb.)", this->h2dsettings.at(1002));
	hismanager->RegisterPlot<TH2F>("TIME_1003", "Events not timed; Reason (0 saturated, 1 no trace, 2 no TraceDelay, 3 no crossing); Global Channel Number (arb.)", this->h2dsettings.at(1003));
	console->info("Finished Declaring Plots");
}

void TimingAnalyzer::InsertAdditionalTypes(const std::string& typestring) {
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

boost::regex TimingAnalyzer::GenerateRegex(const std::string& cratestr, const std::string& modstr, const std::string& channelstr) {
	auto re = Analyzer::GenerateRegex(cratestr, modstr, channelstr);
	auto result = this->KnownSettings.insert(re);
	if (not result.second) {
		this->console->error("duplicate settings tag found for Crate=\"{}\" Module=\"{}\" Channel=\"{}\"", cratestr, modstr, channelstr);
		throw std::runtime_error("duplicate settings found in TimingAnalyzer settings tag");
	}
	return re;
}
