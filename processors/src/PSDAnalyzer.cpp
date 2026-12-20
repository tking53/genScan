#include "PSDAnalyzer.hpp"

#include <string>

PSDAnalyzer::PSDAnalyzer(const std::string& log)
	: SubAnalyzer(log, "PSDAnalyzer") {
	this->Plots = {
		{"PSD_1000", {"PSD from the trace; PSD (arb.); Global Channel Number (arb.)", {1000, 0.0, 1.0, 512, 0, 512.0}}},
		{"PSD_1001", {"Total integral; Integral (ADC * samples); Global Channel Number (arb.)", {16384, 0.0, 131072.0, 512, 0, 512.0}}},
		{"PSD_1002", {"Hits without PSD; Reason (0 saturated, 1 no trace, 2 no pulse, 3 gates outside of trace); Global Channel Number (arb.)", {NUM_REJECT, 0.0, static_cast<double>(NUM_REJECT), 512, 0, 512.0}}},
		{"PSD_1003", {"Neutron likelihood from the trace; ln(neutron / gamma); Global Channel Number (arb.)", {800, -20.0, 20.0, 512, 0, 512.0}}},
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

size_t PSDAnalyzer::AddSettings(const pugi::xml_node& node) {
	const std::string weightfile = node.attribute("weights").as_string("");
	if (weightfile.empty()) {
		this->CheckAttributes(node, {"min", "max", "begin", "tail", "end"}, {"baseline", "step", "weights", "threshold", "polarity"});
	} else {
		this->CheckAttributes(node, {"weights"}, {"baseline", "min", "max", "begin", "tail", "end", "step", "threshold", "polarity"});
	}
	const double threshold = node.attribute("threshold").as_double(0.0);
	const int polarity = this->ReadPolarity(node);
	const auto baselinenode = node.parent().child("Baseline");
	const auto cmanode = node.parent().child("CMA");
	const bool hascma = not cmanode.empty();
	bool shared = node.attribute("baseline").empty();

	PSDWeights weights;
	PSDWeights::FileSettings pulse;
	if (weightfile.empty()) {
		const auto region = this->ReadRegion(node);
		pulse.step = node.attribute("step").as_int(1);
		pulse.min = region.first;
		pulse.max = region.second;
		pulse.baseline = node.attribute("baseline").as_int();
		weights = PSDWeights::Gate(node.attribute("begin").as_double(), node.attribute("tail").as_double(), node.attribute("end").as_double());
		this->console->info("Gate : begin {} tail {} end {}", node.attribute("begin").as_double(), node.attribute("tail").as_double(), node.attribute("end").as_double());
	} else {
		// the weights only fit to the settings they were made with, so these come from the file as well
		weights = PSDWeights::Read(weightfile, pulse);
		auto compare = [&](const char* name, double infile) {
			auto attribute = node.attribute(name);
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
		// the defaults are the ones of the CMAAnalyzer
		const bool samecma = hascma ? (pulse.cmahalfwidth == cmanode.attribute("halfWidth").as_uint(10) and pulse.cmathreshold == cmanode.attribute("rejectThreshold").as_float(3.5)) : pulse.cmahalfwidth == 0;
		const bool samebaseline = samecma and baselinenode.attribute("min").as_int(-1) == 0 and baselinenode.attribute("max").as_int(-1) == pulse.baseline;
		if (shared and not samebaseline) {
			this->console->info("{} was made with another baseline than the one of the {} node, the one of the file is used for the PSD", weightfile, hascma ? "CMA" : "Baseline");
			shared = false;
		}
	}
	if (shared) {
		if (baselinenode.empty()) {
			this->Error("The TracePSD node needs a Baseline node in the same settings, or its own baseline attribute");
		}
		if (not node.attribute("polarity").empty()) {
			this->Error("The polarity is in the Baseline node, the TracePSD node only has one together with its own baseline attribute");
		}
		// only checked by TracePSD, the baseline is already subtracted
		pulse.baseline = pulse.step;
		this->console->info("Baseline of the {} node", hascma ? "CMA" : "Baseline");
	} else {
		this->console->info("Own baseline from the first {} samples, polarity {}", pulse.baseline, node.attribute("polarity").as_string("auto"));
		if (pulse.cmahalfwidth > 0) {
			this->console->info("Own CMA halfWidth {} rejectThreshold {}, from the weight file", pulse.cmahalfwidth, pulse.cmathreshold);
		}
	}
	this->console->info("peak window [{}, {}) step {} threshold {}", pulse.min, pulse.max, pulse.step, threshold);
	this->Settings.push_back(PSDSettings{TracePSD(weights, pulse.baseline, pulse.min, pulse.max, pulse.step, threshold, polarity), shared});
	if (not shared and pulse.cmahalfwidth > 0) {
		this->Settings.back().psd.SetCMA(pulse.cmahalfwidth, pulse.cmathreshold);
	}
	return this->Settings.size() - 1;
}

void PSDAnalyzer::Analyze(PhysicsData& evt, size_t setting, PLOTS::PlotRegistry* hismanager) {
	auto& s = this->Settings[setting];
	const auto gcid = evt.GetGlobalChannelID();
	int reason = -1;
	if (evt.GetSaturation()) {
		reason = SATURATED;
	} else {
		const auto status = s.shared ? s.psd.RunSubtracted(evt.GetBaselineSubtractedTrace(), evt.GetTracePreTriggerBaseline().second)
					     : s.psd.Run(evt.GetRawTrace());
		switch (status) {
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
		hismanager->Fill("PSD_1002", reason, gcid);
		return;
	}
	evt.SetTracePSD(s.psd.GetPSD());
	++(this->NumPSD);
	hismanager->Fill("PSD_1000", s.psd.GetPSD(), gcid);
	hismanager->Fill("PSD_1001", s.psd.GetTotal(), gcid);
	if (s.psd.GetLLR() > -999.0) {
		evt.SetTraceLLR(s.psd.GetLLR());
		++(this->NumLLR);
		hismanager->Fill("PSD_1003", s.psd.GetLLR(), gcid);
	} else {
		++(this->NumNoLLR);
	}
}
