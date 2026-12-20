#include "BaselineAnalyzer.hpp"

BaselineAnalyzer::BaselineAnalyzer(const std::string& log)
	: SubAnalyzer(log, "BaselineAnalyzer") {
	this->Plots = {
		{"WAVE_1000", {"PreTriggerRegion Bounds; Trace position (arb.); Linearized Channel Number (arb.)", {1024, 0, 1024.0, 512, 0, 512.0}}},
		{"WAVE_1001", {"PreTriggerRegion Baseline; Trace baseline (arb.); Linearized Channel Number (arb.)", {16384, 0, 16384.0, 512, 0, 512.0}}},
		{"WAVE_1002", {"PreTriggerRegion Baseline Std. Dev.; Trace baseline std. dev. (arb.); Linearized Channel Number (arb.)", {1024, 0, 1024.0, 512, 0, 512.0}}},
		{"WAVE_1020", {"Max Trace Location; Trace position (arb.); Linearized Channel Number (arb.)", {1024, 0, 1024.0, 512, 0, 512.0}}},
		{"WAVE_1021", {"Max Trace Value; adc value (arb.); Linearized Channel Number (arb.)", {16384, 0, 16384.0, 512, 0, 512.0}}},
		{"WAVE_1022", {"Baseline Subtraced Max Trace Value; adc value (arb.); Linearized Channel Number (arb.)", {16384, 0, 16384.0, 512, 0, 512.0}}},
	};
}

size_t BaselineAnalyzer::AddSettings(const pugi::xml_node& node) {
	this->CheckAttributes(node, {"min", "max", "polarity"}, {});
	BaselineSettings s;
	s.region = this->ReadRegion(node);
	s.polarity = this->ReadPolarity(node);
	s.subtract = node.parent().child("CMA").empty();
	this->console->info("Baseline from samples [{}, {}) polarity {}", s.region.first, s.region.second, node.attribute("polarity").as_string());
	this->Settings.push_back(s);
	return this->Settings.size() - 1;
}

size_t BaselineAnalyzer::GetMinLength(size_t setting) const {
	return this->Settings[setting].region.second;
}

void BaselineAnalyzer::Analyze(PhysicsData& evt, size_t setting, PLOTS::PlotRegistry* hismanager) {
	const auto& s = this->Settings[setting];
	evt.CalcTraceBaseline(s.region, s.polarity);

	const auto gcid = evt.GetGlobalChannelID();
	const auto& baseline = evt.GetTracePreTriggerBaseline();
	const auto& maxval = evt.GetTraceMaxInfo();
	hismanager->Fill("WAVE_1000", s.region.first, gcid);
	hismanager->Fill("WAVE_1000", s.region.second, gcid);
	hismanager->Fill("WAVE_1001", baseline.first, gcid);
	hismanager->Fill("WAVE_1002", baseline.second, gcid);
	hismanager->Fill("WAVE_1020", maxval.first, gcid);
	hismanager->Fill("WAVE_1021", maxval.second, gcid);
	if (s.subtract) {
		evt.SubtractTraceBaseline();
		hismanager->Fill("WAVE_1022", evt.GetBaselineSubtractedMaxValue(), gcid);
	}
}
