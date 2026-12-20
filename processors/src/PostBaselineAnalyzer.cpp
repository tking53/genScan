#include "PostBaselineAnalyzer.hpp"

PostBaselineAnalyzer::PostBaselineAnalyzer(const std::string& log)
	: SubAnalyzer(log, "PostBaselineAnalyzer") {
	this->Plots = {
		{"WAVE_1010", {"PostTriggerRegion Bounds; Trace position (arb.); Linearized Channel Number (arb.)", {1024, 0, 1024.0, 512, 0, 512.0}}},
		{"WAVE_1011", {"PostTriggerRegion Baseline; Trace baseline (arb.); Linearized Channel Number (arb.)", {16384, 0, 16384.0, 512, 0, 512.0}}},
		{"WAVE_1012", {"PostTriggerRegion Baseline Std. Dev.; Trace baseline std. dev. (arb.); Linearized Channel Number (arb.)", {1024, 0, 1024.0, 512, 0, 512.0}}},
	};
}

size_t PostBaselineAnalyzer::AddSettings(const pugi::xml_node& node) {
	this->CheckAttributes(node, {"min", "max"}, {});
	this->Settings.push_back(this->ReadRegion(node));
	this->console->info("Baseline after the pulse from samples [{}, {})", this->Settings.back().first, this->Settings.back().second);
	return this->Settings.size() - 1;
}

size_t PostBaselineAnalyzer::GetMinLength(size_t setting) const {
	return this->Settings[setting].second;
}

void PostBaselineAnalyzer::Analyze(PhysicsData& evt, size_t setting, PLOTS::PlotRegistry* hismanager) {
	const auto& region = this->Settings[setting];
	evt.CalcTracePostBaseline(region);

	const auto gcid = evt.GetGlobalChannelID();
	const auto& baseline = evt.GetTracePostTriggerBaseline();
	hismanager->Fill("WAVE_1010", region.first, gcid);
	hismanager->Fill("WAVE_1010", region.second, gcid);
	hismanager->Fill("WAVE_1011", baseline.first, gcid);
	hismanager->Fill("WAVE_1012", baseline.second, gcid);
}
