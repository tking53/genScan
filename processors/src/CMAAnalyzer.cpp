#include "CMAAnalyzer.hpp"

#include <algorithm>

CMAAnalyzer::CMAAnalyzer(const std::string& log)
	: SubAnalyzer(log, "CMAAnalyzer") {
}

size_t CMAAnalyzer::AddSettings(const pugi::xml_node& node) {
	this->CheckAttributes(node, {}, {"halfWidth", "rejectThreshold"});
	const int halfwidth = node.attribute("halfWidth").as_int(10);
	const float rejectthreshold = node.attribute("rejectThreshold").as_float(3.5);
	if (halfwidth < 1 or not(rejectthreshold > 0.0f)) {
		this->Error("The CMA node needs halfWidth >= 1 and rejectThreshold > 0");
	}
	// the polarity and the position of the largest sample come from the Baseline node
	if (node.parent().child("Baseline").empty()) {
		this->Error("The CMA node needs a Baseline node in the same settings");
	}
	const size_t baseline = node.parent().child("Baseline").attribute("max").as_uint();
	this->console->info("CMA halfWidth {} rejectThreshold {}", halfwidth, rejectthreshold);
	this->Settings.push_back({static_cast<size_t>(halfwidth), rejectthreshold, std::max(2 * static_cast<size_t>(halfwidth), baseline)});
	return this->Settings.size() - 1;
}

size_t CMAAnalyzer::GetMinLength(size_t setting) const {
	return this->Settings[setting].minlength;
}

void CMAAnalyzer::Analyze(PhysicsData& evt, size_t setting, PLOTS::PlotRegistry* hismanager) {
	const auto& s = this->Settings[setting];
	evt.SubtractTraceMovingBaseline(s.halfwidth, s.rejectthreshold);
	// the plot is from the BaselineAnalyzer, which is always there
	hismanager->Fill("WAVE_1022", evt.GetBaselineSubtractedMaxValue(), evt.GetGlobalChannelID());
}
