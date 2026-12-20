#include "FixedPSDAnalyzer.hpp"

#include <tuple>

FixedPSDAnalyzer::FixedPSDAnalyzer(const std::string& log)
	: SubAnalyzer(log, "FixedPSDAnalyzer") {
	this->Plots = {
		{"WAVE_1030", {"Channel vs Early PSD Integral ; Integral (arb.); Linearized Channel Number (arb.)", {16384, 0.0, 16384.0, 512, 0, 512.0}}},
		{"WAVE_1031", {"Channel vs Late PSD Integral ; Integral (arb.); Linearized Channel Number (arb.)", {16384, 0.0, 16384.0, 512, 0, 512.0}}},
		{"WAVE_1032", {"Channel vs Total PSD Integral ; Integral (arb.); Linearized Channel Number (arb.)", {16384, 0.0, 16384.0, 512, 0, 512.0}}},
		{"WAVE_1033", {"Channel vs PSD (Tail/Total) ; PSD (arb.); Linearized Channel Number (arb.)", {16384, -16.0, 16.0, 512, 0, 512.0}}},
		{"WAVE_1034", {"Channel vs PSD (Head/Total) ; PSD (arb.); Linearized Channel Number (arb.)", {16384, -16.0, 16.0, 512, 0, 512.0}}},
		{"WAVE_1035", {"Channel vs PSD (Head/Tail) ; PSD (arb.); Linearized Channel Number (arb.)", {16384, -16.0, 16.0, 512, 0, 512.0}}},
	};
}

size_t FixedPSDAnalyzer::AddSettings(const pugi::xml_node& node) {
	this->CheckAttributes(node, {"begin", "middle", "end"}, {});
	const int begin = node.attribute("begin").as_int(-1);
	const int middle = node.attribute("middle").as_int(-1);
	const int end = node.attribute("end").as_int(-1);
	if (begin < 0 or middle <= begin or end <= middle) {
		this->Error("The FixedPSD node needs 0 <= begin < middle < end");
	}
	this->console->info("Fixed PSD begin {} middle {} end {}", begin, middle, end);
	this->Settings.push_back({static_cast<size_t>(begin), static_cast<size_t>(middle), static_cast<size_t>(end)});
	return this->Settings.size() - 1;
}

size_t FixedPSDAnalyzer::GetMinLength(size_t setting) const {
	return this->Settings[setting].end;
}

bool FixedPSDAnalyzer::NeedsBaseline([[maybe_unused]] size_t setting) const {
	return true;
}

void FixedPSDAnalyzer::Analyze(PhysicsData& evt, size_t setting, PLOTS::PlotRegistry* hismanager) {
	const auto& s = this->Settings[setting];
	evt.CalcTraceFixedPSD(s.begin, s.middle, s.end);

	const auto gcid = evt.GetGlobalChannelID();
	const auto& [head, tail, psd] = evt.GetTraceFixedPSD();
	const auto total = head + tail;
	hismanager->Fill("WAVE_1030", head, gcid);
	hismanager->Fill("WAVE_1031", tail, gcid);
	hismanager->Fill("WAVE_1032", total, gcid);
	hismanager->Fill("WAVE_1033", psd, gcid);
	hismanager->Fill("WAVE_1034", head / total, gcid);
	hismanager->Fill("WAVE_1035", head / tail, gcid);
}
