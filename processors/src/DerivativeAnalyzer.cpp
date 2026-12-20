#include "DerivativeAnalyzer.hpp"

DerivativeAnalyzer::DerivativeAnalyzer(const std::string& log)
	: SubAnalyzer(log, "DerivativeAnalyzer") {
	this->NumSettings = 0;
}

size_t DerivativeAnalyzer::AddSettings(const pugi::xml_node& node) {
	this->CheckAttributes(node, {}, {});
	return this->NumSettings++;
}

bool DerivativeAnalyzer::NeedsBaseline([[maybe_unused]] size_t setting) const {
	return true;
}

void DerivativeAnalyzer::Analyze(PhysicsData& evt, [[maybe_unused]] size_t setting, [[maybe_unused]] PLOTS::PlotRegistry* hismanager) {
	evt.CalculateTraceDerivatives();
}
