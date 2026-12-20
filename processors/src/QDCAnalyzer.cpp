#include "QDCAnalyzer.hpp"

#include <sstream>
#include <string>

QDCAnalyzer::QDCAnalyzer(const std::string& log)
	: SubAnalyzer(log, "QDCAnalyzer") {
}

size_t QDCAnalyzer::AddSettings(const pugi::xml_node& node) {
	this->CheckAttributes(node, {"bounds"}, {});
	const std::string text = node.attribute("bounds").as_string();
	std::vector<size_t> bounds;
	std::istringstream list(text);
	std::string entry;
	while (std::getline(list, entry, ',')) {
		std::istringstream number(entry);
		int bound = -1;
		std::string rest;
		if (not(number >> bound) or (number >> rest) or bound < 0) {
			this->Error("The QDC bounds have to be sample numbers with commas in between, got " + text);
		}
		if (not bounds.empty() and static_cast<size_t>(bound) <= bounds.back()) {
			this->Error("The QDC bounds have to be ascending, got " + text);
		}
		bounds.push_back(static_cast<size_t>(bound));
	}
	if (bounds.size() < 2) {
		this->Error("The QDC node needs at least two bounds, got " + text);
	}
	this->console->info("{} QDC sums, bounds {}", bounds.size() - 1, text);
	this->Settings.push_back(bounds);
	return this->Settings.size() - 1;
}

size_t QDCAnalyzer::GetMinLength(size_t setting) const {
	return this->Settings[setting].back();
}

bool QDCAnalyzer::NeedsBaseline([[maybe_unused]] size_t setting) const {
	return true;
}

void QDCAnalyzer::Analyze(PhysicsData& evt, size_t setting, [[maybe_unused]] PLOTS::PlotRegistry* hismanager) {
	evt.CalcTraceQDCSums(this->Settings[setting]);
}
