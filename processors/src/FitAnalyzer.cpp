#include "FitAnalyzer.hpp"

#include <stdexcept>
#include <string>

#include "TH1.h"

FitAnalyzer::FitAnalyzer(const std::string& log)
	: SubAnalyzer(log, "FitAnalyzer") {
	this->currsave = 0;
	this->NumTraceFits = 0;
	this->fittime = 0.0;
}

FitAnalyzer::~FitAnalyzer() {
	this->console->info("Number of traces fit : {}, total time spent fitting {:.3f}s", this->NumTraceFits, this->fittime / 1000.0);
}

size_t FitAnalyzer::AddSettings(const pugi::xml_node& node) {
	this->CheckAttributes(node, {"name", "min", "max"}, {"max_save"});
	try {
		this->Settings.push_back({RootFitter(node), node.attribute("max_save").as_int(100)});
	} catch (const std::runtime_error& e) {
		this->Error(std::string("error parsing the Fit node : ") + e.what());
	}
	this->console->info("Fit with {}", node.attribute("name").as_string());
	return this->Settings.size() - 1;
}

size_t FitAnalyzer::GetMinLength([[maybe_unused]] size_t setting) const {
	return 1;
}

void FitAnalyzer::Analyze(PhysicsData& evt, size_t setting, [[maybe_unused]] PLOTS::PlotRegistry* hismanager) {
	auto& s = this->Settings[setting];
	const auto& trace = evt.GetRawTrace();
	if (s.fitter.fithist == nullptr) {
		s.fitter.fithist = new TH1D((s.fitter.FitFuncName + evt.GetCMapID()).c_str(), s.fitter.FitFuncName.c_str(), trace.size(), 0, trace.size());
	}
	for (size_t idx = 0; idx < trace.size(); ++idx) {
		s.fitter.fithist->SetBinContent(idx + 1, trace.at(idx));
		// s.fitter.fithist->SetBinError(idx+1,std::sqrt(trace.at(idx)));
		s.fitter.fithist->SetBinError(idx + 1, 0.5);
	}
	for (const auto& parinfo : s.fitter.ParamInfo) {
		auto idx = std::get<0>(parinfo);
		auto isbounded = std::get<1>(parinfo);
		auto isfixed = std::get<2>(parinfo);
		auto value = std::get<4>(parinfo);
		auto lbound = std::get<5>(parinfo);
		auto ubound = std::get<6>(parinfo);

		s.fitter.fitfunc->SetParameter(idx, value);
		if (isfixed) {
			s.fitter.fitfunc->FixParameter(idx, value);
		}

		if (isbounded) {
			s.fitter.fitfunc->SetParLimits(idx, lbound, ubound);
		}
	}
	this->fit_start_time = std::chrono::high_resolution_clock::now();
	this->FitResult = s.fitter.fithist->Fit(s.fitter.fitfunc, "0SQ", "", s.fitter.FitRange.first, s.fitter.FitRange.second);
	this->fit_stop_time = std::chrono::high_resolution_clock::now();
	std::chrono::duration<double, std::milli> dur = this->fit_stop_time - this->fit_start_time;
	this->fittime += dur.count();
	++(this->NumTraceFits);
	// add params to evt
	for (const auto& parinfo : s.fitter.ParamInfo) {
		auto idx = std::get<0>(parinfo);
		auto parname = std::get<3>(parinfo);
		evt.AddTraceFitInfo(parname, this->FitResult->Parameter(idx), this->FitResult->ParError(idx));
		// this->console->info("{} : {}+-{}",parname,this->FitResult->Parameter(idx),this->FitResult->ParError(idx));
	}
	evt.AddTraceFitInfo("Chi2/NDF", this->FitResult->Chi2(), this->FitResult->Ndf());
	if (this->currsave < s.maxsave) {
		this->console->info("===== BEGIN TRACE FIT DUMP {}/{} ====", this->currsave, s.maxsave);
		std::string savename = "FitHist_" + std::to_string(this->currsave);
		this->console->info("saving fit for evt : {} as {}", evt, savename);
		this->console->info("fit values : Chi2/NdF : {}/{} : {}", this->FitResult->Chi2(), this->FitResult->Ndf(), this->FitResult->Chi2() / static_cast<double>(this->FitResult->Ndf()));
		for (const auto& parinfo : s.fitter.ParamInfo) {
			auto idx = std::get<0>(parinfo);
			auto parname = std::get<3>(parinfo);
			this->console->info("{} : {} +- {}", parname, this->FitResult->Parameter(idx), this->FitResult->ParError(idx));
		}
		TH1* currhist = dynamic_cast<TH1*>(s.fitter.fithist->Clone(savename.c_str()));
		currhist->Write(0, 2, 0);
		this->console->info("===== END TRACE FIT DUMP {}/{} , {} ms====", this->currsave, s.maxsave, dur.count());
		++(this->currsave);
	}
	s.fitter.fithist->GetListOfFunctions()->Clear();
}
