#ifndef __FIT_ANALYZER_HPP__
#define __FIT_ANALYZER_HPP__

#include <chrono>
#include <vector>

#include "TFitResult.h"
#include "TFitResultPtr.h"

#include "RootFitter.hpp"
#include "SubAnalyzer.hpp"

/// Fit node : fits the raw trace with one of the functions of RootFitter.hpp, very slow.
/// The parameters are stored in the hit (PhysicsData::GetTraceFitValue). The first max_save fits are written to the root file.
class FitAnalyzer : public SubAnalyzer {
public:
	FitAnalyzer(const std::string&);
	virtual ~FitAnalyzer();

	virtual size_t AddSettings(const pugi::xml_node&);
	virtual size_t GetMinLength(size_t) const;
	virtual void Analyze(PhysicsData&, size_t, PLOTS::PlotRegistry*);

private:
	struct FitSettings {
		RootFitter fitter;
		int maxsave;
	};
	std::vector<FitSettings> Settings;

	TFitResultPtr FitResult;

	std::chrono::time_point<std::chrono::high_resolution_clock> fit_start_time;
	std::chrono::time_point<std::chrono::high_resolution_clock> fit_stop_time;
	double fittime;

	int currsave;
	int NumTraceFits;
};

#endif
