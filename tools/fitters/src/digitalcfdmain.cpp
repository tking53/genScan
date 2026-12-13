#include <chrono>
#include <cstdlib>
#include <fstream>
#include <limits>
#include <string>
#include <vector>

#include <spdlog/common.h>
#include <spdlog/spdlog.h>
#include <spdlog/cfg/env.h>
#include <spdlog/fmt/ostr.h>
#include <spdlog/sinks/basic_file_sink.h>
#include <spdlog/sinks/stdout_color_sinks.h>

#include <boost/program_options.hpp>

#include "DigitalCFD.hpp"

// Runs the fraction of peak digital CFD (DigitalCFD.hpp, as used by the TimingAnalyzer) on one trace
int main(int argc, char* argv[]) {
	std::string inputfile;
	std::string outputfile;
	double fraction = 0.5;
	int average = 2;
	int blen = 20;
	std::string polstr = "auto";
	size_t lo = 0;
	size_t hi = std::numeric_limits<size_t>::max();
	double threshold = 0.0;
	double nspersample = 4.0;
	double tracedelay = 0.0;
	double timestamp = 0.0;
	double offset = 0.0;
	int nval = 1;

	// clang-format off
	boost::program_options::options_description cmdline_options("Generic Options");
	cmdline_options.add_options()
		("help,h", "produce help message")
		("inputfile,i", boost::program_options::value<std::string>(&inputfile)->default_value("trace.txt"), "file to read the trace data in formatted as x y_i")
		("outputfile,o", boost::program_options::value<std::string>(&outputfile)->default_value("cfd.txt"), "file to write x y_i baseline-subtracted_i smoothed_i to")
		("fraction,f", boost::program_options::value<double>(&fraction)->default_value(0.5), "constant fraction of the peak, 0 < f < 1")
		("average,m", boost::program_options::value<int>(&average)->default_value(2), "samples in the trailing moving average (1 = none), its delay is removed from the crossing")
		("baseline,b", boost::program_options::value<int>(&blen)->default_value(20), "samples at the start of the trace used for the baseline")
		("polarity,p", boost::program_options::value<std::string>(&polstr)->default_value("auto"), "auto, positive or negative")
		("min", boost::program_options::value<size_t>(&lo)->default_value(0), "first sample of the peak search window")
		("max", boost::program_options::value<size_t>(&hi), "end (exclusive) of the peak search window (default : end of trace)")
		("threshold", boost::program_options::value<double>(&threshold)->default_value(0.0), "minimum peak height above the baseline (the peak must also exceed 5 baseline sigma)")
		("ns-per-sample", boost::program_options::value<double>(&nspersample)->default_value(4.0), "sample spacing in ns, for the corrected time")
		("trace-delay", boost::program_options::value<double>(&tracedelay)->default_value(0.0), "trace delay in ns, for the corrected time")
		("timestamp", boost::program_options::value<double>(&timestamp)->default_value(0.0), "event timestamp in ns, for the corrected time")
		("offset", boost::program_options::value<double>(&offset)->default_value(0.0), "channel offset in ns, for the corrected time")
		("numeval,n", boost::program_options::value<int>(&nval)->default_value(1), "number of times to run the CFD for timing purposes");
	// clang-format on

	try {
		boost::program_options::variables_map vm;
		store(boost::program_options::command_line_parser(argc, argv).options(cmdline_options).run(), vm);
		notify(vm);
		if (vm.count("help") or argc <= 1) {
			spdlog::info(cmdline_options);
			exit(EXIT_SUCCESS);
		}
	} catch (std::exception& e) {
		spdlog::error(e.what());
		exit(EXIT_FAILURE);
	}

	int polarity = 0;
	if (polstr == "positive") {
		polarity = 1;
	} else if (polstr == "negative") {
		polarity = -1;
	} else if (polstr != "auto") {
		spdlog::error("polarity must be auto, positive or negative, provided : {}", polstr);
		exit(EXIT_FAILURE);
	}
	if (not(fraction > 0.0 and fraction < 1.0)) {
		spdlog::error("fraction must be between 0 and 1, provided : {}", fraction);
		exit(EXIT_FAILURE);
	}
	if (average < 1) {
		spdlog::error("average must be at least 1, provided : {}", average);
		exit(EXIT_FAILURE);
	}

	float currx, curry;
	std::vector<float> tracexvals;
	std::vector<float> traceyvals;
	std::ifstream input(inputfile);
	if (not input.is_open()) {
		spdlog::error("unable to open {}", inputfile);
		exit(EXIT_FAILURE);
	}
	while (input >> currx >> curry) {
		tracexvals.push_back(currx);
		traceyvals.push_back(curry);
	}
	input.close();

	if (blen < 1 or static_cast<size_t>(blen) >= traceyvals.size()) {
		spdlog::error("inappropriate baseline < 1 or >= trace length : {}, provided : {}", traceyvals.size(), blen);
		exit(EXIT_FAILURE);
	}

	DigitalCFD<float> cfd(fraction, average, blen, polarity);

	auto start_time = std::chrono::high_resolution_clock::now();
	for (int ii = 0; ii < nval; ++ii) {
		cfd.RunFilter(traceyvals, lo, hi, threshold);
	}
	auto stop_time = std::chrono::high_resolution_clock::now();
	std::chrono::duration<double, std::milli> dur = (stop_time - start_time);
	bool ok = cfd.RunFilter(traceyvals, lo, hi, threshold);
	spdlog::info("Time to run the CFD {} times : {} ms", nval, dur.count());
	spdlog::info("Baseline : {:.3f} +- {:.3f}, polarity : {}", cfd.baseline, cfd.baselinesigma, cfd.usedpolarity);
	spdlog::info("Peak : {:.3f} at sample {}", cfd.peak, cfd.peakidx);
	if (ok) {
		spdlog::info("Crossing : {:.4f} samples", cfd.crossing);
		spdlog::info("Corrected time : {:.4f} ns (timestamp {} - trace delay {} + crossing * {} ns + offset {})",
			     CFDCorrectedTime(timestamp, tracedelay, nspersample, cfd.crossing, offset), timestamp, tracedelay, nspersample, offset);
	} else {
		spdlog::warn("No crossing found (peak below threshold or 5 baseline sigma, or no rise through the fraction inside the window)");
	}

	std::ofstream out(outputfile);
	for (size_t ii = 0; ii < tracexvals.size(); ++ii) {
		out << tracexvals[ii] << ' ' << traceyvals[ii] << ' ' << cfd.bltrace[ii] << ' ' << cfd.smoothed[ii] << std::endl;
	}
	out.close();

	return ok ? EXIT_SUCCESS : EXIT_FAILURE;
}
