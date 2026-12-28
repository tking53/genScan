// GenBayesUnfold : Richardson-Lucy (Bayesian) unfolding of a spectrum with a set of response functions
//   GenBayesUnfold -c config.yaml [-o prefix]     writes prefix.root and prefix.log
// the config keys are in bayesian/README.md ; SPDLOG_LEVEL=debug logs every iteration

#include <cstdlib>
#include <fstream>
#include <memory>
#include <sstream>
#include <string>
#include <vector>

#include <spdlog/cfg/env.h>
#include <spdlog/fmt/ostr.h>
#include <spdlog/sinks/basic_file_sink.h>
#include <spdlog/sinks/ringbuffer_sink.h>
#include <spdlog/sinks/stdout_color_sinks.h>
#include <spdlog/spdlog.h>

#include <boost/program_options.hpp>

#include "BayesConfig.hpp"
#include "Unfold.hpp"

int main(int argc, char* argv[]) {
	std::string config, output;
	std::vector<std::string> files, hists;
	// clang-format off
	boost::program_options::options_description options("GenBayesUnfold options");
	options.add_options()
		("help,h", "produce help message")
		("config,c", boost::program_options::value<std::string>(&config), "the yaml config")
		("output,o", boost::program_options::value<std::string>(&output), "the output prefix : prefix.root and prefix.log (instead of the config's Output)")
		("file,f", boost::program_options::value<std::vector<std::string>>(&files)->composing(), "the data file instead of the config's (the same Hist) : file for every spectrum, or spectrum=file, repeatable ; the backgrounds and responses are not replaced")
		("histogram,H", boost::program_options::value<std::vector<std::string>>(&hists)->composing(), "the data histogram instead of the config's : histogram (one spectrum), or spectrum=histogram, repeatable ; the spectrum keeps its Name and ResponseHist")
		;
	// clang-format on
	boost::program_options::positional_options_description p;
	p.add("config", 1);
	// the console from the start ; what is logged before the prefix is known is kept and goes to the log file too
	auto console = std::make_shared<spdlog::sinks::stdout_color_sink_mt>();
	auto early = std::make_shared<spdlog::sinks::ringbuffer_sink_mt>(1000);
	auto logger = std::make_shared<spdlog::logger>("GenBayesUnfold", spdlog::sinks_init_list{console, early});
	spdlog::set_default_logger(logger);
	spdlog::cfg::load_env_levels();
	try {
		boost::program_options::variables_map vm;
		store(boost::program_options::command_line_parser(argc, argv).options(options).positional(p).run(), vm);
		notify(vm);
		if (vm.count("help") or config.empty()) {
			std::ostringstream text;
			text << options;
			spdlog::info("GenBayesUnfold -c config.yaml [-o prefix] [-f file | -f spectrum=file ...] [-H histogram | -H spectrum=histogram ...]\n{}", text.str());
			return vm.count("help") ? EXIT_SUCCESS : EXIT_FAILURE;
		}
		Bayesian::Config c = Bayesian::LoadConfig(config);
		for (int ii = 0; ii < argc; ++ii) {
			const std::string a = argv[ii];
			const bool quote = a.empty() or a.find_first_of(" \t'\"\\$") != std::string::npos;
			c.command += (ii == 0 ? "" : " ") + (quote ? "'" + a + "'" : a);
		}
		if (not output.empty()) {
			c.output = Bayesian::OutputPrefix(output);
		}
		if (c.output.empty()) {
			throw std::runtime_error(config + " : no Output in the config and no -o given");
		}
		Bayesian::OverrideData(c, files, hists);
		// before the log is opened : neither output may be an input
		Bayesian::CheckOutputs(c);
		{
			// the lines logged so far, as they were formatted, start the log
			std::ofstream log(c.output + ".log", std::ios::trunc);
			if (not log) {
				throw std::runtime_error("cannot write the log " + c.output + ".log");
			}
			for (const auto& line : early->last_formatted()) {
				log << line;
			}
		}
		logger->sinks() = {console, std::make_shared<spdlog::sinks::basic_file_sink_mt>(c.output + ".log", false)};
		spdlog::info("config {}, output {}.root, log {}.log", config, c.output, c.output);
		Bayesian::RunUnfold(c);
	} catch (const std::exception& e) {
		spdlog::error(e.what());
		return EXIT_FAILURE;
	}
	return EXIT_SUCCESS;
}
