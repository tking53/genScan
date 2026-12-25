// GenViewer : damm for genScan, the plots of a live GenScanor or of genScan ROOT files
//   GenViewer                              the console, IN file.root or IN host:port to start
//   GenViewer -i run.root                  open run.root as the IN source
//   GenViewer -i localhost:9090            watch the scan listening on port 9090
//   GenViewer -i run.root -b cmds.cmd      run cmds.cmd without windows (PRINT writes the plots)
//   GenViewer -i run.root -b -e "DD Raw" -e "PRINT raw.png"   the -e commands without windows
#include <cstdio>
#include <iostream>
#include <string>
#include <vector>

#include <boost/program_options.hpp>

#include <spdlog/spdlog.h>

#include "TApplication.h"
#include "TError.h"
#include "TH1.h"
#include "TROOT.h"

#include "Console.hpp"
#include "Session.hpp"

namespace {
	std::function<void(const std::string&)> RootMessages;

	/// ROOT's messages go to the console so they do not break the terminal screen
	void ToConsole(int level, Bool_t abort, const char* location, const char* msg) {
		if (level < gErrorIgnoreLevel) {
			return;
		}
		// a scan closing its connection, GenViewer says so itself
		const std::string where(location ? location : "");
		if (where.find("UnixRecv") != std::string::npos or where.find("UnixSend") != std::string::npos) {
			return;
		}
		std::string kind = level >= kError ? "error" : level >= kWarning ? "warning" : "info";
		std::string text = "ROOT " + kind + " in " + std::string(location ? location : "") + " : " + std::string(msg ? msg : "");
		if (RootMessages) {
			RootMessages(text);
		} else {
			std::cerr << text << std::endl;
		}
		if (abort) {
			std::abort();
		}
	}
} // namespace

int main(int argc, char* argv[]) {
	std::string input;
	std::string batchfile;
	std::vector<std::string> commands;
	boost::program_options::options_description desc("GenViewer, damm for genScan : the plots of a live GenScanor or of genScan ROOT files.\nH in GenViewer lists the commands.\nOptions");
	desc.add_options()
		("help,h", "this help")
		("input,i", boost::program_options::value<std::string>(&input), "the IN source : file.root, or host:port of a live GenScanor (GenScanor --port, default 9090)")
		("batch,b", boost::program_options::value<std::string>(&batchfile)->implicit_value(""), "run without windows or console and quit : the -e commands, then this command file if one is given, PRINT writes the plots")
		("execute,e", boost::program_options::value<std::vector<std::string>>(&commands)->composing(), "a command to run first, may be given more than once");
	boost::program_options::variables_map vm;
	try {
		boost::program_options::store(boost::program_options::parse_command_line(argc, argv, desc), vm);
		boost::program_options::notify(vm);
	} catch (const std::exception& e) {
		spdlog::error("{}", e.what());
		std::cout << desc << std::endl;
		return 1;
	}
	if (vm.count("help")) {
		std::cout << desc << std::endl;
		return 0;
	}

	TH1::AddDirectory(false);
	ROOT::EnableThreadSafety();
	const bool batch = vm.count("batch") > 0;
	if (batch) {
		gROOT->SetBatch(kTRUE);
		SetErrorHandler(ToConsole);
		Viewer::Session session([](const std::string& line) { std::cout << line << std::endl; }, true);
		if (not input.empty()) {
			session.Execute("IN " + input);
		}
		for (const auto& c : commands) {
			session.Execute(c);
		}
		if (not batchfile.empty()) {
			session.Execute("CMD " + batchfile);
		}
		session.Flush();
		return session.ErrorCount() > 0 ? 1 : 0;
	}

	int rootargc = 1;
	char name[] = "GenViewer";
	char* rootargv[] = {name, nullptr};
	TApplication app("GenViewer", &rootargc, rootargv);
	Viewer::Console console;
	RootMessages = [&console](const std::string& line) { console.Add(line); };
	SetErrorHandler(ToConsole);
	Viewer::Session session([&console](const std::string& line) { console.Add(line); }, false);
	console.Add("GenViewer, damm for genScan. H lists the help items, END quits.");
	if (not input.empty()) {
		session.Execute("IN " + input);
	}
	for (const auto& c : commands) {
		session.Execute(c);
	}
	int code = console.Run(session);
	RootMessages = nullptr;
	return code;
}
