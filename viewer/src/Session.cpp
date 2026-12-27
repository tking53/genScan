#include <algorithm>
#include <cerrno>
#include <csignal>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <thread>

#include <spdlog/sinks/basic_file_sink.h>

#include "TROOT.h"

#include "GenViewerCanvas.hpp"
#include "HelpText.hpp"
#include "Render.hpp"
#include "Session.hpp"

namespace Viewer {
	std::unique_ptr<TCutG> Banana::MakeCut() const {
		auto cut = std::make_unique<TCutG>(("B" + std::to_string(this->id)).c_str(), static_cast<int>(this->points.size()) + 1);
		for (size_t ii = 0; ii < this->points.size(); ++ii) {
			cut->SetPoint(static_cast<int>(ii), this->points[ii].first, this->points[ii].second);
		}
		if (not this->points.empty()) {
			cut->SetPoint(static_cast<int>(this->points.size()), this->points.front().first, this->points.front().second);
		}
		return cut;
	}

	Session::Session(Output out, bool batch) :
		Print(std::move(out)),
		Batch(batch),
		Quit(false),
		Errors(0),
		Memory(std::make_shared<MemorySource>("memory buffers")),
		Projections(std::make_shared<MemorySource>("projections")),
		ActiveWindow(0),
		Fig(1),
		LiveSeconds(0.0),
		WaitingForReturn(false),
		InQueue(false),
		LoopDepth(0),
		LoopCount(0),
		LogOn(false),
		FitYLo(0.0),
		FitYHi(0.0),
		NextID(1),
		IDStep(1),
		CursorOn(false),
		PendingU(false),
		LastPx(0),
		LastPy(0),
		LabelColor(1),
		XYColor(2),
		GainX(),
		GainY(),
		Snapshot(std::make_shared<SnapshotSource>()),
		NextRate(1),
		CalDegree(1),
		CalScale(false),
		CalxCode('N'),
		CalxRelative(false),
		CalxScale(false),
		EffDegree(3),
		PeaksLive(0.0),
		DgateLo(0.0),
		DgateHi(0.0),
		DgateChi2(0.0),
		DgateNdf(0),
		DgateJointOn(false),
		FcsvOn(false),
		FcsvRows(0),
		PeaksRelative(false),
		EffRelative(false),
		CalwDegree(3),
		DriftCode('N'),
		DriftTimeX(false),
		DriftTwo(false),
		DriftRef(0.0),
		DriftRef2(0.0),
		DriftLo(0.0),
		DriftHi(0.0),
		DriftLo2(0.0),
		DriftHi2(0.0),
		MfitLo(0.0),
		MfitHi(0.0),
		MfitMethod(FitMethod::GFIT),
		MfitTrack(false),
		DecayCode('N'),
		CalxDegree(1),
		CalxSlots(13),
		CalxChannels(16),
		GammaLoaded(false),
		RateSeconds(10.0),
		RateReading(false) {
		this->Sources['T'] = this->Snapshot;
		this->LastRate = std::chrono::steady_clock::now();
		this->Sources['M'] = this->Memory;
		this->Sources['P'] = this->Projections;
		this->Draw = std::make_unique<Render>(batch, [this](int event, int px, int py) { return this->CanvasEvent(event, px, py); });
		this->Windows.resize(FigLayout(this->Fig).size());
		this->WaitUntil = std::chrono::steady_clock::now();
		this->LastLive = std::chrono::steady_clock::now();
		this->LastPing = std::chrono::steady_clock::now();
		try {
			this->Log = spdlog::get("GenViewerLog");
			if (not this->Log) {
				this->Log = spdlog::basic_logger_mt("GenViewerLog", "genviewer.log", false);
				this->Log->set_pattern("%Y-%m-%d %H:%M:%S %v");
				this->Log->flush_on(spdlog::level::info);
			}
		} catch (const spdlog::spdlog_ex& e) {
			this->Log.reset();
		}
	}

	Session::~Session() {
		this->Pending.clear();
		if (this->OutputFile) {
			this->OutputFile->Close();
		}
	}

	void Session::Out(const std::string& text) {
		std::istringstream lines(text);
		std::string line;
		while (std::getline(lines, line)) {
			this->Print(line);
			if (this->LogOn) {
				this->ToLog(line);
			}
		}
	}

	void Session::Error(const std::string& text) {
		++this->Errors;
		this->Out("error : " + text);
	}

	void Session::ToLog(const std::string& text) {
		if (this->Log) {
			this->Log->info(text);
		}
	}

	void Session::Prompt(const std::string& label, std::function<void(const std::string&)> action) {
		this->PromptLabel = label;
		this->PromptAction = std::move(action);
		this->Out(label);
	}

	std::shared_ptr<PlotSource> Session::GetSource(char code) {
		auto it = this->Sources.find(code);
		return it == this->Sources.end() ? nullptr : it->second;
	}

	//------------------------------------------------------------------ running commands

	void Session::Execute(const std::string& line) {
		if (this->PromptAction) {
			auto action = std::move(this->PromptAction);
			this->PromptAction = nullptr;
			this->PromptLabel.clear();
			try {
				action(line);
			} catch (const std::exception& e) {
				this->Error(e.what());
			}
			return;
		}
		if (this->WaitingForReturn) {
			// WO : any line (an empty one too) goes on
			this->WaitingForReturn = false;
			std::string verb = ParseLine(line).verb;
			if (verb == "KILL") {
				this->Queue.clear();
				this->Out("the loop or command file was stopped");
				return;
			}
			this->RunQueue();
			if (line.find_first_not_of(" \t") == std::string::npos) {
				return;
			}
		}
		this->Queue.push_back(line);
		this->RunQueue();
	}

	void Session::RunQueue() {
		if (this->InQueue) {
			return;
		}
		this->InQueue = true;
		while (not this->Queue.empty() and not this->Quit) {
			if (this->WaitingForReturn or std::chrono::steady_clock::now() < this->WaitUntil or this->PromptAction) {
				break;
			}
			std::string line = this->Queue.front();
			this->Queue.pop_front();
			this->ExecuteOne(line);
			if (this->Batch) {
				this->Flush();
			}
		}
		this->InQueue = false;
	}

	void Session::RunFile(const std::string& path) {
		std::ifstream input(path);
		if (not input.good()) {
			std::string withext = path + ".cmd";
			input.open(withext);
			if (not input.good()) {
				throw std::runtime_error("unable to open the command file " + path);
			}
		}
		std::vector<std::string> lines;
		std::string line;
		while (std::getline(input, line)) {
			lines.push_back(line);
		}
		// the file runs before what was waiting
		for (auto it = lines.rbegin(); it != lines.rend(); ++it) {
			this->Queue.push_front(*it);
		}
	}

	void Session::ExecuteOne(const std::string& line) {
		CommandLine cmd = ParseLine(line);
		if (this->LoopDepth > 0) {
			if (cmd.verb == "LOOP") {
				++this->LoopDepth;
			} else if (cmd.verb == "ENDL" or cmd.verb == "ENDLOOP") {
				--this->LoopDepth;
			} else if (cmd.verb == "KILL") {
				this->LoopDepth = 0;
				this->LoopBody.clear();
				this->Out("the loop was killed");
				return;
			}
			if (this->LoopDepth == 0) {
				// the body runs LoopCount times before the lines that were waiting
				std::vector<std::string> run;
				for (int ii = 0; ii < this->LoopCount; ++ii) {
					run.insert(run.end(), this->LoopBody.begin(), this->LoopBody.end());
				}
				this->LoopBody.clear();
				for (auto it = run.rbegin(); it != run.rend(); ++it) {
					this->Queue.push_front(*it);
				}
				return;
			}
			this->LoopBody.push_back(line);
			return;
		}
		if (this->LogOn) {
			this->ToLog("> " + line);
		}
		try {
			std::string name, expr;
			if (IsAssignment(line, name, expr)) {
				double value = this->Syms.Evaluate(expr);
				this->Syms.Set(name, value);
				return;
			}
			if (cmd.Empty()) {
				return;
			}
			if (cmd.verb == "LOOP") {
				double n = 0.0;
				if (cmd.args.empty() or not this->Syms.Number(cmd.args[0], n)) {
					throw std::runtime_error("LOOP needs a count, LOOP N");
				}
				this->LoopCount = std::max(0, static_cast<int>(n));
				this->LoopDepth = 1;
				this->LoopBody.clear();
				return;
			}
			if (cmd.verb == "ENDL" or cmd.verb == "ENDLOOP") {
				throw std::runtime_error("ENDL without LOOP");
			}
			this->Dispatch(cmd);
		} catch (const std::exception& e) {
			this->Error(e.what());
		}
	}

	void Session::Dispatch(const CommandLine& cmd) {
		if (this->MiscCommand(cmd) or this->FileCommand(cmd) or this->DisplayCommand(cmd) or this->LabelCommand(cmd) or this->HisCommand(cmd) or this->LiveCommand(cmd) or this->CalibCommand(cmd) or this->SaveCommand(cmd) or this->BufferCommand(cmd) or this->BananaCommand(cmd) or this->FitCommand(cmd)) {
			return;
		}
		throw std::runtime_error("unknown command " + cmd.verb + ", H lists the help topics");
	}

	bool Session::MiscCommand(const CommandLine& cmd) {
		const std::string& v = cmd.verb;
		if (v == "END" or v == "QUIT" or v == "EXIT") {
			this->Quit = true;
		} else if (v == "H" or v == "HELP") {
			this->Out(HelpFor(cmd.Upper(0)));
		} else if (v == "CMD") {
			if (cmd.rest.empty()) {
				throw std::runtime_error("CMD needs a file, CMD FIL or CMD FIL.EXT");
			}
			this->RunFile(this->Syms.Substitute(cmd.rest));
		} else if (v == "WAIT") {
			double ms = 0.0;
			if (cmd.args.empty() or not this->Syms.Number(cmd.args[0], ms)) {
				throw std::runtime_error("WAIT needs milliseconds");
			}
			ms = std::clamp(ms, 0.0, 60000.0);
			if (this->Batch) {
				this->Flush();
				// the rate monitors go on sampling while a batch run waits
				const auto until = std::chrono::steady_clock::now() + std::chrono::milliseconds(static_cast<long>(ms));
				while (std::chrono::steady_clock::now() < until) {
					std::this_thread::sleep_for(std::min<std::chrono::steady_clock::duration>(std::chrono::milliseconds(50), until - std::chrono::steady_clock::now()));
					this->PollRates(true);
				}
			} else {
				this->WaitUntil = std::chrono::steady_clock::now() + std::chrono::milliseconds(static_cast<long>(ms));
			}
		} else if (v == "WO" or v == "WOA" or v == "WHOA") {
			if (not this->Batch and not this->Queue.empty()) {
				this->WaitingForReturn = true;
				this->Out("Type [RETURN] to CONTINUE---> (KILL stops)");
			}
		} else if (v == "KILL") {
			this->Queue.clear();
		} else if (v == "DSYM" or v == "LSYM") {
			std::string text;
			for (const auto& [name, value] : this->Syms.All()) {
				text += name + " = " + FormatValue(value) + "\n";
			}
			if (text.empty()) {
				text = "no symbols are defined";
			}
			if (v == "DSYM") {
				this->Out(text);
			} else {
				this->ToLog(text);
			}
		} else if (v == "ZSYM") {
			this->Syms.Clear();
		} else if (v == "LON") {
			this->LogOn = true;
			this->Out("logging to genviewer.log");
		} else if (v == "LOF") {
			this->LogOn = false;
		} else {
			return false;
		}
		return true;
	}

	//------------------------------------------------------------------ background work

	void Session::Poll() {
		this->RunQueue();
		// the crosshair follows the mouse once a pass, however many motion events came
		this->Draw->FlushCrosshair();
		// the live plots that came in
		for (auto it = this->Pending.begin(); it != this->Pending.end();) {
			if (it->result.wait_for(std::chrono::seconds(0)) != std::future_status::ready) {
				++it;
				continue;
			}
			auto hists = it->result.get();
			size_t ii = it->window;
			bool keepview = it->keepview;
			it = this->Pending.erase(it);
			if (ii >= this->Windows.size()) {
				continue;
			}
			Window& w = this->Windows[ii];
			bool any = false;
			for (size_t k = 0; k < w.layers.size() and k < hists.size(); ++k) {
				if (hists[k]) {
					w.layers[k].hist = std::move(hists[k]);
					any = true;
				}
			}
			if (any) {
				w.updated = std::chrono::steady_clock::now();
				try {
					this->ShowWindow(ii, keepview);
				} catch (const std::exception& e) {
					this->Error(e.what());
				}
			}
		}
		const auto now = std::chrono::steady_clock::now();
		if (this->LiveSeconds > 0.0 and this->Pending.empty() and std::chrono::duration<double>(now - this->LastLive).count() >= this->LiveSeconds) {
			this->LastLive = now;
			this->Refresh(false);
		}
		this->PollRates(this->Batch);
		// notice when a scan ends even when nothing is asked of it
		if (std::chrono::duration<double>(now - this->LastPing).count() >= 2.0) {
			this->LastPing = now;
			for (auto& [code, src] : this->Sources) {
				if (auto live = std::dynamic_pointer_cast<LiveSource>(src); live) {
					live->Ping();
				}
			}
		}
		this->CheckScanEnd();
	}

	void Session::Flush() {
		while (not this->Pending.empty()) {
			for (auto& p : this->Pending) {
				p.result.wait();
			}
			this->Poll();
		}
		this->CheckScanEnd();
	}

	namespace {
		/// every command GenViewer knows, for completion
		const std::vector<std::string>& CommandNames() {
			static const std::vector<std::string> names = {
				"A12", "A21", "ADD1", "ADD2", "ALIM", "ASYM", "BACK", "BAN", "BNA", "BNB", "BND", "BNDEG", "BNF", "BNG", "BNI", "BNK",
				"BNL", "BNM", "BNO", "BNP", "BNR", "BNS", "BNT", "BNZ", "BZOT", "C", "C1", "C2", "CAL", "CLO", "CMD", "COL", "COMP",
				"CRUN", "CTIT", "D", "D1", "D2", "DARK", "DC", "DD", "DDID", "DDIR", "DDX", "DEL", "DF", "DFI", "DFIL", "DIR", "DL", "DMM", "DNOR",
				"DPK", "DPPB", "DPX", "DR", "DS", "DSUM", "DSX", "DSYM", "DX", "ECAL", "END", "ENDL", "EXIT", "FB", "FIG", "FIND",
				"FIT", "FSTAT", "FW", "GASP", "GEN", "GFIT", "GWID", "GX", "GXA", "GXO", "GXS", "GXSA", "GXSO", "GY", "GYA", "GYO",
				"GYS", "GYSA", "GYSO", "H", "HADD", "HCOP", "HDIV", "HSTA", "GSX", "GSY", "GSXOF", "GSYOF", "SHIF", "SHAD", "SNAP", "DSNAP", "RATE", "DRATE", "CALF", "SAVE", "VIEW", "CALX", "CALW", "EFF", "PEAKS", "IDENT", "DRIFT", "MFIT", "DECAY", "DGATE", "FCSV", "SNIP", "SB", "HELP", "I", "IA", "IDST", "IN", "IO", "IS", "ISA", "ISO", "KILL", "KPPL", "LBL", "LDIR",
				"LFIT", "LIGHT", "LIN", "LIVE", "LOF", "LOG", "LON", "LOOP", "LSYM", "M1", "M2", "M2D1", "MN12", "MN21", "MOF", "MON", "MSK1",
				"MSK2", "MX12", "MX21", "NBC", "NOFI", "NUID", "O1", "O2", "OU", "OV", "PBX", "PBY", "PJ", "PJA", "PJAL", "PJO", "PJS", "PJSA",
				"PJSO", "PK", "PKBASE", "PLOF", "PLON", "PR", "PR1", "PR2", "PRB", "PRINT", "PRP", "PZOT", "QF", "QUIT", "RELI", "RF", "RFIT",
				"S1", "S2", "SAH", "SAL", "SAV", "SAW", "SAX", "SET-", "SET1", "SET2", "SETH", "SETL", "SETW", "SF", "SIDA", "SKIP",
				"SSI", "ST", "SUM", "SUM1", "SUM2", "SUML", "SWAP", "U", "USDA", "VAHI", "VALO", "VB", "VW", "VX", "WAIT", "WIN",
				"WLIM", "WO", "WOOD", "XC", "XLAB", "YLAB", "ZLAB", "TLAB", "TOFS", "ZC", "LEG", "LEGL", "LEGM", "KRUD", "KRUD2", "XKRUD", "YKRUD", "LA7", "LA8", "LA9", "LAZ7", "LAZ8", "LAZ9", "LAL", "LAC", "LAP", "LAV", "LAJ", "XYF", "XYI", "XYD", "XYP", "XYC", "AXON", "AXOF", "YC", "Z1", "Z2", "ZBL", "ZCOL", "ZCON", "ZINT", "ZLEV", "ZLIN", "ZLOG", "ZMM", "ZSOF", "ZSON", "ZSYM",
			};
			return names;
		}

		/// the files and directories that start with word, directories end in /
		std::vector<std::string> PathsFor(const std::string& word, size_t& files) {
			std::vector<std::string> out;
			files = 0;
			std::string expanded = word;
			if (not word.empty() and word[0] == '~' and (word.size() == 1 or word[1] == '/')) {
				const char* home = std::getenv("HOME");
				expanded = std::string(home ? home : "") + word.substr(1);
				if (word.size() == 1) {
					return {"~/"};
				}
			}
			const auto slash = expanded.rfind('/');
			const std::string dir = slash == std::string::npos ? std::string(".") : (slash == 0 ? std::string("/") : expanded.substr(0, slash));
			const std::string base = slash == std::string::npos ? expanded : expanded.substr(slash + 1);
			const std::string keep = slash == std::string::npos ? std::string() : word.substr(0, word.rfind('/') + 1);
			std::error_code ec;
			for (std::filesystem::directory_iterator it(dir, std::filesystem::directory_options::skip_permission_denied, ec), end; not ec and it != end; it.increment(ec)) {
				const std::string name = it->path().filename().string();
				if (name.compare(0, base.size(), base) != 0 or (name[0] == '.' and (base.empty() or base[0] != '.'))) {
					continue;
				}
				std::error_code dec;
				const bool isdir = it->is_directory(dec);
				out.push_back(keep + name + (isdir ? "/" : ""));
				if (not isdir) {
					++files;
				}
			}
			std::sort(out.begin(), out.end());
			return out;
		}
	} // namespace

	Completion Session::CompleteLine(const std::string& line) {
		Completion result;
		const auto pos = line.find_last_of(" ,()");
		result.head = pos == std::string::npos ? std::string() : line.substr(0, pos + 1);
		const std::string word = pos == std::string::npos ? line : line.substr(pos + 1);
		const CommandLine before = ParseLine(result.head);
		if (before.verb.empty()) {
			// the command itself, in the case it is typed in
			const std::string upper = ToUpper(word);
			const bool lower = std::any_of(word.begin(), word.end(), [](unsigned char c) { return std::islower(c); });
			for (const auto& name : CommandNames()) {
				if (name.compare(0, upper.size(), upper) == 0) {
					std::string shown = name;
					if (lower) {
						std::transform(shown.begin(), shown.end(), shown.begin(), [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
					}
					result.options.push_back(shown);
				}
			}
			result.complete = result.options.size() == 1;
			return result;
		}
		static const std::vector<std::string> pathverbs = {"IN", "QF", "RF", "SF", "OU", "BAN", "CMD", "PRINT", "XYF", "SAVE"};
		if (std::find(pathverbs.begin(), pathverbs.end(), before.verb) != pathverbs.end() and before.args.empty()) {
			size_t files = 0;
			result.options = PathsFor(word, files);
			result.complete = result.options.size() == 1 and files == 1;
			return result;
		}
		// plot names of the last file code in the line
		char code = 'N';
		for (const auto& a : before.args) {
			if (a.size() == 1 and std::string("NQRSOPMT").find(static_cast<char>(std::toupper(static_cast<unsigned char>(a[0])))) != std::string::npos) {
				code = static_cast<char>(std::toupper(static_cast<unsigned char>(a[0])));
			}
		}
		const auto names = this->NamesOf(code);
		for (const auto& n : names) {
			if (n.compare(0, word.size(), word) == 0) {
				result.options.push_back(n);
			}
		}
		if (result.options.empty()) {
			const std::string upper = ToUpper(word);
			for (const auto& n : names) {
				if (ToUpper(n.substr(0, word.size())) == upper) {
					result.options.push_back(n);
				}
			}
		}
		return result;
	}

	std::string Session::StatusLine() {
		std::string status;
		auto src = this->GetSource('N');
		status += src ? src->Describe() : std::string("no IN source");
		status += " | FIG " + std::to_string(this->Fig) + " WIN " + std::to_string(this->ActiveWindow + 1);
		// the plot of the active window with its ID
		if (this->ActiveWindow < this->Windows.size() and not this->Windows[this->ActiveWindow].layers.empty()) {
			const auto& layer = this->Windows[this->ActiveWindow].layers.front();
			const int id = this->IdOf(layer.code, layer.name);
			status += " : " + std::string(1, layer.code) + " " + (id >= 0 ? FormatId(id) + " " : std::string()) + layer.name;
			if (this->Windows[this->ActiveWindow].layers.size() > 1) {
				status += " +" + std::to_string(this->Windows[this->ActiveWindow].layers.size() - 1);
			}
		}
		if (this->LiveSeconds > 0.0) {
			status += " | LIVE " + FormatValue(this->LiveSeconds) + " s";
		}
		if (not this->Pending.empty()) {
			status += " | reading " + std::to_string(this->Pending.size());
		}
		// the rate monitors : the last rate, ! below MIN, - stopped
		if (not this->Rates.empty()) {
			status += " | RATE";
			size_t shown = 0;
			for (const auto& m : this->Rates) {
				if (shown == 4) {
					status += " +" + std::to_string(this->Rates.size() - shown);
					break;
				}
				status += " " + std::to_string(m.id) + ":" + (m.samples > 0 ? FormatValue(m.now, 4) + "/s" : std::string("..")) + (m.warning ? "!" : m.stopped ? "-" : "");
				++shown;
			}
		}
		if (this->CursorOn) {
			status += " | cursor";
			if (this->Cursor.valid) {
				status += " W" + std::to_string(this->Cursor.window + 1) + " x=" + FormatValue(this->Cursor.x, 6) + " y=" + FormatValue(this->Cursor.y, 6) + " counts=" + FormatValue(this->Cursor.counts, 8);
				if (this->Settings.hascal) {
					status += " E=" + FormatValue(this->Energy(this->Cursor.x), 6);
				}
			}
		}
		if (not this->Ending.empty()) {
			status += " | waiting for the scan output";
		}
		return status;
	}
} // namespace Viewer
