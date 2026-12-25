#include <algorithm>
#include <chrono>
#include <cstdlib>
#include <fstream>
#include <thread>

#include <ftxui/component/component.hpp>
#include <ftxui/component/event.hpp>
#include <ftxui/component/loop.hpp>
#include <ftxui/component/screen_interactive.hpp>
#include <ftxui/dom/elements.hpp>

#include "TSystem.h"

#include "Console.hpp"

namespace Viewer {
	Console::Console(size_t keep, const std::string& history) :
		Keep(keep),
		HistoryPath(history),
		MaxHistory(1000),
		Changed(true) {
		std::string problem;
		this->MaxHistory = HistorySize(problem);
		if (not problem.empty()) {
			this->Add(problem);
		}
		if (this->MaxHistory == 0) {
			// no history : the file is neither read nor written, an old one stays as it is
			this->HistoryPath.clear();
		}
		this->LoadHistory();
	}

	long long Console::HistorySize(std::string& problem) {
		const long long standard = 1000;
		const char* value = std::getenv("GENVIEWER_HISTSIZE");
		if (value == nullptr or *value == '\0') {
			return standard;
		}
		try {
			size_t used = 0;
			const long long size = std::stoll(value, &used);
			if (used == std::string(value).size()) {
				return size;
			}
		} catch (const std::exception&) {
		}
		problem = "GENVIEWER_HISTSIZE=" + std::string(value) + " is not a whole number, " + std::to_string(standard) + " commands are kept";
		return standard;
	}

	std::string Console::DefaultHistory() {
		const char* home = std::getenv("HOME");
		return (home and *home) ? std::string(home) + "/.genviewer_history" : std::string();
	}

	void Console::LoadHistory() {
		if (this->HistoryPath.empty()) {
			return;
		}
		std::ifstream in(this->HistoryPath);
		std::string line;
		std::vector<std::string> all;
		while (std::getline(in, line)) {
			if (not line.empty()) {
				all.push_back(line);
			}
		}
		in.close();
		if (this->MaxHistory > 0 and all.size() > static_cast<size_t>(this->MaxHistory)) {
			all.erase(all.begin(), all.end() - static_cast<long>(this->MaxHistory));
			// the file is cut back to what is kept, so it does not grow without end
			std::ofstream out(this->HistoryPath, std::ios::trunc);
			for (const auto& l : all) {
				out << l << "\n";
			}
		}
		this->History = std::move(all);
	}

	void Console::Remember(const std::string& line) {
		if (line.empty() or (not this->History.empty() and this->History.back() == line)) {
			return;
		}
		this->History.push_back(line);
		if (this->MaxHistory > 0 and this->History.size() > static_cast<size_t>(this->MaxHistory)) {
			this->History.erase(this->History.begin());
		}
		if (not this->HistoryPath.empty()) {
			// appended at once, so a crash or ctrl-c keeps it
			std::ofstream out(this->HistoryPath, std::ios::app);
			out << line << "\n";
		}
	}

	void Console::Add(const std::string& line) {
		this->Lines.push_back(line);
		while (this->Lines.size() > this->Keep) {
			this->Lines.pop_front();
		}
		this->Changed = true;
	}

	namespace {
		/// the command line with a solid white block for the cursor, FTXUI's own cursor is a blinking bar
		ftxui::Element DrawCommand(const std::string& command, int cursor) {
			using namespace ftxui;
			auto block = [](const std::string& glyph) { return text(glyph) | bgcolor(Color::White) | color(Color::Black); };
			if (command.empty()) {
				return hbox({block(" "), text("command, H for help") | dim});
			}
			const size_t at = static_cast<size_t>(std::clamp(cursor, 0, static_cast<int>(command.size())));
			if (at >= command.size()) {
				return hbox({text(command), block(" ")});
			}
			// the whole character under the cursor, a UTF-8 character can be several bytes
			size_t end = at + 1;
			while (end < command.size() and (static_cast<unsigned char>(command[end]) & 0xC0) == 0x80) {
				++end;
			}
			return hbox({text(command.substr(0, at)), block(command.substr(at, end - at)), text(command.substr(end))});
		}
	} // namespace

	int Console::Run(Session& session) {
		using namespace ftxui;
		auto screen = App::Fullscreen();
		// the wheel and the trackpad scroll the output, without this the terminal sends them as UP and DOWN,
		// which step through the history ; to select text hold Option (iTerm2) or Shift (Linux terminals),
		// or turn off View > Allow Mouse Reporting in macOS Terminal, see the README
		screen.TrackMouse(true);
		std::string command;
		int historypos = -1;
		int scroll = 0;
		int cursor = 0;
		// after history and completion the text cursor goes to the end of the line
		auto set = [&](const std::string& text) {
			command = text;
			cursor = static_cast<int>(command.size());
		};
		InputOption option;
		option.multiline = false;
		option.cursor_position = &cursor;
		// FTXUI inverts the focused input, a white bar, the command line is white on black as in a terminal
		option.transform = [](InputState state) {
			state.element |= color(Color::White);
			if (state.is_placeholder) {
				state.element |= dim;
			}
			return state.element;
		};
		option.on_enter = [&] {
			std::string line = command;
			set("");
			historypos = -1;
			scroll = 0;
			const bool answer = session.Prompting();
			// the answer to a question of GenViewer (a banana ID ...) is not a command to recall
			if (not answer) {
				this->Remember(line);
			}
			const std::string prompt = answer ? session.PromptText() + " " : std::string("> ");
			this->Add(prompt + line);
			session.Execute(line);
		};
		Component input = Input(&command, "command, H for help", option);
		Component root = CatchEvent(input, [&](Event event) {
			if (event == Event::ArrowUp) {
				if (not this->History.empty()) {
					historypos = (historypos < 0) ? static_cast<int>(this->History.size()) - 1 : std::max(0, historypos - 1);
					set(this->History[static_cast<size_t>(historypos)]);
				}
				return true;
			}
			if (event == Event::ArrowDown) {
				if (historypos >= 0) {
					++historypos;
					if (historypos >= static_cast<int>(this->History.size())) {
						historypos = -1;
						set("");
					} else {
						set(this->History[static_cast<size_t>(historypos)]);
					}
				}
				return true;
			}
			if (event.is_mouse()) {
				// the wheel scrolls the output, other mouse events do nothing in the console
				if (event.mouse().button == Mouse::WheelUp) {
					scroll += 3;
				} else if (event.mouse().button == Mouse::WheelDown) {
					scroll = std::max(0, scroll - 3);
				}
				return true;
			}
			if (event == Event::PageUp) {
				scroll += 10;
				return true;
			}
			if (event == Event::PageDown) {
				scroll = std::max(0, scroll - 10);
				return true;
			}
			if (event == Event::Tab) {
				// the command names, file paths or plot names that start with the last word
				const Completion done = session.CompleteLine(command);
				const auto& names = done.options;
				if (names.size() == 1) {
					set(done.head + names.front() + (done.complete ? " " : ""));
				} else if (names.size() > 1) {
					std::string common = names.front();
					for (const auto& n : names) {
						size_t k = 0;
						while (k < common.size() and k < n.size() and common[k] == n[k]) {
							++k;
						}
						common.resize(k);
					}
					// a case blind match of plot names can have a shorter common start than the word typed
					if (common.size() >= command.size() - done.head.size()) {
						set(done.head + common);
					}
					std::string list;
					for (size_t ii = 0; ii < names.size() and ii < 40; ++ii) {
						std::string shown = names[ii];
						// paths are listed by their last part, as a shell does
						if (shown.size() > 1) {
							const auto slash = shown.rfind('/', shown.size() - 2);
							if (slash != std::string::npos) {
								shown = shown.substr(slash + 1);
							}
						}
						list += shown + "  ";
					}
					if (names.size() > 40) {
						list += "... (" + std::to_string(names.size()) + ")";
					}
					this->Add(list);
				}
				return true;
			}
			// escape and ctrl-u clear the line, as in a shell
			if (event == Event::Escape or event == Event::Special("\x15")) {
				set("");
				return true;
			}
			return false;
		});
		Component renderer = Renderer(root, [&] {
			const int height = std::max(3, screen.dimy() - 4);
			Elements lines;
			const int total = static_cast<int>(this->Lines.size());
			// no further up than the first line
			scroll = std::clamp(scroll, 0, std::max(0, total - height));
			const int last = std::max(0, total - scroll);
			const int first = std::max(0, last - height);
			for (int ii = first; ii < last; ++ii) {
				lines.push_back(text(this->Lines[static_cast<size_t>(ii)]));
			}
			while (static_cast<int>(lines.size()) < height) {
				lines.insert(lines.begin(), text(""));
			}
			std::string prompt = session.Prompting() ? session.PromptText() + " " : std::string("> ");
			return vbox({
				vbox(std::move(lines)) | flex,
				separator(),
				text(session.StatusLine() + (scroll > 0 ? "  [scrolled " + std::to_string(scroll) + " lines, wheel down or PgDn]" : std::string())) | color(Color::White) | bgcolor(Color::GrayDark),
				hbox({text(prompt) | bold, DrawCommand(command, cursor) | flex}),
			}) | color(Color::White) | bgcolor(Color::Black);
		});
		Loop loop(&screen, renderer);
		auto lastdraw = std::chrono::steady_clock::now();
		while (not loop.HasQuitted()) {
			loop.RunOnce();
			gSystem->ProcessEvents();
			session.Poll();
			if (session.WantsQuit()) {
				screen.Exit();
				loop.RunOnce();
				break;
			}
			// the status line follows the cursor in the canvas, so the screen is drawn again a few times a second
			const auto now = std::chrono::steady_clock::now();
			if (this->Changed or now - lastdraw > std::chrono::milliseconds(150)) {
				this->Changed = false;
				lastdraw = now;
				screen.PostEvent(Event::Custom);
			}
			std::this_thread::sleep_for(std::chrono::milliseconds(10));
		}
		return 0;
	}
} // namespace Viewer
