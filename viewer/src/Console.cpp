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
		/// a word of a command line : letters, digits, _ and the bytes of UTF-8 characters ;
		/// blanks , ( ) ; = and the like are between words, as the parser splits there
		bool WordByte(char c) {
			const unsigned char u = static_cast<unsigned char>(c);
			return std::isalnum(u) or c == '_' or c == '.' or c == '-' or c == '*' or c == '?' or c == '[' or c == ']' or c == '/' or c == '~' or u >= 0x80;
		}

		/// the start of the word before the cursor (over the gap first)
		int WordLeft(const std::string& text, int at) {
			while (at > 0 and not WordByte(text[static_cast<size_t>(at - 1)])) {
				--at;
			}
			while (at > 0 and WordByte(text[static_cast<size_t>(at - 1)])) {
				--at;
			}
			return at;
		}

		/// the end of the word after the cursor (over the gap first)
		int WordRight(const std::string& text, int at) {
			const int size = static_cast<int>(text.size());
			while (at < size and not WordByte(text[static_cast<size_t>(at)])) {
				++at;
			}
			while (at < size and WordByte(text[static_cast<size_t>(at)])) {
				++at;
			}
			return at;
		}

		/// one character left or right of at, a UTF-8 character can be several bytes
		int CharLeft(const std::string& text, int at) {
			if (at > 0) {
				--at;
			}
			while (at > 0 and (static_cast<unsigned char>(text[static_cast<size_t>(at)]) & 0xC0) == 0x80) {
				--at;
			}
			return at;
		}

		int CharRight(const std::string& text, int at) {
			const int size = static_cast<int>(text.size());
			if (at < size) {
				++at;
			}
			while (at < size and (static_cast<unsigned char>(text[static_cast<size_t>(at)]) & 0xC0) == 0x80) {
				++at;
			}
			return at;
		}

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
		// ctrl-c clears the line as in a shell instead of quitting, END quits
		screen.ForceHandleCtrlC(false);
		std::string command;
		int historypos = -1;
		// UP / DOWN : the commands starting with what was typed (prefix), recalled is the one on the line,
		// a line edited after it starts again from the newest command with the new text
		std::string prefix;
		std::string recalled;
		// ctrl-k, ctrl-u, ctrl-w and alt-d keep what they delete for ctrl-y
		std::string killed;
		// alt-. : the last word of an older command each time it is pressed again, the one put in replaced
		bool yanking = false;
		int yankfrom = 0;
		int yankat = 0;
		int yanklength = 0;
		// ctrl-r : the reverse search through the history, as in bash
		bool searching = false;
		bool failing = false;
		std::string query;
		std::string before;
		int match = -1;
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
			recalled.clear();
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
		auto found = [&]() -> std::string {
			return match >= 0 ? this->History[static_cast<size_t>(match)] : std::string();
		};
		// the search found the match : it goes to the command line, the arrows go on from it
		auto accept = [&] {
			searching = false;
			if (match >= 0) {
				set(found());
				historypos = match;
				recalled = command;
				prefix.clear();
			}
		};
		Component root = CatchEvent(input, [&](Event event) {
			const Event ctrlr = Event::Special("\x12");
			// alt-. pressed again goes on to an older command, any other key ends it (not the redraws and the mouse)
			const bool wasyanking = yanking;
			if (event != Event::Custom and not event.is_mouse()) {
				yanking = false;
			}
			if (event == Event::CtrlC) {
				// as in a shell : the line (and a ctrl-r search) is dropped, a fresh prompt
				searching = false;
				historypos = -1;
				recalled.clear();
				if (not command.empty()) {
					this->Add((session.Prompting() ? session.PromptText() + " " : std::string("> ")) + command + "^C");
				}
				set("");
				return true;
			}
			if (event == ctrlr and not searching) {
				searching = true;
				failing = false;
				query.clear();
				before = command;
				match = -1;
				return true;
			}
			if (searching and event != Event::Custom and not event.is_mouse()) {
				const int size = static_cast<int>(this->History.size());
				if (event == ctrlr) {
					// the next older command holding the text
					const int older = SearchHistory(this->History, query, match < 0 ? size : match, found());
					failing = older < 0;
					if (older >= 0) {
						match = older;
					}
					return true;
				}
				if (event.is_character()) {
					// a longer text : the match stays if it still holds it, else an older one
					query += event.character();
					const int at = SearchHistory(this->History, query, match < 0 ? size : match + 1);
					failing = at < 0;
					if (at >= 0) {
						match = at;
					}
					return true;
				}
				if (event == Event::Backspace) {
					if (not query.empty()) {
						query.pop_back();
						// a UTF-8 character can be several bytes
						while (not query.empty() and (static_cast<unsigned char>(query.back()) & 0xC0) == 0x80) {
							query.pop_back();
						}
					}
					match = SearchHistory(this->History, query, size);
					failing = not query.empty() and match < 0;
					return true;
				}
				if (event == Event::Escape or event == Event::Special("\x07")) {
					// cancelled : the line typed before ctrl-r comes back
					searching = false;
					set(before);
					return true;
				}
				if (event == Event::Return) {
					// runs the command found, as bash does
					accept();
					return false;
				}
				// any other key : the command found is kept on the line and the key does what it does
				accept();
			}
			// UP and ctrl-p older, DOWN and ctrl-n newer, of the commands starting with the text typed
			if (event == Event::ArrowUp or event == Event::CtrlP) {
				int from = historypos;
				if (historypos < 0 or command != recalled) {
					prefix = command;
					from = static_cast<int>(this->History.size());
				}
				const int at = PrefixHistory(this->History, prefix, from, -1, command);
				if (at >= 0) {
					historypos = at;
					set(this->History[static_cast<size_t>(at)]);
					recalled = command;
				}
				return true;
			}
			if (event == Event::ArrowDown or event == Event::CtrlN) {
				if (historypos >= 0 and command == recalled) {
					const int at = PrefixHistory(this->History, prefix, historypos, 1, command);
					if (at >= 0) {
						historypos = at;
						set(this->History[static_cast<size_t>(at)]);
						recalled = command;
					} else {
						// past the newest : the text typed comes back
						historypos = -1;
						recalled.clear();
						set(prefix);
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
			// the readline keys of a shell
			{
				const int size = static_cast<int>(command.size());
				cursor = std::clamp(cursor, 0, size);
				if (event == Event::CtrlA) {
					cursor = 0;
					return true;
				}
				if (event == Event::CtrlE) {
					cursor = size;
					return true;
				}
				if (event == Event::CtrlB) {
					cursor = CharLeft(command, cursor);
					return true;
				}
				if (event == Event::CtrlF) {
					cursor = CharRight(command, cursor);
					return true;
				}
				if (event == Event::CtrlD) {
					// the character under the cursor, never quits
					const int to = CharRight(command, cursor);
					command.erase(static_cast<size_t>(cursor), static_cast<size_t>(to - cursor));
					return true;
				}
				if (event == Event::CtrlK) {
					if (cursor < size) {
						killed = command.substr(static_cast<size_t>(cursor));
						command.erase(static_cast<size_t>(cursor));
					}
					return true;
				}
				if (event == Event::CtrlY) {
					command.insert(static_cast<size_t>(cursor), killed);
					cursor += static_cast<int>(killed.size());
					return true;
				}
				if (event == Event::CtrlL) {
					this->Lines.clear();
					scroll = 0;
					this->Changed = true;
					return true;
				}
				if (event.input() == "\x1b.") {
					// the last word of the command before, again : of the one before that
					if (wasyanking) {
						command.erase(static_cast<size_t>(yankat), static_cast<size_t>(yanklength));
						cursor = yankat;
					} else {
						yankfrom = static_cast<int>(this->History.size());
						yankat = cursor;
						yanklength = 0;
					}
					for (int ii = yankfrom - 1; ii >= 0; --ii) {
						const std::string word = LastWord(this->History[static_cast<size_t>(ii)]);
						if (not word.empty()) {
							yankfrom = ii;
							yanklength = static_cast<int>(word.size());
							command.insert(static_cast<size_t>(yankat), word);
							cursor = yankat + yanklength;
							break;
						}
					}
					if (wasyanking and cursor == yankat) {
						// no older word : the last one found stays
						const std::string word = yankfrom < static_cast<int>(this->History.size()) ? LastWord(this->History[static_cast<size_t>(yankfrom)]) : std::string();
						command.insert(static_cast<size_t>(yankat), word);
						yanklength = static_cast<int>(word.size());
						cursor = yankat + yanklength;
					}
					yanking = true;
					return true;
				}
			}
			// words : option / alt + arrows (ESC b / ESC f on macOS Terminal, ESC[1;3D / C on iTerm2 and Linux,
			// ESC[1;5D / C ctrl + arrows, ESC[1;9D / C older iTerm2) move over a word, option / alt + backspace
			// and ctrl-w delete the word before the cursor, alt-d the word after it
			{
				const std::string& in = event.input();
				const int size = static_cast<int>(command.size());
				cursor = std::clamp(cursor, 0, size);
				if (in == "\x1b" "b" or in == "\x1b[1;3D" or in == "\x1b[1;5D" or in == "\x1b[1;9D" or in == "\x1bOd") {
					cursor = WordLeft(command, cursor);
					return true;
				}
				if (in == "\x1b" "f" or in == "\x1b[1;3C" or in == "\x1b[1;5C" or in == "\x1b[1;9C" or in == "\x1bOc") {
					cursor = WordRight(command, cursor);
					return true;
				}
				if (in == "\x1b\x7f" or in == "\x1b\x08" or in == "\x17") {
					const int from = WordLeft(command, cursor);
					if (from < cursor) {
						killed = command.substr(static_cast<size_t>(from), static_cast<size_t>(cursor - from));
					}
					command.erase(static_cast<size_t>(from), static_cast<size_t>(cursor - from));
					cursor = from;
					return true;
				}
				if (in == "\x1b" "d") {
					const int to = WordRight(command, cursor);
					if (to > cursor) {
						killed = command.substr(static_cast<size_t>(cursor), static_cast<size_t>(to - cursor));
					}
					command.erase(static_cast<size_t>(cursor), static_cast<size_t>(to - cursor));
					return true;
				}
			}
			// escape and ctrl-u clear the line, as in a shell
			if (event == Event::Escape or event == Event::Special("\x15")) {
				if (event != Event::Escape and not command.empty()) {
					killed = command;
				}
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
				searching ? hbox({text((failing ? "(failing reverse-i-search)'" : "(reverse-i-search)'") + query + "': ") | bold, text(found()), text(" ") | bgcolor(Color::White), filler()})
						  : hbox({text(prompt) | bold, DrawCommand(command, cursor) | flex}),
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
