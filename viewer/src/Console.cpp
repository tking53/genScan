#include <algorithm>
#include <chrono>
#include <thread>

#include <ftxui/component/component.hpp>
#include <ftxui/component/event.hpp>
#include <ftxui/component/loop.hpp>
#include <ftxui/component/screen_interactive.hpp>
#include <ftxui/dom/elements.hpp>

#include "TSystem.h"

#include "Console.hpp"

namespace Viewer {
	Console::Console(size_t keep) :
		Keep(keep),
		Changed(true) {
	}

	void Console::Add(const std::string& line) {
		this->Lines.push_back(line);
		while (this->Lines.size() > this->Keep) {
			this->Lines.pop_front();
		}
		this->Changed = true;
	}

	int Console::Run(Session& session) {
		using namespace ftxui;
		auto screen = App::Fullscreen();
		// the terminal keeps its mouse so text can be selected and copied
		screen.TrackMouse(false);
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
		option.on_enter = [&] {
			std::string line = command;
			set("");
			historypos = -1;
			scroll = 0;
			if (not line.empty() and (this->History.empty() or this->History.back() != line)) {
				this->History.push_back(line);
			}
			const std::string prompt = session.Prompting() ? session.PromptText() + " " : std::string("> ");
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
			if (event == Event::PageUp) {
				scroll += 10;
				return true;
			}
			if (event == Event::PageDown) {
				scroll = std::max(0, scroll - 10);
				return true;
			}
			if (event == Event::Tab) {
				// complete the last word with the plot names of the IN source
				auto pos = command.find_last_of(" ,()");
				std::string head = pos == std::string::npos ? std::string() : command.substr(0, pos + 1);
				std::string word = pos == std::string::npos ? command : command.substr(pos + 1);
				auto names = session.Complete(word);
				if (names.size() == 1) {
					set(head + names.front());
				} else if (names.size() > 1) {
					std::string common = names.front();
					for (const auto& n : names) {
						size_t k = 0;
						while (k < common.size() and k < n.size() and common[k] == n[k]) {
							++k;
						}
						common.resize(k);
					}
					set(head + common);
					std::string list;
					for (size_t ii = 0; ii < names.size() and ii < 40; ++ii) {
						list += names[ii] + "  ";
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
				text(session.StatusLine() + (scroll > 0 ? "  [scrolled " + std::to_string(scroll) + ", PgDn]" : std::string())) | inverted,
				hbox({text(prompt) | bold, root->Render() | flex}),
			});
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
