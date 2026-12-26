#include <algorithm>
#include <cctype>
#include <cmath>
#include <fstream>
#include <sstream>
#include <stdexcept>

#include "TColor.h"

#include "Render.hpp"
#include "Session.hpp"

namespace Viewer {
	namespace {
		std::string Upper(std::string text) {
			std::transform(text.begin(), text.end(), text.begin(), [](unsigned char c) { return static_cast<char>(std::toupper(c)); });
			return text;
		}

		/// LAC and XYC : damm's colour names (WHIT RED GREE BLUE RG RB GB, four letters are enough) or COL's 1-7,
		/// as ROOT colours of the light mode (white is drawn black on LIGHT)
		int ColourCode(const std::string& name) {
			const std::string c = Upper(name);
			// the start of the word, 3 letters at least (RED, GREE, WHIT)
			auto is = [&c](const std::string& word) { return c.size() >= std::min<size_t>(3, word.size()) and word.compare(0, c.size(), c) == 0; };
			if (c.size() == 1 and c[0] >= '1' and c[0] <= '7') {
				return DammColor(c[0] - '0');
			}
			if (c == "RG" or is("YELLOW")) {
				return DammColor(5);
			}
			if (c == "RB" or is("MAGENTA")) {
				return DammColor(6);
			}
			if (c == "GB" or is("CYAN")) {
				return DammColor(7);
			}
			if (is("WHITE") or is("BLACK")) {
				return DammColor(1);
			}
			if (is("RED")) {
				return DammColor(2);
			}
			if (is("GREEN")) {
				return DammColor(3);
			}
			if (is("BLUE")) {
				return DammColor(4);
			}
			throw std::runtime_error("colour " + name + " : WHIT RED GREE BLUE RG (yellow) RB (magenta) GB (cyan), or 1-7 as COL");
		}

		/// a number as a whole field, std::stod alone takes "12abc"
		bool ReadNumber(const std::string& text, double& value) {
			try {
				size_t used = 0;
				value = std::stod(text, &used);
				return used == text.size() and std::isfinite(value);
			} catch (const std::exception&) {
				return false;
			}
		}

		std::vector<std::string> Fields(const std::string& line) {
			std::vector<std::string> out;
			std::string field;
			for (char c : line) {
				if (c == ' ' or c == '\t' or c == ',' or c == '\r') {
					if (not field.empty()) {
						out.push_back(field);
						field.clear();
					}
				} else {
					field += c;
				}
			}
			if (not field.empty()) {
				out.push_back(field);
			}
			return out;
		}
	} // namespace

	void Session::ReadXY(const std::string& path) {
		std::ifstream in(path);
		if (not in) {
			throw std::runtime_error("XYF : cannot read " + path);
		}
		std::map<int, XYSet> sets;
		XYSet* current = nullptr;
		std::string line;
		int number = 0;
		while (std::getline(in, line)) {
			++number;
			// ; and # start a comment
			line = line.substr(0, std::min(line.find(';'), line.find('#')));
			const auto fields = Fields(line);
			if (fields.empty()) {
				continue;
			}
			const std::string where = path + " line " + std::to_string(number);
			// XYDATA ID [XLEN YLEN], XYDA is enough
			if (Upper(fields[0]).compare(0, 4, "XYDA") == 0) {
				double id = 0.0;
				if (fields.size() < 2 or not ReadNumber(fields[1], id) or id != std::floor(id)) {
					throw std::runtime_error(where + " : XYDATA ID [XLEN YLEN], the ID a whole number");
				}
				if (sets.count(static_cast<int>(id)) > 0) {
					throw std::runtime_error(where + " : XY set " + std::to_string(static_cast<int>(id)) + " a second time");
				}
				current = &sets[static_cast<int>(id)];
				double length = 0.0;
				if (fields.size() > 2 and ReadNumber(fields[2], length) and length > 0.0) {
					current->xlen = length;
				}
				if (fields.size() > 3 and ReadNumber(fields[3], length) and length > 0.0) {
					current->ylen = length;
				}
				continue;
			}
			if (current == nullptr) {
				throw std::runtime_error(where + " : X Y before the first XYDATA ID line");
			}
			double x = 0.0, y = 0.0;
			if (fields.size() < 2 or not ReadNumber(fields[0], x) or not ReadNumber(fields[1], y)) {
				throw std::runtime_error(where + " : two numbers X Y, or XYDATA ID [XLEN YLEN]");
			}
			current->x.push_back(x);
			current->y.push_back(y);
		}
		if (sets.empty()) {
			throw std::runtime_error("XYF : no XYDATA sets in " + path);
		}
		this->XYSets = std::move(sets);
		this->XYPath = path;
	}

	void Session::UpdateNotes(int block) {
		const auto& lines = this->LabelBlocks[static_cast<size_t>(block - 7)];
		for (size_t ii = 0; ii < this->Windows.size(); ++ii) {
			Window& w = this->Windows[ii];
			bool changed = false;
			for (auto it = w.notes.begin(); it != w.notes.end();) {
				if (it->locked or it->block != block) {
					++it;
					continue;
				}
				changed = true;
				if (lines.empty()) {
					it = w.notes.erase(it);
				} else {
					it->lines = lines;
					++it;
				}
			}
			if (changed and not w.layers.empty()) {
				this->ShowWindow(ii, true);
			}
		}
	}

	bool Session::KeyLabel(Window& w, char key, double x, double y) {
		if (key >= '7' and key <= '9') {
			// damm's complement mode : the first strike places the block at the cursor, the next takes it off
			const int block = key - '0';
			auto it = std::find_if(w.notes.begin(), w.notes.end(), [block](const Note& n) { return n.block == block and not n.locked; });
			if (it != w.notes.end()) {
				w.notes.erase(it);
				return true;
			}
			const auto& lines = this->LabelBlocks[static_cast<size_t>(block - 7)];
			if (lines.empty()) {
				throw std::runtime_error("LA" + std::to_string(block) + " has no text, LA" + std::to_string(block) + " TEXT adds a line");
			}
			w.notes.push_back({block, x, y, lines, this->LabelColor, false});
			return true;
		}
		if (key == '0') {
			for (auto& n : w.notes) {
				n.locked = true;
			}
			this->Out("the labels of the window are locked, 7 8 9 place new ones");
			return true;
		}
		if (key == '=') {
			if (w.pointers.empty() or w.pointers.back().locked) {
				w.pointers.push_back({{}, this->LabelColor, false});
			}
			w.pointers.back().points.push_back({x, y});
			return true;
		}
		if (key == '-') {
			if (not w.pointers.empty() and not w.pointers.back().locked) {
				w.pointers.back().points.pop_back();
				if (w.pointers.back().points.empty()) {
					w.pointers.pop_back();
				}
			}
			return true;
		}
		if (key == ';') {
			if (not w.pointers.empty()) {
				w.pointers.back().locked = true;
			}
			return true;
		}
		return false;
	}

	bool Session::LabelCommand(const CommandLine& cmd) {
		const std::string& v = cmd.verb;
		auto number = [&](size_t ii) {
			double value = 0.0;
			if (ii >= cmd.args.size() or not this->Syms.Number(cmd.args[ii], value)) {
				throw std::runtime_error(v + " needs a number as argument " + std::to_string(ii + 1));
			}
			return value;
		};
		auto active = [&]() -> Window& {
			if (this->Windows.empty() or this->ActiveWindow >= this->Windows.size() or this->Windows[this->ActiveWindow].layers.empty()) {
				throw std::runtime_error(v + " needs a plot in the active window");
			}
			return this->Windows[this->ActiveWindow];
		};
		auto text = [&]() {
			std::string t = cmd.rest;
			const auto first = t.find_first_not_of(" \t");
			t = first == std::string::npos ? std::string() : t.substr(first);
			while (not t.empty() and (t.back() == ' ' or t.back() == '\t')) {
				t.pop_back();
			}
			return t;
		};
		if (v == "LA7" or v == "LA8" or v == "LA9") {
			const int block = v[2] - '0';
			auto& lines = this->LabelBlocks[static_cast<size_t>(block - 7)];
			if (lines.size() >= 10) {
				throw std::runtime_error(v + " holds 10 lines, LAZ" + std::to_string(block) + " clears it");
			}
			lines.push_back(text());
			this->Out(v + " : " + std::to_string(lines.size()) + (lines.size() == 1 ? " line" : " lines") + ", the cursor key " + std::to_string(block) + " (or LAP " + std::to_string(block) + " X,Y) places it");
			this->UpdateNotes(block);
		} else if (v == "LAZ7" or v == "LAZ8" or v == "LAZ9") {
			const int block = v[3] - '0';
			this->LabelBlocks[static_cast<size_t>(block - 7)].clear();
			this->UpdateNotes(block);
		} else if (v == "LAL") {
			for (int block = 7; block <= 9; ++block) {
				const auto& lines = this->LabelBlocks[static_cast<size_t>(block - 7)];
				this->Out("LA" + std::to_string(block) + (lines.empty() ? " : empty" : " :"));
				for (const auto& l : lines) {
					this->Out("    " + l);
				}
			}
		} else if (v == "LAC") {
			this->LabelColor = cmd.args.empty() ? 1 : ColourCode(cmd.args[0]);
		} else if (v == "XYC") {
			this->XYColor = cmd.args.empty() ? 2 : ColourCode(cmd.args[0]);
		} else if (v == "LAP") {
			// the 7 8 9 and 0 keys as a command : LAP N X,Y places (or moves) block N, LAP N takes it off, LAP 0 locks
			Window& w = active();
			const double n = number(0);
			if (n == 0.0) {
				for (auto& note : w.notes) {
					note.locked = true;
				}
			} else if (n == 7.0 or n == 8.0 or n == 9.0) {
				const int block = static_cast<int>(n);
				auto it = std::find_if(w.notes.begin(), w.notes.end(), [block](const Note& note) { return note.block == block and not note.locked; });
				if (it != w.notes.end()) {
					w.notes.erase(it);
				}
				if (cmd.args.size() > 1) {
					const auto& lines = this->LabelBlocks[static_cast<size_t>(block - 7)];
					if (lines.empty()) {
						throw std::runtime_error("LA" + std::to_string(block) + " has no text, LA" + std::to_string(block) + " TEXT adds a line");
					}
					w.notes.push_back({block, number(1), number(2), lines, this->LabelColor, false});
				}
			} else {
				throw std::runtime_error("LAP 7 X,Y (8, 9) places that label, LAP 7 takes it off, LAP 0 locks the labels");
			}
			this->ShowWindow(this->ActiveWindow, true);
		} else if (v == "LAV") {
			Window& w = active();
			if (cmd.args.size() < 2 or cmd.args.size() % 2 != 0) {
				throw std::runtime_error("LAV X1,Y1,X2,Y2 ... : the points of a pointer line, in pairs");
			}
			Pointer p{{}, this->LabelColor, true};
			for (size_t ii = 0; ii < cmd.args.size(); ii += 2) {
				p.points.push_back({number(ii), number(ii + 1)});
			}
			w.pointers.push_back(std::move(p));
			this->ShowWindow(this->ActiveWindow, true);
		} else if (v == "LAJ") {
			Window& w = active();
			w.notes.clear();
			w.pointers.clear();
			this->ShowWindow(this->ActiveWindow, true);
		} else if (v == "XYF") {
			const std::string path = text();
			if (path.empty()) {
				throw std::runtime_error("XYF file : the file of XY sets");
			}
			this->ReadXY(path);
			size_t points = 0;
			for (const auto& [id, set] : this->XYSets) {
				points += set.x.size();
			}
			this->Out(std::to_string(this->XYSets.size()) + " XY sets, " + std::to_string(points) + " points from " + path + " (XYI lists them)");
		} else if (v == "XYI") {
			if (this->XYSets.empty()) {
				this->Out("no XY sets, XYF file reads them");
				return true;
			}
			this->Out("XY sets of " + this->XYPath);
			for (const auto& [id, set] : this->XYSets) {
				std::ostringstream line;
				line << "  " << id << " : " << set.x.size() << " points";
				if (not set.x.empty()) {
					const auto [xlo, xhi] = std::minmax_element(set.x.begin(), set.x.end());
					const auto [ylo, yhi] = std::minmax_element(set.y.begin(), set.y.end());
					line << ", x " << FormatValue(*xlo, 6) << " to " << FormatValue(*xhi, 6) << ", y " << FormatValue(*ylo, 6) << " to " << FormatValue(*yhi, 6);
				}
				if (set.xlen > 0.0 or set.ylen > 0.0) {
					line << ", XLEN " << FormatValue(set.xlen, 6) << " YLEN " << FormatValue(set.ylen, 6);
				}
				this->Out(line.str());
			}
		} else if (v == "XYD" or v == "XYP") {
			Window& w = active();
			std::vector<int> ids;
			auto whole = [&](size_t ii) {
				const double value = number(ii);
				if (value != std::floor(value)) {
					throw std::runtime_error(v + " : the XY IDs are whole numbers");
				}
				return static_cast<int>(value);
			};
			for (size_t ii = 0; ii < cmd.args.size(); ++ii) {
				if (cmd.Upper(ii) == "TO") {
					// IDA TO IDB [INC]
					if (ids.empty() or ii + 1 >= cmd.args.size()) {
						throw std::runtime_error(v + " IDA TO IDB [INC]");
					}
					const int from = ids.back(), to = whole(ii + 1);
					int step = 1;
					if (ii + 2 < cmd.args.size()) {
						step = whole(ii + 2);
					}
					if (step < 1) {
						throw std::runtime_error(v + " IDA TO IDB INC : INC from 1");
					}
					for (int id = from + step; id <= to; id += step) {
						ids.push_back(id);
					}
					ii += (ii + 2 < cmd.args.size()) ? 2 : 1;
				} else {
					ids.push_back(whole(ii));
				}
			}
			if (ids.empty()) {
				ids = this->XYLast;
			}
			if (ids.empty()) {
				throw std::runtime_error(v + " ID ... : the XY sets to draw (XYI lists them)");
			}
			for (int id : ids) {
				if (this->XYSets.count(id) == 0) {
					throw std::runtime_error("no XY set " + std::to_string(id) + (this->XYSets.empty() ? ", XYF file reads them" : ", XYI lists them"));
				}
			}
			// damm's complement mode : an ID drawn again is taken off
			for (int id : ids) {
				auto it = std::find_if(w.xy.begin(), w.xy.end(), [id](const XYShown& s) { return s.id == id; });
				if (it != w.xy.end()) {
					w.xy.erase(it);
				} else {
					w.xy.push_back({id, v == "XYP", this->XYColor, this->XYSets[id]});
				}
			}
			this->XYLast = ids;
			this->ShowWindow(this->ActiveWindow, true);
		} else if (v == "AXON" or v == "AXOF") {
			std::vector<size_t> which;
			for (size_t ii = 0; ii < cmd.args.size(); ++ii) {
				const double n = number(ii);
				if (n < 1 or n > static_cast<double>(this->Windows.size()) or n != std::floor(n)) {
					throw std::runtime_error(v + " N : a window of FIG " + std::to_string(this->Fig) + ", 1 to " + std::to_string(this->Windows.size()));
				}
				which.push_back(static_cast<size_t>(n) - 1);
			}
			if (which.empty()) {
				which.push_back(this->ActiveWindow);
			}
			for (size_t ii : which) {
				if (ii >= this->Windows.size()) {
					continue;
				}
				this->Windows[ii].axes = v == "AXON";
				if (not this->Windows[ii].layers.empty()) {
					this->ShowWindow(ii, true);
				}
			}
		} else {
			return false;
		}
		return true;
	}
} // namespace Viewer
