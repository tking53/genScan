#include <algorithm>
#include <cmath>
#include <iomanip>
#include <sstream>
#include <stdexcept>

#include "PeakLocator.hpp"

#include "Render.hpp"
#include "Session.hpp"

namespace Viewer {
	double Session::Energy(double x) const {
		return this->Settings.cal[0] + this->Settings.cal[1] * x + this->Settings.cal[2] * x * x;
	}

	bool Session::DisplayCommand(const CommandLine& cmd) {
		const std::string& v = cmd.verb;
		DisplaySettings& s = this->Settings;
		auto number = [&](size_t ii) {
			double value = 0.0;
			if (ii >= cmd.args.size() or not this->Syms.Number(cmd.args[ii], value)) {
				throw std::runtime_error(v + " needs a number as argument " + std::to_string(ii + 1));
			}
			return value;
		};
		auto range = [&]() -> std::optional<std::pair<double, double>> {
			if (cmd.args.empty()) {
				return std::nullopt;
			}
			double a = number(0), b = number(1);
			return std::make_pair(std::min(a, b), std::max(a, b));
		};
		if (v == "FIG") {
			int fig = cmd.args.empty() ? 1 : static_cast<int>(number(0));
			if (fig < 1 or fig > 20) {
				throw std::runtime_error("FIG goes from 1 to 20");
			}
			this->Fig = fig;
			this->Draw->SetFig(fig);
			this->Windows.clear();
			this->Windows.resize(this->Draw->NumWindows());
			this->ActiveWindow = 0;
			this->Pending.clear();
		} else if (v == "WIN") {
			int win = cmd.args.empty() ? 1 : static_cast<int>(number(0));
			if (win < 1 or win > static_cast<int>(this->Windows.size())) {
				throw std::runtime_error("FIG " + std::to_string(this->Fig) + " has windows 1 to " + std::to_string(this->Windows.size()));
			}
			this->ActiveWindow = static_cast<size_t>(win - 1);
		} else if (v == "DARK" or v == "LIGHT") {
			// black background and white axes, or ROOT's white background and black axes
			this->Draw->SetDark(v == "DARK");
			if (this->Draw->CanvasAlive()) {
				for (size_t ii = 0; ii < this->Windows.size(); ++ii) {
					if (not this->Windows[ii].Shown()) {
						this->Draw->ClearWindow(ii);
					} else {
						this->ShowWindow(ii, true);
					}
				}
			}
			this->Out(v == "DARK" ? "dark mode : black background, white axes" : "light mode : white background, black axes");
		} else if (v == "LIN") {
			s.log = false;
		} else if (v == "LOG") {
			s.log = true;
		} else if (v == "XLAB" or v == "YLAB" or v == "ZLAB" or v == "TLAB") {
			// the rest of the line as typed (case, commas, ROOT's #latex) ; nothing : the histogram's own again
			if (this->Windows.empty()) {
				throw std::runtime_error("there is no window to label, display a plot first");
			}
			Window& w = this->Windows[this->ActiveWindow];
			std::optional<std::string>& label = v == "XLAB" ? w.xlab : v == "YLAB" ? w.ylab : v == "ZLAB" ? w.zlab : w.tlab;
			if (cmd.rest.empty()) {
				// XLAB YLAB ZLAB alone : the histogram's title again ; TLAB alone : no title above the plot at all
				if (v == "TLAB") {
					label = std::string();
				} else {
					label.reset();
				}
			} else {
				label = cmd.rest;
			}
			if (w.Shown()) {
				this->ShowWindow(this->ActiveWindow, true);
			}
		} else if (v == "TOFS") {
			// TOFS X 1.3 Y 1.8 (or X,1.3,Y,1.8) : those axis title offsets ; TOFS OFF : the histograms' own
			const std::string usage = "TOFS X 1.3 Y 1.8 Z 1.2 sets those axis title offsets (1 the usual distance), TOFS OFF the histograms' own";
			if (cmd.args.empty()) {
				throw std::runtime_error(usage);
			}
			if (cmd.args.size() == 1 and cmd.Upper(0) == "OFF") {
				s.xoffset.reset();
				s.yoffset.reset();
				s.zoffset.reset();
			} else {
				if (cmd.args.size() % 2 != 0) {
					throw std::runtime_error(usage);
				}
				// all checked before any is set
				std::vector<std::pair<char, double>> set;
				for (size_t ii = 0; ii < cmd.args.size(); ii += 2) {
					const std::string axis = cmd.Upper(ii);
					double value = 0.0;
					if (axis.size() != 1 or std::string("XYZ").find(axis[0]) == std::string::npos or not this->Syms.Number(cmd.args[ii + 1], value) or value <= 0.0) {
						throw std::runtime_error(usage);
					}
					set.push_back({axis[0], value});
				}
				for (const auto& [axis, value] : set) {
					(axis == 'X' ? s.xoffset : axis == 'Y' ? s.yoffset : s.zoffset) = value;
				}
			}
			auto shown = [](const std::optional<double>& o) { return o ? FormatValue(*o, 3) : std::string("own"); };
			this->Out("axis title offsets : x " + shown(s.xoffset) + ", y " + shown(s.yoffset) + ", z " + shown(s.zoffset));
			for (size_t ii = 0; ii < this->Windows.size(); ++ii) {
				if (this->Windows[ii].Shown()) {
					this->ShowWindow(ii, true);
				}
			}
		} else if (v == "KRUD") {
			// KRUD N : the active 1D window with N bins summed into one, KRUD : the plots' own bins again
			if (this->Windows.empty() or this->Windows[this->ActiveWindow].layers.empty()) {
				throw std::runtime_error("KRUD needs a 1D plot in the active window");
			}
			Window& w = this->Windows[this->ActiveWindow];
			if (w.is2d) {
				throw std::runtime_error("KRUD rebins 1D windows, for a 2D one KRUD2 N [M], XKRUD N or YKRUD N");
			}
			int n = 1;
			if (not cmd.args.empty()) {
				double value = 0.0;
				if (not this->Syms.Number(cmd.args[0], value) or value < 1.0 or value != std::floor(value)) {
					throw std::runtime_error("KRUD N : N bins into one, a whole number from 1, KRUD alone the bins as they are");
				}
				n = static_cast<int>(value);
			}
			if (not w.layers.front().hist) {
				// a live plot still being read (a CMD file right after D) : the factor waits for it
				w.krud = n;
				return true;
			}
			const int nbins = w.layers.front().hist->GetNbinsX();
			if (n > nbins) {
				throw std::runtime_error("KRUD " + std::to_string(n) + " : the plot has " + std::to_string(nbins) + " bins");
			}
			w.krud = n;
			if (n == 1) {
				this->Out("window " + std::to_string(this->ActiveWindow + 1) + " : the plots' own bins");
			} else {
				std::string note = "window " + std::to_string(this->ActiveWindow + 1) + " : " + std::to_string(n) + " bins into one";
				if (nbins % n != 0) {
					note += " (" + std::to_string(nbins % n) + " bins left over at the top go to the overflow)";
				}
				this->Out(note + ", fits and sums use the plot's own bins");
			}
			this->ShowWindow(this->ActiveWindow, true);
		} else if (v == "KRUD2" or v == "XKRUD" or v == "YKRUD") {
			// 2D : KRUD2 N (x and y), KRUD2 N,M (x by N, y by M), XKRUD N, YKRUD N ; alone : those back to the plot's bins
			if (this->Windows.empty() or this->Windows[this->ActiveWindow].layers.empty()) {
				throw std::runtime_error(v + " needs a 2D plot in the active window");
			}
			Window& w = this->Windows[this->ActiveWindow];
			if (not w.is2d) {
				throw std::runtime_error(v + " rebins 2D windows, KRUD N a 1D one");
			}
			const TH1* his = w.layers.front().hist.get();
			if (his == nullptr) {
				// still being read : KRUD2 N,M as typed waits for it
				double a = 1.0, b = 1.0;
				if (not cmd.args.empty() and this->Syms.Number(cmd.args[0], a)) {
					b = a;
				}
				if (cmd.args.size() > 1) {
					this->Syms.Number(cmd.args[1], b);
				}
				if (v == "KRUD2") {
					w.krud = std::max(1, static_cast<int>(a));
					w.krudy = std::max(1, static_cast<int>(b));
				} else {
					(v == "XKRUD" ? w.krud : w.krudy) = std::max(1, static_cast<int>(a));
				}
				return true;
			}
			if (his->InheritsFrom("TH2Poly")) {
				throw std::runtime_error("a TH2Poly has no bins to group");
			}
			auto factor = [&](size_t k, int nbins, const char* axis) {
				double value = 0.0;
				if (not this->Syms.Number(cmd.args[k], value) or value < 1.0 or value != std::floor(value)) {
					throw std::runtime_error(v + " : the factors are whole numbers from 1, " + v + " alone the plot's bins");
				}
				if (value > nbins) {
					throw std::runtime_error(v + " " + cmd.args[k] + " : the plot has " + std::to_string(nbins) + " bins in " + axis);
				}
				return static_cast<int>(value);
			};
			const int nx = his->GetNbinsX(), ny = his->GetNbinsY();
			int kx = w.krud, ky = w.krudy;
			if (v == "KRUD2") {
				if (cmd.args.size() > 2) {
					throw std::runtime_error("KRUD2 N (x and y) or KRUD2 N,M (x by N, y by M)");
				}
				kx = cmd.args.empty() ? 1 : factor(0, nx, "x");
				ky = cmd.args.empty() ? 1 : cmd.args.size() > 1 ? factor(1, ny, "y") : factor(0, ny, "y");
			} else if (v == "XKRUD") {
				kx = cmd.args.empty() ? 1 : factor(0, nx, "x");
			} else {
				ky = cmd.args.empty() ? 1 : factor(0, ny, "y");
			}
			w.krud = kx;
			w.krudy = ky;
			std::string note = "window " + std::to_string(this->ActiveWindow + 1) + " : ";
			if (kx == 1 and ky == 1) {
				note += "the plot's own bins";
			} else {
				note += std::to_string(kx) + " x bins by " + std::to_string(ky) + " y bins into one";
				std::string left;
				if (nx % kx != 0) {
					left += std::to_string(nx % kx) + " x";
				}
				if (ny % ky != 0) {
					left += (left.empty() ? "" : " and ") + std::to_string(ny % ky) + " y";
				}
				if (not left.empty()) {
					note += " (" + left + " bins left over at the top are in a last, smaller group)";
				}
				note += ", sums, gates and projections use the plot's own bins";
			}
			this->Out(note);
			this->ShowWindow(this->ActiveWindow, true);
		} else if (v == "LEGL" or v == "LEGM") {
			if (this->Windows.empty()) {
				throw std::runtime_error("there is no window, display a plot first");
			}
			Window& w = this->Windows[this->ActiveWindow];
			if (v == "LEGL") {
				// LEGL N TEXT : entry N as typed ; LEGL N : the plot name again ; LEGL : every entry
				if (cmd.args.empty()) {
					w.leglabels.clear();
				} else {
					double value = 0.0;
					if (not this->Syms.Number(cmd.args[0], value) or value < 1.0 or value != std::floor(value)) {
						throw std::runtime_error("LEGL N TEXT : N is the entry, 1 for the first plot of the window");
					}
					const int n = static_cast<int>(value);
					// the text after N, as typed
					std::string text = cmd.rest;
					const size_t past = text.find_first_of(" ,(", 0);
					text = past == std::string::npos ? std::string() : text.substr(past);
					const size_t first = text.find_first_not_of(" ,(");
					text = first == std::string::npos ? std::string() : text.substr(first);
					if (text.empty()) {
						w.leglabels.erase(n);
					} else {
						w.leglabels[n] = text;
					}
				}
			} else {
				// LEGM DX,DY : that far from the corner (fractions of the window) ; LEFT RIGHT UP DOWN [STEP] : a step on ; alone : back
				const std::string usage = "LEGM DX,DY (fractions of the window, LEGM -0.2,0 is a fifth to the left), LEGM LEFT / RIGHT / UP / DOWN [STEP] (0.05), LEGM alone : back in the corner";
				if (cmd.args.empty()) {
					w.legdx = 0.0;
					w.legdy = 0.0;
				} else {
					const std::string dir = cmd.Upper(0);
					double step = 0.05;
					if (dir == "LEFT" or dir == "RIGHT" or dir == "UP" or dir == "DOWN" or dir == "L" or dir == "R" or dir == "U" or dir == "D") {
						if (cmd.args.size() > 1 and not this->Syms.Number(cmd.args[1], step)) {
							throw std::runtime_error(usage);
						}
						(dir[0] == 'L' or dir[0] == 'R' ? w.legdx : w.legdy) += (dir[0] == 'L' or dir[0] == 'D' ? -step : step);
					} else {
						double dx = 0.0, dy = 0.0;
						if (cmd.args.size() != 2 or not this->Syms.Number(cmd.args[0], dx) or not this->Syms.Number(cmd.args[1], dy)) {
							throw std::runtime_error(usage);
						}
						w.legdx = dx;
						w.legdy = dy;
					}
					w.legdx = std::clamp(w.legdx, -1.0, 1.0);
					w.legdy = std::clamp(w.legdy, -1.0, 1.0);
				}
				this->Out("legend moved " + FormatValue(w.legdx, 3) + " right, " + FormatValue(w.legdy, 3) + " up from its corner");
			}
			if (not this->Settings.legend) {
				this->Out("LEG shows the legend");
			}
			if (w.Shown()) {
				this->ShowWindow(this->ActiveWindow, true);
			}
		} else if (v == "LEG") {
			// LEG [TL TR BL BR] : the legend of the 1D windows (top right first), LEG OFF : none
			const std::string where = cmd.args.empty() ? std::string("TR") : cmd.Upper(0);
			if (where == "OFF") {
				s.legend.reset();
				this->Out("no legend");
			} else if (where == "TL" or where == "TR" or where == "BL" or where == "BR") {
				s.legend = where;
				this->Out("legend " + where + " in the 1D windows");
			} else {
				throw std::runtime_error("LEG takes TL, TR (the default), BL, BR or OFF");
			}
			for (size_t ii = 0; ii < this->Windows.size(); ++ii) {
				if (not this->Windows[ii].is2d and this->Windows[ii].Shown()) {
					this->ShowWindow(ii, true);
				}
			}
		} else if (v == "CTIT") {
			// CTIT X Y, CTIT XY, CTIT Z : those axis titles at the middle of their axis ; CTIT OFF : at the end, as ROOT does
			std::string axes;
			for (const auto& a : cmd.args) {
				axes += ToUpper(a);
			}
			if (axes.empty()) {
				throw std::runtime_error("CTIT X, Y, Z (or XY, XYZ ...) centres those axis titles, CTIT OFF puts them back at the end");
			}
			if (axes == "OFF") {
				s.centerx = s.centery = s.centerz = false;
			} else {
				if (axes.find_first_not_of("XYZ") != std::string::npos) {
					throw std::runtime_error("CTIT takes the axes X, Y and Z, or OFF");
				}
				s.centerx = axes.find('X') != std::string::npos;
				s.centery = axes.find('Y') != std::string::npos;
				s.centerz = axes.find('Z') != std::string::npos;
			}
			this->Out(std::string("centred axis titles :") + (s.centerx ? " x" : "") + (s.centery ? " y" : "") + (s.centerz ? " z" : "") + (s.centerx or s.centery or s.centerz ? "" : " none"));
			for (size_t ii = 0; ii < this->Windows.size(); ++ii) {
				if (this->Windows[ii].Shown()) {
					this->ShowWindow(ii, true);
				}
			}
		} else if (v == "ST") {
			s.stacked = true;
		} else if (v == "OV") {
			s.stacked = false;
		} else if (v == "CAL") {
			if (cmd.args.empty()) {
				s.hascal = false;
				s.cal[0] = 0.0;
				s.cal[1] = 1.0;
				s.cal[2] = 0.0;
			} else {
				s.cal[0] = number(0);
				s.cal[1] = cmd.args.size() > 1 ? number(1) : 1.0;
				s.cal[2] = cmd.args.size() > 2 ? number(2) : 0.0;
				s.hascal = true;
			}
		} else if (v == "COL") {
			std::vector<int> colors;
			for (size_t ii = 0; ii < cmd.args.size(); ++ii) {
				colors.push_back(std::clamp(static_cast<int>(number(ii)), 1, 7));
			}
			if (colors.empty()) {
				colors = {1, 2, 3, 4, 5, 6, 7};
			}
			s.colors = colors;
		} else if (v == "GWID") {
			s.gwid = std::max(1.0, number(0));
		} else if (v == "DNOR") {
			s.dnor = range();
		} else if (v == "DL") {
			s.dl = range();
		} else if (v == "DMM") {
			s.dmmlo.reset();
			s.dmmhi.reset();
			double value = 0.0;
			if (cmd.args.size() > 0 and cmd.Upper(0) != "X" and this->Syms.Number(cmd.args[0], value)) {
				s.dmmlo = value;
			}
			if (cmd.args.size() > 1 and cmd.Upper(1) != "X" and this->Syms.Number(cmd.args[1], value)) {
				s.dmmhi = value;
			}
		} else if (v == "SUML") {
			s.suml = range();
		} else if (v == "SUM") {
			if (not s.suml) {
				throw std::runtime_error("set the sum region first, SUML LO,HI");
			}
			auto refs = this->ResolveIDs(cmd, 0, 'N', false);
			if (refs.empty()) {
				refs = this->Last1D;
			}
			for (const auto& r : refs) {
				auto his = this->FetchRef(r);
				const TAxis* ax = his->GetXaxis();
				double sum = 0.0;
				if (his->GetDimension() == 1) {
					sum = his->Integral(std::max(1, ax->FindFixBin(s.suml->first)), std::min(ax->GetNbins(), ax->FindFixBin(s.suml->second)));
				} else {
					throw std::runtime_error(r.name + " is not 1D");
				}
				this->Out(this->Describe(r) + " : sum " + FormatValue(s.suml->first) + " to " + FormatValue(s.suml->second) + " = " + FormatValue(sum, 12) + " | " + FlowText(*his));
			}
		} else if (v == "D" or v == "DX") {
			auto refs = this->ResolveIDs(cmd, 0);
			if (refs.empty()) {
				refs = this->Last1D;
			}
			if (refs.empty()) {
				throw std::runtime_error(v + " needs an ID list");
			}
			this->Last1D = refs;
			this->Display(refs, false, v == "DX", false);
		} else if (v == "DS" or v == "DSX") {
			auto refs = this->ResolveIDs(cmd, 0, 'N', false);
			if (refs.empty()) {
				refs = this->LastDS;
			}
			if (refs.empty()) {
				throw std::runtime_error(v + " needs an ID");
			}
			refs.resize(1);
			// DS ID,ILO,IHI replaces the DL limits for this display
			if (v == "DS" and cmd.args.size() >= 3) {
				double lo = 0.0, hi = 0.0;
				if (this->Syms.Number(cmd.args[cmd.args.size() - 2], lo) and this->Syms.Number(cmd.args.back(), hi)) {
					auto saved = s.dl;
					s.dl = std::make_pair(std::min(lo, hi), std::max(lo, hi));
					this->LastDS = refs;
					this->Display(refs, false, false, true);
					s.dl = saved;
					return true;
				}
			}
			this->LastDS = refs;
			this->Display(refs, false, v == "DSX", true);
		} else if (v == "DD" or v == "DDX") {
			auto refs = this->ResolveIDs(cmd, 0, 'N', false);
			if (refs.empty()) {
				refs = this->Last2D;
			}
			if (refs.empty()) {
				throw std::runtime_error(v + " needs an ID");
			}
			refs.resize(1);
			this->Last2D = refs;
			this->Display(refs, true, v == "DDX", false);
		} else if (v == "DDID") {
			const Window& w = this->Windows[this->ActiveWindow];
			if (w.layers.empty() or not w.is2d) {
				this->Out("window " + std::to_string(this->ActiveWindow + 1) + " has no 2D display");
			} else {
				auto src = this->GetSource(w.layers.front().code);
				this->Out(w.title + " from " + (src ? src->Describe() : std::string("?")));
			}
		} else if (v == "XC") {
			s.xc = range();
		} else if (v == "YC") {
			s.yc = range();
		} else if (v == "ZC") {
			// SetMinimum / SetMaximum of the active window : the y range of a 1D one (as DMM), the counts of a 2D one (as ZMM),
			// redrawn at once ; X keeps that side automatic, ZC alone both
			if (this->Windows.empty() or this->Windows[this->ActiveWindow].layers.empty()) {
				throw std::runtime_error("ZC needs a plot in the active window, ZC LO,HI (X for automatic, ZC alone both)");
			}
			const bool is2d = this->Windows[this->ActiveWindow].is2d;
			std::optional<double>& lo = is2d ? s.zclo : s.dmmlo;
			std::optional<double>& hi = is2d ? s.zchi : s.dmmhi;
			if (is2d) {
				s.zmmlo.reset();
				s.zmmhi.reset();
			}
			std::optional<double> newlo, newhi;
			auto side = [&](size_t k, std::optional<double>& out) {
				if (k < cmd.args.size() and cmd.Upper(k) != "X") {
					double value = 0.0;
					if (not this->Syms.Number(cmd.args[k], value)) {
						throw std::runtime_error("ZC LO,HI takes numbers or X (automatic), not " + cmd.args[k]);
					}
					out = value;
				}
			};
			side(0, newlo);
			side(1, newhi);
			if (newlo and newhi and *newlo >= *newhi) {
				throw std::runtime_error("ZC : the minimum must be below the maximum");
			}
			lo = newlo;
			hi = newhi;
			auto shown = [](const std::optional<double>& o) { return o ? FormatValue(*o, 6) : std::string("auto"); };
			this->Out(std::string(is2d ? "2D counts" : "1D y range") + " : minimum " + shown(lo) + ", maximum " + shown(hi) + (is2d ? " (on the colour axis as drawn)" : ""));
			for (size_t ii = 0; ii < this->Windows.size(); ++ii) {
				if (this->Windows[ii].is2d == is2d and not this->Windows[ii].layers.empty()) {
					this->ShowWindow(ii, true);
				}
			}
		} else if (v == "ZMM") {
			s.zmmlo.reset();
			s.zmmhi.reset();
			s.zclo.reset();
			s.zchi.reset();
			if (cmd.args.size() > 0) {
				s.zmmlo = number(0);
			}
			if (cmd.args.size() > 1) {
				s.zmmhi = number(1);
			}
		} else if (v == "ZLEV") {
			s.zlev = cmd.args.empty() ? 10 : std::clamp(static_cast<int>(number(0)), 2, 255);
		} else if (v == "ZINT") {
			// ZINT COLR / GREY as damm, any ROOT palette by name or number, INV reverses it, alone lists them
			std::string kind = cmd.Upper(0);
			auto current = [&]() {
				std::string name = std::to_string(s.palette);
				for (const auto& [n, number] : PaletteNames()) {
					if (number == s.palette) {
						name = n + " (" + std::to_string(number) + ")";
						break;
					}
				}
				return name + (s.invert ? " reversed" : "");
			};
			if (kind.empty()) {
				std::string list = "palettes (ZINT NAME or NUMBER, ZINT INV reverses, COLR is BIRD, GREY or GRAY is GREYSCALE) :";
				int k = 0;
				for (const auto& [n, number] : PaletteNames()) {
					list += (k++ % 6 == 0 ? "\n  " : "  ") + n + " " + std::to_string(number);
				}
				this->Out(list + "\nnow : " + current());
				return true;
			}
			if (kind == "DOTS") {
				throw std::runtime_error("ZINT DOTS is not available, use COLR, GREY or a palette (ZINT lists them)");
			}
			if (kind == "INV") {
				s.invert = not s.invert;
			} else {
				const int number = PaletteNumber(cmd.args[0]);
				if (number < 0) {
					throw std::runtime_error("no palette " + cmd.args[0] + ", ZINT alone lists them");
				}
				s.palette = number;
				s.invert = false;
			}
			this->Out("palette " + current());
			// the 2D windows in the new colours at once
			for (size_t ii = 0; ii < this->Windows.size(); ++ii) {
				if (this->Windows[ii].is2d and not this->Windows[ii].layers.empty()) {
					this->ShowWindow(ii, true);
				}
			}
		} else if (v == "ZCON" or v == "ZCOL") {
			s.contour = v == "ZCON";
			this->Out(s.contour ? "the 2D plots as contour lines (ROOT's CONT1Z : the levels told apart by line style, ZLEV of them ; on fine sparse bins they are islands round single bins, KRUD2 N sums bins for smooth contours)" : "the 2D plots as colour boxes");
			for (size_t ii = 0; ii < this->Windows.size(); ++ii) {
				if (this->Windows[ii].is2d and not this->Windows[ii].layers.empty()) {
					this->ShowWindow(ii, true);
				}
			}
		} else if (v == "ZSON") {
			s.zscale = true;
		} else if (v == "ZSOF") {
			s.zscale = false;
		} else if (v == "ZLIN") {
			s.zlog = false;
		} else if (v == "ZLOG") {
			s.zlog = true;
		} else if (v == "SSI") {
			this->Pending.clear();
			for (auto& w : this->Windows) {
				w = Window();
			}
			this->Draw->ClearAll();
		} else if (v == "FIND") {
			s.find = true;
			if (cmd.args.size() > 0) {
				s.findbias = number(0);
			}
			if (cmd.args.size() > 1) {
				s.findfwhm = number(1);
			}
		} else if (v == "NOFI") {
			s.find = false;
		} else if (v == "PLON") {
			s.peaklog = true;
		} else if (v == "PLOF") {
			s.peaklog = false;
		} else if (v == "C") {
			if (this->Batch) {
				throw std::runtime_error("cursor mode needs the canvas window, it is not available in batch mode");
			}
			this->CursorOn = true;
			this->PendingU = false;
			this->Draw->Crosshair(true);
			this->Out("cursor mode : the keys typed in the canvas window are cursor commands, Q leaves (H CURS lists them)");
		} else {
			return false;
		}
		return true;
	}

	void Session::Display(const std::vector<Ref>& refs, bool is2d, bool expand, bool fitdisplay) {
		if (this->Windows.empty()) {
			this->Windows.resize(this->Draw->NumWindows() == 0 ? 1 : this->Draw->NumWindows());
		}
		const size_t ii = this->ActiveWindow;
		Window& w = this->Windows[ii];
		if (expand) {
			if (not w.explo or not w.exphi) {
				throw std::runtime_error("set the expand region first with the , and . (or arrow) cursor keys");
			}
		}
		// the labels were for the plot shown before
		if (w.layers.empty() or refs.empty() or w.layers.front().name != refs.front().name or w.layers.front().code != refs.front().code) {
			w.xlab.reset();
			w.ylab.reset();
			w.zlab.reset();
			w.tlab.reset();
			w.leglabels.clear();
			w.notes.clear();
			w.pointers.clear();
			w.xy.clear();
		}
		// KRUD factors are for 1D or for 2D windows, not carried from one kind to the other
		if (w.is2d != is2d) {
			w.krud = 1;
			w.krudy = 1;
		}
		w.layers.clear();
		w.rates.clear();
		w.ratecurves.clear();
		w.graphs.clear();
		w.overlays.clear();
		w.is2d = is2d;
		w.fitdisplay = fitdisplay;
		w.showfit = false;
		w.showpeak = 0;
		w.marks.clear();
		w.found.clear();
		w.message.clear();
		std::string title;
		for (const auto& r : refs) {
			Layer l;
			l.code = r.code;
			l.name = r.name;
			l.coef = r.coef;
			w.layers.push_back(std::move(l));
			title += (title.empty() ? "" : ", ") + this->Describe(r);
		}
		w.title = title;
		bool live = false;
		std::vector<std::pair<std::shared_ptr<PlotSource>, std::string>> what;
		for (const auto& r : refs) {
			auto src = this->GetSource(r.code);
			if (this->Running(src)) {
				live = true;
			}
			what.emplace_back(src, r.name);
		}
		auto check = [&](const TH1& his, const std::string& name) {
			if (is2d and his.GetDimension() != 2) {
				throw std::runtime_error(name + " is 1D, show it with D");
			}
			if (not is2d and his.GetDimension() != 1) {
				throw std::runtime_error(name + " is 2D, show it with DD");
			}
		};
		if (live and not this->Batch) {
			// the live plots come in the background, Poll draws them
			for (const auto& [src, name] : what) {
				if (not src) {
					throw std::runtime_error("a file of the list is not open");
				}
			}
			w.message = "reading " + title + " ...";
			this->Draw->DrawWindow(ii, w, this->Settings, this->Bananas, this->Fit);
			w.hasview = false;
			PendingFetch p;
			p.window = ii;
			p.keepview = expand;
			p.result = std::async(std::launch::async, [what]() {
				std::vector<std::unique_ptr<TH1>> out;
				for (const auto& [src, name] : what) {
					out.push_back(src->Get(name));
				}
				return out;
			});
			if (expand) {
				w.hasview = true;
				w.xlo = *w.explo;
				w.xhi = *w.exphi;
				if (is2d and w.expylo and w.expyhi) {
					w.ylo = *w.expylo;
					w.yhi = *w.expyhi;
				}
			}
			this->Pending.push_back(std::move(p));
			return;
		}
		for (auto& l : w.layers) {
			l.hist = this->Fetch(l.code, l.name);
			check(*l.hist, l.name);
		}
		w.updated = std::chrono::steady_clock::now();
		if (expand) {
			w.hasview = true;
			w.xlo = std::min(*w.explo, *w.exphi);
			w.xhi = std::max(*w.explo, *w.exphi);
			if (is2d) {
				const TH1* h = w.layers.front().hist.get();
				w.ylo = w.expylo ? std::min(*w.expylo, *w.expyhi) : h->GetYaxis()->GetXmin();
				w.yhi = w.expyhi ? std::max(*w.expylo, *w.expyhi) : h->GetYaxis()->GetXmax();
			}
			this->ShowWindow(ii, true);
		} else {
			this->ShowWindow(ii, false);
		}
	}

	void Session::SetView(Window& w, bool keepview) {
		if (w.layers.empty() or not w.layers.front().hist) {
			return;
		}
		const TH1* h = w.layers.front().hist.get();
		if (keepview and w.hasview) {
			return;
		}
		const DisplaySettings& s = this->Settings;
		w.xlo = h->GetXaxis()->GetXmin();
		w.xhi = h->GetXaxis()->GetXmax();
		if (w.is2d) {
			w.ylo = h->GetYaxis()->GetXmin();
			w.yhi = h->GetYaxis()->GetXmax();
			if (s.xc) {
				w.xlo = s.xc->first;
				w.xhi = s.xc->second;
			}
			if (s.yc) {
				w.ylo = s.yc->first;
				w.yhi = s.yc->second;
			}
		} else if (s.dl) {
			w.xlo = s.dl->first;
			w.xhi = s.dl->second;
		}
		w.hasview = true;
	}

	void Session::ShowWindow(size_t ii, bool keepview) {
		if (ii >= this->Windows.size()) {
			return;
		}
		Window& w = this->Windows[ii];
		if (not w.layers.empty() and w.layers.front().hist) {
			// the live copies of a display that was asked for by type check here
			const TH1* h = w.layers.front().hist.get();
			if (w.is2d != (h->GetDimension() == 2)) {
				std::string name = w.layers.front().name;
				w.layers.clear();
				w.message.clear();
				this->Draw->DrawWindow(ii, w, this->Settings, this->Bananas, this->Fit);
				throw std::runtime_error(name + (w.is2d ? " is 1D, show it with D" : " is 2D, show it with DD"));
			}
			w.message.clear();
		}
		this->SetView(w, keepview);
		if (not w.is2d and this->Settings.find and not w.layers.empty() and w.layers.front().hist) {
			this->FindPeaks(w);
		}
		this->Draw->DrawWindow(ii, w, this->Settings, this->Bananas, this->Fit);
	}

	void Session::FindPeaks(Window& w) {
		const TH1* h = w.layers.front().hist.get();
		const TAxis* ax = h->GetXaxis();
		const int b1 = std::max(1, ax->FindFixBin(w.xlo));
		const int b2 = std::min(ax->GetNbins(), ax->FindFixBin(w.xhi));
		std::vector<double> x, y;
		for (int ii = b1; ii <= b2; ++ii) {
			x.push_back(ax->GetBinCenter(ii));
			y.push_back(h->GetBinContent(ii));
		}
		PeakFinding::Parameters p;
		const double width = ax->GetBinWidth(std::max(1, b1));
		p.sigma = std::max(2, static_cast<int>(std::lround(this->Settings.findfwhm / width)));
		p.length = std::max(4, 2 * p.sigma);
		p.significance = this->Settings.findbias;
		PeakFinding::PeakLocator locator(x, y, p);
		w.found.clear();
		for (const auto& pk : locator.peaks) {
			w.found.push_back(pk.centroid);
			if (this->Settings.peaklog) {
				std::ostringstream line;
				line << "PEAK " << std::setw(10) << w.layers.front().name << " " << std::setw(10) << pk.centroid << " " << std::setw(10) << pk.significance;
				this->ToLog(line.str());
			}
		}
		// on a DS display the found peaks join the fit library unless one is within FWHM / 2
		if (w.fitdisplay) {
			int added = 0;
			for (const auto& pk : locator.peaks) {
				const double c = pk.centroid;
				int near = this->Fit.Nearest(c);
				if (near >= 0 and std::fabs(this->Fit.peaks[static_cast<size_t>(near)].x - c) < 0.5 * std::max(this->Fit.StdWidth(c), pk.fwhm)) {
					continue;
				}
				this->Fit.AddPeak(c);
				// the width the peak finder measured is a better start than the standard width
				if (pk.fwhm > 0.0) {
					for (auto& p : this->Fit.peaks) {
						if (p.x == c) {
							p.w = pk.fwhm;
						}
					}
				}
				++added;
			}
			if (added > 0) {
				this->Out(std::to_string(added) + " found peaks added to the peak library");
			}
		}
	}

	void Session::SumRegion(Window& w, double lo, double hi, bool cursorbgd, double ylo, double yhi) {
		if (w.layers.empty() or not w.layers.front().hist) {
			return;
		}
		if (hi < lo) {
			std::swap(lo, hi);
			std::swap(ylo, yhi);
		}
		const TH1* h = w.layers.front().hist.get();
		const TAxis* ax = h->GetXaxis();
		const int b1 = std::max(1, ax->FindFixBin(lo));
		const int b2 = std::min(ax->GetNbins(), ax->FindFixBin(hi));
		const double coef = w.layers.front().coef;
		// the background is a line between the data (S) or the cursor (A) at the two limits
		const double x1 = ax->GetBinCenter(b1), x2 = ax->GetBinCenter(b2);
		const double y1 = cursorbgd ? ylo : h->GetBinContent(b1) * coef;
		const double y2 = cursorbgd ? yhi : h->GetBinContent(b2) * coef;
		double gross = 0.0, net = 0.0, first = 0.0;
		for (int ii = b1; ii <= b2; ++ii) {
			const double x = ax->GetBinCenter(ii);
			const double y = h->GetBinContent(ii) * coef;
			const double b = (x2 > x1) ? y1 + (y2 - y1) * (x - x1) / (x2 - x1) : y1;
			gross += y;
			net += y - b;
			first += (y - b) * x;
		}
		const double centroid = net != 0.0 ? first / net : 0.5 * (lo + hi);
		double second = 0.0;
		for (int ii = b1; ii <= b2; ++ii) {
			const double x = ax->GetBinCenter(ii);
			const double y = h->GetBinContent(ii) * coef;
			const double b = (x2 > x1) ? y1 + (y2 - y1) * (x - x1) / (x2 - x1) : y1;
			second += (y - b) * (x - centroid) * (x - centroid);
		}
		const double fwhm = (net > 0.0 and second > 0.0) ? 2.354 * std::sqrt(second / net) : 0.0;
		std::ostringstream out;
		out << "sum " << FormatValue(x1) << " to " << FormatValue(x2) << " : gross " << FormatValue(gross, 10) << ", net " << FormatValue(net, 10) << ", centroid " << FormatValue(centroid, 7) << ", fwhm " << FormatValue(fwhm, 5);
		if (this->Settings.hascal) {
			out << ", energy " << FormatValue(this->Energy(centroid), 7);
		}
		out << " | " << FlowText(*h, coef);
		this->Out(out.str());
	}
} // namespace Viewer
