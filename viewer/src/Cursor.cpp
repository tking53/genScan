#include <algorithm>
#include <cmath>
#include <iomanip>
#include <limits>
#include <sstream>
#include <stdexcept>

#include "Buttons.h"
#include "KeySymbols.h"
#include "TH2.h"

#include "Render.hpp"
#include "Session.hpp"

namespace Viewer {
	std::pair<double, double> Session::CursorXY(int px, int py, size_t& window, bool& ok) {
		TPad* pad = nullptr;
		int win = this->Draw->WindowAt(px, py, pad);
		ok = false;
		if (win < 0 or pad == nullptr) {
			return {0.0, 0.0};
		}
		double x = pad->AbsPixeltoX(px);
		double y = pad->AbsPixeltoY(py);
		if (pad->GetLogx()) {
			x = std::pow(10.0, x);
		}
		if (pad->GetLogy()) {
			y = std::pow(10.0, y);
		}
		window = static_cast<size_t>(win);
		ok = true;
		return {x, y};
	}

	bool Session::CanvasEvent(int event, int px, int py) {
		if (event == kMouseLeave) {
			this->Draw->HideCrosshair();
			return false;
		}
		if (event == kMouseMotion or event == kButton1Motion or event == kButton1Down) {
			this->LastPx = px;
			this->LastPy = py;
			this->Draw->MoveCrosshair(px, py);
			size_t win = 0;
			bool ok = false;
			auto [x, y] = this->CursorXY(px, py, win, ok);
			this->Cursor.valid = ok and win < this->Windows.size() and not this->Windows[win].layers.empty() and this->Windows[win].layers.front().hist;
			if (this->Cursor.valid) {
				const Window& w = this->Windows[win];
				const TH1* h = w.layers.front().hist.get();
				this->Cursor.window = win;
				this->Cursor.x = x;
				this->Cursor.y = y;
				if (w.is2d) {
					// with KRUD the group of bins drawn as one
					const int kx = std::max(1, w.krud), ky = std::max(1, w.krudy);
					const int bx = h->GetXaxis()->FindFixBin(x), by = h->GetYaxis()->FindFixBin(y);
					const bool in = bx >= 1 and bx <= h->GetNbinsX() and by >= 1 and by <= h->GetNbinsY() and not h->InheritsFrom("TH2Poly");
					if (in and (kx > 1 or ky > 1)) {
						const int fx = ((bx - 1) / kx) * kx + 1, fy = ((by - 1) / ky) * ky + 1;
						double sum = 0.0;
						for (int j = fy; j < fy + ky and j <= h->GetNbinsY(); ++j) {
							for (int i = fx; i < fx + kx and i <= h->GetNbinsX(); ++i) {
								sum += h->GetBinContent(i, j);
							}
						}
						this->Cursor.counts = sum * w.layers.front().coef;
					} else {
						this->Cursor.counts = h->GetBinContent(h->FindFixBin(x, y)) * w.layers.front().coef;
					}
				} else {
					// the bin as drawn : with KRUD the group of bins it is in
					const int bin = h->FindFixBin(x);
					const int k = std::max(1, w.krud);
					const int first = bin >= 1 and bin <= h->GetNbinsX() ? ((bin - 1) / k) * k + 1 : bin;
					double sum = 0.0;
					for (int b = first; b < first + k and b <= h->GetNbinsX() + 1; ++b) {
						sum += h->GetBinContent(b);
					}
					this->Cursor.counts = (bin >= 1 and bin <= h->GetNbinsX() ? sum : h->GetBinContent(bin)) * w.layers.front().coef;
				}
			}
			return false;
		}
		if (event != kKeyPress or not this->CursorOn) {
			return false;
		}
		char key = static_cast<char>(std::toupper(px & 0xff));
		switch (py) {
		case kKey_Left:
			key = ',';
			break;
		case kKey_Right:
			key = '.';
			break;
		case kKey_Up:
		case kKey_PageUp:
			key = '^';
			break;
		case kKey_Down:
		case kKey_PageDown:
			key = '_';
			break;
		default:
			break;
		}
		if (key == 0) {
			return true;
		}
		if (key == 'Q' and not this->PendingU) {
			this->CursorOn = false;
			this->Draw->Crosshair(false);
			this->Out("cursor mode off");
			return true;
		}
		size_t win = 0;
		bool ok = false;
		auto [x, y] = this->CursorXY(this->LastPx, this->LastPy, win, ok);
		if (not ok) {
			return true;
		}
		try {
			this->CursorKey(win, key, x, y);
		} catch (const std::exception& e) {
			this->Error(e.what());
		}
		return true;
	}

	bool Session::CursorKey(size_t ii, char key, double x, double y) {
		if (ii >= this->Windows.size()) {
			return false;
		}
		Window& w = this->Windows[ii];
		if (w.layers.empty() or not w.layers.front().hist) {
			return false;
		}
		key = static_cast<char>(std::toupper(static_cast<unsigned char>(key)));
		bool used = false;
		if (this->KeyLabel(w, key, x, y)) {
			used = true;
		} else if (w.is2d) {
			used = this->Key2D(w, ii, key, x, y);
		} else if (w.fitdisplay) {
			used = this->KeyFit(w, ii, key, x, y);
		} else {
			used = this->Key1D(w, ii, key, x, y);
		}
		if (used and ii < this->Windows.size()) {
			this->ShowWindow(ii, true);
		}
		return used;
	}

	void Session::Readout(Window& w, double x, double y, bool log) {
		const TH1* h = w.layers.front().hist.get();
		std::ostringstream out;
		if (w.is2d) {
			const int bin = h->FindFixBin(x, y);
			out << w.layers.front().name << " : x " << FormatValue(x, 7) << "  y " << FormatValue(y, 7) << "  counts " << FormatValue(h->GetBinContent(bin) * w.layers.front().coef, 10);
			if (log or this->Settings.peaklog) {
				std::ostringstream entry;
				entry << "MAR2 " << std::setw(10) << w.layers.front().name << " " << std::setw(10) << FormatValue(x, 7) << " " << std::setw(10) << FormatValue(y, 7);
				this->ToLog(entry.str());
			}
		} else {
			const int bin = h->FindFixBin(x);
			out << w.layers.front().name << " : x " << FormatValue(x, 7) << "  y " << FormatValue(y, 7) << "  channel " << bin - 1 << "  counts " << FormatValue(h->GetBinContent(bin) * w.layers.front().coef, 10);
			if (this->Settings.hascal) {
				out << "  energy " << FormatValue(this->Energy(x), 7);
			}
			if (log or this->Settings.peaklog) {
				std::ostringstream entry;
				entry << "MARK " << std::setw(10) << w.layers.front().name << " " << std::setw(10) << FormatValue(x, 7) << " " << std::setw(10) << FormatValue(this->Energy(x), 7);
				this->ToLog(entry.str());
			}
		}
		this->Out(out.str());
	}

	void Session::PanTo(Window& w, double x, bool left) {
		if (not w.hasview) {
			return;
		}
		const double width = w.xhi - w.xlo;
		if (left) {
			w.xlo = x;
			w.xhi = x + width;
		} else {
			w.xhi = x;
			w.xlo = x - width;
		}
	}

	bool Session::Key1D(Window& w, size_t ii, char key, double x, double y) {
		(void)ii;
		const TH1* h = w.layers.front().hist.get();
		switch (key) {
		case ',':
			w.explo = x;
			w.explotop = y;
			break;
		case '.':
			w.exphi = x;
			w.exphitop = y;
			break;
		case 'E':
			if (not w.explo or not w.exphi) {
				throw std::runtime_error("set both expand limits first, , and . (or the arrow keys)");
			}
			w.hasview = true;
			w.xlo = std::min(*w.explo, *w.exphi);
			w.xhi = std::max(*w.explo, *w.exphi);
			break;
		case '^':
			this->PanTo(w, x, true);
			break;
		case '_':
			this->PanTo(w, x, false);
			break;
		case 'L':
			w.sumlo = x;
			w.sumylo = y;
			break;
		case 'H':
			w.sumhi = x;
			w.sumyhi = y;
			break;
		case 'G': {
			const double width = h->GetXaxis()->GetBinWidth(h->GetXaxis()->FindFixBin(x));
			w.sumlo = x;
			w.sumhi = x + (this->Settings.gwid - 1.0) * width;
			w.sumylo = y;
			w.sumyhi = y;
			break;
		}
		case 'V':
			w.markers = not w.markers;
			break;
		case 'M':
			w.markers = true;
			break;
		case 'J':
			w.explo.reset();
			w.exphi.reset();
			w.sumlo.reset();
			w.sumhi.reset();
			break;
		case 'S':
		case 'A':
			if (not w.sumlo or not w.sumhi) {
				throw std::runtime_error("set the sum region first, L and H (or G)");
			}
			this->SumRegion(w, *w.sumlo, *w.sumhi, key == 'A', w.sumylo, w.sumyhi);
			return false;
		case 'C':
		case 'P':
			w.marks.push_back({x, y, key == 'P'});
			this->Out((key == 'P' ? "energy " + FormatValue(this->Energy(x), 7) : "x " + FormatValue(x, 7)));
			if (key == 'P') {
				// as PK x : the peak goes into the fit library for the next FIT or GFIT
				this->Fit.AddPeak(x);
				this->Out("peak " + FormatValue(x, 7) + " added to the fit library (" + std::to_string(this->Fit.peaks.size()) + " peaks, PRP lists them)");
			}
			if (this->Settings.peaklog) {
				std::ostringstream entry;
				entry << "MARK " << std::setw(10) << w.layers.front().name << " " << std::setw(10) << FormatValue(x, 7) << " " << std::setw(10) << FormatValue(this->Energy(x), 7);
				this->ToLog(entry.str());
			}
			break;
		case '/':
		case '?':
			this->Readout(w, x, y, false);
			return false;
		case '\'':
			this->Readout(w, x, y, true);
			return false;
		default:
			return false;
		}
		return true;
	}

	bool Session::Key2D(Window& w, size_t ii, char key, double x, double y) {
		const double sx = std::max(w.xhi - w.xlo, 1e-12), sy = std::max(w.yhi - w.ylo, 1e-12);
		auto nearest = [&]() {
			int best = -1;
			double dist = std::numeric_limits<double>::max();
			for (size_t k = 0; k < w.active.size(); ++k) {
				const double dx = (w.active[k].first - x) / sx, dy = (w.active[k].second - y) / sy;
				if (dx * dx + dy * dy < dist) {
					dist = dx * dx + dy * dy;
					best = static_cast<int>(k);
				}
			}
			return best;
		};
		// the banana a key works on : the active list when it is new and closed, else the nearest one in memory
		auto target = [&]() {
			if (w.activeid == 0 and w.active.size() >= 3) {
				return 0;
			}
			int id = this->NearestBanana(w, x, y);
			if (id == 0) {
				throw std::runtime_error("there is no banana near the cursor");
			}
			return id;
		};
		switch (key) {
		case ',':
			w.explo = x;
			w.expylo = y;
			break;
		case '.':
			w.exphi = x;
			w.expyhi = y;
			break;
		case 'E':
			if (not w.explo or not w.exphi) {
				throw std::runtime_error("set both expand corners first, , and . (or the arrow keys)");
			}
			w.hasview = true;
			w.xlo = std::min(*w.explo, *w.exphi);
			w.xhi = std::max(*w.explo, *w.exphi);
			w.ylo = std::min(*w.expylo, *w.expyhi);
			w.yhi = std::max(*w.expylo, *w.expyhi);
			break;
		case 'V':
			w.markers = not w.markers;
			break;
		case 'J':
			w.explo.reset();
			w.exphi.reset();
			w.expylo.reset();
			w.expyhi.reset();
			break;
		case '1':
		case '2':
		case '3':
		case '4': {
			const double width = w.xhi - w.xlo, height = w.yhi - w.ylo;
			const bool left = key == '1' or key == '2';
			const bool low = key == '1' or key == '4';
			w.xlo = left ? x : x - width;
			w.xhi = w.xlo + width;
			w.ylo = low ? y : y - height;
			w.yhi = w.ylo + height;
			break;
		}
		case 'Z':
			w.active.clear();
			w.activeid = 0;
			break;
		case 'A':
			w.active.push_back({x, y});
			break;
		case 'D':
			if (int k = nearest(); k >= 0) {
				w.active.erase(w.active.begin() + k);
			}
			break;
		case 'M':
			if (int k = nearest(); k >= 0) {
				w.active[static_cast<size_t>(k)] = {x, y};
			}
			break;
		case 'I': {
			// into the side of the polygon nearest the cursor
			if (w.active.size() < 2) {
				w.active.push_back({x, y});
				break;
			}
			size_t best = 0;
			double dist = std::numeric_limits<double>::max();
			for (size_t k = 0; k < w.active.size(); ++k) {
				const auto& a = w.active[k];
				const auto& b = w.active[(k + 1) % w.active.size()];
				const double ax = (a.first - x) / sx, ay = (a.second - y) / sy;
				const double bx = (b.first - x) / sx, by = (b.second - y) / sy;
				const double d = std::sqrt(ax * ax + ay * ay) + std::sqrt(bx * bx + by * by);
				if (d < dist) {
					dist = d;
					best = k;
				}
			}
			w.active.insert(w.active.begin() + static_cast<long>(best) + 1, {x, y});
			break;
		}
		case 'L': {
			std::ostringstream out;
			out << "active list (" << w.active.size() << " points" << (w.activeid > 0 ? ", from banana " + std::to_string(w.activeid) : std::string()) << ") :";
			for (const auto& p : w.active) {
				out << " (" << FormatValue(p.first, 7) << ", " << FormatValue(p.second, 7) << ")";
			}
			this->Out(out.str());
			return false;
		}
		case 'B':
			w.showbananas = true;
			break;
		case 'G':
			this->Prompt("banana ID to read from the BAN file :", [this, ii](const std::string& text) {
				double id = 0.0;
				if (not this->Syms.Number(ParseLine(text).verb, id) and not ParseNumber(text, id)) {
					throw std::runtime_error("a banana ID is a number");
				}
				if (not this->LoadBanana(static_cast<int>(id))) {
					throw std::runtime_error("there is no banana " + FormatValue(id) + " in the BAN file");
				}
				this->Out("banana " + FormatValue(id) + " read into memory");
				this->ShowWindow(ii, true);
			});
			return false;
		case 'O': {
			int id = this->NearestBanana(w, x, y);
			if (id == 0) {
				throw std::runtime_error("there is no banana near the cursor");
			}
			w.active = this->Bananas[id].points;
			w.activeid = id;
			this->Out("banana " + std::to_string(id) + " is open, R stores it again");
			break;
		}
		case 'S':
			this->Prompt("banana ID to store the active list as :", [this, ii](const std::string& text) {
				double id = 0.0;
				if (not ParseNumber(ParseLine(text).verb, id)) {
					throw std::runtime_error("a banana ID is a number");
				}
				this->StoreActive(this->Windows.at(ii), static_cast<int>(id));
				this->ShowWindow(ii, true);
			});
			return false;
		case 'R':
			if (w.activeid < 1) {
				throw std::runtime_error("the active list was not opened from a banana (O), store it with S");
			}
			this->StoreActive(w, w.activeid);
			break;
		case 'F':
		case 'K': {
			int id = this->NearestBanana(w, x, y);
			if (id == 0) {
				throw std::runtime_error("there is no banana near the cursor");
			}
			this->Bananas.erase(id);
			if (key == 'K') {
				this->DeleteBananaFile(id);
			}
			if (w.activeid == id) {
				w.activeid = 0;
			}
			break;
		}
		case 'T': {
			int id = target();
			this->Out((id == 0 ? std::string("the active list") : "banana " + std::to_string(id)) + " : " + FormatValue(this->Totalize(w, id), 12) + " counts");
			return false;
		}
		case 'P':
			this->BananaProjections(w, target());
			return false;
		case '/':
		case '?':
			this->Readout(w, x, y, false);
			return false;
		case '\'':
			this->Readout(w, x, y, true);
			return false;
		default:
			return false;
		}
		return true;
	}

	bool Session::KeyFit(Window& w, size_t ii, char key, double x, double y) {
		FitSetup& f = this->Fit;
		if (this->PendingU) {
			this->PendingU = false;
			const int k = f.Nearest(x);
			switch (key) {
			case 'P':
				if (k >= 0) {
					f.peaks.erase(f.peaks.begin() + k);
				}
				return true;
			case 'X':
			case 'W':
			case 'L':
			case 'H':
			case 'O':
				if (k >= 0) {
					FitPeak& p = f.peaks[static_cast<size_t>(k)];
					(key == 'X' ? p.fixx : key == 'W' ? p.fixw : key == 'L' ? p.fixl : key == 'H' ? p.fixh : p.on) = (key == 'O');
				}
				return true;
			case 'B': {
				int best = -1;
				double dist = std::numeric_limits<double>::max();
				for (size_t j = 0; j < f.bkgpoints.size(); ++j) {
					if (std::fabs(f.bkgpoints[j].first - x) < dist) {
						dist = std::fabs(f.bkgpoints[j].first - x);
						best = static_cast<int>(j);
					}
				}
				if (best >= 0) {
					f.bkgpoints.erase(f.bkgpoints.begin() + best);
				}
				return true;
			}
			default:
				this->Out("U goes with P, X, W, L, H, O or B");
				return false;
			}
		}
		const int k = f.Nearest(x);
		switch (key) {
		case 'U':
			this->PendingU = true;
			return false;
		case 'P':
			f.AddPeak(x);
			return true;
		case 'M':
			if (k >= 0) {
				f.peaks[static_cast<size_t>(k)].x = x;
				std::sort(f.peaks.begin(), f.peaks.end(), [](const FitPeak& a, const FitPeak& b) { return a.x < b.x; });
			}
			return true;
		case 'X':
		case 'W':
		case 'L':
		case 'H':
		case 'O':
			if (k >= 0) {
				FitPeak& p = f.peaks[static_cast<size_t>(k)];
				(key == 'X' ? p.fixx : key == 'W' ? p.fixw : key == 'L' ? p.fixl : key == 'H' ? p.fixh : p.on) = (key != 'O');
			}
			return true;
		case 'B':
			f.bkgpoints.push_back({x, y});
			std::sort(f.bkgpoints.begin(), f.bkgpoints.end());
			return true;
		case '[':
			f.fitlo = x;
			f.fitlotop = y;
			this->FitYLo = y;
			return true;
		case ']':
			f.fithi = x;
			f.fithitop = y;
			this->FitYHi = y;
			return true;
		case 'J':
			f.fitlo.reset();
			f.fithi.reset();
			return this->Key1D(w, ii, key, x, y);
		case 'S':
		case 'A':
			if (not f.fitlo or not f.fithi) {
				throw std::runtime_error("set the fit region first, [ and ]");
			}
			this->SumRegion(w, *f.fitlo, *f.fithi, key == 'A', this->FitYLo, this->FitYHi);
			return false;
		case ',':
		case '.':
		case 'E':
		case '^':
		case '_':
		case 'V':
		case '/':
		case '?':
		case '\'':
			return this->Key1D(w, ii, key, x, y);
		default:
			return false;
		}
	}
} // namespace Viewer
