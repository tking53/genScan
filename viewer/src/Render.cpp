#include <algorithm>
#include <limits>
#include <cmath>
#include <stdexcept>

#include "TColor.h"
#include "TLegend.h"
#include "TLegendEntry.h"
#include "TGaxis.h"
#include "TGraph.h"
#include "TGraphErrors.h"
#include "TH2Poly.h"
#include "TLatex.h"
#include "TLine.h"
#include "TList.h"
#include "TMarker.h"
#include "TROOT.h"
#include "TError.h"
#include "TPDF.h"
#include "TPostScript.h"
#include "TStyle.h"
#include "TStyle.h"

#include "Render.hpp"
#include "ViewerCommand.hpp"

namespace Viewer {
	std::vector<std::array<double, 4>> FigLayout(int fig) {
		// damm's screen configurations, one entry per row from the top :
		// n > 0 n windows across the row, -1 one window on the left half
		std::vector<int> rows;
		switch (fig) {
		case 2:
			rows = {2};
			break;
		case 3:
			rows = {2, -1};
			break;
		case 4:
			rows = {2, 2};
			break;
		case 5:
			rows = {2, -1, -1};
			break;
		case 6:
			rows = {2, 2, 2};
			break;
		case 7:
			rows = {2, -1, -1, -1};
			break;
		case 8:
			rows = {2, 2, 2, 2};
			break;
		case 9:
			rows = {2, -1, -1, -1, -1};
			break;
		case 10:
			rows = {2, 2, 2, 2, 2};
			break;
		case 11:
			rows = {1};
			break;
		case 12:
			rows = {1, 1};
			break;
		case 13:
			rows = {1, 1, 1};
			break;
		case 14:
			rows = {1, 1, 1, 1};
			break;
		case 15:
			rows = {3, 3, 3, 3, 3};
			break;
		case 20:
			rows = {4, 4, 4, 4, 4};
			break;
		default:
			// 1 and the 2D configurations 16-19
			rows = {1};
			break;
		}
		std::vector<std::array<double, 4>> rects;
		const double nrows = static_cast<double>(rows.size());
		for (size_t r = 0; r < rows.size(); ++r) {
			const double y2 = 1.0 - r / nrows;
			const double y1 = 1.0 - (r + 1) / nrows;
			if (rows[r] < 0) {
				rects.push_back({0.0, y1, 0.5, y2});
				continue;
			}
			for (int c = 0; c < rows[r]; ++c) {
				rects.push_back({c / static_cast<double>(rows[r]), y1, (c + 1) / static_cast<double>(rows[r]), y2});
			}
		}
		return rects;
	}

	int DammColor(int c) {
		switch (c) {
		case 2:
			return kRed;
		case 3:
			return kGreen + 2;
		case 4:
			return kBlue;
		case 5:
			return kOrange - 3;
		case 6:
			return kMagenta;
		case 7:
			return kCyan + 2;
		default:
			return kBlack;
		}
	}

	std::unique_ptr<TH2> DisplayCopy(const TH2& his, double xlo, double xhi, double ylo, double yhi, int maxbins, int& groupx, int& groupy, int krudx, int krudy) {
		groupx = 1;
		groupy = 1;
		krudx = std::max(1, krudx);
		krudy = std::max(1, krudy);
		const TAxis* ax = his.GetXaxis();
		const TAxis* ay = his.GetYaxis();
		if (ax->GetXbins()->GetSize() > 0 or ay->GetXbins()->GetSize() > 0 or his.InheritsFrom(TH2Poly::Class())) {
			auto* copy = static_cast<TH2*>(his.Clone());
			copy->SetDirectory(nullptr);
			// variable bins : ROOT's Rebin2D (a TH2Poly has no bins to group)
			if ((krudx > 1 or krudy > 1) and not his.InheritsFrom(TH2Poly::Class())) {
				const Int_t level = gErrorIgnoreLevel;
				gErrorIgnoreLevel = std::max(level, static_cast<Int_t>(kError));
				copy->Rebin2D(krudx, krudy);
				gErrorIgnoreLevel = level;
				groupx = krudx;
				groupy = krudy;
			}
			return std::unique_ptr<TH2>(copy);
		}
		int bx1 = std::clamp(ax->FindFixBin(xlo), 1, ax->GetNbins());
		int bx2 = std::clamp(ax->FindFixBin(xhi), bx1, ax->GetNbins());
		int by1 = std::clamp(ay->FindFixBin(ylo), 1, ay->GetNbins());
		int by2 = std::clamp(ay->FindFixBin(yhi), by1, ay->GetNbins());
		// a group is a whole number of KRUD groups, so that too many bins are summed on top of KRUD
		auto group = [maxbins](int n, int krud) {
			return krud * std::max(1, (n + maxbins * krud - 1) / (maxbins * krud));
		};
		groupx = group(bx2 - bx1 + 1, krudx);
		groupy = group(by2 - by1 + 1, krudy);
		// KRUD groups count from the first bin of the plot, as RebinX does, so they stay where they are when the view moves
		if (krudx > 1) {
			bx1 = ((bx1 - 1) / groupx) * groupx + 1;
		}
		if (krudy > 1) {
			by1 = ((by1 - 1) / groupy) * groupy + 1;
		}
		const int nx = bx2 - bx1 + 1;
		const int ny = by2 - by1 + 1;
		const int nxo = (nx + groupx - 1) / groupx;
		const int nyo = (ny + groupy - 1) / groupy;
		const double x0 = ax->GetBinLowEdge(bx1);
		const double y0 = ay->GetBinLowEdge(by1);
		const double wx = ax->GetBinWidth(bx1) * groupx;
		const double wy = ay->GetBinWidth(by1) * groupy;
		auto out = std::make_unique<TH2D>("", his.GetTitle(), nxo, x0, x0 + nxo * wx, nyo, y0, y0 + nyo * wy);
		out->SetDirectory(nullptr);
		out->GetXaxis()->SetTitle(ax->GetTitle());
		out->GetYaxis()->SetTitle(ay->GetTitle());
		for (int jj = by1; jj <= by2; ++jj) {
			const int oj = 1 + (jj - by1) / groupy;
			for (int ii = bx1; ii <= bx2; ++ii) {
				const double v = his.GetBinContent(ii, jj);
				if (v != 0.0) {
					const int oi = 1 + (ii - bx1) / groupx;
					const int bin = out->GetBin(oi, oj);
					out->SetBinContent(bin, out->GetBinContent(bin) + v);
				}
			}
		}
		out->SetEntries(his.GetEntries());
		return out;
	}

	Render::Render(bool batch, GenViewerCanvas::Handler handler) :
		Batch(batch),
		Handler(std::move(handler)),
		Canvas(nullptr),
		Fig(1),
		Counter(0),
		Dark(true),
		Palette(-1),
		CrossOn(false),
		CrossPad(nullptr),
		CrossOverlay(nullptr),
		CrossPx(0),
		CrossPy(0),
		CrossDirty(false) {
		gStyle->SetOptStat(0);
		gStyle->SetOptTitle(1);
		gStyle->SetTitleFontSize(0.045);
		gStyle->SetPadRightMargin(0.12);
		this->SetDark(true);
	}

	void Render::SetDark(bool dark) {
		this->Dark = dark;
		const int fg = dark ? kWhite : kBlack;
		const int bg = dark ? kBlack : kWhite;
		// the plot titles are drawn by ROOT from the style
		gStyle->SetTitleTextColor(fg);
		gStyle->SetTitleFillColor(bg);
		gStyle->SetTitleBorderSize(0);
		if (this->CanvasAlive()) {
			this->Canvas->SetFillColor(bg);
			for (auto* p : this->Pads) {
				this->Theme(p);
			}
			this->Canvas->Modified();
			this->Canvas->Update();
		}
	}

	int Render::Ink(int color) const {
		if (not this->Dark) {
			return color;
		}
		if (color == kBlack) {
			return kWhite;
		}
		if (color == kBlue) {
			return kAzure + 7;
		}
		if (color == kGreen + 2) {
			return kGreen;
		}
		if (color == kCyan + 2) {
			return kCyan;
		}
		if (color == kGray + 2) {
			return kGray;
		}
		return color;
	}

	void Render::Theme(TPad* pad) const {
		const int fg = this->Dark ? kWhite : kBlack;
		const int bg = this->Dark ? kBlack : kWhite;
		pad->SetFillColor(bg);
		pad->SetFrameFillColor(bg);
		pad->SetFrameLineColor(fg);
	}

	void Render::Theme(TH1* his) const {
		const int fg = this->Dark ? kWhite : kBlack;
		for (TAxis* axis : {his->GetXaxis(), his->GetYaxis(), his->GetZaxis()}) {
			axis->SetAxisColor(fg);
			axis->SetLabelColor(fg);
			axis->SetTitleColor(fg);
		}
	}

	Render::~Render() {
		if (this->CanvasAlive()) {
			this->DropCrosshairOverlay();
			delete this->Canvas;
		}
	}

	bool Render::CanvasAlive() const {
		if (this->Canvas == nullptr) {
			return false;
		}
		// the canvas is gone when its window was closed
		TIter next(gROOT->GetListOfCanvases());
		while (TObject* obj = next()) {
			if (obj == this->Canvas) {
				return true;
			}
		}
		return false;
	}

	TCanvas* Render::GetCanvas() {
		if (not this->CanvasAlive()) {
			this->Make();
		}
		return this->Canvas;
	}

	void Render::Make() {
		if (not this->CanvasAlive()) {
			// the window was closed, its pads and the crosshair's pad went with it
			this->CrossPad = nullptr;
			this->CrossOverlay = nullptr;
			this->Canvas = new GenViewerCanvas("GenViewer", "GenViewer", 1100, 800, this->Handler);
			this->Pads.clear();
		}
		this->Canvas->SetFillColor(this->Dark ? kBlack : kWhite);
		this->DropCrosshairOverlay();
		for (auto* p : this->Pads) {
			delete p;
		}
		this->Pads.clear();
		this->Canvas->cd();
		auto rects = FigLayout(this->Fig);
		for (size_t ii = 0; ii < rects.size(); ++ii) {
			this->Canvas->cd();
			std::string name = "window" + std::to_string(ii + 1);
			auto* pad = new TPad(name.c_str(), name.c_str(), rects[ii][0], rects[ii][1], rects[ii][2], rects[ii][3]);
			pad->SetLeftMargin(0.11);
			pad->SetBottomMargin(0.11);
			this->Theme(pad);
			pad->Draw();
			this->Pads.push_back(pad);
		}
		this->Canvas->Modified();
		this->Canvas->Update();
	}

	void Render::SetFig(int fig) {
		this->Fig = fig;
		this->Make();
	}

	TPad* Render::GetPad(size_t ii) {
		if (not this->CanvasAlive()) {
			this->Make();
		}
		return ii < this->Pads.size() ? this->Pads[ii] : nullptr;
	}

	void Render::ClearWindow(size_t ii) {
		TPad* pad = this->GetPad(ii);
		if (pad == nullptr) {
			return;
		}
		pad->Clear();
		this->Theme(pad);
		pad->Modified();
		this->Canvas->Update();
	}

	void Render::ClearAll() {
		for (size_t ii = 0; ii < this->Pads.size(); ++ii) {
			this->ClearWindow(ii);
		}
	}

	namespace {
		/// a file name ending in .pdf, any case
		bool IsPdf(const std::string& file) {
			return file.size() > 4 and ToUpper(file.substr(file.size() - 4)) == ".PDF";
		}

		/// .ps, any case (not .eps : ROOT's EPS is upright and cut to the drawing)
		bool IsPs(const std::string& file) {
			return file.size() > 3 and ToUpper(file.substr(file.size() - 3)) == ".PS" and not (file.size() > 4 and ToUpper(file.substr(file.size() - 4)) == ".EPS");
		}
	}

	void Render::SavePdf(TCanvas& canvas, const std::string& file) {
		// ROOT puts a landscape canvas on an A4 page turned on its side (/Rotate 90), and an upright page is too
		// narrow for it ; on an A3 page the drawing fits upright and its crop box, the page viewers show, is the
		// drawing alone. The paper size is the drawing at most 28 x 40 cm, in the shape of the canvas
		float paperx = 0.0F, papery = 0.0F;
		gStyle->GetPaperSize(paperx, papery);
		const double aspect = static_cast<double>(canvas.GetWh()) / std::max<UInt_t>(1, canvas.GetWw());
		// PostScript has no page size of its own : the drawing at most 19 x 27 cm fits a letter or an A4 page
		const double width = IsPs(file) ? std::min(19.0, 27.0 / aspect) : std::min(28.0, 40.0 / aspect);
		gStyle->SetPaperSize(static_cast<float>(width), static_cast<float>(width * aspect));
		{
			TVirtualPad* before = gPad;
			canvas.cd();
			// A3 (format 3), portrait
			if (IsPs(file)) {
				// PostScript upright (portrait, 111), not on its side as ROOT puts a landscape canvas
				TPostScript ps(file.c_str(), 111);
				canvas.Paint();
				ps.Close();
			} else {
				TPDF pdf(file.c_str(), 3111);
				canvas.Paint();
				pdf.Close();
			}
			if (before != nullptr) {
				before->cd();
			}
		}
		gStyle->SetPaperSize(paperx, papery);
	}

	bool Render::Print(const std::string& file) {
		TCanvas* c = this->GetCanvas();
		c->Modified();
		c->Update();
		if (IsPdf(file) or IsPs(file)) {
			this->SavePdf(*c, file);
		} else {
			c->SaveAs(file.c_str());
		}
		return true;
	}

	bool Render::PrintWindow(size_t ii, const Window& w, const DisplaySettings& s, const std::map<int, Banana>& bananas, const FitSetup& fit, const std::string& file) {
		// ROOT saves a pad of a divided canvas badly (no fills in png, two pdf pages), so the window is drawn again
		// alone on a canvas of the size of the whole one, off the screen ; the caller draws the window on the screen again
		TCanvas* c = this->GetCanvas();
		const bool batch = gROOT->IsBatch();
		gROOT->SetBatch(true);
		{
			TCanvas print("GenViewerPrint", "GenViewer print", static_cast<Int_t>(c->GetWw()), static_cast<Int_t>(c->GetWh()));
			print.SetWindowSize(c->GetWw(), c->GetWh());
			print.cd();
			this->Theme(&print);
			if (w.rates.empty() and w.graphs.empty() and (w.layers.empty() or not w.layers.front().hist)) {
				gROOT->SetBatch(batch);
				return false;
			}
			if (not w.rates.empty() or not w.graphs.empty()) {
				this->DrawRates(&print, w, s);
			} else if (w.is2d) {
				this->Draw2D(&print, ii, w, s, bananas);
			} else {
				this->Draw1D(&print, ii, w, s, fit);
			}
			print.Modified();
			print.Update();
			if (IsPdf(file) or IsPs(file)) {
				this->SavePdf(print, file);
			} else {
				print.SaveAs(file.c_str());
			}
			print.Clear();
		}
		gROOT->SetBatch(batch);
		c->cd();
		return true;
	}

	void Render::Crosshair(bool on) {
		this->CrossOn = on;
		if (not on) {
			this->HideCrosshair();
		}
	}

	void Render::RemoveCrosshair() {
		// the lines are owned here, the overlay pad only lists them
		if (this->CrossOverlay != nullptr) {
			if (this->CrossX) {
				this->CrossOverlay->GetListOfPrimitives()->Remove(this->CrossX.get());
			}
			if (this->CrossY) {
				this->CrossOverlay->GetListOfPrimitives()->Remove(this->CrossY.get());
			}
			this->CrossOverlay->Modified();
		}
		this->CrossPad = nullptr;
	}

	void Render::DropCrosshairOverlay() {
		// before the window pads are made again : the overlay must stay above them
		if (this->CrossOverlay != nullptr and this->CanvasAlive()) {
			this->RemoveCrosshair();
			this->Canvas->GetListOfPrimitives()->Remove(this->CrossOverlay);
			delete this->CrossOverlay;
		}
		this->CrossOverlay = nullptr;
		this->CrossPad = nullptr;
	}

	void Render::HideCrosshair() {
		this->CrossDirty = false;
		if (this->CrossPad != nullptr and this->CanvasAlive()) {
			this->RemoveCrosshair();
			this->Canvas->Update();
		}
		this->CrossPad = nullptr;
	}

	void Render::MoveCrosshair(int px, int py) {
		if (not this->CrossOn) {
			return;
		}
		this->CrossPx = px;
		this->CrossPy = py;
		this->CrossDirty = true;
	}

	void Render::FlushCrosshair() {
		if (not this->CrossDirty or not this->CrossOn or not this->CanvasAlive()) {
			return;
		}
		this->CrossDirty = false;
		TPad* pad = nullptr;
		if (this->WindowAt(this->CrossPx, this->CrossPy, pad) < 0 or pad == nullptr) {
			this->HideCrosshair();
			return;
		}
		// the crosshair is drawn in a transparent pad over the window : moving it repaints only that pad,
		// the plot under it is copied, not painted again (a full 2D plot takes over 100 ms to paint)
		const double x1 = pad->GetAbsXlowNDC(), y1 = pad->GetAbsYlowNDC();
		const double x2 = x1 + pad->GetAbsWNDC(), y2 = y1 + pad->GetAbsHNDC();
		if (this->CrossOverlay == nullptr) {
			TVirtualPad* saved = gPad;
			this->Canvas->cd();
			this->CrossOverlay = new TPad("GenViewerCrosshair", "", x1, y1, x2, y2);
			this->CrossOverlay->SetFillStyle(4000);
			this->CrossOverlay->SetFrameFillStyle(4000);
			this->CrossOverlay->SetBorderMode(0);
			this->CrossOverlay->SetBorderSize(0);
			// clicks and keys go through it to the window and its plot
			this->CrossOverlay->SetBit(kCannotPick);
			this->CrossOverlay->Draw();
			if (saved != nullptr) {
				saved->cd();
			}
		}
		if (not this->CrossX) {
			this->CrossX = std::make_unique<TLine>();
			this->CrossY = std::make_unique<TLine>();
			for (TLine* l : {this->CrossX.get(), this->CrossY.get()}) {
				l->SetNDC(true);
				l->SetLineWidth(1);
				l->SetBit(kCannotPick);
			}
		}
		if (pad != this->CrossPad) {
			this->CrossOverlay->SetPad(x1, y1, x2, y2);
		}
		TList* prims = this->CrossOverlay->GetListOfPrimitives();
		if (prims->FindObject(this->CrossX.get()) == nullptr) {
			prims->Add(this->CrossX.get());
			prims->Add(this->CrossY.get());
		}
		this->CrossPad = pad;
		// purple in dark mode, black in light mode as ROOT's own
		const int color = this->Dark ? kViolet + 1 : kBlack;
		this->CrossX->SetLineColor(color);
		this->CrossY->SetLineColor(color);
		// across the frame of the window, in its NDC (the overlay has the same)
		const double u = (pad->AbsPixeltoX(this->CrossPx) - pad->GetX1()) / (pad->GetX2() - pad->GetX1());
		const double v = (pad->AbsPixeltoY(this->CrossPy) - pad->GetY1()) / (pad->GetY2() - pad->GetY1());
		const double left = pad->GetLeftMargin(), right = 1.0 - pad->GetRightMargin();
		const double bottom = pad->GetBottomMargin(), top = 1.0 - pad->GetTopMargin();
		if (u < left or u > right or v < bottom or v > top) {
			// outside the frame : no crosshair
			this->RemoveCrosshair();
			this->Canvas->Update();
			return;
		}
		this->CrossX->SetX1(left);
		this->CrossX->SetX2(right);
		this->CrossX->SetY1(v);
		this->CrossX->SetY2(v);
		this->CrossY->SetX1(u);
		this->CrossY->SetX2(u);
		this->CrossY->SetY1(bottom);
		this->CrossY->SetY2(top);
		this->CrossOverlay->Modified();
		this->Canvas->Update();
	}

	int Render::WindowAt(int px, int py, TPad*& pad) {
		pad = nullptr;
		if (not this->CanvasAlive()) {
			return -1;
		}
		TPad* picked = this->Canvas->Pick(px, py, nullptr);
		pad = picked;
		for (TVirtualPad* p = picked; p != nullptr and p != this->Canvas; p = p->GetMother()) {
			for (size_t ii = 0; ii < this->Pads.size(); ++ii) {
				if (p == this->Pads[ii]) {
					return static_cast<int>(ii);
				}
			}
			if (p == p->GetMother()) {
				break;
			}
		}
		return -1;
	}

	void Render::Margins(TPad* pad, const DisplaySettings& s, bool is2d) {
		// a title further out (TOFS) needs a wider margin on its side, else it is cut at the edge of the window
		const auto factor = [](const std::optional<double>& o) { return o ? std::max(1.0, *o) : 1.0; };
		pad->SetLeftMargin(std::min(0.35, 0.11 * factor(s.yoffset)));
		pad->SetBottomMargin(std::min(0.35, 0.11 * factor(s.xoffset)));
		if (is2d) {
			pad->SetRightMargin(std::min(0.35, 0.12 * factor(s.zoffset)));
		}
	}

	void Render::Labels(TH1* his, const Window& w, const DisplaySettings& s) {
		// CTIT : the titles at the middle of the axes asked for
		his->GetXaxis()->CenterTitle(s.centerx);
		his->GetYaxis()->CenterTitle(s.centery);
		his->GetZaxis()->CenterTitle(s.centerz);
		// TOFS : the title further from (or nearer to) its axis
		if (s.xoffset) {
			his->GetXaxis()->SetTitleOffset(static_cast<float>(*s.xoffset));
		}
		if (s.yoffset) {
			his->GetYaxis()->SetTitleOffset(static_cast<float>(*s.yoffset));
		}
		if (s.zoffset) {
			his->GetZaxis()->SetTitleOffset(static_cast<float>(*s.zoffset));
		}
		if (w.xlab) {
			his->GetXaxis()->SetTitle(w.xlab->c_str());
		}
		if (w.ylab) {
			his->GetYaxis()->SetTitle(w.ylab->c_str());
		}
		if (w.zlab) {
			his->GetZaxis()->SetTitle(w.zlab->c_str());
		}
	}

	void Render::DrawWindow(size_t ii, const Window& w, const DisplaySettings& s, const std::map<int, Banana>& bananas, const FitSetup& fit) {
		TPad* pad = this->GetPad(ii);
		if (pad == nullptr) {
			throw std::runtime_error("FIG " + std::to_string(this->Fig) + " has no window " + std::to_string(ii + 1));
		}
		pad->cd();
		pad->Clear();
		this->Theme(pad);
		pad->SetLogx(0);
		pad->SetLogy(0);
		pad->SetLogz(0);
		if (not w.rates.empty() or not w.graphs.empty()) {
			this->DrawRates(pad, w, s);
		} else if (w.layers.empty() or not w.layers.front().hist) {
			if (not w.message.empty()) {
				auto* text = new TLatex(0.5, 0.5, w.message.c_str());
				text->SetNDC();
				text->SetTextAlign(22);
				text->SetTextSize(0.05);
				text->SetTextColor(this->Ink(kBlack));
				text->SetBit(kCanDelete);
				text->Draw();
			}
		} else if (w.is2d) {
			this->Draw2D(pad, ii, w, s, bananas);
		} else {
			this->Draw1D(pad, ii, w, s, fit);
		}
		pad->Modified();
		pad->Update();
		this->Canvas->Modified();
		this->Canvas->Update();
	}

	void Render::Draw1D(TPad* pad, size_t ii, const Window& w, const DisplaySettings& settings, const FitSetup& fit) {
		// DECAY DRAW is on a log scale whatever LIN/LOG say
		DisplaySettings s = settings;
		if (not w.overlays.empty()) {
			s.log = true;
		}
		std::vector<const Layer*> layers;
		for (const auto& l : w.layers) {
			if (l.hist) {
				layers.push_back(&l);
			}
		}
		const bool stack = s.stacked and layers.size() > 1;
		if (stack) {
			pad->Divide(1, static_cast<int>(layers.size()), 0.0, 0.0);
		}
		double ref = 0.0;
		// LEG : the name of each plot (with its file code when another file has a plot of the same name, its factor when scaled)
		std::vector<std::pair<TH1*, std::string>> entries;
		auto entry = [&](size_t k) {
			// LEGL : the text given for this entry
			if (auto it = w.leglabels.find(static_cast<int>(k) + 1); it != w.leglabels.end()) {
				return it->second;
			}
			std::string text = layers[k]->name;
			for (const Layer* other : layers) {
				if (other != layers[k] and other->name == layers[k]->name and other->code != layers[k]->code) {
					text = std::string(1, layers[k]->code) + " " + text;
					break;
				}
			}
			if (layers[k]->coef != 1.0) {
				text += " (x" + FormatValue(layers[k]->coef, 6) + ")";
			}
			return text;
		};
		auto legend = [&](TPad* target) {
			if (not s.legend or entries.empty()) {
				return;
			}
			target->cd();
			const std::string& corner = *s.legend;
			const double left = target->GetLeftMargin(), right = 1.0 - target->GetRightMargin();
			const double bottom = target->GetBottomMargin(), top = 1.0 - target->GetTopMargin();
			const double height = std::min(0.06 * entries.size() + 0.02, top - bottom);
			const double width = std::min(0.40, right - left);
			const bool east = corner[1] == 'R', north = corner[0] == 'T';
			// LEGM moves it from its corner, it stays inside the window
			const double x1 = std::clamp((east ? right - width - 0.01 : left + 0.01) + w.legdx, 0.0, 1.0 - width);
			const double y1 = std::clamp((north ? top - height - 0.01 : bottom + 0.01) + w.legdy, 0.0, 1.0 - height);
			auto* leg = new TLegend(x1, y1, x1 + width, y1 + height);
			leg->SetBorderSize(0);
			leg->SetFillStyle(0);
			leg->SetTextColor(this->Ink(kBlack));
			leg->SetTextSize(std::min(0.04, 0.9 * height / entries.size()));
			for (const auto& [his, text] : entries) {
				// thicker than the plot, a thin line is hard to see in a legend
				TLegendEntry* e = leg->AddEntry(static_cast<TObject*>(nullptr), text.c_str(), "l");
				e->SetLineColor(his->GetLineColor());
				e->SetLineStyle(his->GetLineStyle());
				e->SetLineWidth(3);
			}
			leg->SetBit(kCanDelete);
			leg->Draw();
		};
		for (size_t k = 0; k < layers.size(); ++k) {
			TPad* target = stack ? static_cast<TPad*>(pad->cd(static_cast<int>(k) + 1)) : pad;
			target->cd();
			this->Theme(target);
			this->Margins(target, s, false);
			target->SetLogy(s.log ? 1 : 0);
			const TH1& src = *layers[k]->hist;
			std::string name = "gv" + std::to_string(++this->Counter);
			auto* his = static_cast<TH1*>(src.Clone(name.c_str()));
			his->SetDirectory(nullptr);
			his->SetBit(kCanDelete);
			his->SetStats(false);
			this->Theme(his);
			if (w.krud > 1) {
				// KRUD : the bins summed in groups for the display only, fits and sums use the plot's own bins ;
				// KRUD says itself when bins are left over, ROOT's warning would say it again on every redraw
				const Int_t level = gErrorIgnoreLevel;
				gErrorIgnoreLevel = std::max(level, static_cast<Int_t>(kError));
				his->Rebin(w.krud);
				gErrorIgnoreLevel = level;
			}
			if (layers[k]->coef != 1.0) {
				his->Scale(layers[k]->coef);
			}
			if (s.dnor) {
				const TAxis* ax = his->GetXaxis();
				const double sum = his->Integral(std::max(1, ax->FindFixBin(s.dnor->first)), std::min(ax->GetNbins(), ax->FindFixBin(s.dnor->second)));
				if (k == 0) {
					ref = sum;
				} else if (sum > 0.0) {
					his->Scale(ref / sum);
				}
			}
			if (w.hasview) {
				his->GetXaxis()->SetRangeUser(w.xlo, w.xhi);
			}
			if (s.dmmlo) {
				his->SetMinimum(*s.dmmlo);
			} else if (s.log) {
				his->SetMinimum(0.5);
			}
			if (s.dmmhi) {
				his->SetMaximum(*s.dmmhi);
			}
			const int color = DammColor(s.colors[k % s.colors.size()]);
			his->SetLineColor(this->Ink(color));
			his->SetMarkerColor(this->Ink(color));
			if (k == 0 or stack) {
				std::string title = stack ? std::string(1, layers[k]->code) + " " + layers[k]->name : w.title;
				if (w.krud > 1 and (k == 0 or stack)) {
					title += " (KRUD " + std::to_string(w.krud) + ")";
				}
				if (w.tlab and k == 0) {
					title = *w.tlab;
				}
				// SetTitle reads title;x;y, the labels go on after it
				his->SetTitle(title.c_str());
				this->Labels(his, w, s);
				// AXOF : ROOT's A, no axes
				his->Draw(w.axes ? "hist" : "hist A");
			} else {
				his->Draw("hist same");
			}
			entries.push_back({his, entry(k)});
			if (stack) {
				// a pane, a legend
				legend(target);
				entries.clear();
			}
			if (k == 0 or stack) {
				target->Update();
				double ymin = target->GetUymin();
				double ymax = target->GetUymax();
				if (s.log) {
					ymin = std::pow(10.0, ymin);
					ymax = std::pow(10.0, ymax);
				}
				if (k == 0) {
					this->DrawMarkers1D(target, w, s, fit, ymin, ymax, his);
					if (w.showfit) {
						this->DrawFit(target, w, fit, ymin);
					}
					// DECAY DRAW : the total, the parts and the background over the plot
					if (not w.overlays.empty()) {
						static const int colors[] = {kRed, kGreen + 1, kMagenta, kOrange + 1, kCyan + 1};
						auto* leg = new TLegend(0.6, 0.88 - 0.05 * w.overlays.size(), 0.94, 0.9);
						leg->SetBorderSize(0);
						leg->SetFillStyle(0);
						leg->SetTextColor(this->Ink(kBlack));
						leg->SetTextSize(0.035);
						for (size_t c = 0; c < w.overlays.size(); ++c) {
							const auto& o = w.overlays[c];
							if (o.t.empty()) {
								continue;
							}
							auto* g = new TGraph(static_cast<Int_t>(o.t.size()));
							for (size_t ii = 0; ii < o.t.size(); ++ii) {
								g->SetPoint(static_cast<Int_t>(ii), o.t[ii], std::max(o.r[ii], ymin));
							}
							const bool bkg = o.label == "background";
							g->SetLineColor(this->Ink(bkg ? kBlue : colors[c % 5]));
							g->SetLineStyle(bkg ? 2 : (c == 0 ? 1 : 7));
							g->SetLineWidth(2);
							g->SetBit(kCanDelete);
							g->Draw("L same");
							TLegendEntry* e = leg->AddEntry(static_cast<TObject*>(nullptr), o.label.c_str(), "l");
							e->SetLineColor(g->GetLineColor());
							e->SetLineStyle(g->GetLineStyle());
							e->SetLineWidth(3);
						}
						leg->SetBit(kCanDelete);
						leg->Draw();
					}
				}
				if (k == 0) {
					this->DrawNotes(target, w);
				}
				if (s.hascal and s.cal[2] == 0.0 and s.cal[1] != 0.0 and w.axes) {
					// the energy axis on top
					const double x1 = target->GetUxmin();
					const double x2 = target->GetUxmax();
					auto* axis = new TGaxis(x1, ymax, x2, ymax, s.cal[0] + s.cal[1] * x1, s.cal[0] + s.cal[1] * x2, 510, "-");
					axis->SetLabelSize(0.03);
					axis->SetLabelColor(this->Ink(kGray + 2));
					axis->SetLineColor(this->Ink(kGray + 2));
					axis->SetBit(kCanDelete);
					axis->Draw();
				}
			}
		}
		if (not stack) {
			legend(pad);
		}
	}

	void Render::DrawMarkers1D(TPad* pad, const Window& w, const DisplaySettings& s, const FitSetup& fit, double ymin, double ymax, const TH1* shown) {
		pad->cd();
		// the lines the cursor placed : purple, from the bottom of the window up to where the cursor was
		const int purple = kViolet + 1;
		auto vline = [&](double x, std::optional<double> upto, int style) {
			if (x < pad->GetUxmin() or x > pad->GetUxmax()) {
				return;
			}
			const double y2 = upto ? std::clamp(*upto, ymin, ymax) : ymax;
			auto* line = new TLine(x, ymin, x, y2);
			const int color = purple;
			line->SetLineColor(color);
			line->SetLineStyle(style);
			line->SetLineWidth(2);
			line->SetBit(kCanDelete);
			line->Draw();
		};
		auto label = [&](double x, double y, const std::string& text, int color) {
			auto* t = new TLatex(x, y, text.c_str());
			t->SetTextSize(0.035);
			t->SetTextAlign(21);
			t->SetTextColor(this->Ink(color));
			t->SetBit(kCanDelete);
			t->Draw();
		};
		auto marker = [&](double x, double y, int style, int color) {
			auto* m = new TMarker(x, y, style);
			m->SetMarkerColor(this->Ink(color));
			m->SetMarkerSize(1.2);
			m->SetBit(kCanDelete);
			m->Draw();
		};
		const double vlo = pad->GetUxmin(), vhi = pad->GetUxmax();
		auto inside = [&](double x) { return x >= vlo and x <= vhi; };
		// the height of the bin as drawn (KRUD and the factor in it)
		auto top = [&](double x) {
			int bin = shown->GetXaxis()->FindFixBin(x);
			double y = shown->GetBinContent(bin);
			return std::clamp(y, ymin, ymax);
		};
		auto energy = [&](double x) {
			return s.cal[0] + s.cal[1] * x + s.cal[2] * x * x;
		};
		if (w.markers) {
			// dashed expand limits, dotted sum region, long dashed fit region
			if (w.explo) {
				vline(*w.explo, w.explotop, 2);
			}
			if (w.exphi) {
				vline(*w.exphi, w.exphitop, 2);
			}
			if (w.sumlo) {
				vline(*w.sumlo, w.sumylo, 3);
			}
			if (w.sumhi) {
				vline(*w.sumhi, w.sumyhi, 3);
			}
			if (w.fitdisplay and fit.fitlo) {
				vline(*fit.fitlo, fit.fitlotop, 9);
			}
			if (w.fitdisplay and fit.fithi) {
				vline(*fit.fithi, fit.fithitop, 9);
			}
		}
		// C and P : a purple line from the bottom of the window up to the cursor, its x or energy on top
		for (const auto& m : w.marks) {
			if (not inside(m.x)) {
				continue;
			}
			vline(m.x, m.y, 1);
			const double y = std::clamp(m.y, ymin, ymax);
			label(m.x, s.log ? y * 1.1 : y + 0.01 * (ymax - ymin), FormatValue(m.energy ? energy(m.x) : m.x, 6), purple);
		}
		for (double x : w.found) {
			if (not inside(x)) {
				continue;
			}
			marker(x, top(x), 23, kBlue);
			label(x, top(x) * (s.log ? 1.4 : 1.0) + (s.log ? 0.0 : 0.03 * (ymax - ymin)), FormatValue(std::round(energy(x))), kBlue);
		}
		const FitResult& r = fit.last;
		const bool fitted = w.showfit and r.valid and r.hist == w.layers.front().name;
		if ((w.fitdisplay or fitted) and fit.markers) {
			// after a fit of this plot the fitted centroids (in any window that shows the fit), before it
			// where the peaks were placed (fit windows only) ; purple lines from the bottom of the window to a little above
			for (size_t k = 0; k < fit.peaks.size(); ++k) {
				const auto& p = fit.peaks[k];
				double px = p.x;
				if (fitted) {
					auto it = std::find_if(r.peaks.begin(), r.peaks.end(), [k](const FitResultPeak& rp) { return rp.lib == k; });
					if (it != r.peaks.end()) {
						px = it->x;
					} else if (not w.fitdisplay) {
						// a plain display shows only the peaks of the fit
						continue;
					}
				}
				if (not inside(px)) {
					continue;
				}
				const int color = p.on ? purple : this->Ink(kGray);
				// after a fit the height of the fitted function at the centroid, before it the bin
				const double y = fitted ? std::clamp(r.Total(px) * w.layers.front().coef * w.krud, ymin, ymax) : top(px);
				const double above = s.log ? std::min(y * 2.0, ymax) : std::min(y + 0.05 * (ymax - ymin), ymax);
				auto* line = new TLine(px, ymin, px, above);
				line->SetLineColor(color);
				line->SetLineWidth(2);
				line->SetBit(kCanDelete);
				line->Draw();
				// one peak in the fit : no number to tell it from the others
				const bool alone = fitted and r.peaks.size() == 1 and r.peaks.front().lib == k;
				std::string flags = alone ? std::string() : std::to_string(k + 1);
				if (p.fixx) {
					flags += "x";
				}
				if (p.fixw) {
					flags += "w";
				}
				if (not flags.empty()) {
					label(px, s.log ? above * 1.1 : above + 0.01 * (ymax - ymin), flags, color);
				}
			}
			for (const auto& b : fit.bkgpoints) {
				if (inside(b.first)) {
					marker(b.first, b.second, 20, kBlue);
				}
			}
		}
	}

	void Render::DrawFit(TPad* pad, const Window& w, const FitSetup& fit, double ymin) {
		const FitResult& r = fit.last;
		if (not r.valid) {
			return;
		}
		pad->cd();
		const int nsteps = std::max(50, static_cast<int>(4.0 * (r.hi - r.lo) / r.binwidth));
		// the fit counts per bin of the plot, a KRUD display has bins KRUD times as wide
		const double binscale = static_cast<double>(std::max(1, w.krud));
		auto curve = [&](auto value, int color, int style, int width) {
			auto* g = new TGraph(nsteps + 1);
			for (int ii = 0; ii <= nsteps; ++ii) {
				const double x = r.lo + (r.hi - r.lo) * ii / nsteps;
				g->SetPoint(ii, x, std::max(value(x) * binscale, ymin));
			}
			g->SetLineColor(this->Ink(color));
			g->SetLineStyle(style);
			g->SetLineWidth(width);
			g->SetBit(kCanDelete);
			g->Draw("L same");
		};
		if (w.showpeak > 0) {
			const size_t k = static_cast<size_t>(w.showpeak - 1);
			if (k < r.peaks.size()) {
				curve([&](double x) { return r.Peak(k, x); }, kRed, 1, 2);
			}
			return;
		}
		curve([&](double x) { return r.Background(x) + r.Wood(x); }, kBlue, 2, 2);
		// GFIT always shows each gaussian on its own, apart from the background ; FIT as DFI, DPK or DPPB say
		const int mode = (r.method == FitMethod::GFIT and fit.dispmode == 0) ? 1 : fit.dispmode;
		if (mode >= 1) {
			// PKBASE LOW : the peaks drawn on their own sit on the lowest point of the background in the fit range
			double base = 0.0;
			if (mode == 1 and fit.peaklow) {
				base = std::numeric_limits<double>::max();
				for (int ii = 0; ii <= nsteps; ++ii) {
					const double x = r.lo + (r.hi - r.lo) * ii / nsteps;
					base = std::min(base, r.Background(x) + r.Wood(x));
				}
			}
			for (size_t k = 0; k < r.peaks.size(); ++k) {
				if (mode == 1) {
					curve([&](double x) { return base + r.Peak(k, x); }, kGreen + 2, 1, 2);
				} else {
					curve([&](double x) { return r.Peak(k, x) + r.Background(x) + r.Wood(x); }, kGreen + 2, 1, 1);
				}
			}
		}
		curve([&](double x) { return r.Total(x); }, kRed, 1, 2);
	}

	void Render::Draw2D(TPad* pad, size_t ii, const Window& w, const DisplaySettings& s, const std::map<int, Banana>& bananas) {
		const auto& layer = w.layers.front();
		const TH2* his = static_cast<const TH2*>(layer.hist.get());
		pad->cd();
		pad->SetLogz(s.zlog ? 1 : 0);
		this->Margins(pad, s, true);
		// grey in light mode : few counts light grey on white, in dark mode : few counts dark grey on black ;
		// ZINT INV reverses whichever palette. ROOT keeps a palette that is set again as it is and InvertPalette
		// flips it, so it is set only when it changes, from another palette first so it starts the right way up
		const bool reversed = s.invert != (s.palette == kGreyScale and not this->Dark);
		const int wanted = s.palette * 2 + (reversed ? 1 : 0);
		if (wanted != this->Palette) {
			gStyle->SetPalette(s.palette == kGreyScale ? kBird : kGreyScale);
			gStyle->SetPalette(s.palette);
			if (reversed) {
				TColor::InvertPalette();
			}
			this->Palette = wanted;
		}
		double xlo = his->GetXaxis()->GetXmin(), xhi = his->GetXaxis()->GetXmax();
		double ylo = his->GetYaxis()->GetXmin(), yhi = his->GetYaxis()->GetXmax();
		if (w.hasview) {
			xlo = w.xlo;
			xhi = w.xhi;
			ylo = w.ylo;
			yhi = w.yhi;
		}
		int gx = 1, gy = 1;
		auto copy = DisplayCopy(*his, xlo, xhi, ylo, yhi, 1000, gx, gy, w.krud, w.krudy);
		TH2* show = copy.release();
		show->SetName(("gv" + std::to_string(++this->Counter)).c_str());
		show->SetBit(kCanDelete);
		show->SetStats(false);
		this->Theme(show);
		show->SetContour(s.zlev);
		std::string title = w.title;
		const int kx = std::max(1, w.krud), ky = std::max(1, w.krudy);
		if (kx > 1 or ky > 1) {
			title += " (KRUD " + std::to_string(kx) + "x" + std::to_string(ky) + ")";
		}
		if (gx > kx or gy > ky) {
			title += " (shown " + std::to_string(gx) + "x" + std::to_string(gy) + " bins summed)";
		}
		show->SetTitle((w.tlab ? *w.tlab : title).c_str());
		this->Labels(show, w, s);
		if (layer.coef != 1.0) {
			show->Scale(layer.coef);
		}
		if (s.zmmlo) {
			show->SetMinimum(*s.zmmlo * gx * gy);
		}
		if (s.zmmhi) {
			show->SetMaximum(*s.zmmhi * gx * gy);
		}
		// ZC : the colour axis as typed, whatever the summing
		if (s.zclo) {
			show->SetMinimum(*s.zclo);
		}
		if (s.zchi) {
			show->SetMaximum(*s.zchi);
		}
		show->GetXaxis()->SetRangeUser(xlo, xhi);
		show->GetYaxis()->SetRangeUser(ylo, yhi);
		// ZCON : contour lines told apart by line style (cont1), else colour boxes ; z : the scale beside them
		show->Draw((std::string(s.contour ? "cont1" : "col") + (s.zscale ? "z" : "") + (w.axes ? "" : " A")).c_str());
		pad->Update();
		auto polyline = [&](const std::vector<std::pair<double, double>>& pts, bool closed, int color, bool markers) {
			if (pts.empty()) {
				return;
			}
			auto* g = new TGraph();
			for (const auto& p : pts) {
				g->AddPoint(p.first, p.second);
			}
			if (closed and pts.size() > 2) {
				g->AddPoint(pts.front().first, pts.front().second);
			}
			g->SetLineColor(this->Ink(color));
			g->SetLineWidth(2);
			g->SetMarkerColor(this->Ink(color));
			g->SetMarkerStyle(20);
			g->SetMarkerSize(0.7);
			g->SetBit(kCanDelete);
			g->Draw(markers ? "LP same" : "L same");
		};
		for (const auto& [id, b] : bananas) {
			if (b.hist != layer.name and not w.showbananas) {
				continue;
			}
			polyline(b.points, true, (id == w.activeid) ? kGray : kRed, false);
			auto* t = new TLatex(b.points.front().first, b.points.front().second, std::to_string(id).c_str());
			t->SetTextColor(this->Ink(kRed));
			t->SetTextSize(0.035);
			t->SetBit(kCanDelete);
			t->Draw();
		}
		polyline(w.active, false, kMagenta, true);
		if (w.markers) {
			auto line = [&](double x1, double y1, double x2, double y2) {
				auto* l = new TLine(x1, y1, x2, y2);
				l->SetLineColor(this->Ink(kGreen + 2));
				l->SetLineStyle(2);
				l->SetLineWidth(2);
				l->SetBit(kCanDelete);
				l->Draw();
			};
			if (w.explo) {
				line(*w.explo, ylo, *w.explo, yhi);
			}
			if (w.exphi) {
				line(*w.exphi, ylo, *w.exphi, yhi);
			}
			if (w.expylo) {
				line(xlo, *w.expylo, xhi, *w.expylo);
			}
			if (w.expyhi) {
				line(xlo, *w.expyhi, xhi, *w.expyhi);
			}
		}
		for (const auto& m : w.marks) {
			auto* mk = new TMarker(m.x, m.y, 29);
			mk->SetMarkerColor(this->Ink(kRed));
			mk->SetMarkerSize(1.5);
			mk->SetBit(kCanDelete);
			mk->Draw();
		}
		this->DrawNotes(pad, w);
		(void)ii;
	}

	void Render::DrawRates(TPad* pad, const Window& w, const DisplaySettings& s) {
		pad->cd();
		this->Margins(pad, s, false);
		pad->SetLogy(s.log ? 1 : 0);
		double tlo = std::numeric_limits<double>::max(), thi = std::numeric_limits<double>::lowest();
		double rhi = 0.0, rlo = std::numeric_limits<double>::max();
		// DRATE : rates against the time of day ; CALX DRAW : values against the channel, points only
		const bool timeaxis = not w.rates.empty();
		const std::vector<RateCurve>& curves = timeaxis ? w.ratecurves : w.graphs;
		double glo = std::numeric_limits<double>::max();
		double tpos = std::numeric_limits<double>::max();
		for (const auto& c : curves) {
			for (size_t ii = 0; ii < c.r.size(); ++ii) {
				glo = std::min(glo, c.r[ii] - (ii < c.dr.size() ? c.dr[ii] : 0.0));
			}
		}
		for (const auto& c : curves) {
			for (size_t ii = 0; ii < c.t.size(); ++ii) {
				const double e = ii < c.dr.size() ? c.dr[ii] : 0.0;
				tlo = std::min(tlo, c.t[ii]);
				thi = std::max(thi, c.t[ii]);
				rhi = std::max(rhi, c.r[ii] + e);
				if (c.r[ii] > 0.0) {
					rlo = std::min(rlo, c.r[ii]);
				}
				if (c.t[ii] > 0.0) {
					tpos = std::min(tpos, c.t[ii]);
				}
			}
		}
		const bool logx = not timeaxis and w.graphlogx and tpos < std::numeric_limits<double>::max();
		const bool logy = not timeaxis and w.graphlogy and rlo < std::numeric_limits<double>::max();
		if (not timeaxis) {
			pad->SetLogx(logx ? 1 : 0);
			pad->SetLogy(logy ? 1 : 0);
		}
		if (tlo > thi) {
			auto* text = new TLatex(0.5, 0.5, (w.title + (timeaxis ? " : the rates come with the second sample" : " : nothing to draw")).c_str());
			text->SetNDC();
			text->SetTextAlign(22);
			text->SetTextSize(0.04);
			text->SetTextColor(this->Ink(kBlack));
			text->SetBit(kCanDelete);
			text->Draw();
			return;
		}
		// a few seconds of samples at the start still fill the window
		double ylo = 0.0, yhi = 1.0;
		if (timeaxis) {
			if (thi - tlo < 10.0) {
				thi = tlo + 10.0;
			}
			ylo = s.log ? (rlo < std::numeric_limits<double>::max() ? rlo * 0.5 : 0.1) : 0.0;
			yhi = s.log ? std::max(rhi, 1.0) * 3.0 : std::max(rhi, 1.0) * 1.15;
		} else {
			// the spread of the values, with room around them
			const double span = std::max(rhi - glo, 1e-9 * std::max(1.0, std::fabs(rhi)));
			ylo = glo - 0.1 * span;
			yhi = rhi + 0.1 * span;
			if (logy) {
				ylo = rlo / 1.5;
				yhi = rhi * 1.5;
			}
			if (logx) {
				tlo = tpos / 1.2;
				thi *= 1.2;
			} else {
				const double tspan = std::max(thi - tlo, 1.0);
				tlo -= 0.02 * tspan;
				thi += 0.02 * tspan;
			}
		}
		TH1F* frame = pad->DrawFrame(tlo, ylo, thi + (timeaxis ? 0.02 * (thi - tlo) : 0.0), yhi);
		this->Theme(frame);
		frame->SetTitle(((w.tlab ? *w.tlab : w.title) + ";" + (timeaxis ? std::string("time") : w.graphx) + ";" + (timeaxis ? std::string("counts / s") : w.graphy)).c_str());
		this->Labels(frame, w, s);
		if (timeaxis) {
			// the time of day on the computer GenViewer runs on
			frame->GetXaxis()->SetTimeDisplay(1);
			frame->GetXaxis()->SetTimeFormat("%H:%M:%S");
			frame->GetXaxis()->SetTimeOffset(0, "local");
			frame->GetXaxis()->SetNdivisions(505);
		}
		std::vector<std::pair<TGraph*, std::string>> entries;
		for (size_t k = 0; k < curves.size(); ++k) {
			const auto& c = curves[k];
			if (c.t.empty()) {
				continue;
			}
			TGraph* g = nullptr;
			if (not timeaxis and c.dr.size() == c.r.size()) {
				g = new TGraphErrors(static_cast<Int_t>(c.t.size()), c.t.data(), c.r.data(), nullptr, c.dr.data());
			} else {
				g = new TGraph(static_cast<Int_t>(c.t.size()), c.t.data(), c.r.data());
			}
			const int color = this->Ink(DammColor(s.colors[k % s.colors.size()]));
			g->SetLineColor(color);
			g->SetMarkerColor(color);
			g->SetLineWidth(2);
			g->SetMarkerStyle(20);
			g->SetMarkerSize(0.5);
			g->SetBit(kCanDelete);
			if (not timeaxis) {
				g->SetMarkerSize(0.9);
			}
			if (c.line) {
				g->Draw("L same");
			} else {
				g->Draw(c.t.size() == 1 or not timeaxis ? "P same" : "LP same");
			}
			auto it = w.leglabels.find(static_cast<int>(k) + 1);
			entries.push_back({g, it != w.leglabels.end() ? it->second : c.label});
		}
		// a legend when there are several, or LEG asks for one
		if (entries.size() > 1 or s.legend) {
			const std::string corner = s.legend ? *s.legend : std::string("TL");
			const double left = pad->GetLeftMargin(), right = 1.0 - pad->GetRightMargin();
			const double bottom = pad->GetBottomMargin(), top = 1.0 - pad->GetTopMargin();
			const double height = std::min(0.06 * entries.size() + 0.02, top - bottom);
			const double width = std::min(0.45, right - left);
			const double x1 = std::clamp((corner[1] == 'R' ? right - width - 0.01 : left + 0.01) + w.legdx, 0.0, 1.0 - width);
			const double y1 = std::clamp((corner[0] == 'T' ? top - height - 0.01 : bottom + 0.01) + w.legdy, 0.0, 1.0 - height);
			auto* leg = new TLegend(x1, y1, x1 + width, y1 + height);
			leg->SetBorderSize(0);
			leg->SetFillStyle(0);
			leg->SetTextColor(this->Ink(kBlack));
			leg->SetTextSize(std::min(0.04, 0.9 * height / entries.size()));
			for (const auto& [g, text] : entries) {
				TLegendEntry* e = leg->AddEntry(static_cast<TObject*>(nullptr), text.c_str(), "l");
				e->SetLineColor(g->GetLineColor());
				e->SetLineWidth(3);
			}
			leg->SetBit(kCanDelete);
			leg->Draw();
		}
	}

	void Render::DrawNotes(TPad* pad, const Window& w) {
		if (w.layers.empty() or not w.layers.front().hist or (w.xy.empty() and w.pointers.empty() and w.notes.empty())) {
			return;
		}
		pad->cd();
		pad->Update();
		const TH1* h = w.layers.front().hist.get();
		const double ax0 = h->GetXaxis()->GetXmin(), ax1 = h->GetXaxis()->GetXmax();
		const double ay0 = h->GetYaxis()->GetXmin(), ay1 = h->GetYaxis()->GetXmax();
		// a point of the plot as a fraction of the pad (log axes too)
		auto ndc = [pad](double x, double y) {
			const double px = pad->XtoPad(x), py = pad->YtoPad(y);
			return std::make_pair((px - pad->GetX1()) / (pad->GetX2() - pad->GetX1()), (py - pad->GetY1()) / (pad->GetY2() - pad->GetY1()));
		};
		auto graph = [&](const std::vector<std::pair<double, double>>& pts, int color, bool markers) {
			auto* g = new TGraph(static_cast<Int_t>(pts.size()));
			for (size_t ii = 0; ii < pts.size(); ++ii) {
				g->SetPoint(static_cast<Int_t>(ii), pts[ii].first, pts[ii].second);
			}
			g->SetLineColor(this->Ink(color));
			g->SetLineWidth(2);
			g->SetMarkerColor(this->Ink(color));
			g->SetMarkerStyle(20);
			g->SetMarkerSize(0.7);
			g->SetBit(kCanDelete);
			g->Draw(pts.size() == 1 ? "P same" : (markers ? "LP same" : "L same"));
		};
		// XYD / XYP : XLEN (YLEN on 2D) spread the set over the plot's axis, damm's histogram length
		for (const auto& set : w.xy) {
			const XYSet& d = set.data;
			if (d.x.empty()) {
				continue;
			}
			std::vector<std::pair<double, double>> pts;
			for (size_t ii = 0; ii < d.x.size(); ++ii) {
				const double x = d.xlen > 0.0 ? ax0 + d.x[ii] / d.xlen * (ax1 - ax0) : d.x[ii];
				const double y = (w.is2d and d.ylen > 0.0) ? ay0 + d.y[ii] / d.ylen * (ay1 - ay0) : d.y[ii];
				pts.push_back({x, y});
			}
			graph(pts, set.color, set.points);
			// the ID next to the point nearest the middle of the window, as damm
			size_t best = 0;
			double dist = std::numeric_limits<double>::max();
			for (size_t ii = 0; ii < pts.size(); ++ii) {
				const auto [nx, ny] = ndc(pts[ii].first, pts[ii].second);
				const double d2 = (nx - 0.5) * (nx - 0.5) + (ny - 0.5) * (ny - 0.5);
				if (d2 < dist) {
					dist = d2;
					best = ii;
				}
			}
			const auto [nx, ny] = ndc(pts[best].first, pts[best].second);
			auto* t = new TLatex(nx + 0.01, ny + 0.01, std::to_string(set.id).c_str());
			t->SetNDC();
			t->SetTextSize(0.03);
			t->SetTextColor(this->Ink(set.color));
			t->SetBit(kCanDelete);
			t->Draw();
		}
		// the pointer lines, the one still taking points with its points marked
		for (const auto& p : w.pointers) {
			if (not p.points.empty()) {
				graph(p.points, p.color, not p.locked);
			}
		}
		// LA7 LA8 LA9 : the lines down from the upper left corner
		for (const auto& n : w.notes) {
			const auto [nx, ny] = ndc(n.x, n.y);
			for (size_t ii = 0; ii < n.lines.size(); ++ii) {
				auto* t = new TLatex(nx, ny - 0.045 * static_cast<double>(ii), n.lines[ii].c_str());
				t->SetNDC();
				t->SetTextAlign(13);
				t->SetTextSize(0.035);
				t->SetTextColor(this->Ink(n.color));
				t->SetBit(kCanDelete);
				t->Draw();
			}
		}
	}
} // namespace Viewer
