#ifndef __GENVIEWER_RENDER_HPP__
#define __GENVIEWER_RENDER_HPP__

#include <array>
#include <map>
#include <memory>
#include <string>
#include <vector>

#include "TH2.h"
#include "TPad.h"

#include "GenViewerCanvas.hpp"
#include "Session.hpp"

class TLine;

namespace Viewer {
	/// the windows of a FIG configuration, x1 y1 x2 y2 in canvas NDC
	std::vector<std::array<double, 4>> FigLayout(int fig);
	/// the ROOT colour of damm colour 1-7 (white is drawn black on the white canvas)
	int DammColor(int c);
	/// a copy of the shown part of a 2D plot with at most maxbins bins on each axis, the counts summed
	std::unique_ptr<TH2> DisplayCopy(const TH2& his, double xlo, double xhi, double ylo, double yhi, int maxbins, int& groupx, int& groupy, int krudx = 1, int krudy = 1);

	/// draws the windows on the GenViewer canvas
	class Render {
	public:
		Render(bool batch, GenViewerCanvas::Handler handler);
		~Render();
		/// the canvas with the windows of fig, made again if it was closed
		void SetFig(int fig);
		size_t NumWindows() const { return this->Pads.size(); }
		void DrawWindow(size_t ii, const Window& w, const DisplaySettings& s, const std::map<int, Banana>& bananas, const FitSetup& fit);
		void ClearWindow(size_t ii);
		/// erases every window (SSI)
		void ClearAll();
		bool Print(const std::string& file);
		/// canvas to a pdf file, upright, the page the size of the drawing
		void SavePdf(TCanvas& canvas, const std::string& file);
		/// only window ii, alone at the size of the canvas, PRINT WIN ; false when it shows nothing
		bool PrintWindow(size_t ii, const Window& w, const DisplaySettings& s, const std::map<int, Banana>& bananas, const FitSetup& fit, const std::string& file);
		/// the window under canvas pixel px, py, -1 outside
		int WindowAt(int px, int py, TPad*& pad);
		TPad* GetPad(size_t ii);
		TCanvas* GetCanvas();
		void Crosshair(bool on);
		bool CanvasAlive() const;
		/// dark : black background and white axes (the default), else ROOT's white background and black axes
		void SetDark(bool dark);
		/// the XLAB YLAB ZLAB axis titles of the window on its histogram
		void Labels(TH1* his, const Window& w, const DisplaySettings& s);
		/// the margins of a window, wider on the sides whose titles TOFS moved further out
		void Margins(TPad* pad, const DisplaySettings& s, bool is2d);
		/// the cursor mode crosshair follows the mouse at px, py (canvas pixels), drawn by the next FlushCrosshair ;
		/// ROOT's own crosshair is black on macOS whatever the background, so GenViewer draws its own,
		/// in a transparent pad over the window so that moving it does not paint the plot again
		void MoveCrosshair(int px, int py);
		/// draws the crosshair where the mouse last was, at most once a pass of the event loop
		void FlushCrosshair();
		/// takes the crosshair off the canvas (mouse left the canvas)
		void HideCrosshair();
		bool IsDark() const { return this->Dark; }

	private:
		void Make();
		/// a colour that shows on the background : in dark mode black becomes white and the dark colours lighter
		int Ink(int color) const;
		/// the background, frame and axis colours of the mode
		void Theme(TPad* pad) const;
		void Theme(TH1* his) const;
		bool Dark;
		/// the crosshair : on in cursor mode, its two lines (owned here), the pad they are in, where the mouse is
		bool CrossOn;
		std::unique_ptr<TLine> CrossX, CrossY;
		TPad* CrossPad;
		/// the transparent pad over the window the crosshair is drawn in (owned by the canvas)
		TPad* CrossOverlay;
		void DropCrosshairOverlay();
		int CrossPx, CrossPy;
		bool CrossDirty;
		void RemoveCrosshair();
		/// the palette set : ROOT's number times 2, plus 1 when reversed, -1 none yet
		int Palette;
		void Draw1D(TPad* pad, size_t ii, const Window& w, const DisplaySettings& s, const FitSetup& fit);
		void Draw2D(TPad* pad, size_t ii, const Window& w, const DisplaySettings& s, const std::map<int, Banana>& bananas);
		void DrawMarkers1D(TPad* pad, const Window& w, const DisplaySettings& s, const FitSetup& fit, double ymin, double ymax, const TH1* shown);
		void DrawFit(TPad* pad, const Window& w, const FitSetup& fit, double ymin);
		/// the XY lines, pointer lines and labels of the window, over what is drawn on pad
		void DrawNotes(TPad* pad, const Window& w);
		/// DRATE : the rate histories of the window against the time of day
		void DrawRates(TPad* pad, const Window& w, const DisplaySettings& s);
		bool Batch;
		GenViewerCanvas::Handler Handler;
		GenViewerCanvas* Canvas;
		int Fig;
		std::vector<TPad*> Pads;
		int Counter;
	};
} // namespace Viewer

#endif
