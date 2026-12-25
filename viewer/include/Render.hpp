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

namespace Viewer {
	/// the windows of a FIG configuration, x1 y1 x2 y2 in canvas NDC
	std::vector<std::array<double, 4>> FigLayout(int fig);
	/// the ROOT colour of damm colour 1-7 (white is drawn black on the white canvas)
	int DammColor(int c);
	/// a copy of the shown part of a 2D plot with at most maxbins bins on each axis, the counts summed
	std::unique_ptr<TH2> DisplayCopy(const TH2& his, double xlo, double xhi, double ylo, double yhi, int maxbins, int& groupx, int& groupy);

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
		/// the window under canvas pixel px, py, -1 outside
		int WindowAt(int px, int py, TPad*& pad);
		TPad* GetPad(size_t ii);
		TCanvas* GetCanvas();
		void Crosshair(bool on);
		bool CanvasAlive() const;

	private:
		void Make();
		void Draw1D(TPad* pad, size_t ii, const Window& w, const DisplaySettings& s, const FitSetup& fit);
		void Draw2D(TPad* pad, size_t ii, const Window& w, const DisplaySettings& s, const std::map<int, Banana>& bananas);
		void DrawMarkers1D(TPad* pad, const Window& w, const DisplaySettings& s, const FitSetup& fit, double ymin, double ymax);
		void DrawFit(TPad* pad, const Window& w, const FitSetup& fit, double ymin);
		bool Batch;
		GenViewerCanvas::Handler Handler;
		GenViewerCanvas* Canvas;
		int Fig;
		std::vector<TPad*> Pads;
		int Counter;
	};
} // namespace Viewer

#endif
