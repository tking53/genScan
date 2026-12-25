#ifndef __GENVIEWER_CANVAS_HPP__
#define __GENVIEWER_CANVAS_HPP__

#include <functional>

#include "TCanvas.h"

namespace Viewer {
	/// a TCanvas that hands its keys and mouse events to GenViewer first, ROOT gets the ones GenViewer does not use
	class GenViewerCanvas : public TCanvas {
	public:
		/// event, px, py as in TCanvas::HandleInput, true when GenViewer used the event
		using Handler = std::function<bool(int, int, int)>;
		GenViewerCanvas(const char* name, const char* title, int width, int height, Handler handler);
		void HandleInput(EEventType event, Int_t px, Int_t py) override;

	private:
		Handler Callback;
	};
} // namespace Viewer

#endif
