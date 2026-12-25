#include "GenViewerCanvas.hpp"

namespace Viewer {
	GenViewerCanvas::GenViewerCanvas(const char* name, const char* title, int width, int height, Handler handler) :
		TCanvas(name, title, width, height),
		Callback(std::move(handler)) {
	}

	void GenViewerCanvas::HandleInput(EEventType event, Int_t px, Int_t py) {
		if (this->Callback and this->Callback(static_cast<int>(event), px, py)) {
			return;
		}
		TCanvas::HandleInput(event, px, py);
	}
} // namespace Viewer
