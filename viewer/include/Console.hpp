#ifndef __GENVIEWER_CONSOLE_HPP__
#define __GENVIEWER_CONSOLE_HPP__

#include <deque>
#include <string>
#include <vector>

#include "Session.hpp"

namespace Viewer {
	/// the terminal side of GenViewer : the output, the status line and the command line, the plots are in the ROOT canvas
	class Console {
	public:
		explicit Console(size_t keep = 5000);
		/// a line for the output pane
		void Add(const std::string& line);
		/// runs until END or ctrl-c, the ROOT events and the session are served between the terminal events
		int Run(Session& session);

	private:
		std::deque<std::string> Lines;
		size_t Keep;
		std::vector<std::string> History;
		bool Changed;
	};
} // namespace Viewer

#endif
