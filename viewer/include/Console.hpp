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
		/// keep : lines of output kept, history : the file the commands are kept in across sessions (empty : none)
		explicit Console(size_t keep = 5000, const std::string& history = DefaultHistory());
		/// ~/.genviewer_history, empty when there is no HOME
		static std::string DefaultHistory();
		/// the commands kept, from GENVIEWER_HISTSIZE as a shell's HISTSIZE : unset 1000, 0 none, negative no limit
		static long long HistorySize(std::string& problem);
		/// a line for the output pane
		void Add(const std::string& line);
		/// runs until END (ctrl-c clears the line), the ROOT events and the session are served between the terminal events
		int Run(Session& session);

	private:
		std::deque<std::string> Lines;
		size_t Keep;
		/// the history file read at the start, the last MaxHistory commands of it
		void LoadHistory();
		/// a command entered, kept in History and appended to the history file
		void Remember(const std::string& line);
		std::vector<std::string> History;
		std::string HistoryPath;
		/// negative : no limit, 0 : no history file
		long long MaxHistory;
		bool Changed;
	};
} // namespace Viewer

#endif
