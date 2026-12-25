#ifndef __GENVIEWER_PLOTSOURCE_HPP__
#define __GENVIEWER_PLOTSOURCE_HPP__

#include <atomic>
#include <memory>
#include <mutex>
#include <string>
#include <vector>

#include "TFile.h"
#include "TH1.h"
#include "TSocket.h"

class TKey;

namespace Viewer {
	/// what GenViewer knows about a plot before reading it
	struct PlotInfo {
		std::string name;
		std::string classname;
		std::string title;
		int nbinsx = 0;
		int nbinsy = 0;
		/// the axis ranges, once known (from the live list, a header or a read)
		bool hasaxes = false;
		double xmin = 0.0, xmax = 0.0, ymin = 0.0, ymax = 0.0;
		bool Is2D() const;
		/// the bins and axis ranges of his
		void SetAxes(const TH1& his);
	};

	/// a place plots come from, a live GenScanor or a ROOT file
	class PlotSource {
	public:
		virtual ~PlotSource() = default;
		/// every plot, sorted by name, the ID of a plot is its index + 1
		virtual const std::vector<PlotInfo>& List() = 0;
		/// a copy of the plot, nullptr if there is no such plot, the copy belongs to the caller and to no directory
		virtual std::unique_ptr<TH1> Get(const std::string& name) = 0;
		/// what the source is, for DFIL and the status line
		virtual std::string Describe() const = 0;
		virtual bool IsLive() const = 0;
		/// the index + 1 of name in List(), 0 if there is none
		int FindID(const std::string& name);
		/// the class, bins and axis ranges of a plot without reading its contents when the source can (DDIR),
		/// false when only Get can tell
		virtual bool Header(const std::string& name, PlotInfo& info);
	};

	/// the histograms of one genScan output, prefix.root and the files the trees rolled over into (prefix_N.root)
	class FileSource : public PlotSource {
	public:
		/// path is a .root file ; with rollover its tree rollover files path_1.root, path_2.root ... (up to the first
		/// missing number) are read with it. Only when asked : _1, _2 ... are also used to name test scans
		explicit FileSource(const std::string& path, bool rollover = false);
		const std::vector<PlotInfo>& List() override;
		std::unique_ptr<TH1> Get(const std::string& name) override;
		/// reads only the start of the object, the axes come before the bin contents
		bool Header(const std::string& name, PlotInfo& info) override;
		std::string Describe() const override;
		bool IsLive() const override { return false; }
		/// the files read, the first is path
		const std::vector<std::string>& GetFiles() const { return this->FileNames; }
		/// prefix.root and prefix_N.root that exist, sorted by N
		static std::vector<std::string> FindFiles(const std::string& path);

		/// what the file holds besides plots (trees, graphs, ...), class and name, for a file with no plots
		const std::vector<std::pair<std::string, std::string>>& GetOthers() const { return this->Others; }

	private:
		/// where a plot comes from : a key of a file, maybe an object inside it (a canvas, pad, list, folder or stack),
		/// maybe a projection of a 3D or N dimensional histogram on axis ax (1D) or ay against ax (2D)
		struct Recipe {
			size_t file = 0;
			std::string key;
			std::vector<std::string> inner;
			int ax = -1;
			int ay = -1;
			/// the key of a plot stored as itself, for Header
			TKey* tkey;
			Recipe() : tkey(nullptr) {}
		};
		void Walk(TDirectory* dir, const std::string& path, size_t fileidx);
		/// the plots an object read from the file holds
		void AddObject(TObject* obj, const std::string& name, const Recipe& recipe, int depth);
		void AddPlot(const std::string& name, const std::string& classname, const std::string& title, int nx, int ny, const Recipe& recipe);
		std::vector<std::string> FileNames;
		std::vector<std::unique_ptr<TFile>> Files;
		std::vector<PlotInfo> Plots;
		/// how each plot is read, from the last file that has it
		std::vector<Recipe> Recipes;
		std::vector<std::pair<std::string, std::string>> Others;
	};

	/// a running GenScanor, through the port of its plot server
	class LiveSource : public PlotSource {
	public:
		LiveSource(const std::string& host, int port);
		~LiveSource() override;
		const std::vector<PlotInfo>& List() override;
		std::unique_ptr<TH1> Get(const std::string& name) override;
		std::string Describe() const override;
		bool IsLive() const override { return true; }

		/// the scan closed the connection, usually because it ended
		bool Closed() const { return this->IsClosed.load(); }
		/// the output prefix of the scan (absolute), its pid and its host, from __GENVIEWER_INFO__
		const std::string& GetPrefix() const { return this->Prefix; }
		int GetPid() const { return this->Pid; }
		const std::string& GetScanHost() const { return this->ScanHost; }
		/// the scan runs on this computer, so its pid can be watched
		bool SameHost() const;
		/// refresh the list of plots
		void Reload();
		/// asks the scan whether it is still there when nothing else uses the connection, false once it is closed
		bool Ping();

	private:
		/// sends a request and reads the answer, nullptr and Closed() when the connection is gone
		std::unique_ptr<TObject> Request(const std::string& request);
		std::string Host;
		int Port;
		std::unique_ptr<TSocket> Socket;
		std::mutex SocketMutex;
		std::atomic<bool> IsClosed;
		std::vector<PlotInfo> Plots;
		bool Listed;
		std::string Prefix;
		int Pid;
		std::string ScanHost;
	};

	/// histograms held in memory : the buffers (file code M) and the projections (file code P)
	class MemorySource : public PlotSource {
	public:
		explicit MemorySource(const std::string& what);
		const std::vector<PlotInfo>& List() override;
		std::unique_ptr<TH1> Get(const std::string& name) override;
		std::string Describe() const override;
		bool IsLive() const override { return false; }
		/// keeps a copy of his under name, replacing one with the same name
		void Put(const std::string& name, const TH1& his);
		void Clear();
		size_t Size() const { return this->Hists.size(); }

	private:
		std::string What;
		std::vector<std::unique_ptr<TH1>> Hists;
		std::vector<PlotInfo> Plots;
		bool Dirty;
	};

	/// a copy of his that belongs to no directory
	std::unique_ptr<TH1> DetachedClone(const TH1& his, const std::string& name = "");
} // namespace Viewer

#endif
