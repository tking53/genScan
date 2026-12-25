#include <algorithm>
#include <filesystem>
#include <map>
#include <regex>
#include <stdexcept>
#include <unistd.h>

#include "TClass.h"
#include "TError.h"
#include "TDirectory.h"
#include "TKey.h"
#include "TMessage.h"
#include "TNamed.h"
#include "TObjArray.h"
#include "TH2.h"

#include "PlotSource.hpp"

namespace Viewer {
	bool PlotInfo::Is2D() const {
		return this->nbinsy > 0 or this->classname.rfind("TH2", 0) == 0;
	}

	int PlotSource::FindID(const std::string& name) {
		const auto& plots = this->List();
		for (size_t ii = 0; ii < plots.size(); ++ii) {
			if (plots[ii].name == name) {
				return static_cast<int>(ii) + 1;
			}
		}
		return 0;
	}

	std::unique_ptr<TH1> DetachedClone(const TH1& his, const std::string& name) {
		auto* copy = static_cast<TH1*>(his.Clone(name.empty() ? his.GetName() : name.c_str()));
		copy->SetDirectory(nullptr);
		return std::unique_ptr<TH1>(copy);
	}

	//------------------------------------------------------------------ FileSource

	std::vector<std::string> FileSource::FindFiles(const std::string& path) {
		std::vector<std::string> files = {path};
		std::filesystem::path p(path);
		if (p.extension() != ".root") {
			return files;
		}
		std::filesystem::path dir = p.has_parent_path() ? p.parent_path() : std::filesystem::path(".");
		std::string stem = p.stem().string();
		// the trees roll over into prefix_1.root, prefix_2.root ..., see RootFileManager
		std::vector<std::pair<int, std::string>> rolled;
		std::error_code ec;
		for (const auto& entry : std::filesystem::directory_iterator(dir, ec)) {
			const std::string name = entry.path().filename().string();
			if (name.size() <= stem.size() + 6 or name.compare(0, stem.size() + 1, stem + "_") != 0 or entry.path().extension() != ".root") {
				continue;
			}
			std::string middle = name.substr(stem.size() + 1, name.size() - stem.size() - 6);
			if (not middle.empty() and std::all_of(middle.begin(), middle.end(), ::isdigit)) {
				rolled.emplace_back(std::stoi(middle), entry.path().string());
			}
		}
		std::sort(rolled.begin(), rolled.end());
		for (const auto& r : rolled) {
			files.push_back(r.second);
		}
		return files;
	}

	FileSource::FileSource(const std::string& path) {
		this->FileNames = FindFiles(path);
		// the tree classes of the processors have no dictionary here, ROOT's warnings about them say nothing about the plots
		const int ignore = gErrorIgnoreLevel;
		gErrorIgnoreLevel = std::max(ignore, static_cast<int>(kError));
		for (size_t ii = 0; ii < this->FileNames.size(); ++ii) {
			std::unique_ptr<TFile> f(TFile::Open(this->FileNames[ii].c_str(), "READ"));
			if (not f or f->IsZombie()) {
				if (ii == 0) {
					gErrorIgnoreLevel = ignore;
					throw std::runtime_error("unable to open " + this->FileNames[ii]);
				}
				continue;
			}
			this->Files.push_back(std::move(f));
		}
		gErrorIgnoreLevel = ignore;
		for (size_t ii = 0; ii < this->Files.size(); ++ii) {
			this->Walk(this->Files[ii].get(), "", ii);
		}
		// one entry per name, read from the last file that has it (the plots go into the last rollover file)
		std::map<std::string, std::pair<PlotInfo, size_t>> unique;
		for (size_t ii = 0; ii < this->Plots.size(); ++ii) {
			unique[this->Plots[ii].name] = {this->Plots[ii], this->PlotFile[ii]};
		}
		this->Plots.clear();
		this->PlotFile.clear();
		for (auto& [name, entry] : unique) {
			this->Plots.push_back(entry.first);
			this->PlotFile.push_back(entry.second);
		}
	}

	void FileSource::Walk(TDirectory* dir, const std::string& path, size_t fileidx) {
		std::vector<std::string> seen;
		TIter next(dir->GetListOfKeys());
		while (auto* key = static_cast<TKey*>(next())) {
			std::string name = key->GetName();
			// the keys of the highest cycle come first
			if (std::find(seen.begin(), seen.end(), name) != seen.end()) {
				continue;
			}
			seen.push_back(name);
			TClass* cls = TClass::GetClass(key->GetClassName());
			if (cls == nullptr) {
				continue;
			}
			std::string full = path.empty() ? name : path + "/" + name;
			if (cls->InheritsFrom(TDirectory::Class())) {
				auto* sub = dir->GetDirectory(name.c_str());
				if (sub != nullptr) {
					this->Walk(sub, full, fileidx);
				}
			} else if (cls->InheritsFrom(TH1::Class()) and not cls->InheritsFrom("TH3")) {
				PlotInfo info;
				info.name = full;
				info.classname = key->GetClassName();
				info.title = key->GetTitle();
				info.nbinsx = 0;
				info.nbinsy = cls->InheritsFrom(TH2::Class()) ? -1 : 0;
				this->Plots.push_back(info);
				this->PlotFile.push_back(fileidx);
			}
		}
	}

	const std::vector<PlotInfo>& FileSource::List() {
		return this->Plots;
	}

	std::unique_ptr<TH1> FileSource::Get(const std::string& name) {
		for (size_t ii = 0; ii < this->Plots.size(); ++ii) {
			if (this->Plots[ii].name != name) {
				continue;
			}
			auto* his = this->Files[this->PlotFile[ii]]->Get<TH1>(name.c_str());
			if (his == nullptr) {
				return nullptr;
			}
			his->SetDirectory(nullptr);
			// the number of bins is only known once read
			this->Plots[ii].nbinsx = his->GetNbinsX();
			this->Plots[ii].nbinsy = his->GetDimension() > 1 ? his->GetNbinsY() : 0;
			return std::unique_ptr<TH1>(his);
		}
		return nullptr;
	}

	std::string FileSource::Describe() const {
		std::string desc = this->FileNames.front();
		if (this->Files.size() > 1) {
			desc += " (+" + std::to_string(this->Files.size() - 1) + " rollover files)";
		}
		return desc;
	}

	//------------------------------------------------------------------ LiveSource

	LiveSource::LiveSource(const std::string& host, int port) :
		Host(host),
		Port(port),
		IsClosed(false),
		Listed(false),
		Pid(-1) {
		this->Socket = std::make_unique<TSocket>(host.c_str(), port);
		if (not this->Socket->IsValid()) {
			throw std::runtime_error("unable to connect to " + host + ":" + std::to_string(port) + ", is GenScanor running with --port " + std::to_string(port) + " ?");
		}
		auto info = this->Request("__GENVIEWER_INFO__");
		if (info and info->InheritsFrom(TNamed::Class()) and std::string(info->GetName()) == "__GENVIEWER_INFO__") {
			std::string desc = info->GetTitle();
			auto first = desc.find('\n');
			auto second = desc.find('\n', first + 1);
			if (first != std::string::npos and second != std::string::npos) {
				this->Prefix = desc.substr(0, first);
				this->Pid = std::stoi(desc.substr(first + 1, second - first - 1));
				this->ScanHost = desc.substr(second + 1);
			}
		}
	}

	LiveSource::~LiveSource() {
		std::lock_guard<std::mutex> lock(this->SocketMutex);
		if (this->Socket and this->Socket->IsValid()) {
			this->Socket->Close();
		}
	}

	std::unique_ptr<TObject> LiveSource::Request(const std::string& request) {
		std::lock_guard<std::mutex> lock(this->SocketMutex);
		if (this->IsClosed.load() or not this->Socket->IsValid()) {
			this->IsClosed.store(true);
			return nullptr;
		}
		if (this->Socket->Send(request.c_str()) <= 0) {
			this->IsClosed.store(true);
			return nullptr;
		}
		TMessage* mess = nullptr;
		if (this->Socket->Recv(mess) <= 0 or mess == nullptr) {
			this->IsClosed.store(true);
			delete mess;
			return nullptr;
		}
		std::unique_ptr<TMessage> owned(mess);
		if (owned->What() != kMESS_OBJECT or owned->GetClass() == nullptr) {
			// an old GenScanor answers requests it does not know with an empty message
			return nullptr;
		}
		return std::unique_ptr<TObject>(static_cast<TObject*>(owned->ReadObject(owned->GetClass())));
	}

	bool LiveSource::Ping() {
		if (this->IsClosed.load()) {
			return false;
		}
		{
			std::unique_lock<std::mutex> lock(this->SocketMutex, std::try_to_lock);
			if (not lock.owns_lock()) {
				// a plot is on its way, so the connection is in use
				return true;
			}
		}
		this->Request("__GENVIEWER_INFO__");
		return not this->IsClosed.load();
	}

	void LiveSource::Reload() {
		auto list = this->Request("__GENVIEWER_LIST__");
		if (not list or not list->InheritsFrom(TObjArray::Class())) {
			return;
		}
		std::vector<PlotInfo> plots;
		auto* arr = static_cast<TObjArray*>(list.get());
		arr->SetOwner(true);
		for (int ii = 0; ii <= arr->GetLast(); ++ii) {
			auto* named = static_cast<TNamed*>(arr->At(ii));
			if (named == nullptr) {
				continue;
			}
			PlotInfo info;
			info.name = named->GetName();
			std::string desc = named->GetTitle();
			std::vector<std::string> parts;
			size_t start = 0;
			for (int jj = 0; jj < 3; ++jj) {
				auto end = desc.find('\n', start);
				if (end == std::string::npos) {
					break;
				}
				parts.push_back(desc.substr(start, end - start));
				start = end + 1;
			}
			if (parts.size() == 3) {
				info.classname = parts[0];
				info.nbinsx = std::stoi(parts[1]);
				info.nbinsy = std::stoi(parts[2]);
				info.title = desc.substr(start);
			}
			plots.push_back(info);
		}
		std::sort(plots.begin(), plots.end(), [](const PlotInfo& a, const PlotInfo& b) { return a.name < b.name; });
		this->Plots = plots;
		this->Listed = true;
	}

	const std::vector<PlotInfo>& LiveSource::List() {
		if (not this->Listed and not this->Closed()) {
			this->Reload();
		}
		return this->Plots;
	}

	std::unique_ptr<TH1> LiveSource::Get(const std::string& name) {
		auto obj = this->Request(name);
		if (not obj or not obj->InheritsFrom(TH1::Class())) {
			return nullptr;
		}
		auto* his = static_cast<TH1*>(obj.release());
		his->SetDirectory(nullptr);
		return std::unique_ptr<TH1>(his);
	}

	std::string LiveSource::Describe() const {
		std::string desc = "live " + this->Host + ":" + std::to_string(this->Port);
		if (not this->Prefix.empty()) {
			desc += " (scan writing " + this->Prefix + ".root)";
		}
		if (this->Closed()) {
			desc += " closed";
		}
		return desc;
	}

	bool LiveSource::SameHost() const {
		if (this->ScanHost.empty()) {
			return false;
		}
		char host[256] = {0};
		gethostname(host, sizeof(host) - 1);
		return this->ScanHost == host;
	}

	//------------------------------------------------------------------ MemorySource

	MemorySource::MemorySource(const std::string& what) :
		What(what),
		Dirty(true) {
	}

	void MemorySource::Put(const std::string& name, const TH1& his) {
		auto copy = DetachedClone(his, name);
		for (auto& h : this->Hists) {
			if (name == h->GetName()) {
				h = std::move(copy);
				this->Dirty = true;
				return;
			}
		}
		this->Hists.push_back(std::move(copy));
		this->Dirty = true;
	}

	void MemorySource::Clear() {
		this->Hists.clear();
		this->Dirty = true;
	}

	const std::vector<PlotInfo>& MemorySource::List() {
		if (this->Dirty) {
			this->Plots.clear();
			for (const auto& h : this->Hists) {
				PlotInfo info;
				info.name = h->GetName();
				info.classname = h->ClassName();
				info.title = h->GetTitle();
				info.nbinsx = h->GetNbinsX();
				info.nbinsy = h->GetDimension() > 1 ? h->GetNbinsY() : 0;
				this->Plots.push_back(info);
			}
			this->Dirty = false;
		}
		return this->Plots;
	}

	std::unique_ptr<TH1> MemorySource::Get(const std::string& name) {
		for (const auto& h : this->Hists) {
			if (name == h->GetName()) {
				return DetachedClone(*h);
			}
		}
		return nullptr;
	}

	std::string MemorySource::Describe() const {
		return this->What + " (" + std::to_string(this->Hists.size()) + " histograms in memory)";
	}
} // namespace Viewer
