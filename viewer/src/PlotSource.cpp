#include <ctime>
#include <algorithm>
#include <filesystem>
#include <map>
#include <regex>
#include <sstream>
#include <stdexcept>
#include <unistd.h>

#include "TClass.h"
#include "TError.h"
#include "TDirectory.h"
#include "TKey.h"
#include "TMessage.h"
#include "TNamed.h"
#include "TObjArray.h"
#include "TCollection.h"
#include "TFolder.h"
#include "TH2.h"
#include "TH3.h"
#include "THStack.h"
#include "THnBase.h"
#include "TPad.h"
#include "TBufferFile.h"
#include "TAttFill.h"
#include "TAttLine.h"
#include "TAttMarker.h"
#include "TAxis.h"
#include "RZip.h"

#include "PlotSource.hpp"

namespace Viewer {
	bool PlotInfo::Is2D() const {
		return this->nbinsy > 0 or this->classname.rfind("TH2", 0) == 0;
	}

	void PlotInfo::SetAxes(const TH1& his) {
		this->nbinsx = his.GetNbinsX();
		this->xmin = his.GetXaxis()->GetXmin();
		this->xmax = his.GetXaxis()->GetXmax();
		if (his.GetDimension() > 1) {
			this->nbinsy = his.GetNbinsY();
			this->ymin = his.GetYaxis()->GetXmin();
			this->ymax = his.GetYaxis()->GetXmax();
		} else {
			this->nbinsy = 0;
		}
		this->hasaxes = true;
	}

	bool PlotSource::Header(const std::string& name, PlotInfo& info) {
		for (const auto& p : this->List()) {
			if (p.name == name and p.hasaxes) {
				info = p;
				return true;
			}
		}
		return false;
	}

	namespace {
		/// the bins and axes of the histogram in key, from the first compressed block alone : TH1 streams its
		/// TNamed, TAtt*, fNcells and the axes before any bin content, and ROOT compresses big objects in blocks
		/// of up to 16 MB. The plain TH1x and TH2x classes only, false for anything else (Get reads those)
		bool ReadHeader(TFile& file, TKey& key, PlotInfo& info) {
			const std::string cls = key.GetClassName();
			const bool known = cls.size() == 4 and (cls.compare(0, 3, "TH1") == 0 or cls.compare(0, 3, "TH2") == 0) and std::string("CSIFDL").find(cls[3]) != std::string::npos;
			if (not known) {
				return false;
			}
			const int keylen = key.GetKeylen();
			const int nbytes = key.GetNbytes() - keylen;
			const int objlen = key.GetObjlen();
			if (nbytes <= 0 or objlen <= 0) {
				return false;
			}
			std::vector<char> raw(static_cast<size_t>(nbytes));
			file.Seek(key.GetSeekKey() + keylen);
			if (file.ReadBuffer(raw.data(), nbytes)) {
				return false;
			}
			// the buffer starts with room for the key, as TKey::ReadObj has it, the references count from there
			std::vector<char> buffer(static_cast<size_t>(keylen), 0);
			if (objlen <= nbytes) {
				buffer.insert(buffer.end(), raw.begin(), raw.end());
			} else {
				int srcsize = 0, tgtsize = 0;
				if (R__unzip_header(&srcsize, reinterpret_cast<unsigned char*>(raw.data()), &tgtsize) != 0 or srcsize > nbytes or tgtsize <= 0) {
					return false;
				}
				buffer.resize(static_cast<size_t>(keylen + tgtsize));
				int out = 0;
				R__unzip(&srcsize, reinterpret_cast<unsigned char*>(raw.data()), &tgtsize, reinterpret_cast<unsigned char*>(buffer.data() + keylen), &out);
				if (out <= 0) {
					return false;
				}
				buffer.resize(static_cast<size_t>(keylen + out));
			}
			TBufferFile b(TBuffer::kRead, static_cast<Int_t>(buffer.size()), buffer.data(), kFALSE);
			b.SetParent(&file);
			b.SetBufferOffset(keylen);
			const bool is2d = cls[2] == '2';
			UInt_t start = 0, count = 0;
			// TH1F or TH2F ..., then TH2, then TH1
			b.ReadVersion(&start, &count);
			if (is2d) {
				b.ReadVersion(&start, &count);
			}
			if (b.ReadVersion(&start, &count) < 3) {
				return false;
			}
			TNamed named;
			named.Streamer(b);
			TAttLine line;
			line.Streamer(b);
			TAttFill fill;
			fill.Streamer(b);
			TAttMarker marker;
			marker.Streamer(b);
			Int_t ncells = 0;
			b >> ncells;
			TAxis xaxis, yaxis;
			xaxis.Streamer(b);
			if (is2d) {
				yaxis.Streamer(b);
			}
			// read past what the block holds, or numbers that do not fit together : not trusted
			if (b.Length() > static_cast<Int_t>(buffer.size()) or xaxis.GetNbins() <= 0 or (is2d and yaxis.GetNbins() <= 0)) {
				return false;
			}
			const long cells = (xaxis.GetNbins() + 2L) * (is2d ? yaxis.GetNbins() + 2L : 1L);
			if (cells != ncells) {
				return false;
			}
			info.classname = cls;
			info.nbinsx = xaxis.GetNbins();
			info.xmin = xaxis.GetXmin();
			info.xmax = xaxis.GetXmax();
			info.nbinsy = is2d ? yaxis.GetNbins() : 0;
			info.ymin = yaxis.GetXmin();
			info.ymax = yaxis.GetXmax();
			info.hasaxes = true;
			return true;
		}
	} // namespace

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
		// ROOT's TTree::ChangeFile rolls the trees over into prefix_1.root, prefix_2.root ... with no gaps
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
		for (size_t ii = 0; ii < rolled.size() and rolled[ii].first == static_cast<int>(ii) + 1; ++ii) {
			files.push_back(rolled[ii].second);
		}
		return files;
	}

	FileSource::FileSource(const std::string& path, bool rollover) {
		this->FileNames = {path};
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
		this->Walk(this->Files.front().get(), "", 0);
		if (rollover) {
			auto all = FindFiles(path);
			for (size_t ii = 1; ii < all.size(); ++ii) {
				std::unique_ptr<TFile> f(TFile::Open(all[ii].c_str(), "READ"));
				if (not f or f->IsZombie()) {
					continue;
				}
				this->FileNames.push_back(all[ii]);
				this->Files.push_back(std::move(f));
				this->Walk(this->Files.back().get(), "", this->Files.size() - 1);
			}
		}
		gErrorIgnoreLevel = ignore;
		// one entry per name, read from the last file that has it (the plots go into the last rollover file)
		std::map<std::string, std::pair<PlotInfo, Recipe>> unique;
		for (size_t ii = 0; ii < this->Plots.size(); ++ii) {
			unique[this->Plots[ii].name] = {this->Plots[ii], this->Recipes[ii]};
		}
		this->Plots.clear();
		this->Recipes.clear();
		for (auto& [name, entry] : unique) {
			this->Plots.push_back(entry.first);
			this->Recipes.push_back(entry.second);
		}
	}

	namespace {
		/// the axes of an N dimensional histogram by name when they have usable names, else ax0, ax1 ...
		std::vector<std::string> AxisNames(const THnBase& hn) {
			std::vector<std::string> names;
			for (int ii = 0; ii < hn.GetNdimensions(); ++ii) {
				std::string n = hn.GetAxis(ii)->GetName();
				const bool usable = not n.empty() and n.find_first_of(" ,():/*?") == std::string::npos and std::find(names.begin(), names.end(), n) == names.end();
				names.push_back(usable ? n : "ax" + std::to_string(ii));
			}
			return names;
		}

		/// the objects inside a container, nullptr when obj holds none
		TCollection* Contents(TObject* obj) {
			if (obj->InheritsFrom(TPad::Class())) {
				return static_cast<TPad*>(obj)->GetListOfPrimitives();
			}
			if (obj->InheritsFrom(THStack::Class())) {
				return static_cast<THStack*>(obj)->GetHists();
			}
			if (obj->InheritsFrom(TFolder::Class())) {
				return static_cast<TFolder*>(obj)->GetListOfFolders();
			}
			if (obj->InheritsFrom(TCollection::Class())) {
				return static_cast<TCollection*>(obj);
			}
			return nullptr;
		}

		/// a projection of a 3D or N dimensional histogram, x is the horizontal axis
		TH1* Project(TObject* obj, int ax, int ay, const std::string& name) {
			TH1* out = nullptr;
			if (obj->InheritsFrom(TH3::Class())) {
				const char letters[] = "xyz";
				std::string option = ay < 0 ? std::string(1, letters[ax]) : std::string(1, letters[ay]) + letters[ax];
				auto* h3 = static_cast<TH3*>(obj);
				// Project3D reads every letter of its option, the result is renamed below
				out = h3->Project3D(option.c_str());
			} else if (obj->InheritsFrom(THnBase::Class())) {
				auto* hn = static_cast<THnBase*>(obj);
				out = ay < 0 ? static_cast<TH1*>(hn->Projection(ax)) : static_cast<TH1*>(hn->Projection(ay, ax));
			}
			if (out != nullptr) {
				out->SetDirectory(nullptr);
				out->SetName(name.c_str());
			}
			return out;
		}
	} // namespace

	void FileSource::AddPlot(const std::string& name, const std::string& classname, const std::string& title, int nx, int ny, const Recipe& recipe) {
		PlotInfo info;
		info.name = name;
		info.classname = classname;
		info.title = title;
		info.nbinsx = nx;
		info.nbinsy = ny;
		this->Plots.push_back(info);
		this->Recipes.push_back(recipe);
	}

	void FileSource::AddObject(TObject* obj, const std::string& name, const Recipe& recipe, int depth) {
		if (obj == nullptr or depth > 8) {
			return;
		}
		if (obj->InheritsFrom(TH3::Class())) {
			// a 3D histogram is shown by its three 1D and three 2D projections
			auto* h3 = static_cast<TH3*>(obj);
			const TAxis* axes[3] = {h3->GetXaxis(), h3->GetYaxis(), h3->GetZaxis()};
			const char letters[] = "xyz";
			for (int a = 0; a < 3; ++a) {
				Recipe r = recipe;
				r.ax = a;
				AddPlot(name + ":" + letters[a], "TH1D", std::string(h3->GetTitle()) + " (" + letters[a] + " projection)", axes[a]->GetNbins(), 0, r);
			}
			for (int a = 0; a < 3; ++a) {
				for (int b = a + 1; b < 3; ++b) {
					Recipe r = recipe;
					r.ax = a;
					r.ay = b;
					AddPlot(name + ":" + letters[b] + "_vs_" + letters[a], "TH2D", std::string(h3->GetTitle()) + " (" + letters[b] + " vs " + letters[a] + ")", axes[a]->GetNbins(), axes[b]->GetNbins(), r);
				}
			}
			return;
		}
		if (obj->InheritsFrom(THnBase::Class())) {
			auto* hn = static_cast<THnBase*>(obj);
			const auto names = AxisNames(*hn);
			const int n = hn->GetNdimensions();
			for (int a = 0; a < n; ++a) {
				Recipe r = recipe;
				r.ax = a;
				AddPlot(name + ":" + names[a], "TH1D", std::string(hn->GetTitle()) + " (" + names[a] + ")", hn->GetAxis(a)->GetNbins(), 0, r);
			}
			for (int a = 0; a < n; ++a) {
				for (int b = a + 1; b < n; ++b) {
					Recipe r = recipe;
					r.ax = a;
					r.ay = b;
					AddPlot(name + ":" + names[b] + "_vs_" + names[a], "TH2D", std::string(hn->GetTitle()) + " (" + names[b] + " vs " + names[a] + ")", hn->GetAxis(a)->GetNbins(), hn->GetAxis(b)->GetNbins(), r);
				}
			}
			return;
		}
		if (obj->InheritsFrom(TH1::Class())) {
			auto* his = static_cast<TH1*>(obj);
			AddPlot(name, his->ClassName(), his->GetTitle(), his->GetNbinsX(), his->GetDimension() > 1 ? his->GetNbinsY() : 0, recipe);
			return;
		}
		if (TCollection* items = Contents(obj)) {
			std::vector<std::string> seen;
			TIter next(items);
			while (TObject* item = next()) {
				const std::string inner = item->GetName();
				// a plot drawn twice in a canvas is listed once
				if (inner.empty() or std::find(seen.begin(), seen.end(), inner) != seen.end()) {
					continue;
				}
				seen.push_back(inner);
				Recipe r = recipe;
				r.inner.push_back(inner);
				this->AddObject(item, name + "/" + inner, r, depth + 1);
			}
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
			} else if (cls->InheritsFrom(TH1::Class()) and not cls->InheritsFrom(TH3::Class())) {
				// 1D and 2D plots are read when shown, the number of bins is known then
				PlotInfo info;
				info.name = full;
				info.classname = key->GetClassName();
				info.title = key->GetTitle();
				info.nbinsx = 0;
				info.nbinsy = cls->InheritsFrom(TH2::Class()) ? -1 : 0;
				Recipe r;
				r.file = fileidx;
				r.key = full;
				r.tkey = key;
				this->Plots.push_back(info);
				this->Recipes.push_back(r);
			} else if (cls->InheritsFrom(TH3::Class()) or cls->InheritsFrom(THnBase::Class()) or cls->InheritsFrom(TPad::Class()) or cls->InheritsFrom(TCollection::Class()) or cls->InheritsFrom(TFolder::Class()) or cls->InheritsFrom(THStack::Class())) {
				// the plots inside are found by reading the object
				std::unique_ptr<TObject> obj(key->ReadObj());
				if (obj and obj->InheritsFrom(TH1::Class())) {
					static_cast<TH1*>(obj.get())->SetDirectory(nullptr);
				}
				Recipe r;
				r.file = fileidx;
				r.key = full;
				const size_t before = this->Plots.size();
				this->AddObject(obj.get(), full, r, 0);
				if (this->Plots.size() == before) {
					this->Others.push_back({key->GetClassName(), full});
				}
			} else {
				this->Others.push_back({key->GetClassName(), full});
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
			const Recipe& r = this->Recipes[ii];
			std::unique_ptr<TObject> top(this->Files[r.file]->Get<TObject>(r.key.c_str()));
			if (not top) {
				return nullptr;
			}
			if (top->InheritsFrom(TH1::Class())) {
				static_cast<TH1*>(top.get())->SetDirectory(nullptr);
			}
			// down to the object inside a canvas, list, folder or stack, owned by top
			TObject* obj = top.get();
			for (const auto& inner : r.inner) {
				TCollection* items = Contents(obj);
				obj = items ? items->FindObject(inner.c_str()) : nullptr;
				if (obj == nullptr) {
					return nullptr;
				}
			}
			std::unique_ptr<TH1> his;
			if (r.ax >= 0) {
				his.reset(Project(obj, r.ax, r.ay, name));
			} else if (obj == top.get()) {
				his.reset(static_cast<TH1*>(top.release()));
			} else if (obj->InheritsFrom(TH1::Class())) {
				his = DetachedClone(*static_cast<TH1*>(obj), name);
			}
			if (not his) {
				return nullptr;
			}
			// the number of bins is only known once read (or its header)
			this->Plots[ii].SetAxes(*his);
			return his;
		}
		return nullptr;
	}

	bool FileSource::Header(const std::string& name, PlotInfo& info) {
		for (size_t ii = 0; ii < this->Plots.size(); ++ii) {
			if (this->Plots[ii].name != name) {
				continue;
			}
			PlotInfo& p = this->Plots[ii];
			const Recipe& r = this->Recipes[ii];
			if (not p.hasaxes and r.tkey != nullptr) {
				PlotInfo read = p;
				if (ReadHeader(*this->Files[r.file], *r.tkey, read)) {
					p = read;
				}
			}
			if (p.hasaxes) {
				info = p;
				return true;
			}
			return false;
		}
		return false;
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
				// newer scans send the axis ranges on a line of their own before the title
				const std::string tag = "@axes ";
				if (info.title.compare(0, tag.size(), tag) == 0) {
					const auto end = info.title.find('\n');
					std::istringstream axes(info.title.substr(tag.size(), end == std::string::npos ? std::string::npos : end - tag.size()));
					if (axes >> info.xmin >> info.xmax >> info.ymin >> info.ymax) {
						info.hasaxes = true;
					}
					info.title = end == std::string::npos ? std::string() : info.title.substr(end + 1);
				}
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

	SnapshotSource::SnapshotSource() :
		Code(' '),
		ByteCount(0) {
	}

	size_t SnapshotSource::BytesOf(const std::string& classname, long long cells) {
		// TH1C TH1S TH1I TH1F TH1D ... the last letter is the type of a bin
		const char last = classname.empty() ? 'D' : classname.back();
		const size_t each = last == 'C' ? 1 : last == 'S' ? 2 : (last == 'I' or last == 'F') ? 4 : 8;
		return static_cast<size_t>(std::max(0LL, cells)) * each;
	}

	void SnapshotSource::Take(char code, std::shared_ptr<PlotSource> base, std::vector<std::unique_ptr<TH1>> copies, std::chrono::system_clock::time_point when) {
		std::map<std::string, std::shared_ptr<const TH1>> held;
		std::vector<PlotInfo> plots;
		size_t bytes = 0;
		for (auto& h : copies) {
			if (not h) {
				continue;
			}
			PlotInfo info;
			info.name = h->GetName();
			info.classname = h->ClassName();
			info.title = h->GetTitle();
			info.nbinsx = h->GetNbinsX();
			info.nbinsy = h->GetDimension() > 1 ? h->GetNbinsY() : 0;
			info.SetAxes(*h);
			plots.push_back(info);
			bytes += BytesOf(h->ClassName(), h->GetNcells()) + static_cast<size_t>(h->GetSumw2N()) * sizeof(double);
			held[info.name] = std::shared_ptr<const TH1>(std::move(h));
		}
		std::sort(plots.begin(), plots.end(), [](const PlotInfo& a, const PlotInfo& b) { return a.name < b.name; });
		std::lock_guard<std::mutex> guard(this->Lock);
		this->Code = code;
		this->Base = std::move(base);
		this->Copies = std::move(held);
		this->Plots = std::move(plots);
		this->Moment = when;
		this->ByteCount = bytes;
	}

	void SnapshotSource::SetBase(std::shared_ptr<PlotSource> base) {
		std::lock_guard<std::mutex> guard(this->Lock);
		this->Base = std::move(base);
	}

	std::shared_ptr<PlotSource> SnapshotSource::GetBase() const {
		std::lock_guard<std::mutex> guard(this->Lock);
		return this->Base;
	}

	void SnapshotSource::Clear() {
		std::lock_guard<std::mutex> guard(this->Lock);
		this->Code = ' ';
		this->Base.reset();
		this->Copies.clear();
		this->Plots.clear();
		this->ByteCount = 0;
	}

	bool SnapshotSource::Empty() const {
		std::lock_guard<std::mutex> guard(this->Lock);
		return this->Copies.empty();
	}

	char SnapshotSource::BaseCode() const {
		std::lock_guard<std::mutex> guard(this->Lock);
		return this->Code;
	}

	std::chrono::system_clock::time_point SnapshotSource::When() const {
		std::lock_guard<std::mutex> guard(this->Lock);
		return this->Moment;
	}

	size_t SnapshotSource::Bytes() const {
		std::lock_guard<std::mutex> guard(this->Lock);
		return this->ByteCount;
	}

	std::vector<std::string> SnapshotSource::Names() const {
		std::lock_guard<std::mutex> guard(this->Lock);
		std::vector<std::string> names;
		for (const auto& p : this->Plots) {
			names.push_back(p.name);
		}
		return names;
	}

	std::string SnapshotSource::WhenText() const {
		const std::time_t t = std::chrono::system_clock::to_time_t(this->When());
		std::tm local{};
		localtime_r(&t, &local);
		char text[16];
		std::strftime(text, sizeof(text), "%H:%M:%S", &local);
		return text;
	}

	const std::vector<PlotInfo>& SnapshotSource::List() {
		return this->Plots;
	}

	std::unique_ptr<TH1> SnapshotSource::Get(const std::string& name) {
		std::shared_ptr<PlotSource> base;
		std::shared_ptr<const TH1> copy;
		{
			std::lock_guard<std::mutex> guard(this->Lock);
			base = this->Base;
			auto it = this->Copies.find(name);
			if (it != this->Copies.end()) {
				copy = it->second;
			}
		}
		if (not base or not copy) {
			return nullptr;
		}
		auto now = base->Get(name);
		if (not now or now->GetDimension() != copy->GetDimension() or now->GetNcells() != copy->GetNcells()) {
			return nullptr;
		}
		auto out = DetachedClone(*now, name);
		out->Add(copy.get(), -1.0);
		out->SetEntries(std::max(0.0, now->GetEntries() - copy->GetEntries()));
		return out;
	}

	std::string SnapshotSource::Describe() const {
		std::lock_guard<std::mutex> guard(this->Lock);
		if (this->Copies.empty()) {
			return "snapshot : none (SNAP takes one)";
		}
		const std::time_t t = std::chrono::system_clock::to_time_t(this->Moment);
		std::tm local{};
		localtime_r(&t, &local);
		char text[16];
		std::strftime(text, sizeof(text), "%H:%M:%S", &local);
		return "snapshot of " + std::string(1, this->Code) + " at " + text;
	}

	bool SnapshotSource::IsLive() const {
		std::lock_guard<std::mutex> guard(this->Lock);
		return this->Base and this->Base->IsLive();
	}
} // namespace Viewer
