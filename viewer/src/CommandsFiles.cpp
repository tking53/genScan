#include <algorithm>
#include <cerrno>
#include <csignal>
#include <filesystem>
#include <iomanip>
#include <map>
#include <sstream>
#include <unordered_set>
#include <stdexcept>

#include "TKey.h"
#include "TROOT.h"

#include "Render.hpp"
#include "Session.hpp"

namespace Viewer {
	namespace {
		/// host:port, :port or a bare port number
		bool LiveAddress(const std::string& what, std::string& host, int& port) {
			if (std::filesystem::exists(what)) {
				return false;
			}
			auto colon = what.rfind(':');
			std::string h = colon == std::string::npos ? std::string("localhost") : what.substr(0, colon);
			std::string p = colon == std::string::npos ? what : what.substr(colon + 1);
			if (p.empty() or not std::all_of(p.begin(), p.end(), ::isdigit)) {
				return false;
			}
			host = h.empty() ? std::string("localhost") : h;
			port = std::stoi(p);
			return true;
		}

		bool Alive(int pid) {
			if (pid <= 0) {
				return false;
			}
			return ::kill(pid, 0) == 0 or errno == EPERM;
		}
	} // namespace

	bool Session::FileCommand(const CommandLine& cmd) {
		const std::string& v = cmd.verb;
		static const std::map<std::string, char> opens = {{"IN", 'N'}, {"QF", 'Q'}, {"RF", 'R'}, {"SF", 'S'}};
		if (auto it = opens.find(v); it != opens.end()) {
			if (cmd.rest.empty()) {
				throw std::runtime_error(v + " needs a file.root or a live scan host:port");
			}
			// IN file.root ROLL : the tree rollover files too, never by itself since _1, _2 ... also name test scans
			std::string what = cmd.rest;
			bool rollover = false;
			const auto blank = what.find_last_of(" \t");
			if (blank != std::string::npos and ToUpper(what.substr(blank + 1)) == "ROLL") {
				rollover = true;
				what = what.substr(0, what.find_last_not_of(" \t", blank) + 1);
			}
			this->Open(it->second, this->Syms.Substitute(what), rollover);
		} else if (v == "OU") {
			if (cmd.rest.empty()) {
				throw std::runtime_error("OU needs a file.root");
			}
			this->OpenOutput(this->Syms.Substitute(cmd.rest));
		} else if (v == "CLO") {
			std::string what = cmd.Upper(0);
			if (what == "BAN") {
				this->BananaPrefix.clear();
				this->Out("the BAN file is closed");
			} else if (what == "O") {
				if (this->OutputFile) {
					this->OutputFile->Close();
					this->OutputFile.reset();
				}
				this->OutputPath.clear();
			} else if (what.size() == 1 and std::string("NQRS").find(what[0]) != std::string::npos) {
				this->Sources.erase(what[0]);
				this->Opened.erase(what[0]);
				this->Ending.erase(std::remove_if(this->Ending.begin(), this->Ending.end(), [&](const ScanEnd& e) { return e.code == what[0]; }), this->Ending.end());
			} else if (what == "P") {
				this->Projections->Clear();
			} else if (what == "T") {
				this->Snapshot->Clear();
				this->Out("the snapshot is dropped");
			} else {
				throw std::runtime_error("CLO needs N, O, P, Q, R, S, T or BAN");
			}
		} else if (v == "DFIL") {
			for (char code : std::string("NOPQRSMT")) {
				std::string desc;
				if (code == 'O') {
					desc = this->OutputPath.empty() ? std::string() : this->OutputPath + " (output)";
				} else if (auto src = this->GetSource(code); src) {
					desc = src->Describe();
				}
				if (not desc.empty()) {
					this->Out(std::string(1, code) + " : " + desc);
				}
			}
			if (not this->BananaPrefix.empty()) {
				this->Out("BAN : " + this->BananaPrefix + "_B<ID>.Cut.cxx");
			}
		} else if (v == "DIR" or v == "LDIR" or v == "DDIR" or v == "DSUM") {
			char code = 'N';
			std::string kf = cmd.Upper(0);
			if (kf == "BAN") {
				std::string text = "bananas in memory :";
				for (const auto& [id, b] : this->Bananas) {
					text += " " + std::to_string(id);
				}
				this->Out(text);
				return true;
			}
			// DIR [KF] [PATTERN ...] : a one letter file code first, then names or globs (MTAS_33[0-4]0, Raw_*)
			size_t first = 0;
			if (kf.size() == 1 and std::string("NOPQRSMT").find(kf[0]) != std::string::npos) {
				code = kf[0];
				first = 1;
			}
			std::vector<std::string> patterns(cmd.args.begin() + static_cast<long>(std::min(first, cmd.args.size())), cmd.args.end());
			this->Directory(code, v == "DDIR", v == "DSUM", v == "LDIR", patterns);
		} else if (v == "LIVE") {
			std::string arg = cmd.Upper(0);
			if (arg == "OFF" or arg == "0") {
				this->LiveSeconds = 0.0;
				this->Out("LIVE is off");
			} else {
				double s = 2.0;
				if (not arg.empty() and not this->Syms.Number(cmd.args[0], s)) {
					throw std::runtime_error("LIVE N needs seconds, or LIVE OFF");
				}
				this->LiveSeconds = std::max(0.2, s);
				this->LastLive = std::chrono::steady_clock::now();
				this->Out("the live plots on the screen are read again every " + FormatValue(this->LiveSeconds) + " s");
			}
		} else if (v == "U") {
			this->Refresh(true);
		} else if (v == "PRINT") {
			if (cmd.rest.empty()) {
				throw std::runtime_error("PRINT needs a file name, file.pdf or file.png");
			}
			std::string path = this->Syms.Substitute(cmd.rest);
			// PRINT WIN [N] file : only the active window, or window N
			if (cmd.Upper(0) == "WIN") {
				std::string rest = path.substr(path.find_first_of(" ,") == std::string::npos ? path.size() : path.find_first_of(" ,"));
				rest = rest.substr(std::min(rest.size(), rest.find_first_not_of(" ,")));
				size_t ii = this->ActiveWindow;
				double n = 0.0;
				const size_t gap = rest.find_first_of(" ,");
				if (gap != std::string::npos and this->Syms.Number(rest.substr(0, gap), n)) {
					if (n < 1.0 or n > static_cast<double>(this->Windows.size()) or n != std::floor(n)) {
						throw std::runtime_error("there is no window " + rest.substr(0, gap) + ", FIG " + std::to_string(this->Fig) + " has " + std::to_string(this->Windows.size()));
					}
					ii = static_cast<size_t>(n) - 1;
					rest = rest.substr(gap);
					rest = rest.substr(std::min(rest.size(), rest.find_first_not_of(" ,")));
				}
				if (rest.empty()) {
					throw std::runtime_error("PRINT WIN [N] file.png : only the active window (or window N) to the file");
				}
				this->Flush();
				if (not this->Draw->PrintWindow(ii, this->Windows[ii], this->Settings, this->Bananas, this->Fit, rest)) {
					throw std::runtime_error("window " + std::to_string(ii + 1) + " shows nothing to print");
				}
				// the drawing for the file used the window's place in the renderer, the screen gets it back
				this->ShowWindow(ii, true);
				this->Out("wrote window " + std::to_string(ii + 1) + " to " + rest);
				return true;
			}
			this->Flush();
			this->Draw->Print(path);
			this->Out("wrote " + path);
		} else {
			return false;
		}
		return true;
	}

	void Session::Open(char code, const std::string& what, bool rollover) {
		std::string host;
		int port = 0;
		std::shared_ptr<PlotSource> src;
		this->Ending.erase(std::remove_if(this->Ending.begin(), this->Ending.end(), [&](const ScanEnd& e) { return e.code == code; }), this->Ending.end());
		if (LiveAddress(what, host, port)) {
			if (rollover) {
				throw std::runtime_error("ROLL is for files, a live scan is read whole");
			}
			auto live = std::make_shared<LiveSource>(host, port);
			live->Reload();
			src = live;
			std::string text = std::string(1, code) + " : connected to the scan on " + host + ":" + std::to_string(port) + ", " + std::to_string(live->List().size()) + " plots";
			if (not live->GetPrefix().empty()) {
				text += ", it writes " + live->GetPrefix() + ".root (pid " + std::to_string(live->GetPid()) + " on " + live->GetScanHost() + ")";
			} else {
				text += ", this GenScanor does not say where it writes, so GenViewer can not open its file when it ends";
			}
			if (live->List().empty()) {
				text += "\nthis GenScanor does not list its plots (it is older than GenViewer), plots can still be shown by name";
			}
			this->Out(text);
		} else {
			auto f = std::make_shared<FileSource>(what, rollover);
			src = f;
			std::string text = std::string(1, code) + " : " + f->Describe() + ", " + std::to_string(f->List().size()) + " plots";
			// a file with no histograms : say what it does hold
			const auto& others = f->GetOthers();
			if (f->List().empty() and not others.empty()) {
				text += "\nthere are no histograms in it, it holds";
				for (size_t ii = 0; ii < others.size() and ii < 12; ++ii) {
					text += (ii == 0 ? " " : ", ") + others[ii].first + " " + others[ii].second;
				}
				if (others.size() > 12) {
					text += " and " + std::to_string(others.size() - 12) + " more";
				}
				text += "\n(trees and ntuples are not plots, ROOT draws them)";
			}
			this->Out(text);
		}
		this->Sources[code] = src;
		this->Opened[code] = std::string(code == 'N' ? "IN" : code == 'Q' ? "QF" : code == 'R' ? "RF" : "SF") + " " + what + (rollover ? " ROLL" : "");
		// the copies were of the plots of the source this code had, they say nothing of another
		if (not this->Snapshot->Empty() and this->Snapshot->BaseCode() == code) {
			this->Snapshot->Clear();
			this->Out("the snapshot (T) was of the plots of " + std::string(1, code) + " before, it is dropped");
		}
	}

	void Session::OpenOutput(const std::string& path) {
		if (this->OutputFile) {
			this->OutputFile->Close();
		}
		this->OutputFile.reset(TFile::Open(path.c_str(), "UPDATE"));
		gROOT->cd();
		if (not this->OutputFile or this->OutputFile->IsZombie()) {
			this->OutputFile.reset();
			this->OutputPath.clear();
			throw std::runtime_error("unable to open " + path + " for output");
		}
		this->OutputPath = path;
		this->Out("O : " + path + " for output (O1, O2, projections)");
	}

	void Session::WriteOutput(const TH1& his, const std::string& name) {
		if (not this->OutputFile) {
			throw std::runtime_error("open an output file first, OU file.root");
		}
		this->OutputFile->cd();
		auto copy = DetachedClone(his, name);
		copy->Write(name.c_str(), TObject::kOverwrite);
		// the keys, the streamer info and the header on disk, so the file can be read while GenViewer has it open
		this->OutputFile->SaveSelf(kTRUE);
		this->OutputFile->WriteStreamerInfo();
		this->OutputFile->WriteHeader();
		this->OutputFile->Flush();
		gROOT->cd();
		this->Out("wrote " + name + " to " + this->OutputPath);
	}

	std::vector<std::string> Session::NamesOf(char code) {
		std::vector<std::string> names;
		if (code == 'O') {
			if (this->OutputFile) {
				TIter next(this->OutputFile->GetListOfKeys());
				while (auto* key = static_cast<TKey*>(next())) {
					if (std::find(names.begin(), names.end(), key->GetName()) == names.end()) {
						names.push_back(key->GetName());
					}
				}
				std::sort(names.begin(), names.end());
			}
			return names;
		}
		auto src = this->GetSource(code);
		if (src) {
			for (const auto& p : src->List()) {
				names.push_back(p.name);
			}
		}
		return names;
	}

	std::vector<Session::PlotId> Session::IdsOf(char code) {
		std::vector<std::string> names = this->NamesOf(code);
		std::sort(names.begin(), names.end());
		names.erase(std::unique(names.begin(), names.end()), names.end());
		// the names in order take their hash, a name whose hash is taken takes the next free number ;
		// so a number only moves when a new plot shares its hash and sorts before it
		std::vector<PlotId> ids;
		ids.reserve(names.size());
		std::unordered_set<int> taken;
		for (const auto& n : names) {
			int id = NameHash(n);
			bool moved = false;
			while (taken.count(id) > 0) {
				id = (id + 1) % IdCount;
				moved = true;
			}
			taken.insert(id);
			ids.push_back({id, n, moved});
		}
		return ids;
	}

	int Session::IdOf(char code, const std::string& name) {
		try {
			for (const auto& p : this->IdsOf(code)) {
				if (p.name == name) {
					return p.id;
				}
			}
		} catch (const std::exception&) {
		}
		return -1;
	}

	void Session::Directory(char code, bool detail, bool sums, bool log, const std::vector<std::string>& patterns) {
		std::ostringstream out;
		// the plots listed : all, or those matching one of the patterns ; their ID numbers stay those of the whole list
		auto wanted = [&](const std::string& name) {
			if (patterns.empty()) {
				return true;
			}
			for (const auto& p : patterns) {
				if (HasGlob(p) ? GlobMatch(p, name, true) : ToUpper(p) == ToUpper(name)) {
					return true;
				}
			}
			return false;
		};
		std::string joined;
		for (const auto& p : patterns) {
			joined += (joined.empty() ? "" : " ") + p;
		}
		size_t shown = 0;
		// the ID with its leading zeros, a * when its hash was taken by another name
		auto idtext = [](const PlotId& p) {
			return " " + FormatId(p.id) + (p.moved ? "*" : " ");
		};
		if (code == 'O') {
			for (const auto& p : this->IdsOf('O')) {
				if (wanted(p.name)) {
					out << idtext(p) << "  " << p.name << "\n";
					++shown;
				}
			}
		} else {
			auto src = this->GetSource(code);
			if (not src) {
				throw std::runtime_error(std::string("file ") + code + " is not open");
			}
			const auto& plots = src->List();
			out << std::string(1, code) << " : " << src->Describe() << ", " << plots.size() << " plots";
			size_t matching = 0;
			for (const auto& p : plots) {
				matching += wanted(p.name) ? 1 : 0;
			}
			if (not patterns.empty()) {
				out << ", " << matching << " match " << joined;
			}
			out << "\n";
			std::map<std::string, PlotId> ids;
			for (const auto& p : this->IdsOf(code)) {
				ids.emplace(p.name, p);
			}
			for (size_t ii = 0; ii < plots.size(); ++ii) {
				const auto& p = plots[ii];
				if (not wanted(p.name)) {
					continue;
				}
				++shown;
				out << idtext(ids.at(p.name)) << "  " << std::left << std::setw(36) << p.name << std::right;
				PlotInfo head;
				if (detail and not sums and src->Header(p.name, head)) {
					// the bins and axes without reading the contents
					out << "  " << head.classname << " " << head.nbinsx;
					if (head.nbinsy > 0) {
						out << " x " << head.nbinsy;
					}
					out << "  [" << head.xmin << ", " << head.xmax << "]";
					if (head.nbinsy > 0) {
						out << " [" << head.ymin << ", " << head.ymax << "]";
					}
				} else if (detail or sums) {
					auto his = src->Get(p.name);
					if (his) {
						if (detail) {
							out << "  " << his->ClassName() << " " << his->GetNbinsX();
							if (his->GetDimension() > 1) {
								out << " x " << his->GetNbinsY();
							}
							out << "  [" << his->GetXaxis()->GetXmin() << ", " << his->GetXaxis()->GetXmax() << "]";
							if (his->GetDimension() > 1) {
								out << " [" << his->GetYaxis()->GetXmin() << ", " << his->GetYaxis()->GetXmax() << "]";
							}
						}
						if (sums) {
							out << "  sum " << FormatValue(his->Integral(), 12) << " | " << FlowText(*his);
						}
					}
				} else {
					out << "  " << p.classname;
					if (p.nbinsx > 0) {
						out << " " << p.nbinsx;
						if (p.nbinsy > 0) {
							out << " x " << p.nbinsy;
						}
					}
				}
				if (not sums) {
					out << "  " << p.title;
				}
				out << "\n";
			}
		}
		if (not patterns.empty() and shown == 0) {
			throw std::runtime_error("no plot in " + std::string(1, code) + " matches " + joined);
		}
		if (log) {
			this->ToLog(out.str());
			this->Out("the list is in genviewer.log");
		} else {
			this->Out(out.str());
		}
	}

	std::vector<Session::Ref> Session::ResolveIDs(const CommandLine& cmd, size_t start, char code, bool allowcoef) {
		std::vector<Ref> refs;
		char kf = code;
		double coef = 1.0;
		int lastid = 0;
		auto byid = [&](int id) {
			if (kf == 'M' and (id == 1 or id == 2)) {
				return std::string(id == 1 ? "B1" : "B2");
			}
			for (const auto& p : this->IdsOf(kf)) {
				if (p.id == id) {
					return p.name;
				}
			}
			throw std::runtime_error("there is no ID " + std::to_string(id) + " in " + std::string(1, kf) + " (DIR lists the IDs)");
		};
		for (size_t ii = start; ii < cmd.args.size(); ++ii) {
			const std::string& a = cmd.args[ii];
			const std::string up = ToUpper(a);
			if (up.size() == 1 and std::string("MNOPQRST").find(up[0]) != std::string::npos) {
				kf = up[0];
				continue;
			}
			if (up == "TO") {
				double hi = 0.0;
				if (lastid == 0 or ii + 1 >= cmd.args.size() or not this->Syms.Number(cmd.args[ii + 1], hi)) {
					throw std::runtime_error("IDA TO IDB needs numbers on both sides");
				}
				double inc = 1.0;
				if (ii + 2 < cmd.args.size() and this->Syms.Number(cmd.args[ii + 2], inc)) {
					ii += 2;
				} else {
					ii += 1;
				}
				// the plots whose IDs are in the range, every INC-th number from IDA
				const int step = std::max(1, static_cast<int>(inc));
				std::vector<PlotId> inrange;
				for (const auto& p : this->IdsOf(kf)) {
					if (p.id > lastid and p.id <= static_cast<int>(hi) and (p.id - lastid) % step == 0) {
						inrange.push_back(p);
					}
				}
				std::sort(inrange.begin(), inrange.end(), [](const PlotId& a, const PlotId& b) { return a.id < b.id; });
				for (const auto& p : inrange) {
					refs.push_back({kf, p.name, coef});
				}
				lastid = static_cast<int>(hi);
				continue;
			}
			double value = 0.0;
			if (allowcoef and IsFloatLiteral(a)) {
				ParseNumber(a, value);
				coef = value;
				continue;
			}
			if (this->Syms.Number(a, value)) {
				const int id = static_cast<int>(value);
				refs.push_back({kf, byid(id), coef});
				lastid = id;
				coef = 1.0;
				continue;
			}
			if (HasGlob(a)) {
				size_t before = refs.size();
				for (const auto& n : this->NamesOf(kf)) {
					if (GlobMatch(a, n, true)) {
						refs.push_back({kf, n, coef});
					}
				}
				if (refs.size() == before) {
					throw std::runtime_error("no plot in " + std::string(1, kf) + " matches " + a);
				}
				coef = 1.0;
				continue;
			}
			refs.push_back({kf, this->MatchName(kf, a), coef});
			coef = 1.0;
		}
		return refs;
	}

	std::string Session::MatchName(char code, const std::string& name) {
		// the exact name first, then the one name that is the same but for case (mtas_3300 is MTAS_3300)
		std::vector<std::string> names;
		try {
			names = this->NamesOf(code);
		} catch (const std::exception&) {
			return name;
		}
		std::vector<std::string> blind;
		const std::string upper = ToUpper(name);
		for (const auto& n : names) {
			if (n == name) {
				return n;
			}
			if (ToUpper(n) == upper) {
				blind.push_back(n);
			}
		}
		if (blind.size() > 1) {
			std::string list;
			for (const auto& n : blind) {
				list += " " + n;
			}
			throw std::runtime_error(name + " could be any of" + list + ", give it with its case");
		}
		// none : the name as typed, fetching it says it is not there
		return blind.empty() ? name : blind.front();
	}

	std::unique_ptr<TH1> Session::Fetch(char code, const std::string& name) {
		std::unique_ptr<TH1> his;
		if (code == 'O') {
			if (not this->OutputFile) {
				throw std::runtime_error("no output file is open (OU)");
			}
			auto* h = this->OutputFile->Get<TH1>(name.c_str());
			if (h != nullptr) {
				his = DetachedClone(*h);
			}
			gROOT->cd();
		} else if (code == 'M') {
			this->SyncMemory();
			his = this->Memory->Get(name);
		} else {
			auto src = this->GetSource(code);
			if (not src) {
				throw std::runtime_error(std::string("file ") + code + " is not open (IN, QF, RF, SF)");
			}
			his = src->Get(name);
			if (not his and src->IsLive()) {
				auto* live = dynamic_cast<LiveSource*>(src.get());
				if (live and live->Closed()) {
					throw std::runtime_error("the scan on " + std::string(1, code) + " has ended, its plots come back when GenScanor has written " + (live->GetPrefix().empty() ? std::string("its output") : live->GetPrefix() + ".root"));
				}
			}
		}
		if (not his) {
			if (code == 'T') {
				throw std::runtime_error(this->Snapshot->Empty() ? std::string("there is no snapshot, SNAP takes one") : name + " is not in the snapshot (DSNAP lists it), or its bins are no longer those of the copy");
			}
			throw std::runtime_error("there is no plot " + name + " in " + std::string(1, code));
		}
		return his;
	}

	std::unique_ptr<TH1> Session::FetchRef(const Ref& ref) {
		return this->Fetch(ref.code, ref.name);
	}

	std::string Session::Describe(const Ref& ref) {
		std::string text = std::string(1, ref.code) + " ";
		const int id = this->IdOf(ref.code, ref.name);
		if (id >= 0) {
			text += FormatId(id) + " ";
		}
		text += ref.name;
		if (ref.coef != 1.0) {
			text += " x " + FormatValue(ref.coef);
		}
		if (ref.code == 'T' and not this->Snapshot->Empty()) {
			text += " (since " + this->Snapshot->WhenText() + ")";
		}
		return text;
	}

	void Session::Refresh(bool all) {
		for (size_t ii = 0; ii < this->Windows.size(); ++ii) {
			Window& w = this->Windows[ii];
			if (w.layers.empty()) {
				continue;
			}
			bool live = false;
			for (const auto& l : w.layers) {
				auto src = this->GetSource(l.code);
				if (this->Running(src)) {
					live = true;
				}
			}
			if (not live and not all) {
				continue;
			}
			std::vector<std::pair<std::shared_ptr<PlotSource>, std::string>> what;
			bool usable = true;
			for (const auto& l : w.layers) {
				auto src = this->GetSource(l.code);
				if (not src) {
					usable = false;
				}
				what.emplace_back(src, l.name);
			}
			if (not usable) {
				continue;
			}
			if (live and not this->Batch) {
				PendingFetch p;
				p.window = ii;
				p.keepview = true;
				p.result = std::async(std::launch::async, [what]() {
					std::vector<std::unique_ptr<TH1>> out;
					for (const auto& [src, name] : what) {
						out.push_back(src->Get(name));
					}
					return out;
				});
				this->Pending.push_back(std::move(p));
			} else {
				for (size_t k = 0; k < w.layers.size(); ++k) {
					auto his = what[k].first->Get(what[k].second);
					if (his) {
						w.layers[k].hist = std::move(his);
					}
				}
				w.updated = std::chrono::steady_clock::now();
				this->ShowWindow(ii, true);
			}
		}
	}

	void Session::CheckScanEnd() {
		const auto now = std::chrono::steady_clock::now();
		for (auto& [code, src] : this->Sources) {
			auto live = std::dynamic_pointer_cast<LiveSource>(src);
			if (not live or not live->Closed()) {
				continue;
			}
			bool known = std::any_of(this->Ending.begin(), this->Ending.end(), [&](const ScanEnd& e) { return e.live == live; });
			if (known) {
				continue;
			}
			ScanEnd e;
			e.code = code;
			e.live = live;
			e.since = now;
			e.sizesince = now;
			this->Ending.push_back(e);
		}
		for (auto it = this->Ending.begin(); it != this->Ending.end();) {
			ScanEnd& e = *it;
			if (this->GetSource(e.code) != e.live) {
				it = this->Ending.erase(it);
				continue;
			}
			const std::string prefix = e.live->GetPrefix();
			if (prefix.empty()) {
				if (not e.told) {
					this->Out("the scan on " + std::string(1, e.code) + " closed the connection, it did not say where it writes, open its output with IN file.root");
					e.told = true;
				}
				++it;
				continue;
			}
			const std::string path = prefix + ".root";
			if (not e.told) {
				this->Out("the scan on " + std::string(1, e.code) + " has ended, waiting for it to write " + path);
				e.told = true;
			}
			bool done = false;
			if (e.live->SameHost() and e.live->GetPid() > 0) {
				done = not Alive(e.live->GetPid());
			} else {
				// on another computer : the file is done when its size stays the same for 5 s
				std::error_code ec;
				long long size = std::filesystem::exists(path, ec) ? static_cast<long long>(std::filesystem::file_size(path, ec)) : -1;
				if (size != e.lastsize) {
					e.lastsize = size;
					e.sizesince = now;
				}
				done = size > 0 and std::chrono::duration<double>(now - e.sizesince).count() > 5.0;
			}
			if (not done) {
				++it;
				continue;
			}
			std::shared_ptr<FileSource> f;
			try {
				f = std::make_shared<FileSource>(path);
			} catch (const std::exception& ex) {
				this->Error("the scan ended but " + path + " can not be read (" + ex.what() + "), the last live plots stay on the screen");
			}
			char code = e.code;
			it = this->Ending.erase(it);
			if (not f) {
				continue;
			}
			if (f->List().empty()) {
				std::string text = "the scan ended but " + path + " has no plots, the last live plots stay on the screen";
				// the trees may have rolled over, the plots are then in the last file, only the user knows whether these are the scan's
				if (FileSource::FindFiles(path).size() > 1) {
					text += "\nif this scan rolled its trees over, its plots are in the last rollover file : IN " + path + " ROLL";
				}
				this->Error(text);
				continue;
			}
			this->Sources[code] = f;
			this->Opened[code] = std::string(code == 'N' ? "IN" : code == 'Q' ? "QF" : code == 'R' ? "RF" : "SF") + " " + path;
			this->Out(std::string(1, code) + " : the scan finished, now showing " + f->Describe());
			// the snapshot goes on from the file : T is the end of the scan minus the copies
			const bool snapped = not this->Snapshot->Empty() and this->Snapshot->BaseCode() == code;
			if (snapped) {
				this->Snapshot->SetBase(f);
			}
			for (size_t ii = 0; ii < this->Windows.size(); ++ii) {
				Window& w = this->Windows[ii];
				bool uses = false;
				for (auto& l : w.layers) {
					if (l.code != code and not (snapped and l.code == 'T')) {
						continue;
					}
					uses = true;
					auto his = l.code == 'T' ? this->Snapshot->Get(l.name) : f->Get(l.name);
					if (his) {
						l.hist = std::move(his);
					}
				}
				if (uses) {
					try {
						this->ShowWindow(ii, true);
					} catch (const std::exception& ex) {
						this->Error(ex.what());
					}
				}
			}
			// the iterator was reset by erase, start again from the first
			it = this->Ending.begin();
		}
	}
} // namespace Viewer
