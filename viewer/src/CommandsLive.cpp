#include <algorithm>
#include <cmath>
#include <ctime>
#include <iomanip>
#include <set>
#include <sstream>
#include <stdexcept>

#include "TH2.h"

#include "Render.hpp"
#include "Session.hpp"

namespace Viewer {
	namespace {
		std::string Megabytes(size_t bytes) {
			std::ostringstream out;
			if (bytes < 1024 * 1024) {
				out << std::fixed << std::setprecision(1) << static_cast<double>(bytes) / 1024.0 << " kB";
			} else {
				out << std::fixed << std::setprecision(1) << static_cast<double>(bytes) / (1024.0 * 1024.0) << " MB";
			}
			return out.str();
		}

		std::string Clock(std::chrono::system_clock::time_point when) {
			const std::time_t t = std::chrono::system_clock::to_time_t(when);
			std::tm local{};
			localtime_r(&t, &local);
			char text[16];
			std::strftime(text, sizeof(text), "%H:%M:%S", &local);
			return text;
		}

		std::string Age(double seconds) {
			if (seconds < 120.0) {
				return FormatValue(std::round(seconds), 6) + " s";
			}
			if (seconds < 7200.0) {
				return FormatValue(std::round(seconds / 60.0), 6) + " min";
			}
			return FormatValue(std::round(seconds / 360.0) / 10.0, 6) + " h";
		}

		/// the counts in the region of a monitor, the region in axis values (both ends inside), no overflows
		double RegionSum(const TH1& h, const RateMonitor& m) {
			const TAxis* ax = h.GetXaxis();
			const int bx1 = m.whole ? 1 : std::clamp(ax->FindFixBin(m.xlo), 1, ax->GetNbins());
			const int bx2 = m.whole ? ax->GetNbins() : std::clamp(ax->FindFixBin(m.xhi), 1, ax->GetNbins());
			if (h.GetDimension() == 2) {
				const auto* h2 = dynamic_cast<const TH2*>(&h);
				if (h2 == nullptr) {
					return 0.0;
				}
				const TAxis* ay = h.GetYaxis();
				const bool ally = m.whole or not m.twod;
				const int by1 = ally ? 1 : std::clamp(ay->FindFixBin(m.ylo), 1, ay->GetNbins());
				const int by2 = ally ? ay->GetNbins() : std::clamp(ay->FindFixBin(m.yhi), 1, ay->GetNbins());
				return h2->Integral(std::min(bx1, bx2), std::max(bx1, bx2), std::min(by1, by2), std::max(by1, by2));
			}
			return h.Integral(std::min(bx1, bx2), std::max(bx1, bx2));
		}

		std::string Region(const RateMonitor& m) {
			if (m.whole) {
				return "all";
			}
			std::string text = FormatValue(m.xlo, 6) + ".." + FormatValue(m.xhi, 6);
			if (m.twod) {
				text += " x " + FormatValue(m.ylo, 6) + ".." + FormatValue(m.yhi, 6);
			}
			return text;
		}

		double Mean(const RateMonitor& m) {
			const double dt = std::chrono::duration<double>(m.lastt - m.firstt).count();
			return dt > 0.0 ? (m.lastsum - m.firstsum) / dt : 0.0;
		}
	} // namespace

	bool Session::Running(const std::shared_ptr<PlotSource>& src) const {
		if (not src) {
			return false;
		}
		if (auto snap = std::dynamic_pointer_cast<SnapshotSource>(src)) {
			return this->Running(snap->GetBase());
		}
		auto live = std::dynamic_pointer_cast<LiveSource>(src);
		return live and not live->Closed();
	}

	void Session::UpdateRateWindows() {
		for (size_t ii = 0; ii < this->Windows.size(); ++ii) {
			Window& w = this->Windows[ii];
			if (w.rates.empty()) {
				continue;
			}
			w.ratecurves.clear();
			for (int id : w.rates) {
				auto it = std::find_if(this->Rates.begin(), this->Rates.end(), [id](const RateMonitor& m) { return m.id == id; });
				if (it == this->Rates.end()) {
					continue;
				}
				RateCurve c;
				c.id = id;
				c.label = "RATE " + std::to_string(id) + " " + it->name + (it->whole ? std::string() : " " + Region(*it));
				for (const auto& [t, r] : it->history) {
					c.t.push_back(t);
					c.r.push_back(r);
				}
				w.ratecurves.push_back(std::move(c));
			}
			try {
				this->ShowWindow(ii, true);
			} catch (const std::exception& e) {
				this->Error(e.what());
			}
		}
	}

	void Session::TakeRates(RateSums sums) {
		const double wall = std::chrono::duration<double>(sums.wall.time_since_epoch()).count();
		for (const auto& [id, bytes] : sums.bytes) {
			for (auto& m : this->Rates) {
				if (m.id == id) {
					m.bytes = bytes;
				}
			}
		}
		for (const auto& [id, sum] : sums.sums) {
			auto it = std::find_if(this->Rates.begin(), this->Rates.end(), [id = id](const RateMonitor& m) { return m.id == id; });
			if (it == this->Rates.end() or it->stopped) {
				continue;
			}
			RateMonitor& m = *it;
			const std::string who = "RATE " + std::to_string(m.id) + " " + m.name;
			if (not sum) {
				m.stopped = true;
				const double span = std::chrono::duration<double>(m.lastt - m.firstt).count();
				this->Out(who + (this->Running(this->GetSource(m.code)) ? " stopped : the plot can not be read any more" : " stopped, the scan ended") + (span > 0.0 ? " : " + FormatValue(Mean(m), 6) + " counts/s on average over " + Age(span) : std::string()));
				continue;
			}
			if (not m.started or *sum < m.lastsum) {
				if (m.started) {
					this->Out(who + " : the counts went down (the scan started again or was zeroed ?), the monitor starts again");
					this->ToLog(who + " : the counts went down, the monitor starts again");
					m.samples = 0;
					m.low = 0;
					m.warning = false;
				}
				m.started = true;
				m.firstsum = m.lastsum = *sum;
				m.firstt = m.lastt = sums.at;
				m.since = sums.wall;
				continue;
			}
			const double dt = std::chrono::duration<double>(sums.at - m.lastt).count();
			if (dt <= 0.0) {
				continue;
			}
			const double rate = (*sum - m.lastsum) / dt;
			m.lastsum = *sum;
			m.lastt = sums.at;
			m.now = rate;
			m.lo = m.samples == 0 ? rate : std::min(m.lo, rate);
			m.hi = m.samples == 0 ? rate : std::max(m.hi, rate);
			++m.samples;
			m.history.push_back({wall, rate});
			while (m.history.size() > 1000) {
				m.history.pop_front();
			}
			if (m.min) {
				if (rate < *m.min) {
					++m.low;
					if (m.low >= 2 and not m.warning) {
						m.warning = true;
						++m.warnings;
						const std::string text = "WARNING " + who + " : " + FormatValue(rate, 6) + " counts/s, below MIN " + FormatValue(*m.min, 6) + " for " + std::to_string(m.low) + " samples (" + Clock(sums.wall) + ")";
						this->Out(text);
						this->ToLog(text);
					}
				} else {
					m.low = 0;
					if (m.warning) {
						m.warning = false;
						const std::string text = who + " is back to " + FormatValue(rate, 6) + " counts/s (" + Clock(sums.wall) + ")";
						this->Out(text);
						this->ToLog(text);
					}
				}
			}
		}
		this->UpdateRateWindows();
	}

	void Session::PollRates(bool sync) {
		if (this->RateReading) {
			if (not sync and this->RateFetch.wait_for(std::chrono::seconds(0)) != std::future_status::ready) {
				return;
			}
			this->RateReading = false;
			this->TakeRates(this->RateFetch.get());
		}
		if (std::none_of(this->Rates.begin(), this->Rates.end(), [](const RateMonitor& m) { return not m.stopped; })) {
			return;
		}
		const auto now = std::chrono::steady_clock::now();
		if (std::chrono::duration<double>(now - this->LastRate).count() < this->RateSeconds) {
			return;
		}
		this->LastRate = now;
		// the plots to read, each once, with the monitors on it ; a monitor whose scan ended stops
		struct Item {
			std::shared_ptr<PlotSource> src;
			std::string name;
			std::vector<RateMonitor> monitors;
		};
		std::vector<Item> work;
		for (auto& m : this->Rates) {
			if (m.stopped) {
				continue;
			}
			auto src = this->GetSource(m.code);
			if (not this->Running(src)) {
				m.stopped = true;
				const double span = std::chrono::duration<double>(m.lastt - m.firstt).count();
				this->Out("RATE " + std::to_string(m.id) + " " + m.name + " stopped, the scan ended" + (span > 0.0 ? " : " + FormatValue(Mean(m), 6) + " counts/s on average over " + Age(span) : std::string()));
				continue;
			}
			auto it = std::find_if(work.begin(), work.end(), [&](const Item& w) { return w.src == src and w.name == m.name; });
			if (it == work.end()) {
				work.push_back({src, m.name, {}});
				it = work.end() - 1;
			}
			it->monitors.push_back(m);
		}
		if (work.empty()) {
			return;
		}
		auto job = [work]() {
			RateSums out;
			for (const auto& item : work) {
				std::unique_ptr<TH1> h = item.src->Get(item.name);
				for (const auto& m : item.monitors) {
					out.sums.push_back({m.id, h ? std::optional<double>(RegionSum(*h, m)) : std::nullopt});
					if (h) {
						out.bytes.push_back({m.id, SnapshotSource::BytesOf(h->ClassName(), h->GetNcells())});
					}
				}
			}
			out.at = std::chrono::steady_clock::now();
			out.wall = std::chrono::system_clock::now();
			return out;
		};
		if (sync) {
			this->TakeRates(job());
		} else {
			this->RateFetch = std::async(std::launch::async, job);
			this->RateReading = true;
		}
	}

	bool Session::LiveCommand(const CommandLine& cmd) {
		const std::string& v = cmd.verb;
		if (v == "SNAP") {
			if (cmd.args.size() == 1 and cmd.Upper(0) == "OFF") {
				this->Snapshot->Clear();
				this->Out("the snapshot is dropped");
				return true;
			}
			std::vector<Ref> refs;
			char code = 'N';
			if (cmd.args.empty() or (cmd.args.size() == 1 and cmd.Upper(0).size() == 1 and std::string("NOPQRSM").find(cmd.Upper(0)[0]) != std::string::npos)) {
				// SNAP [kf] : the plots of that source shown in the windows
				if (not cmd.args.empty()) {
					code = cmd.Upper(0)[0];
				}
				std::set<std::string> seen;
				for (const auto& w : this->Windows) {
					for (const auto& l : w.layers) {
						if (l.code == code and seen.insert(l.name).second) {
							refs.push_back({code, l.name, 1.0});
						}
					}
				}
				if (refs.empty()) {
					throw std::runtime_error(std::string("no plots of ") + code + " are on the screen, SNAP " + code + " NAMES takes those plots");
				}
			} else {
				refs = this->ResolveIDs(cmd, 0, 'N', false);
				if (refs.empty()) {
					throw std::runtime_error("SNAP [kf] NAMES : the plots to copy (IDs, names, globs)");
				}
				code = refs.front().code;
				for (const auto& r : refs) {
					if (r.code != code) {
						throw std::runtime_error("SNAP takes the plots of one file code at a time");
					}
				}
			}
			if (code == 'T') {
				throw std::runtime_error("SNAP copies plots of N O P Q R S or M, not of the snapshot itself");
			}
			auto src = this->GetSource(code);
			if (not src) {
				throw std::runtime_error(std::string("file ") + code + " is not open");
			}
			// the memory, from what the source knows before reading
			size_t guess = 0;
			for (const auto& r : refs) {
				for (const auto& p : src->List()) {
					if (p.name == r.name) {
						guess += SnapshotSource::BytesOf(p.classname, static_cast<long long>(p.nbinsx + 2) * (p.nbinsy > 0 ? p.nbinsy + 2 : 1));
					}
				}
			}
			if (guess > 1024ull * 1024ull * 1024ull) {
				this->Out("warning : the snapshot takes about " + Megabytes(guess) + " of memory");
			}
			const auto when = std::chrono::system_clock::now();
			std::vector<std::unique_ptr<TH1>> copies;
			std::vector<std::string> missed;
			for (const auto& r : refs) {
				try {
					copies.push_back(this->Fetch(code, r.name));
				} catch (const std::exception&) {
					missed.push_back(r.name);
				}
			}
			if (copies.empty()) {
				throw std::runtime_error("SNAP could not read any of the plots");
			}
			const size_t count = copies.size();
			this->Snapshot->Take(code, src, std::move(copies), when);
			std::string text = "SNAP : " + std::to_string(count) + (count == 1 ? " plot of " : " plots of ") + std::string(1, code) + " at " + this->Snapshot->WhenText() + ", " + Megabytes(this->Snapshot->Bytes()) + " ; D T NAME shows what came in since";
			if (not missed.empty()) {
				text += "\nnot read : " + missed.front() + (missed.size() > 1 ? " and " + std::to_string(missed.size() - 1) + " more" : std::string());
			}
			this->Out(text);
			// the T windows start again from the new moment
			for (size_t ii = 0; ii < this->Windows.size(); ++ii) {
				Window& w = this->Windows[ii];
				bool uses = false;
				for (auto& l : w.layers) {
					if (l.code == 'T') {
						uses = true;
						if (auto his = this->Snapshot->Get(l.name)) {
							l.hist = std::move(his);
						}
					}
				}
				if (uses) {
					try {
						this->ShowWindow(ii, true);
					} catch (const std::exception& e) {
						this->Error(e.what());
					}
				}
			}
			return true;
		}
		if (v == "DSNAP") {
			if (this->Snapshot->Empty()) {
				this->Out("no snapshot, SNAP takes one");
				return true;
			}
			const double age = std::chrono::duration<double>(std::chrono::system_clock::now() - this->Snapshot->When()).count();
			const auto names = this->Snapshot->Names();
			this->Out("snapshot of " + std::string(1, this->Snapshot->BaseCode()) + " at " + this->Snapshot->WhenText() + " (" + Age(age) + " ago), " + std::to_string(names.size()) + " plots, " + Megabytes(this->Snapshot->Bytes()) + (this->Running(this->Snapshot) ? ", live" : ""));
			std::string line;
			for (size_t ii = 0; ii < names.size(); ++ii) {
				line += (line.empty() ? "  " : "  ") + names[ii];
				if (line.size() > 100 or ii + 1 == names.size()) {
					this->Out(line);
					line.clear();
				}
			}
			return true;
		}
		if (v == "RATE") {
			if (cmd.args.empty()) {
				if (this->Rates.empty()) {
					this->Out("no rate monitors, RATE [kf] ID[,LO,HI[,YLO,YHI]] [MIN X] starts one");
					return true;
				}
				std::ostringstream head;
				head << std::left << std::setw(5) << "RATE" << std::setw(32) << "plot (region)" << std::right << std::setw(11) << "now /s" << std::setw(11) << "mean /s" << std::setw(11) << "min /s" << std::setw(11) << "max /s" << "  " << std::left << std::setw(10) << "since" << std::right << std::setw(8) << "samples" << "  " << std::setw(10) << "MIN" << "  state";
				this->Out(head.str() + "    (every " + FormatValue(this->RateSeconds) + " s)");
				for (const auto& m : this->Rates) {
					std::ostringstream line;
					const std::string state = m.stopped ? "stopped" : m.warning ? "LOW" : not m.started ? "waiting" : "ok";
					auto val = [&m](double x) { return m.samples > 0 ? FormatValue(x, 6) : std::string("-"); };
					line << std::left << std::setw(5) << m.id << std::setw(32) << (std::string(1, m.code) + " " + m.name + " " + Region(m)) << std::right << std::setw(11) << val(m.now) << std::setw(11) << val(Mean(m)) << std::setw(11) << val(m.lo) << std::setw(11) << val(m.hi) << "  " << std::left << std::setw(10) << (m.started ? Clock(m.since) : std::string("-")) << std::right << std::setw(8) << m.samples << "  " << std::setw(10) << (m.min ? FormatValue(*m.min, 6) : std::string("-")) << "  " << state;
					if (m.warnings > 0) {
						line << ", " << m.warnings << (m.warnings == 1 ? " warning" : " warnings");
					}
					if (m.bytes > 0) {
						line << ", " << Megabytes(m.bytes) << " a sample";
					}
					this->Out(line.str());
				}
				return true;
			}
			if (cmd.Upper(0) == "OFF") {
				if (cmd.args.size() == 1) {
					this->Rates.clear();
					this->Out("the rate monitors are off");
				} else {
					for (size_t ii = 1; ii < cmd.args.size(); ++ii) {
						double id = 0.0;
						if (not this->Syms.Number(cmd.args[ii], id)) {
							throw std::runtime_error("RATE OFF [ID ...] : the monitors to stop");
						}
						const auto before = this->Rates.size();
						this->Rates.erase(std::remove_if(this->Rates.begin(), this->Rates.end(), [id](const RateMonitor& m) { return m.id == static_cast<int>(id); }), this->Rates.end());
						if (this->Rates.size() == before) {
							throw std::runtime_error("there is no rate monitor " + cmd.args[ii]);
						}
					}
				}
				this->UpdateRateWindows();
				return true;
			}
			if (cmd.Upper(0) == "EVERY") {
				double s = 0.0;
				if (cmd.args.size() != 2 or not this->Syms.Number(cmd.args[1], s) or s <= 0.0) {
					throw std::runtime_error("RATE EVERY N : sample every N seconds (0.5 at least)");
				}
				this->RateSeconds = std::max(0.5, s);
				this->Out("the rate monitors sample every " + FormatValue(this->RateSeconds) + " s");
				return true;
			}
			// RATE [kf] ID[,LO,HI[,YLO,YHI]] [MIN X]
			const std::string usage = "RATE [kf] ID[,LO,HI[,YLO,YHI]] [MIN X] : counts/s in LO..HI (and YLO..YHI of a 2D plot) of a live plot, a warning below X";
			std::vector<std::string> rest;
			std::optional<double> min;
			char kf = 'N';
			size_t start = 0;
			if (cmd.Upper(0).size() == 1 and std::string("NOPQRSMT").find(cmd.Upper(0)[0]) != std::string::npos and cmd.args.size() > 1) {
				kf = cmd.Upper(0)[0];
				start = 1;
			}
			if (start >= cmd.args.size()) {
				throw std::runtime_error(usage);
			}
			const std::string plot = cmd.args[start];
			for (size_t ii = start + 1; ii < cmd.args.size(); ++ii) {
				if (cmd.Upper(ii) == "MIN") {
					double value = 0.0;
					if (ii + 1 >= cmd.args.size() or not this->Syms.Number(cmd.args[ii + 1], value)) {
						throw std::runtime_error("MIN needs the lowest rate, counts/s ; " + usage);
					}
					min = value;
					++ii;
				} else {
					rest.push_back(cmd.args[ii]);
				}
			}
			if (rest.size() != 0 and rest.size() != 2 and rest.size() != 4) {
				throw std::runtime_error(usage);
			}
			std::vector<double> region;
			for (const auto& r : rest) {
				double value = 0.0;
				if (not this->Syms.Number(r, value)) {
					throw std::runtime_error(r + " is not a number ; " + usage);
				}
				region.push_back(value);
			}
			CommandLine one;
			one.args = {std::string(1, kf), plot};
			const auto refs = this->ResolveIDs(one, 0, kf, false);
			if (refs.empty()) {
				throw std::runtime_error(usage);
			}
			if (refs.front().code == 'T') {
				throw std::runtime_error("RATE on T is the rate of the plot itself, RATE " + std::string(1, this->Snapshot->BaseCode()) + " NAME");
			}
			auto src = this->GetSource(refs.front().code);
			if (not this->Running(src)) {
				throw std::runtime_error(std::string("RATE needs a running scan, ") + refs.front().code + (src ? " is " + src->Describe() : std::string(" is not open")) + " (IN host:port connects to one)");
			}
			std::vector<std::string> started;
			size_t bytes = 0;
			for (const auto& r : refs) {
				RateMonitor m;
				m.code = r.code;
				m.name = r.name;
				bool twod = false;
				for (const auto& p : src->List()) {
					if (p.name == r.name) {
						twod = p.Is2D();
						bytes += SnapshotSource::BytesOf(p.classname, static_cast<long long>(p.nbinsx + 2) * (p.nbinsy > 0 ? p.nbinsy + 2 : 1));
					}
				}
				if (region.size() == 4 and not twod) {
					throw std::runtime_error(r.name + " is 1D, its region is LO,HI");
				}
				m.whole = region.empty();
				if (region.size() >= 2) {
					m.xlo = std::min(region[0], region[1]);
					m.xhi = std::max(region[0], region[1]);
				}
				if (region.size() == 4) {
					m.twod = true;
					m.ylo = std::min(region[2], region[3]);
					m.yhi = std::max(region[2], region[3]);
				}
				m.min = min;
				m.id = this->NextRate++;
				started.push_back(std::to_string(m.id) + " " + m.name);
				this->Rates.push_back(std::move(m));
			}
			std::string text = "RATE " + started.front() + (started.size() > 1 ? " ... " + started.back() + " (" + std::to_string(started.size()) + " monitors)" : std::string()) + ", every " + FormatValue(this->RateSeconds) + " s";
			if (bytes > 0) {
				text += ", each sample reads about " + Megabytes(bytes);
			}
			this->Out(text + " ; RATE shows the table, DRATE draws them");
			// the first sample now, the rates come with the second
			this->LastRate = std::chrono::steady_clock::now() - std::chrono::milliseconds(static_cast<long>(this->RateSeconds * 1000.0) + 1);
			return true;
		}
		if (v == "DRATE") {
			if (this->Rates.empty()) {
				throw std::runtime_error("no rate monitors, RATE starts one");
			}
			std::vector<int> ids;
			for (size_t ii = 0; ii < cmd.args.size(); ++ii) {
				double id = 0.0;
				if (not this->Syms.Number(cmd.args[ii], id) or std::none_of(this->Rates.begin(), this->Rates.end(), [id](const RateMonitor& m) { return m.id == static_cast<int>(id); })) {
					throw std::runtime_error("there is no rate monitor " + cmd.args[ii] + " (RATE lists them)");
				}
				ids.push_back(static_cast<int>(id));
			}
			if (ids.empty()) {
				for (const auto& m : this->Rates) {
					ids.push_back(m.id);
				}
			}
			if (this->Windows.empty()) {
				this->Windows.resize(this->Draw->NumWindows() == 0 ? 1 : this->Draw->NumWindows());
			}
			Window& w = this->Windows[this->ActiveWindow];
			w.layers.clear();
			w.notes.clear();
			w.pointers.clear();
			w.xy.clear();
			w.marks.clear();
			w.found.clear();
			w.xlab.reset();
			w.ylab.reset();
			w.zlab.reset();
			w.tlab.reset();
			w.leglabels.clear();
			w.is2d = false;
			w.fitdisplay = false;
			w.showfit = false;
			w.hasview = false;
			w.message.clear();
			w.graphs.clear();
			w.rates = ids;
			std::string title = "RATE";
			for (int id : ids) {
				title += " " + std::to_string(id);
			}
			w.title = title;
			this->UpdateRateWindows();
			return true;
		}
		return false;
	}
} // namespace Viewer
