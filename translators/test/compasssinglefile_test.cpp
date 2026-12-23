// Test of the CompassBinSingleFileTranslator (CoMPASS data with all channels in one file).
// The test writes small BIN files where the hits of each board are in time order but the boards come in spills that
// are not in order with each other, and checks the events against a list of all hits sorted by time.

#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <memory>
#include <random>
#include <stdexcept>
#include <string>
#include <tuple>
#include <vector>

#include <spdlog/sinks/null_sink.h>
#include <spdlog/spdlog.h>

#include "ChannelMap.hpp"
#include "CompassBinSingleFileTranslator.hpp"
#include "RollingTriggerCorrelator.hpp"
#include "RollingWindowCorrelator.hpp"
#include "DecompressStream.hpp"

namespace {
	int failures = 0;
	/// the second run of every test : the files compressed with pbzip2 (NAME.BIN.bz2)
	bool compressed = false;
	const std::filesystem::path folder = "compasssinglefile_test_files";

	void Check(bool ok, const std::string& what) {
		if (not ok) {
			++failures;
			std::printf("FAIL : %s\n", what.c_str());
		}
	}

	struct Hit {
		uint16_t board;
		uint16_t channel;
		uint64_t ns;
		uint16_t energy = 100;
		uint32_t flags = 0x4000;
		std::vector<uint16_t> trace = {1, 2, 3};
	};

	constexpr uint16_t FULL = 0xCAED; // energy, short energy and trace

	template<typename T>
	void Put(std::string& out, T value) {
		out.append(reinterpret_cast<const char*>(&value), sizeof(T));
	}

	std::string Bytes(const std::vector<Hit>& hits, uint16_t header) {
		std::string out;
		for (const auto& h : hits) {
			Put(out, h.board);
			Put(out, h.channel);
			Put<uint64_t>(out, h.ns * 1000);
			if (header & 1) {
				Put(out, h.energy);
			}
			if (header & 2) {
				Put(out, 0.5 * h.energy);
			}
			if (header & 4) {
				Put<uint16_t>(out, h.energy / 2);
			}
			Put(out, h.flags);
			if (header & 8) {
				Put<uint8_t>(out, 1);
				Put<uint32_t>(out, h.trace.size());
				for (auto s : h.trace) {
					Put(out, s);
				}
			}
		}
		return out;
	}

	/// writes one file, the header is only in the first piece
	std::string File(const std::string& name, const std::vector<Hit>& hits, bool first = true, uint16_t header = FULL, size_t cut = 0) {
		std::string out;
		if (first) {
			Put(out, header);
		}
		out += Bytes(hits, header);
		out.resize(out.size() - cut);
		const auto path = (folder / (name + ".BIN")).string();
		std::ofstream(path, std::ofstream::binary) << out;
		return path;
	}

	using Event = std::vector<Hit>;

	std::vector<Event> Scan(const std::vector<std::string>& files, bool window, double width = 100.0) {
		auto cmap = std::make_shared<ChannelMap>(1, 13, 16, 4);
		std::shared_ptr<Correlator> correlator;
		if (window) {
			correlator = std::make_shared<RollingWindowCorrelator>("test", width);
		} else {
			correlator = std::make_shared<RollingTriggerCorrelator>("test", width);
		}
		CompassBinSingleFileTranslator translator("test", "translator");
		for (const auto& f : files) {
			std::string path = f;
			if (compressed) {
				path = f + ".bz2";
				const std::string command = "'" + Decompress::Program() + "' -kfc '" + f + "' > '" + path + "'";
				if (std::system(command.c_str()) != 0) {
					throw std::runtime_error("unable to run " + command);
				}
			}
			if (not translator.AddFile(path)) {
				throw std::runtime_error("no file " + path);
			}
		}
		translator.SetChannelMap(cmap);
		translator.SetCorrelator(correlator);
		translator.FinalizeFiles();
		std::vector<Event> events;
		auto state = Translator::TRANSLATORSTATE::PARSING;
		while (state == Translator::TRANSLATORSTATE::PARSING) {
			boost::container::devector<PhysicsData> raw;
			state = translator.Parse(raw);
			Event event;
			for (const auto& h : raw) {
				event.push_back({static_cast<uint16_t>(h.GetModule()), static_cast<uint16_t>(h.GetChannel()), static_cast<uint64_t>(h.GetTimeStamp() + 0.5),
						 static_cast<uint16_t>(h.GetRawEnergy()), static_cast<uint32_t>((h.GetPileup() ? 1 : 0) + (h.GetSaturation() ? 2 : 0)), h.GetRawTrace()});
			}
			// GenScanor stops when an event in the middle of the data is empty
			Check(not event.empty() or state == Translator::TRANSLATORSTATE::COMPLETE, "no empty events");
			if (not event.empty()) {
				events.push_back(event);
			}
		}
		return events;
	}

	std::string Times(const std::vector<Event>& events) {
		std::string out;
		for (const auto& e : events) {
			for (const auto& h : e) {
				out += std::to_string(h.ns) + " ";
			}
			out += "| ";
		}
		return out;
	}

	std::string ErrorOf(const std::vector<std::string>& files) {
		try {
			Scan(files, false);
		} catch (const std::runtime_error& e) {
			return e.what();
		}
		return "";
	}

	void Example() {
		// board 2 has its spill with 1050 after the one of board 1 with 1080
		const auto file = File("DataR_run_1", {{1, 0, 1000}, {1, 2, 1030}, {1, 0, 1080}, {2, 0, 1050}, {2, 1, 1150}, {1, 0, 7000}, {2, 3, 5000}});
		Check(Times(Scan({file}, false)) == "1000 1030 1050 1080 | 1150 | 5000 | 7000 | ", "rolling trigger : " + Times(Scan({file}, false)));
		Check(Times(Scan({file}, true)) == "1000 1030 1050 1080 1150 | 5000 | 7000 | ", "rolling window : " + Times(Scan({file}, true)));
	}

	void Random() {
		// 2 or 3 boards with 4 channels each, written in spills of random size that come out late by a random readout
		// time, split into a random number of pieces, against all hits sorted by time
		std::mt19937 rng(1);
		for (int round = 0; round < 30; ++round) {
			const uint16_t numboards = 2 + round % 2;
			std::vector<Hit> all;
			std::vector<std::pair<uint64_t, std::vector<Hit>>> spills; // readout time and hits
			for (uint16_t board = 0; board < numboards; ++board) {
				std::vector<Hit> hits;
				uint64_t t = rng() % 50;
				// a board can also stop early or be much slower than the others
				const size_t n = board == 1 and round % 5 == 0 ? 20 : 300 + rng() % 600;
				for (size_t ii = 0; ii < n; ++ii) {
					t += 1 + rng() % (board == 2 ? 3000 : 300);
					hits.push_back({board, static_cast<uint16_t>(rng() % 4), t, static_cast<uint16_t>(rng() % 4096), 0x4000, std::vector<uint16_t>(rng() % 20, static_cast<uint16_t>(rng()))});
				}
				all.insert(all.end(), hits.begin(), hits.end());
				// the spills of one board are read out in order
				uint64_t readout = 0;
				for (size_t first = 0; first < hits.size();) {
					const size_t size = std::min<size_t>(hits.size() - first, 1 + rng() % 80);
					std::vector<Hit> spill(hits.begin() + first, hits.begin() + first + size);
					readout = std::max(readout, spill.back().ns + rng() % 5000);
					spills.emplace_back(readout, spill);
					first += size;
				}
			}
			std::stable_sort(spills.begin(), spills.end(), [](const auto& a, const auto& b) { return a.first < b.first; });
			std::vector<Hit> written;
			for (const auto& s : spills) {
				written.insert(written.end(), s.second.begin(), s.second.end());
			}
			const size_t pieces = 1 + rng() % 6;
			std::vector<std::string> files;
			for (size_t p = 0; p < pieces; ++p) {
				std::vector<Hit> part(written.begin() + p * written.size() / pieces, written.begin() + (p + 1) * written.size() / pieces);
				files.push_back(File(p == 0 ? "DataR_run_7" : "DataR_run_7_" + std::to_string(p), part, p == 0));
			}
			std::shuffle(files.begin(), files.end(), rng);

			std::stable_sort(all.begin(), all.end(), [](const Hit& a, const Hit& b) { return std::tie(a.ns, a.board) < std::tie(b.ns, b.board); });
			for (bool window : {false, true}) {
				std::vector<Event> expected;
				for (const auto& h : all) {
					if (expected.empty() or not(h.ns - (window ? expected.back().back().ns : expected.back().front().ns) < 100)) {
						expected.emplace_back();
					}
					expected.back().push_back(h);
				}
				const auto events = Scan(files, window);
				bool same = events.size() == expected.size();
				for (size_t ii = 0; same and ii < events.size(); ++ii) {
					same = events[ii].size() == expected[ii].size();
					for (size_t jj = 0; same and jj < events[ii].size(); ++jj) {
						const auto& a = events[ii][jj];
						const auto& b = expected[ii][jj];
						same = std::tie(a.board, a.channel, a.ns, a.energy, a.trace) == std::tie(b.board, b.channel, b.ns, b.energy, b.trace);
					}
				}
				Check(same, "random spills, round " + std::to_string(round) + (window ? " window" : " trigger"));
			}
		}
	}

	void OneBoard() {
		std::vector<Hit> hits;
		for (uint64_t t = 1000; t < 100000; t += 150) {
			hits.push_back({0, static_cast<uint16_t>(t % 3), t});
		}
		const auto events = Scan({File("DataR_run_2", hits)}, false);
		bool same = events.size() == hits.size();
		for (size_t ii = 0; same and ii < events.size(); ++ii) {
			same = events[ii].size() == 1 and events[ii][0].ns == hits[ii].ns;
		}
		Check(same, "one board, every hit is its own event");
	}

	void Formats() {
		for (uint16_t header = 0xCAE0; header <= 0xCAEF; ++header) {
			std::vector<Hit> hits = {{1, 5, 1000, 321, 0x4000}, {1, 5, 2000, 322, 0x8000}, {1, 5, 3000, 323, 0x400}, {1, 5, 4000, 324, 0x80}};
			const auto events = Scan({File("DataR_run_1", hits, true, header)}, false);
			bool same = events.size() == 4;
			for (size_t ii = 0; same and ii < 4; ++ii) {
				const auto& h = events[ii].front();
				same = h.ns == hits[ii].ns and h.channel == 5 and h.energy == ((header & 1) ? hits[ii].energy : 0)
				       and h.trace.size() == ((header & 8) ? 3u : 0u) and h.flags == (ii == 0 ? 0u : (ii == 1 ? 1u : 2u));
			}
			Check(same, "header type " + std::to_string(header & 0xF));
		}
	}

	void CutFiles() {
		// cut in the trace, before the trace, and in the timestamp. The hit before and the next piece are not lost
		for (size_t cut : {1, 8, 30}) {
			const auto first = File("DataR_run_1", {{1, 0, 1000}, {2, 0, 1500}, {1, 0, 2000}}, true, FULL, cut);
			const auto second = File("DataR_run_1_1", {{2, 0, 2500}, {1, 0, 3000}}, false);
			const auto times = Times(Scan({second, first}, false));
			Check(times == "1000 | 1500 | 2500 | 3000 | ", "file cut by " + std::to_string(cut) + " bytes : " + times);
		}
		Check(Scan({File("DataR_run_1", {{1, 0, 1000}}, true, FULL, 1)}, false).empty(), "a file with only a cut hit");
		Check(Scan({File("DataR_run_1", {})}, false).empty(), "a file without hits");
		const auto first = File("DataR_run_1", {{1, 0, 1000}});
		const auto empty = File("DataR_run_1_1", {}, false);
		const auto third = File("DataR_run_1_2", {{1, 0, 2000}}, false);
		Check(Times(Scan({first, empty, third}, false)) == "1000 | 2000 | ", "an empty piece in the middle");
	}

	void Errors() {
		const auto noheader = File("DataR_run_1", {{1, 0, 1000}}, false);
		auto has = [](const std::string& error, const std::string& text) { return error.find(text) != std::string::npos; };
		Check(has(ErrorOf({noheader}), "no CoMPASS header"), "no header : " + ErrorOf({noheader}));
		const auto first = File("DataR_run_1", {{1, 0, 1000}});
		const auto other = File("DataR_run_1_1", {{1, 0, 2000}}, true, 0xCAE1);
		Check(has(ErrorOf({first, other}), "another CoMPASS header"), "two headers : " + ErrorOf({first, other}));
		// only the first file of a run has the header, a later one with it is another run, read as part of this one
		const auto same = File("DataR_run_1_1", {{1, 0, 2000}}, true, FULL);
		Check(Times(Scan({first, same}, false)) == "1000 | 2000 | ", "a later file with the same header is read on");
	}
} // namespace

int main() {
	spdlog::register_logger(std::make_shared<spdlog::logger>("test", std::make_shared<spdlog::sinks::null_sink_st>()));
	std::filesystem::create_directories(folder);
	for (bool bz2 : {false, true}) {
		compressed = bz2;
		Example();
		Random();
		OneBoard();
		Formats();
		CutFiles();
		Errors();
	}
	std::filesystem::remove_all(folder);
	std::printf("%s (%d failures)\n", failures == 0 ? "PASS" : "FAIL", failures);
	return failures == 0 ? 0 : 1;
}
