// Test of the CompassBinSingleChannelTranslator (CoMPASS data with one file per channel).
// The test writes small BIN files and checks the events against a list of all hits sorted by time.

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
#include <vector>

#include <spdlog/sinks/null_sink.h>
#include <spdlog/spdlog.h>

#include "ChannelMap.hpp"
#include "CompassBinSingleChannelTranslator.hpp"
#include "RollingTriggerCorrelator.hpp"
#include "RollingWindowCorrelator.hpp"
#include "DecompressStream.hpp"

namespace {
	int failures = 0;
	/// the second run of every test : the files compressed with pbzip2 (NAME.BIN.bz2)
	bool compressed = false;
	const std::filesystem::path folder = "compasssinglechannel_test_files";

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
		CompassBinSingleChannelTranslator translator("test", "translator");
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
		translator.FinalizeFiles();
		translator.SetChannelMap(cmap);
		translator.SetCorrelator(correlator);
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
		// channel 0 joins after two hits of channel 2 were read
		std::vector<std::string> files = {
			File("DataR_CH0@DT5730S_1_run_1", {{1, 0, 1050}, {1, 0, 1150}, {1, 0, 5000}}),
			File("DataR_CH2@DT5730S_1_run_1", {{1, 2, 1000}, {1, 2, 1030}, {1, 2, 1080}, {1, 2, 7000}})};
		const auto trigger = Times(Scan(files, false));
		const auto window = Times(Scan(files, true));
		Check(trigger == "1000 1030 1050 1080 | 1150 | 5000 | 7000 | ", "rolling trigger : " + trigger);
		Check(window == "1000 1030 1050 1080 1150 | 5000 | 7000 | ", "rolling window : " + window);
		std::reverse(files.begin(), files.end());
		Check(Times(Scan(files, false)) == trigger, "the order of the files does not matter");
	}

	void Random() {
		// 8 channels on 2 digitizers with different numbers of pieces, against all hits sorted by time
		std::mt19937 rng(1);
		for (int round = 0; round < 20; ++round) {
			std::vector<Hit> all;
			std::vector<std::string> files;
			for (uint16_t ch = 0; ch < 8; ++ch) {
				std::vector<Hit> hits;
				uint64_t t = rng() % 50;
				const size_t n = ch == 3 ? 0 : 200 + rng() % 200;
				for (size_t ii = 0; ii < n; ++ii) {
					t += 1 + rng() % (ch < 4 ? 300 : 3000);
					hits.push_back({static_cast<uint16_t>(ch / 4), static_cast<uint16_t>(ch % 4), t, static_cast<uint16_t>(rng() % 4096), 0x4000, std::vector<uint16_t>(rng() % 20, static_cast<uint16_t>(rng()))});
				}
				all.insert(all.end(), hits.begin(), hits.end());
				const std::string name = "DataR_CH" + std::to_string(ch % 4) + "@" + (ch < 4 ? "DT5730S_1" : "V1782_2") + "_run_7";
				const size_t pieces = ch == 3 ? 1 : 1 + rng() % 12;
				for (size_t p = 0; p < pieces; ++p) {
					std::vector<Hit> part(hits.begin() + p * n / pieces, hits.begin() + (p + 1) * n / pieces);
					files.push_back(File(p == 0 ? name : name + "_" + std::to_string(p), part, p == 0));
				}
			}
			std::sort(all.begin(), all.end(), [](const Hit& a, const Hit& b) { return std::tie(a.ns, a.board, a.channel) < std::tie(b.ns, b.board, b.channel); });
			std::shuffle(files.begin(), files.end(), rng);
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
				Check(same, "random hits, round " + std::to_string(round) + (window ? " window" : " trigger"));
			}
		}
	}

	void Formats() {
		for (uint16_t header = 0xCAE0; header <= 0xCAEF; ++header) {
			std::vector<Hit> hits = {{1, 5, 1000, 321, 0x4000}, {1, 5, 2000, 322, 0x8000}, {1, 5, 3000, 323, 0x400}, {1, 5, 4000, 324, 0x80}};
			const auto events = Scan({File("DataR_CH5@DT5730S_1_run_1", hits, true, header)}, false);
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
		const std::string name = "DataR_CH0@DT5730S_1_run_1";
		const auto other = File("DataR_CH2@DT5730S_1_run_1", {{1, 2, 1500}, {1, 2, 2500}});
		// cut in the trace, before the trace, and in the timestamp. The hit before and the next piece are not lost
		for (size_t cut : {1, 8, 30}) {
			const auto first = File(name, {{1, 0, 1000}, {1, 0, 2000}}, true, FULL, cut);
			const auto second = File(name + "_1", {{1, 0, 3000}}, false);
			const auto times = Times(Scan({first, second, other}, false));
			Check(times == "1000 | 1500 | 2500 | 3000 | ", "file cut by " + std::to_string(cut) + " bytes : " + times);
		}
		const auto only = File(name, {{1, 0, 1000}}, true, FULL, 1);
		Check(Scan({only}, false).empty(), "a file with only a cut hit");
		const auto empty = File(name, {});
		Check(Scan({empty}, false).empty(), "a file without hits");
	}

	void Errors() {
		const std::string name = "DataR_CH0@DT5730S_1_run_1";
		const auto first = File(name, {{1, 0, 1000}});
		const auto second = File(name + "_1", {{1, 0, 2000}}, false);
		const auto tenth = File(name + "_3", {{1, 0, 4000}}, false);
		const auto otherrun = File("DataR_CH0@DT5730S_1_run_2", {{1, 0, 1000}});
		const auto filtered = File("DataF_CH2@DT5730S_1_run_1", {{1, 2, 1000}});
		const auto wrongname = File("DataR_run_1", {{1, 0, 1000}});
		const auto nonumber = File("DataR_CH4@DT5730S_1_test", {{1, 4, 1000}}, false);
		auto has = [](const std::string& error, const std::string& text) { return error.find(text) != std::string::npos; };
		Check(ErrorOf({first, second}).empty(), "a split file is no error");
		Check(has(ErrorOf({first, otherrun}), "run_1, run_2"), "two runs : " + ErrorOf({first, otherrun}));
		Check(has(ErrorOf({second}), "first file of CH0@DT5730S_1 is missing"), "first piece missing : " + ErrorOf({second}));
		Check(has(ErrorOf({first, first}), "same part"), "the same file twice : " + ErrorOf({first, first}));
		Check(has(ErrorOf({first, filtered}), "DataF, DataR"), "raw and filtered files : " + ErrorOf({first, filtered}));
		Check(has(ErrorOf({wrongname}), "not a CoMPASS file"), "wrong name : " + ErrorOf({wrongname}));
		Check(has(ErrorOf({nonumber}), "no CoMPASS header"), "no header and no number : " + ErrorOf({nonumber}));
		Check(Times(Scan({tenth, second, first}, false)) == "1000 | 2000 | 4000 | ", "a missing piece in the middle is read over");
	}
} // namespace

int main() {
	spdlog::register_logger(std::make_shared<spdlog::logger>("test", std::make_shared<spdlog::sinks::null_sink_st>()));
	std::filesystem::create_directories(folder);
	for (bool bz2 : {false, true}) {
		compressed = bz2;
		Example();
		Random();
		Formats();
		CutFiles();
		Errors();
	}
	std::filesystem::remove_all(folder);
	std::printf("%s (%d failures)\n", failures == 0 ? "PASS" : "FAIL", failures);
	return failures == 0 ? 0 : 1;
}
