/********************************************************************/
/*	ldfdump.cpp							    */
/*		Prints what is inside of pixie LDF files, and whether the    */
/*		spills in them are intact. No config file is needed.         */
/*								    */
/*		The files are decoded here and not with the translators, so  */
/*		that the numbers can be used to check the translators        */
/********************************************************************/

#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <ctime>
#include <exception>
#include <filesystem>
#include <fstream>
#include <limits>
#include <map>
#include <sstream>
#include <string>
#include <vector>

#include <boost/program_options.hpp>

#include <spdlog/fmt/fmt.h>
#include <spdlog/spdlog.h>

// An LDF file is a list of buffers of 8194 words. The first word is the type, the second the size.
// DATA buffers hold chunks : size in bytes (with these three words), chunks in the spill, chunk number, data.
// The last chunk of a spill is a short footer. Unused words are 0xFFFFFFFF.
constexpr size_t BUFFERWORDS = 8194;
constexpr size_t BUFFERBYTES = BUFFERWORDS * sizeof(uint32_t);
constexpr uint32_t PADDING = 0xFFFFFFFF;

enum BUFFERTYPE : uint32_t {
	HEAD = 1145128264,
	DATA = 1096040772,
	SCAL = 1279345491,
	DEAD = 1145128260,
	DIR = 542263620,
	PAC = 541278544,
	ENDFILE = 541478725
};

// The data of a spill is a list of records : size in words (with these two words), vsn, data
constexpr uint32_t MAXMODULEVSN = 14;
constexpr uint32_t CLOCKVSN = 1000;
constexpr uint32_t FOOTERVSN = 9999;
// GenScanor leaves out every record of this size
constexpr uint32_t SKIPPEDRECORDSIZE = 6;

constexpr size_t MAXWARNINGS = 25;

std::string BufferName(uint32_t type) {
	switch (type) {
	case HEAD:
		return "HEAD";
	case DATA:
		return "DATA";
	case SCAL:
		return "SCAL";
	case DEAD:
		return "DEAD";
	case DIR:
		return "DIR";
	case PAC:
		return "PAC";
	case ENDFILE:
		return "EOF";
	default:
		return fmt::format("0x{:08X}", type);
	}
}

struct DumpOptions {
	bool buffers = false;
	bool spills = false;
	bool hits = false;
	bool traces = false;
	uint64_t firstspill = 0;
	uint64_t lastspill = std::numeric_limits<uint64_t>::max();
	int module = -1;
	int channel = -1;
	uint64_t limit = std::numeric_limits<uint64_t>::max();
};

struct Hit {
	uint32_t crate;
	uint32_t slot;
	uint32_t channel;
	uint32_t headerlength; // words
	uint32_t tracelength;  // samples
	uint32_t energy;
	uint64_t timestamp; // clock ticks
	bool pileup;
	const uint32_t* trace;

	// the config file counts the modules from slot 2
	int Module() const {
		return static_cast<int>(this->slot) - 2;
	}

	uint32_t Words() const {
		return this->headerlength + this->tracelength / 2;
	}

	// returns false if the words can't be a hit
	bool Decode(const uint32_t* words, size_t available) {
		if (available < 4) {
			return false;
		}
		this->channel = words[0] & 0xF;
		this->slot = (words[0] >> 4) & 0xF;
		this->crate = (words[0] >> 8) & 0xF;
		this->headerlength = (words[0] >> 12) & 0x1F;
		this->pileup = (words[0] >> 31) != 0;
		this->timestamp = (static_cast<uint64_t>(words[2] & 0xFFFF) << 32) | words[1];
		this->energy = words[3] & 0xFFFF;
		this->tracelength = (words[3] >> 16) & 0x7FFF;
		if (this->headerlength < 4 or this->Words() > available) {
			return false;
		}
		// the event length has 13 bits in old firmware and 14 in new
		const uint32_t eventlength = (words[0] >> 17) & 0x3FFF;
		if (eventlength != this->Words() and (eventlength & 0x1FFF) != this->Words()) {
			return false;
		}
		this->trace = words + this->headerlength;
		return true;
	}
};

struct ChannelSummary {
	uint64_t hits = 0;
	uint64_t pileups = 0;
	uint64_t earliest = std::numeric_limits<uint64_t>::max();
	uint64_t latest = 0;
	uint32_t headerlengths = 0; // bit N is set if a header of N words was seen
	uint32_t shortesttrace = std::numeric_limits<uint32_t>::max();
	uint32_t longesttrace = 0;

	void Add(const Hit& hit) {
		++this->hits;
		this->pileups += hit.pileup;
		this->earliest = std::min(this->earliest, hit.timestamp);
		this->latest = std::max(this->latest, hit.timestamp);
		this->headerlengths |= (1u << hit.headerlength);
		this->shortesttrace = std::min(this->shortesttrace, hit.tracelength);
		this->longesttrace = std::max(this->longesttrace, hit.tracelength);
	}

	std::string HeaderLengths() const {
		std::string result;
		for (uint32_t ii = 0; ii < 32; ++ii) {
			if (this->headerlengths & (1u << ii)) {
				result += fmt::format("{}{}", result.empty() ? "" : ",", ii);
			}
		}
		return result;
	}

	std::string TraceLengths() const {
		if (this->shortesttrace == this->longesttrace) {
			return fmt::format("{}", this->longesttrace);
		}
		return fmt::format("{}-{}", this->shortesttrace, this->longesttrace);
	}
};

class LDFDumper {
public:
	explicit LDFDumper(const DumpOptions& options)
		: opts(options)
		, channels(16 * 16 * 16) {
	}

	// returns false if the file can't be read or isn't an LDF file
	bool ReadFile(const std::string& name) {
		std::error_code err;
		const auto size = std::filesystem::file_size(name, err);
		std::ifstream input(name, std::ios::binary);
		if (err or not input.good()) {
			spdlog::error("{} : can't be opened", name);
			return false;
		}
		this->filename = std::filesystem::path(name).filename().string();
		this->buffernumber = 0;
		std::map<uint32_t, uint64_t> buffercounts;
		std::vector<std::string> heads;

		std::vector<uint32_t> buffer(BUFFERWORDS);
		while (input.read(reinterpret_cast<char*>(buffer.data()), BUFFERBYTES)) {
			const auto type = buffer[0];
			if (this->buffernumber == 0 and type != DIR and type != HEAD and type != DATA) {
				spdlog::error("{} : isn't an LDF file, it starts with {}", name, BufferName(type));
				return false;
			}
			++buffercounts[type];
			std::string content;
			if (type == DATA) {
				content = this->ReadDataBuffer(buffer);
			} else {
				this->StartBreak();
				if (type == HEAD) {
					content = this->ReadHeadBuffer(buffer);
					heads.push_back(fmt::format("buffer {:>8} : {}", this->buffernumber, content));
				}
			}
			if (this->opts.buffers and this->MayPrint()) {
				spdlog::info("{} buffer {} : {} {}", this->filename, this->buffernumber, BufferName(type), content);
			}
			++this->buffernumber;
		}
		if (this->buffernumber == 0) {
			spdlog::error("{} : is too short to be an LDF file ({} bytes)", name, size);
			return false;
		}
		// the next file may carry on with the open spill
		this->StartBreak();

		this->filesummaries.push_back(fmt::format("{} : {} bytes, {} buffers", name, size, this->buffernumber));
		std::string counts;
		for (const auto& kv : buffercounts) {
			counts += fmt::format("{}{} {}", counts.empty() ? "" : ", ", kv.second, BufferName(kv.first));
		}
		this->filesummaries.push_back("    " + counts);
		for (const auto& head : heads) {
			this->filesummaries.push_back("    " + head);
		}
		const auto leftover = input.gcount();
		if (leftover != 0) {
			this->filesummaries.push_back(fmt::format("    the file is cut off, the last {} bytes aren't a whole buffer", leftover));
		}
		return true;
	}

	// call once after the last file
	void Finish() {
		this->inbreak = false;
		if (this->spillopen) {
			this->CloseCutSpill("the data ends");
		}
	}

	void PrintSummary() const {
		spdlog::info("");
		spdlog::info("Files");
		for (const auto& line : this->filesummaries) {
			spdlog::info("  {}", line);
		}

		spdlog::info("");
		spdlog::info("Breaks in the data : {}", this->breaks.size());
		for (const auto& line : this->breaks) {
			spdlog::info("  {}", line);
		}

		spdlog::info("");
		spdlog::info("Spills");
		spdlog::info("  complete                     : {}", this->completespills);
		spdlog::info("  cut off                      : {}", this->cutspills);
		spdlog::info("  without their first chunk    : {}", this->headlessspills);
		spdlog::info("  unreadable chunks            : {}", this->badchunks);
		spdlog::info("  unreadable records           : {}", this->badrecords);
		spdlog::info("  unknown records              : {}", this->unknownrecords);
		spdlog::info("  6 word records, not counted  : {} ({} of them look like one hit, GenScanor skips them too)", this->skippedrecords, this->skippedhits);
		if (this->clockrecords > 0) {
			spdlog::info("  clock records                : {}, from {} to {}", this->clockrecords, this->FormatClock(this->firstclock), this->FormatClock(this->lastclock));
		}
		if (not this->warnings.empty()) {
			spdlog::info("");
			spdlog::info("Problems : {}{}", this->numwarnings, this->numwarnings > this->warnings.size() ? fmt::format(", the first {} are", this->warnings.size()) : "");
			for (const auto& line : this->warnings) {
				spdlog::info("  {}", line);
			}
		}

		spdlog::info("");
		spdlog::info("Hits in complete spills (module as in the config file, timestamps in clock ticks)");
		spdlog::info("  {:>5} {:>6} {:>7} {:>12} {:>10} {:>16} {:>16} {:>12} {:>12}", "crate", "module", "channel", "hits", "pileups", "earliest", "latest", "header words", "trace length");
		uint64_t total = 0;
		uint64_t pileups = 0;
		for (size_t ii = 0; ii < this->channels.size(); ++ii) {
			const auto& chan = this->channels[ii];
			if (chan.hits == 0) {
				continue;
			}
			total += chan.hits;
			pileups += chan.pileups;
			spdlog::info("  {:>5} {:>6} {:>7} {:>12} {:>10} {:>16} {:>16} {:>12} {:>12}", ii / 256, static_cast<int>((ii / 16) % 16) - 2, ii % 16, chan.hits, chan.pileups, chan.earliest, chan.latest, chan.HeaderLengths(), chan.TraceLengths());
		}
		spdlog::info("  {:>20} {:>12} {:>10}", "total", total, pileups);
	}

private:
	const DumpOptions opts;

	std::string filename;
	uint64_t buffernumber = 0;
	uint64_t numprinted = 0;

	// the spill that is being put together
	bool spillopen = false;
	bool headless = false; // inside of a spill that has no first chunk
	uint32_t nextchunk = 0;
	uint32_t totalchunks = 0;
	uint64_t spillnumber = 0;
	std::string spillstart;
	std::vector<uint32_t> spilldata;

	// everything between two DATA buffers that isn't data
	bool seendata = false;
	bool inbreak = false;
	std::string breakstart;
	uint32_t runnumber = 0;
	uint32_t breakrunnumber = 0;

	std::vector<std::string> filesummaries;
	std::vector<std::string> breaks;
	std::vector<std::string> warnings;
	uint64_t numwarnings = 0;

	uint64_t completespills = 0;
	uint64_t cutspills = 0;
	uint64_t headlessspills = 0;
	uint64_t badchunks = 0;
	uint64_t badrecords = 0;
	uint64_t unknownrecords = 0;
	uint64_t skippedrecords = 0;
	uint64_t skippedhits = 0;
	uint64_t clockrecords = 0;
	time_t firstclock = 0;
	time_t lastclock = 0;
	std::vector<ChannelSummary> channels;

	bool MayPrint() {
		if (this->numprinted >= this->opts.limit) {
			return false;
		}
		++this->numprinted;
		return true;
	}

	std::string Position() const {
		return fmt::format("{} buffer {}", this->filename, this->buffernumber);
	}

	void Warn(const std::string& message) {
		this->Warn(this->Position(), message);
	}

	void Warn(const std::string& position, const std::string& message) {
		++this->numwarnings;
		if (this->warnings.size() < MAXWARNINGS) {
			this->warnings.push_back(fmt::format("{} : {}", position, message));
		}
	}

	static std::string FormatClock(time_t value) {
		const auto* local = std::localtime(&value);
		std::array<char, 64> text{};
		if (local == nullptr or std::strftime(text.data(), text.size(), "%Y-%m-%d %H:%M:%S", local) == 0) {
			return "an invalid time";
		}
		return text.data();
	}

	// fixed size text that is padded with spaces or zeros
	static std::string ReadText(const char* text, size_t size) {
		std::string result;
		for (size_t ii = 0; ii < size and text[ii] != '\0'; ++ii) {
			const bool printable = text[ii] >= ' ' and text[ii] <= '~';
			result += printable ? text[ii] : '?';
		}
		result.erase(result.find_last_not_of(' ') + 1);
		return result;
	}

	std::string ReadHeadBuffer(const std::vector<uint32_t>& buffer) {
		// type, size, facility (8), format (8), type (16), date (16), title (80), run number
		const auto* text = reinterpret_cast<const char*>(buffer.data());
		std::memcpy(&this->runnumber, text + 136, sizeof(this->runnumber));
		return fmt::format("run {}, \"{}\", {}", this->runnumber, ReadText(text + 56, 80), ReadText(text + 40, 16));
	}

	void StartBreak() {
		if (this->inbreak or not this->seendata) {
			return;
		}
		this->inbreak = true;
		this->breakstart = this->Position();
		this->breakrunnumber = this->runnumber;
	}

	// called with the first chunk after a break
	void EndBreak(uint32_t chunk, uint32_t total) {
		this->inbreak = false;
		std::string state;
		if (this->spillopen and chunk == this->nextchunk and total == this->totalchunks) {
			state = fmt::format("the spill continues with chunk {} of {}", chunk, total);
		} else if (this->spillopen) {
			state = fmt::format("DATA IS MISSING, expected chunk {} of {} but got {} of {}", this->nextchunk, this->totalchunks, chunk, total);
		} else if (chunk == 0) {
			state = "between two spills";
		} else if (this->headless) {
			state = fmt::format("inside of a spill without its first chunk, goes on with chunk {} of {}", chunk, total);
		} else {
			state = fmt::format("DATA IS MISSING, expected a new spill but got chunk {} of {}", chunk, total);
		}
		this->breaks.push_back(fmt::format("{} to {}, run {} to {} : {}", this->breakstart, this->Position(), this->breakrunnumber, this->runnumber, state));
	}

	// returns the list of chunks for --buffers
	std::string ReadDataBuffer(const std::vector<uint32_t>& buffer) {
		std::string content;
		size_t pos = 2;
		while (true) {
			while (pos < BUFFERWORDS and buffer[pos] == PADDING) {
				++pos;
			}
			if (pos + 3 > BUFFERWORDS) {
				break;
			}
			const auto bytes = buffer[pos];
			const auto total = buffer[pos + 1];
			const auto chunk = buffer[pos + 2];
			if (bytes < 12 or bytes % 4 != 0 or bytes / 4 > BUFFERWORDS - pos or chunk >= total) {
				++this->badchunks;
				this->Warn(fmt::format("unreadable chunk at word {}, size {} bytes, chunk {} of {}", pos, bytes, chunk, total));
				if (this->spillopen) {
					this->CloseCutSpill("an unreadable chunk");
				}
				content += " unreadable";
				break;
			}
			if (this->opts.buffers) {
				content += fmt::format("{}/{} ({} bytes) ", chunk, total, bytes);
			}
			this->AddChunk(chunk, total, buffer.data() + pos + 3, bytes / 4 - 3);
			pos += bytes / 4;
		}
		return content;
	}

	void AddChunk(uint32_t chunk, uint32_t total, const uint32_t* data, size_t words) {
		if (this->inbreak) {
			this->EndBreak(chunk, total);
		}
		if (this->spillopen and (chunk != this->nextchunk or total != this->totalchunks)) {
			this->CloseCutSpill(fmt::format("chunk {} of {}", chunk, total));
		}
		if (chunk == 0) {
			this->spillopen = true;
			this->headless = false;
			this->totalchunks = total;
			this->spilldata.clear();
			this->spillstart = this->Position();
		} else if (not this->spillopen) {
			if (not this->headless) {
				++this->headlessspills;
				this->headless = true;
				// a file that starts inside of a spill is normal
				if (this->seendata) {
					this->Warn(fmt::format("got chunk {} of {} without the first chunk of the spill", chunk, total));
				}
			}
			if (chunk == total - 1) {
				this->headless = false;
			}
			this->seendata = true;
			return;
		}
		this->seendata = true;
		this->nextchunk = chunk + 1;
		this->spilldata.insert(this->spilldata.end(), data, data + words);
		if (this->nextchunk == this->totalchunks) {
			this->CloseCompleteSpill();
		}
	}

	bool IsSelected(uint64_t spill) const {
		return spill >= this->opts.firstspill and spill <= this->opts.lastspill;
	}

	bool IsSelected(const Hit& hit) const {
		return (this->opts.module < 0 or hit.Module() == this->opts.module) and (this->opts.channel < 0 or static_cast<int>(hit.channel) == this->opts.channel);
	}

	// the hits of a spill that isn't complete are never used
	void CloseCutSpill(const std::string& reason) {
		++this->cutspills;
		this->Warn(this->spillstart, fmt::format("spill {} is cut off after {} of {} chunks, followed by : {}", this->spillnumber, this->nextchunk, this->totalchunks, reason));
		if (this->opts.spills and this->IsSelected(this->spillnumber) and this->MayPrint()) {
			spdlog::info("spill {} : {}, {} of {} chunks, {} bytes, CUT OFF", this->spillnumber, this->spillstart, this->nextchunk, this->totalchunks, this->spilldata.size() * sizeof(uint32_t));
		}
		this->spillopen = false;
		++this->spillnumber;
	}

	void CloseCompleteSpill() {
		++this->completespills;
		uint64_t hits = 0;
		uint64_t earliest = std::numeric_limits<uint64_t>::max();
		uint64_t latest = 0;
		const bool printhits = this->opts.hits and this->IsSelected(this->spillnumber);

		const auto size = this->spilldata.size();
		size_t pos = 0;
		while (pos + 2 <= size) {
			if (this->spilldata[pos] == PADDING) {
				++pos;
				continue;
			}
			const auto* record = this->spilldata.data() + pos;
			const auto length = record[0];
			const auto vsn = record[1];
			if (length < 2 or length > size - pos) {
				++this->badrecords;
				this->Warn(fmt::format("spill {} has an unreadable record of {} words with vsn {}", this->spillnumber, length, vsn));
				break;
			}
			if (vsn == FOOTERVSN) {
				break;
			}
			pos += length;

			Hit hit;
			if (length == SKIPPEDRECORDSIZE) {
				++this->skippedrecords;
				this->skippedhits += vsn < MAXMODULEVSN and hit.Decode(record + 2, 4);
			} else if (vsn < MAXMODULEVSN) {
				for (uint32_t word = 2; word < length; word += hit.Words()) {
					if (not hit.Decode(record + word, length - word)) {
						++this->badrecords;
						this->Warn(fmt::format("spill {} vsn {} has an unreadable hit at word {} of {}", this->spillnumber, vsn, word, length));
						break;
					}
					++hits;
					earliest = std::min(earliest, hit.timestamp);
					latest = std::max(latest, hit.timestamp);
					this->channels[hit.crate * 256 + hit.slot * 16 + hit.channel].Add(hit);
					if (printhits and this->IsSelected(hit) and this->MayPrint()) {
						this->PrintHit(hit);
					}
				}
			} else if (vsn == CLOCKVSN and length >= 4) {
				time_t value = 0;
				std::memcpy(&value, record + 2, sizeof(value));
				if (this->clockrecords == 0) {
					this->firstclock = value;
				}
				this->lastclock = value;
				++this->clockrecords;
			} else {
				++this->unknownrecords;
				this->Warn(fmt::format("spill {} has a record of {} words with the unknown vsn {}", this->spillnumber, length, vsn));
			}
		}

		if (this->opts.spills and this->IsSelected(this->spillnumber) and this->MayPrint()) {
			const auto times = hits > 0 ? fmt::format(", timestamps {} to {}", earliest, latest) : "";
			spdlog::info("spill {} : {}, {} chunks, {} bytes, {} hits{}", this->spillnumber, this->spillstart, this->totalchunks, size * sizeof(uint32_t), hits, times);
		}
		this->spillopen = false;
		++this->spillnumber;
	}

	void PrintHit(const Hit& hit) const {
		std::string trace;
		if (this->opts.traces) {
			for (uint32_t ii = 0; ii < hit.tracelength / 2; ++ii) {
				trace += fmt::format(" {} {}", hit.trace[ii] & 0xFFFF, hit.trace[ii] >> 16);
			}
		}
		spdlog::info("spill {} crate {} module {} channel {} energy {} timestamp {} pileup {} tracelength {}{}", this->spillnumber, hit.crate, hit.Module(), hit.channel, hit.energy, hit.timestamp, hit.pileup ? 1 : 0, hit.tracelength, trace);
	}
};

int main(int argc, char* argv[]) {
	DumpOptions opts;
	std::vector<std::string> files;

	// clang-format off
	boost::program_options::options_description cmdline_options("Generic Options");
	cmdline_options.add_options()
		("file,f", boost::program_options::value<std::vector<std::string>>(&files)->multitoken(),
				"ldf files, in the order they were written")
		("buffers", "print every buffer and the chunks in it")
		("spills", "print every spill")
		("hits", "print every hit")
		("traces", "print every hit with its trace")
		("first-spill", boost::program_options::value<uint64_t>(&opts.firstspill), "first spill to print, they are counted from 0")
		("last-spill", boost::program_options::value<uint64_t>(&opts.lastspill), "last spill to print")
		("module", boost::program_options::value<int>(&opts.module), "only print the hits of this module")
		("channel", boost::program_options::value<int>(&opts.channel), "only print the hits of this channel")
		("limit", boost::program_options::value<uint64_t>(&opts.limit), "print at most this many lines, the summary always covers everything")
		("help,h", "produce this message");
	// clang-format on

	boost::program_options::positional_options_description p;
	p.add("file", -1);

	spdlog::set_pattern("%v");
	try {
		boost::program_options::variables_map vm;
		store(boost::program_options::command_line_parser(argc, argv).options(cmdline_options).positional(p).run(), vm);
		notify(vm);
		if (vm.count("help") or files.empty()) {
			std::ostringstream help;
			help << cmdline_options;
			spdlog::info("Usage : {} file.ldf [more files] [options]", argv[0]);
			spdlog::info("Prints a summary of pixie LDF files, for both the ldf and the pacman_ldf format of GenScanor\n");
			spdlog::info("{}", help.str());
			spdlog::info("Timestamps are in clock ticks, as the files don't hold the frequency of the modules.");
			spdlog::info("Energies are all 16 bits, some firmware only uses the lower 15 for the energy.");
			return vm.count("help") ? EXIT_SUCCESS : EXIT_FAILURE;
		}
		opts.buffers = vm.count("buffers") > 0;
		opts.spills = vm.count("spills") > 0;
		opts.traces = vm.count("traces") > 0;
		opts.hits = opts.traces or vm.count("hits") > 0;
	} catch (const std::exception& e) {
		spdlog::error(e.what());
		return EXIT_FAILURE;
	}

	LDFDumper dumper(opts);
	bool allread = true;
	bool anyread = false;
	for (const auto& file : files) {
		const bool good = dumper.ReadFile(file);
		allread = allread and good;
		anyread = anyread or good;
	}
	if (not anyread) {
		return EXIT_FAILURE;
	}
	dumper.Finish();
	dumper.PrintSummary();
	return allread ? EXIT_SUCCESS : EXIT_FAILURE;
}
