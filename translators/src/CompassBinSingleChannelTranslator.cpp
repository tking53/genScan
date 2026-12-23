#include <algorithm>
#include <cerrno>
#include <charconv>
#include <chrono>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <map>
#include <regex>
#include <set>
#include <stdexcept>

#include "BitDecoder.hpp"
#include "CompassBinSingleChannelTranslator.hpp"
#include "Translator.hpp"

namespace {
	constexpr size_t HEADERSIZE = sizeof(uint16_t);
	constexpr size_t STARTSIZE = 2 * sizeof(uint16_t) + sizeof(uint64_t); // board, channel, timestamp
	constexpr size_t BUFFERSIZE = 1 << 18;

	/// one input file, from its name and first two bytes
	struct FileInfo {
		std::string path;
		std::uintmax_t size = 0;
		std::string run; ///< run name, without the number of the piece
		unsigned int piece = 0; ///< 0 for the file with the header
		uint16_t header = 0;
	};

	template<typename T>
	T Take(const char*& pos) {
		T value;
		std::memcpy(&value, pos, sizeof(T));
		pos += sizeof(T);
		return value;
	}
} // namespace

CompassBinSingleChannelTranslator::ChannelReader::ChannelReader()
	: nextfile(0)
	, buffer(BUFFERSIZE)
	, fixedsize(0)
	, board(0)
	, channel(0)
	, timestamp(0)
	, numhits(0)
	, numbackwards(0) {
}

CompassBinSingleChannelTranslator::CompassBinSingleChannelTranslator(const std::string& log, const std::string& translatorname)
	: Translator(log, translatorname) {
	this->TotalBytes = 0;
	this->BytesRead = 0;
	this->NextReport = 0;
	this->Started = false;
	this->Finished = false;
	this->Compressed = false;
}

CompassBinSingleChannelTranslator::~CompassBinSingleChannelTranslator() {
	for (const auto& c : this->Channels) {
		this->console->info("{} : {} hits", c->name, c->numhits);
		if (c->numbackwards > 0) {
			this->console->error("{} : {} hits are earlier than the hit before them, events around them can be wrong", c->name, c->numbackwards);
		}
	}
	if (this->Finished) {
		// the files are not read through CurrentFile, tell the base class that everything was read
		this->CurrentFile->setstate(std::ios::eofbit);
		this->CurrentFileIndex = this->NumTotalFiles;
	}
}

void CompassBinSingleChannelTranslator::FinalizeFiles() {
	if (this->KeepFileOrder) {
		this->console->warn("--in-order has no effect, the hits of all files are read in time order");
	}
	this->FindChannels();
	Translator::FinalizeFiles();

	for (auto& c : this->Channels) {
		if (this->ReadNextStart(*c)) {
			this->Heap.push_back(c.get());
		}
	}
	std::make_heap(this->Heap.begin(), this->Heap.end(), IsLater);
	this->NextReport = this->TotalBytes / 10;
}

void CompassBinSingleChannelTranslator::FindChannels() {
	// DataR_CH0@DT5730S_14693_run_150, later pieces of a split file have _1, _2, ... at the end
	const std::regex pattern("(.*)_CH(\\d+)@([^_]+_\\d+)_(.+)");
	std::map<std::pair<std::string, int>, std::vector<FileInfo>> found; // digitizer and channel
	std::set<std::string> datatypes;
	std::set<std::string> runs;

	for (size_t ii = 0; ii < this->InputFiles.size(); ++ii) {
		FileInfo info;
		info.path = this->InputFiles[ii];
		info.size = this->FileSizes[ii];
		const std::string stem = std::filesystem::path(Decompress::Uncompressed(info.path)).stem().string();
		std::smatch match;
		if (not std::regex_match(stem, match, pattern)) {
			throw std::runtime_error(info.path + " is not a CoMPASS file of a single channel, the name should look like DataR_CH0@DT5730S_14693_run_1.BIN");
		}
		this->Compressed = this->Compressed or Decompress::IsCompressed(info.path, this->DecompressMode);
		auto input = Decompress::Open(info.path, this->DecompressMode);
		if (not *input) {
			throw std::runtime_error("Unable to open " + info.path + " : " + std::strerror(errno));
		}
		input->read(reinterpret_cast<char*>(&info.header), HEADERSIZE);
		if (input->gcount() < static_cast<std::streamsize>(HEADERSIZE)) {
			this->console->warn("{} is empty", info.path);
			continue;
		}

		info.run = match[4].str();
		if ((info.header & 0xFFF0) != 0xCAE0) {
			// no header, so this is a later piece and the number is not part of the run name
			const auto separator = info.run.rfind('_');
			const char* last = info.run.data() + info.run.size();
			const char* first = separator == std::string::npos ? last : info.run.data() + separator + 1;
			const auto [end, error] = std::from_chars(first, last, info.piece);
			if (error != std::errc() or end != last or info.piece == 0) {
				throw std::runtime_error(info.path + " has no CoMPASS header and no number of a split file at the end of its name");
			}
			info.run.resize(separator);
		}
		datatypes.insert(match[1].str());
		runs.insert(info.run);
		found[{match[3].str(), std::stoi(match[2])}].push_back(info);
	}

	auto list = [](const std::set<std::string>& names) {
		std::string result;
		for (const auto& n : names) {
			result += (result.empty() ? "" : ", ") + n;
		}
		return result;
	};
	if (runs.size() > 1) {
		throw std::runtime_error("The files are from more than one run : " + list(runs) + ". Only one run can be scanned at a time");
	}
	if (datatypes.size() > 1) {
		throw std::runtime_error("The files have more than one type of CoMPASS data : " + list(datatypes) + ". These can have the same hits, use only one of them");
	}

	this->InputFiles.clear();
	this->FileSizes.clear();
	for (auto& [key, pieces] : found) {
		std::sort(pieces.begin(), pieces.end(), [](const auto& a, const auto& b) { return a.piece < b.piece; });

		auto reader = std::make_unique<ChannelReader>();
		reader->name = "CH" + std::to_string(key.second) + "@" + key.first;
		if (pieces.front().piece != 0) {
			throw std::runtime_error("The first file of " + reader->name + " is missing (the one without a number at the end), only that one has the header");
		}
		for (size_t ii = 0; ii < pieces.size(); ++ii) {
			if (ii > 0 and pieces[ii].piece == pieces[ii - 1].piece) {
				throw std::runtime_error(pieces[ii - 1].path + " and " + pieces[ii].path + " are the same part of " + reader->name);
			}
			if (ii > 0 and pieces[ii].piece != pieces[ii - 1].piece + 1) {
				this->console->warn("{} : files are missing between {} and {}, there are no hits for that time", reader->name,
						    std::filesystem::path(pieces[ii - 1].path).filename().string(), std::filesystem::path(pieces[ii].path).filename().string());
			}
			reader->files.push_back(pieces[ii].path);
			reader->sizes.push_back(pieces[ii].size);
			this->InputFiles.push_back(pieces[ii].path);
			this->FileSizes.push_back(pieces[ii].size);
			this->TotalBytes += pieces[ii].size;
		}

		reader->decoder.SetBits(pieces.front().header);
		reader->fixedsize = (reader->decoder.HasBit0() ? sizeof(uint16_t) : 0) // energy
				    + (reader->decoder.HasBit1() ? sizeof(double) : 0) // calibrated energy
				    + (reader->decoder.HasBit2() ? sizeof(uint16_t) : 0) // short energy
				    + sizeof(uint32_t) // flags
				    + (reader->decoder.HasBit3() ? sizeof(uint8_t) + sizeof(uint32_t) : 0); // waveform code, number of samples
		this->Channels.push_back(std::move(reader));
	}

	this->console->info("{} channels in {} files", this->Channels.size(), this->InputFiles.size());
	for (const auto& c : this->Channels) {
		this->console->info("{}", c->name);
		for (const auto& f : c->files) {
			this->console->info("    {}", f);
		}
	}
}

bool CompassBinSingleChannelTranslator::OpenNextPiece(ChannelReader& c) {
	if (c.input) {
		Decompress::Close(*c.input);
		c.input.reset();
	}
	if (c.nextfile == c.files.size()) {
		return false;
	}
	const auto& file = c.files[c.nextfile];
	if (c.nextfile > 0) {
		this->console->info("{} : next file {}", c.name, std::filesystem::path(file).filename().string());
	}
	c.input = Decompress::Open(file, this->DecompressMode, &c.buffer);
	if (not *c.input) {
		throw std::runtime_error("Unable to open " + file + " : " + std::strerror(errno));
	}
	if (c.nextfile == 0) {
		c.input->ignore(HEADERSIZE);
		this->BytesRead += HEADERSIZE;
	}
	++(c.nextfile);
	return true;
}

void CompassBinSingleChannelTranslator::SkipCutHit(ChannelReader& c, std::streamsize bytes) {
	this->console->warn("{} ends inside of a hit, that hit is left out", c.files[c.nextfile - 1]);
	this->BytesRead += bytes;
}

bool CompassBinSingleChannelTranslator::ReadNextStart(ChannelReader& c) {
	// the end of a file is found by reading : the size of a compressed file says nothing about the data in it
	char start[STARTSIZE];
	while (true) {
		if (c.input) {
			c.input->read(start, STARTSIZE);
			const auto got = c.input->gcount();
			if (got == static_cast<std::streamsize>(STARTSIZE)) {
				break;
			}
			if (got > 0) {
				this->SkipCutHit(c, got);
			}
		}
		if (not this->OpenNextPiece(c)) {
			return false;
		}
	}
	this->BytesRead += STARTSIZE;

	const char* pos = start;
	c.board = Take<uint16_t>(pos);
	c.channel = Take<uint16_t>(pos);
	const auto previous = c.timestamp;
	c.timestamp = Take<uint64_t>(pos);
	if (c.timestamp < previous) {
		if (c.numbackwards == 0) {
			this->console->critical("{} : timestamp out of order current : {}, previous : {}", c.name, c.timestamp, previous);
		}
		++(c.numbackwards);
	}
	return true;
}

bool CompassBinSingleChannelTranslator::ReadHit(ChannelReader& c, boost::container::devector<PhysicsData>& RawEvents) {
	char fixed[2 * sizeof(uint16_t) + sizeof(double) + 2 * sizeof(uint32_t) + sizeof(uint8_t)];
	c.input->read(fixed, c.fixedsize);
	if (c.input->gcount() < static_cast<std::streamsize>(c.fixedsize)) {
		this->SkipCutHit(c, c.input->gcount());
		return false;
	}
	this->BytesRead += c.fixedsize;

	const char* pos = fixed;
	const uint16_t energy = c.decoder.HasBit0() ? Take<uint16_t>(pos) : 0;
	if (c.decoder.HasBit1()) {
		pos += sizeof(double); // calibrated by CoMPASS, GenScanor uses its own calibration
	}
	const uint16_t energyshort = c.decoder.HasBit2() ? Take<uint16_t>(pos) : 0;
	const uint32_t flags = Take<uint32_t>(pos);
	uint32_t numsamples = 0;
	if (c.decoder.HasBit3()) {
		pos += sizeof(uint8_t); // waveform code
		numsamples = Take<uint32_t>(pos);
	}
	const std::streamsize tracesize = static_cast<std::streamsize>(numsamples) * sizeof(uint16_t);

	const double timestampns = c.timestamp * 1.0e-3;
	// built directly in the list, a temporary PhysicsData would have to be moved in
	RawEvents.emplace_back(0, 0, 0, c.board, c.channel,
			       this->CMap->GetGlobalBoardID(0, c.board),
			       this->CMap->GetGlobalChanID(0, c.board, c.channel),
			       energy, c.timestamp / 1000);
	auto& hit = RawEvents.back();
	hit.SetTimeStamp(timestampns);
	hit.SetCFDTimeStamp(timestampns);
	if (c.decoder.HasBit2()) {
		// store the short energy within the QDC sum
		hit.SetQDCSumLength(1);
		hit.SetRawQDCValue(0, energyshort);
	}
	hit.SetPileup((flags & 0x8000) != 0);
	// the input is saturating (trace out of range), or the energy within the gate is
	hit.SetSaturation((flags & 0x400) != 0 or (flags & 0x80) != 0);
	if (c.decoder.HasBit3()) {
		hit.SetRawTraceLength(numsamples);
		c.input->read(reinterpret_cast<char*>(hit.GetRawTraceData().data()), tracesize);
		if (c.input->gcount() < tracesize) {
			this->SkipCutHit(c, c.input->gcount());
			RawEvents.pop_back();
			return false;
		}
		this->BytesRead += tracesize;
	}
	++(c.numhits);
	return true;
}

bool CompassBinSingleChannelTranslator::IsLater(const ChannelReader* a, const ChannelReader* b) {
	if (a->timestamp != b->timestamp) {
		return a->timestamp > b->timestamp;
	}
	// equal times : always the same order
	return a->board != b->board ? a->board > b->board : a->channel > b->channel;
}

void CompassBinSingleChannelTranslator::ReportProgress() {
	const double elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - this->FirstFileStart).count();
	if (this->Compressed) {
		// the size of the data in a compressed file is not known
		this->console->info("{:.2f} GB of data read in {:.1f} min", this->BytesRead * 1.0e-9, elapsed / 60.0);
		this->NextReport = this->BytesRead + std::max<std::uintmax_t>(1, this->TotalBytes / 10);
		return;
	}
	const double fraction = static_cast<double>(this->BytesRead) / this->TotalBytes;
	this->console->info("{:.0f}% of {:.2f} GB read in {:.1f} min, estimated time remaining : {:.1f} min", 100.0 * fraction, this->TotalBytes * 1.0e-9, elapsed / 60.0, elapsed * (1.0 - fraction) / fraction / 60.0);
	while (this->NextReport <= this->BytesRead) {
		this->NextReport += std::max<std::uintmax_t>(1, this->TotalBytes / 10);
	}
}

Translator::TRANSLATORSTATE CompassBinSingleChannelTranslator::Parse(boost::container::devector<PhysicsData>& RawEvents) {
	if (not this->Started) {
		this->Started = true;
		this->FirstFileStart = std::chrono::steady_clock::now();
	}

	this->correlator->Clear();
	while (not this->Heap.empty()) {
		// Every hit that is left is later than the event. So the earliest one is the closest to the event, when it is
		// outside of the window all the others are as well. It stays with its channel and starts the next event.
		ChannelReader* c = this->Heap.front();
		if (not this->correlator->IsWithinCorrelationWindow(c->timestamp * 1.0e-3, 0, c->board, c->channel)) {
			return Translator::TRANSLATORSTATE::PARSING;
		}

		std::pop_heap(this->Heap.begin(), this->Heap.end(), IsLater);
		const bool complete = this->ReadHit(*c, RawEvents);
		if (complete) {
#ifdef TRANSLATOR_DEBUG
			this->console->debug("{}", RawEvents.back());
#endif
		} else if (RawEvents.empty()) {
			// the event was started with the time of a hit that is cut off
			this->correlator->Clear();
		}
		if (this->ReadNextStart(*c)) {
			std::push_heap(this->Heap.begin(), this->Heap.end(), IsLater);
		} else {
			this->Heap.pop_back();
		}
		if (this->BytesRead >= this->NextReport and (this->Compressed or this->BytesRead < this->TotalBytes)) {
			this->ReportProgress();
		}
	}
	this->Finished = true;
	return Translator::TRANSLATORSTATE::COMPLETE;
}
