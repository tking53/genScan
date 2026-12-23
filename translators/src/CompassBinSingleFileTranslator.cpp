#include <algorithm>
#include <cerrno>
#include <chrono>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <stdexcept>

#include <spdlog/fmt/fmt.h>

#include "BitDecoder.hpp"
#include "CompassBinSingleFileTranslator.hpp"
#include "Translator.hpp"

namespace {
	constexpr size_t HEADERSIZE = sizeof(uint16_t);
	constexpr size_t STARTSIZE = 2 * sizeof(uint16_t) + sizeof(uint64_t); // board, channel, timestamp
	constexpr size_t BUFFERSIZE = 1 << 18;

	bool IsHeader(uint16_t word) {
		return (word & 0xFFF0) == 0xCAE0;
	}

	template<typename T>
	T Take(const char*& pos) {
		T value;
		std::memcpy(&value, pos, sizeof(T));
		pos += sizeof(T);
		return value;
	}
} // namespace

CompassBinSingleFileTranslator::BoardQueue::BoardQueue(uint16_t number)
	: board(number)
	, lastread(0)
	, numhits(0)
	, numread(0)
	, numbackwards(0)
	, numlate(0) {
}

CompassBinSingleFileTranslator::CompassBinSingleFileTranslator(const std::string& log, const std::string& translatorname)
	: Translator(log, translatorname) {
	this->NumWaiting = 0;
	this->Buffer.resize(BUFFERSIZE);
	this->NextFile = 0;
	this->BytesLeft = 0;
	this->Header = 0;
	this->FixedSize = 0;
	this->LastUsed = 0.0;
	this->TotalBytes = 0;
	this->BytesRead = 0;
	this->NextReport = 0;
	this->Started = false;
	this->EndOfFiles = false;
	this->Finished = false;
	this->Warned = false;
}

CompassBinSingleFileTranslator::~CompassBinSingleFileTranslator() {
	for (const auto& b : this->Boards) {
		this->console->info("board {} : {} hits", b->board, b->numread);
		if (b->numbackwards > 0) {
			this->console->error("board {} : {} hits are earlier than the hit of the board before them, events around them can be wrong", b->board, b->numbackwards);
		}
		if (b->numlate > 0) {
			this->console->error("board {} : {} hits came after a later hit of another board was used, events around them can be wrong", b->board, b->numlate);
		}
		if (not b->hits.empty()) {
			this->console->error("board {} : {} hits were not used", b->board, b->hits.size());
		}
	}
	if (this->Finished) {
		// the files are not read through CurrentFile, tell the base class that everything was read
		this->CurrentFile.setstate(std::ios::eofbit);
		this->CurrentFileIndex = this->NumTotalFiles;
	}
}

void CompassBinSingleFileTranslator::FinalizeFiles() {
	if (this->KeepFileOrder) {
		this->console->info("Reading the files in the order they were given");
	} else {
		// NAME.BIN, NAME_1.BIN, NAME_2.BIN, ... : by the length of the name, then by the number at its end
		this->console->info("Sorting Files for Compass");
		std::vector<size_t> order(this->InputFiles.size());
		for (size_t ii = 0; ii < order.size(); ++ii) {
			order[ii] = ii;
		}
		auto number = [](const std::string& stem) {
			const auto separator = stem.rfind('_');
			const std::string end = separator == std::string::npos ? "" : stem.substr(separator + 1);
			return (not end.empty() and std::all_of(end.begin(), end.end(), ::isdigit)) ? std::stoull(end) : 0ULL;
		};
		std::stable_sort(order.begin(), order.end(), [&](size_t a, size_t b) {
			const auto stem_a = std::filesystem::path(this->InputFiles[a]).stem().string();
			const auto stem_b = std::filesystem::path(this->InputFiles[b]).stem().string();
			if (stem_a.length() != stem_b.length()) {
				return stem_a.length() < stem_b.length();
			}
			return number(stem_a) < number(stem_b);
		});
		std::vector<std::string> files;
		std::vector<std::uintmax_t> sizes;
		for (auto ii : order) {
			files.push_back(this->InputFiles[ii]);
			sizes.push_back(this->FileSizes[ii]);
		}
		this->InputFiles = files;
		this->FileSizes = sizes;
	}
	this->console->info("Here is the order we will process the files");
	for (const auto& f : this->InputFiles) {
		this->console->info("{}", f);
	}
	Translator::FinalizeFiles();

	if (this->InputFiles.empty()) {
		this->EndOfFiles = true;
		return;
	}
	for (auto size : this->FileSizes) {
		this->TotalBytes += size;
	}
	std::ifstream first(this->InputFiles.front(), std::ifstream::binary);
	if (not first.read(reinterpret_cast<char*>(&this->Header), HEADERSIZE) or not IsHeader(this->Header)) {
		throw std::runtime_error(this->InputFiles.front() + " has no CoMPASS header, it has to be the first file of the run");
	}
	this->Decoder.SetBits(this->Header);
	this->FixedSize = (this->Decoder.HasBit0() ? sizeof(uint16_t) : 0) // energy
			  + (this->Decoder.HasBit1() ? sizeof(double) : 0) // calibrated energy
			  + (this->Decoder.HasBit2() ? sizeof(uint16_t) : 0) // short energy
			  + sizeof(uint32_t) // flags
			  + (this->Decoder.HasBit3() ? sizeof(uint8_t) + sizeof(uint32_t) : 0); // waveform code, number of samples
	this->CountHits();
	this->Rewind();
	this->NextReport = this->TotalBytes / 10;
}

void CompassBinSingleFileTranslator::Rewind() {
	if (this->Input.is_open()) {
		this->Input.close();
	}
	this->NextFile = 0;
	this->BytesLeft = 0;
	this->BytesRead = 0;
	this->EndOfFiles = false;
}

void CompassBinSingleFileTranslator::CountHits() {
	const auto start = std::chrono::steady_clock::now();
	this->Rewind();
	while (this->ReadHit(true)) {
	}
	std::sort(this->Boards.begin(), this->Boards.end(), [](const auto& a, const auto& b) { return a->board < b->board; });
	this->NumWaiting = 0;
	std::string summary;
	for (const auto& b : this->Boards) {
		if (b->numhits > 0) {
			++(this->NumWaiting);
		}
		summary += fmt::format("{}board {} : {} hits", summary.empty() ? "" : ", ", b->board, b->numhits);
	}
	const double elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
	this->console->info("First pass over {:.2f} GB in {:.1f} s : {} boards, {}", this->TotalBytes * 1.0e-9, elapsed, this->Boards.size(), summary);
}

bool CompassBinSingleFileTranslator::OpenNextPiece() {
	if (this->Input.is_open()) {
		this->Input.close();
	}
	while (this->NextFile < this->InputFiles.size()) {
		const auto& file = this->InputFiles[this->NextFile];
		if (this->NextFile > 0) {
			this->console->info("next file {}", std::filesystem::path(file).filename().string());
		}
		this->Input.clear();
		this->Input.rdbuf()->pubsetbuf(this->Buffer.data(), this->Buffer.size()); // only has an effect before the file is opened
		this->Input.open(file, std::ifstream::binary);
		if (not this->Input.is_open()) {
			throw std::runtime_error("Unable to open " + file + " : " + std::strerror(errno));
		}
		this->BytesLeft = this->FileSizes[this->NextFile];
		++(this->NextFile);
		// the first piece starts with the header; a hit starts with the board number, which is never a header
		uint16_t word = 0;
		if (this->BytesLeft >= HEADERSIZE and this->Input.read(reinterpret_cast<char*>(&word), HEADERSIZE) and IsHeader(word)) {
			if (word != this->Header) {
				throw std::runtime_error(file + " has another CoMPASS header than the first file, the files are not from one run");
			}
			if (this->NextFile > 1 and not this->Warned) {
				// only the first file of a run has the header : this is most likely another run, which is not separated
				this->console->warn("{} starts with a CoMPASS header like the first file of a run, all files are read as one run : scan one run at a time", file);
				this->Warned = true;
			}
			this->BytesLeft -= HEADERSIZE;
			this->BytesRead += HEADERSIZE;
		} else {
			this->Input.clear();
			this->Input.seekg(0);
		}
		if (this->BytesLeft > 0) {
			return true;
		}
		this->Input.close();
	}
	return false;
}

void CompassBinSingleFileTranslator::SkipCutHit(bool quiet) {
	if (not quiet) {
		this->console->warn("{} ends inside of a hit, that hit is left out", this->InputFiles[this->NextFile - 1]);
	}
	this->BytesRead += this->BytesLeft;
	this->BytesLeft = 0;
}

bool CompassBinSingleFileTranslator::ReadHit(bool count) {
	while (this->BytesLeft < STARTSIZE) {
		if (this->BytesLeft > 0) {
			this->SkipCutHit(count);
		}
		if (not this->OpenNextPiece()) {
			this->EndOfFiles = true;
			return false;
		}
	}
	char start[STARTSIZE];
	if (not this->Input.read(start, STARTSIZE)) {
		throw std::runtime_error("Unable to read " + this->InputFiles[this->NextFile - 1]);
	}
	this->BytesLeft -= STARTSIZE;
	this->BytesRead += STARTSIZE;
	const char* pos = start;
	const uint16_t board = Take<uint16_t>(pos);
	const uint16_t channel = Take<uint16_t>(pos);
	const uint64_t timestamp = Take<uint64_t>(pos); // ps

	if (this->BytesLeft < this->FixedSize) {
		this->SkipCutHit(count);
		return true;
	}
	char fixed[2 * sizeof(uint16_t) + sizeof(double) + 2 * sizeof(uint32_t) + sizeof(uint8_t)];
	if (not this->Input.read(fixed, this->FixedSize)) {
		throw std::runtime_error("Unable to read " + this->InputFiles[this->NextFile - 1]);
	}
	this->BytesLeft -= this->FixedSize;
	this->BytesRead += this->FixedSize;
	pos = fixed;
	const uint16_t energy = this->Decoder.HasBit0() ? Take<uint16_t>(pos) : 0;
	if (this->Decoder.HasBit1()) {
		pos += sizeof(double); // calibrated by CoMPASS, GenScanor uses its own calibration
	}
	const uint16_t energyshort = this->Decoder.HasBit2() ? Take<uint16_t>(pos) : 0;
	const uint32_t flags = Take<uint32_t>(pos);
	uint32_t numsamples = 0;
	if (this->Decoder.HasBit3()) {
		pos += sizeof(uint8_t); // waveform code
		numsamples = Take<uint32_t>(pos);
	}
	const std::uintmax_t tracesize = static_cast<std::uintmax_t>(numsamples) * sizeof(uint16_t);
	if (this->BytesLeft < tracesize) {
		this->SkipCutHit(count);
		return true;
	}

	auto found = this->BoardIndex.find(board);
	if (count) {
		// the first pass : only the board and the number of its hits, the trace is skipped
		if (found == this->BoardIndex.end()) {
			this->Boards.push_back(std::make_unique<BoardQueue>(board));
			found = this->BoardIndex.emplace(board, this->Boards.back().get()).first;
		}
		++(found->second->numhits);
		this->Input.ignore(static_cast<std::streamsize>(tracesize));
		this->BytesLeft -= tracesize;
		this->BytesRead += tracesize;
		return true;
	}
	if (found == this->BoardIndex.end()) {
		throw std::runtime_error("board " + std::to_string(board) + " was not in the files in the first pass, the files changed while they were read");
	}
	BoardQueue& b = *(found->second);
	if (timestamp < b.lastread) {
		if (b.numbackwards == 0) {
			this->console->critical("board {} : timestamp out of order current : {}, previous : {}", board, timestamp, b.lastread);
		}
		++(b.numbackwards);
	}
	b.lastread = timestamp;

	const double timestampns = timestamp * 1.0e-3;
	if (timestampns < this->LastUsed) {
		++(b.numlate);
	}
	// built directly in the queue, a temporary PhysicsData would have to be moved in
	b.hits.emplace_back(0, 0, 0, board, channel,
			    this->CMap->GetGlobalBoardID(0, board),
			    this->CMap->GetGlobalChanID(0, board, channel),
			    energy, timestamp / 1000);
	auto& hit = b.hits.back();
	hit.SetTimeStamp(timestampns);
	hit.SetCFDTimeStamp(timestampns);
	if (this->Decoder.HasBit2()) {
		// store the short energy within the QDC sum
		hit.SetQDCSumLength(1);
		hit.SetRawQDCValue(0, energyshort);
	}
	hit.SetPileup((flags & 0x8000) != 0);
	// the input is saturating (trace out of range), or the energy within the gate is
	hit.SetSaturation((flags & 0x400) != 0 or (flags & 0x80) != 0);
	if (this->Decoder.HasBit3()) {
		hit.SetRawTraceLength(numsamples);
		if (not this->Input.read(reinterpret_cast<char*>(hit.GetRawTraceData().data()), tracesize)) {
			throw std::runtime_error("Unable to read " + this->InputFiles[this->NextFile - 1]);
		}
		this->BytesLeft -= tracesize;
		this->BytesRead += tracesize;
	}
	++(b.numread);

	if (b.hits.size() == 1) {
		--(this->NumWaiting);
		this->Heap.push_back(&b);
		std::push_heap(this->Heap.begin(), this->Heap.end(), IsLater);
	}
	return true;
}

bool CompassBinSingleFileTranslator::IsLater(const BoardQueue* a, const BoardQueue* b) {
	const double ta = a->hits.front().GetTimeStamp();
	const double tb = b->hits.front().GetTimeStamp();
	if (ta != tb) {
		return ta > tb;
	}
	// equal times : always the same order
	return a->board > b->board;
}

void CompassBinSingleFileTranslator::ReportProgress() {
	const double elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - this->FirstFileStart).count();
	const double fraction = static_cast<double>(this->BytesRead) / this->TotalBytes;
	this->console->info("{:.0f}% of {:.2f} GB read in {:.1f} min, estimated time remaining : {:.1f} min", 100.0 * fraction, this->TotalBytes * 1.0e-9, elapsed / 60.0, elapsed * (1.0 - fraction) / fraction / 60.0);
	while (this->NextReport <= this->BytesRead) {
		this->NextReport += std::max<std::uintmax_t>(1, this->TotalBytes / 10);
	}
}

Translator::TRANSLATORSTATE CompassBinSingleFileTranslator::Parse(boost::container::devector<PhysicsData>& RawEvents) {
	if (not this->Started) {
		this->Started = true;
		this->FirstFileStart = std::chrono::steady_clock::now();
	}

	this->correlator->Clear();
	while (true) {
		// a board without a queued hit that still has hits in the files could have an earlier one further in the file
		while (not this->EndOfFiles and this->NumWaiting > 0) {
			this->ReadHit();
		}
		if (this->Heap.empty()) {
			break;
		}
		// Every hit that is left is later than the event. So the earliest one is the closest to the event, when it is
		// outside of the window all the others are as well. It stays in its queue and starts the next event.
		BoardQueue* b = this->Heap.front();
		const auto& next = b->hits.front();
		if (not this->correlator->IsWithinCorrelationWindow(next.GetTimeStamp(), next.GetCrate(), next.GetModule(), next.GetChannel())) {
			return Translator::TRANSLATORSTATE::PARSING;
		}

		std::pop_heap(this->Heap.begin(), this->Heap.end(), IsLater);
		this->LastUsed = next.GetTimeStamp();
		RawEvents.push_back(std::move(b->hits.front()));
		b->hits.pop_front();
#ifdef TRANSLATOR_DEBUG
		this->console->debug("{}", RawEvents.back());
#endif
		if (b->hits.empty()) {
			this->Heap.pop_back();
			if (b->numread < b->numhits) {
				++(this->NumWaiting);
			}
		} else {
			std::push_heap(this->Heap.begin(), this->Heap.end(), IsLater);
		}
		if (this->BytesRead >= this->NextReport and this->BytesRead < this->TotalBytes) {
			this->ReportProgress();
		}
	}
	this->Finished = true;
	return Translator::TRANSLATORSTATE::COMPLETE;
}
