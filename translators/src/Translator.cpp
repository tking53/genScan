#include <algorithm>
#include <filesystem>
#include <fstream>
#include <limits>
#include <numeric>
#include <stdexcept>

#include "StringManipFunctions.hpp"
#include "Translator.hpp"

namespace {
	/// time as "1h 05m 12s", or "5m 12s" under an hour
	std::string FormatDuration(double seconds) {
		const long long total = static_cast<long long>(seconds + 0.5);
		const long long hours = total / 3600;
		const long long minutes = (total % 3600) / 60;
		const long long secs = total % 60;
		if (hours > 0) {
			return fmt::format("{}h {:02}m {:02}s", hours, minutes, secs);
		}
		return fmt::format("{}m {:02}s", minutes, secs);
	}
} // namespace

Translator::Translator(const std::string& log, const std::string& translatorname) {
	this->LogName = log;
	this->TranslatorName = translatorname;

	this->console = spdlog::get(this->LogName)->clone(this->TranslatorName);
	this->console->info("Created Translator [{}]", this->TranslatorName);

	this->KeepFileOrder = false;
	this->LastReadEvtWithin = false;
	this->CurrExtTS = std::numeric_limits<uint64_t>::max();

	this->CustomLeftovers = boost::container::vector<boost::container::deque<PhysicsData>>(13, boost::container::deque<PhysicsData>());
}

Translator::~Translator() {
	if (not this->CurrentFile.eof() or this->CurrentFileIndex < this->NumTotalFiles) {
		this->console->error("Translator didn't finish reading final file");
	}
}

bool Translator::AddFile(const std::string& filename) {
	std::filesystem::path filepath(filename);
	if (std::filesystem::exists(filepath)) {
		this->FileSizes.push_back(std::filesystem::file_size(filepath));
		this->InputFiles.push_back(filename);
		this->console->info("Added File {} to list of files to translate, File Size : {}", this->InputFiles.back(), this->FileSizes.back());
		return true;
	} else {
		return false;
	}
}

[[noreturn]] Translator::TRANSLATORSTATE Translator::Parse([[maybe_unused]] boost::container::devector<PhysicsData>& RawEvents) {
	this->console->error("Called Translator::Parse(), not the overload");
	throw std::runtime_error("Called Translator::Parse(), not the overload");
}

void Translator::FinalizeFiles() {
	this->NumTotalFiles = this->InputFiles.size();
	this->NumFilesRemaining = this->NumTotalFiles;
	this->CurrentFileIndex = 0;
	this->FinishedCurrentFile = true;
	for (const auto& f : this->InputFiles) {
		this->InputStems.push_back(std::filesystem::path(f).stem().string());
	}
}

void Translator::SetKeepFileOrder(bool keep) {
	this->KeepFileOrder = keep;
}

const std::vector<std::string>& Translator::GetInputFiles() const {
	return this->InputFiles;
}

void Translator::SortSplitFiles() {
	if (this->InputFiles.size() < 2) {
		return;
	}
	if (this->KeepFileOrder) {
		this->console->info("Reading the files in the order they were given");
		return;
	}

	std::string prefix;
	const auto numbers = StringManip::GetSplitFileNumbers(this->InputFiles, prefix);
	if (numbers.empty()) {
		this->console->info("The files don't all share one prefix, reading them in the order they were given");
		return;
	}

	std::vector<size_t> order(numbers.size());
	std::iota(order.begin(), order.end(), 0);
	std::stable_sort(order.begin(), order.end(), [&numbers](size_t a, size_t b) { return numbers[a] < numbers[b]; });

	for (size_t ii = 1; ii < order.size(); ++ii) {
		if (numbers[order[ii]] == numbers[order[ii - 1]]) {
			this->console->warn("{} and {} are the same piece of {}, reading the files in the order they were given",
			                    this->InputFiles[order[ii - 1]], this->InputFiles[order[ii]], prefix);
			return;
		}
	}
	for (size_t ii = 1; ii < order.size(); ++ii) {
		const auto previous = numbers[order[ii - 1]];
		const auto current = numbers[order[ii]];
		if (current == previous + 2) {
			this->console->warn("File {}-{} is missing from the input files", prefix, previous + 1);
		} else if (current > previous + 2) {
			this->console->warn("Files {0}-{1} to {0}-{2} are missing from the input files", prefix, previous + 1, current - 1);
		}
	}

	if (std::is_sorted(order.begin(), order.end())) {
		this->console->info("The files of {} are already in order", prefix);
		return;
	}
	std::vector<std::string> sortedfiles;
	std::vector<std::uintmax_t> sortedsizes;
	for (const auto& idx : order) {
		sortedfiles.push_back(this->InputFiles[idx]);
		sortedsizes.push_back(this->FileSizes[idx]);
	}
	this->InputFiles = sortedfiles;
	this->FileSizes = sortedsizes;
	this->console->info("Sorted the files of {}, use --in-order to keep the order they were given in. They are read as", prefix);
	for (const auto& f : this->InputFiles) {
		this->console->info("{}", f);
	}
}

bool Translator::OpenNextFile() {
	this->FinishedCurrentFile = false;
	if (this->CurrentFileIndex == 0) {
		this->console->info("Opening First File : {}", this->InputStems.at(this->CurrentFileIndex));
		this->FirstFileStart = std::chrono::steady_clock::now();
		this->CurrentFile.open(this->InputFiles.at(this->CurrentFileIndex), std::ifstream::binary);
		++(this->CurrentFileIndex);
		return true;
	} else if (this->CurrentFileIndex == this->NumTotalFiles) {
		this->console->info("Completed Final File : {}", this->InputStems.at(this->CurrentFileIndex - 1));
		const double elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - this->FirstFileStart).count();
		if (elapsed > 0.0) {
			this->console->info("Read {} Files in {}, {:.2f} files/min", this->NumTotalFiles, FormatDuration(elapsed), this->NumTotalFiles / (elapsed / 60.0));
		}
		this->CurrentFile.close();
		return false;
	} else {
		this->console->info("Swapping input File from : {} to : {}", this->InputStems.at(this->CurrentFileIndex - 1), this->InputStems.at(this->CurrentFileIndex));
		// rate from the wall time since the first file opened (reading and processing), the estimate
		// assumes the files left are about the size of the ones done
		const double elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - this->FirstFileStart).count();
		if (elapsed > 0.0) {
			const size_t filesleft = this->NumTotalFiles - this->CurrentFileIndex;
			this->console->info("{}/{} Files Processed, {:.2f} files/min, estimated time remaining : {}", this->CurrentFileIndex, this->NumTotalFiles,
			                    this->CurrentFileIndex / (elapsed / 60.0), FormatDuration(filesleft * elapsed / this->CurrentFileIndex));
		} else {
			this->console->info("{}/{} Files Processed", this->CurrentFileIndex, this->NumTotalFiles);
		}
		this->CurrentFile.close();
		this->CurrentFile.open(this->InputFiles.at(this->CurrentFileIndex), std::ifstream::binary);
		++(this->CurrentFileIndex);
		return true;
	}
}

void Translator::SetChannelMap(const std::shared_ptr<ChannelMap>& cmap) {
	this->CMap = cmap;
}

void Translator::SetCorrelator(const std::shared_ptr<Correlator>& corr) {
	this->correlator = corr;
}
