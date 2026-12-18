#include <filesystem>
#include <fstream>
#include <limits>
#include <stdexcept>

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
