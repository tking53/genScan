#ifndef __TRANSLATOR_HPP__
#define __TRANSLATOR_HPP__

#include <chrono>
#include <cstdint>
#include <memory>
#include <string>
#include <fstream>

#include <spdlog/common.h>
#include <spdlog/spdlog.h>
#include <spdlog/cfg/env.h>
#include <spdlog/fmt/ostr.h>
#include <spdlog/sinks/basic_file_sink.h>
#include <spdlog/sinks/stdout_color_sinks.h>

#include <boost/container/devector.hpp>
#include <boost/container/vector.hpp>
#include <boost/container/deque.hpp>

#include "BitDecoder.hpp"
#include "ChannelMap.hpp"
#include "DecompressStream.hpp"

#include "Correlator.hpp"
#include "PhysicsData.hpp"

/// @addtogroup Decoding
/// @{
/// @class Translator
class Translator {
public:
	enum TRANSLATORSTATE {
		PARSING,
		COMPLETE,
		UNKNOWN
	};
	Translator(const std::string&, const std::string&);
	virtual ~Translator();
	virtual bool AddFile(const std::string&);
	[[noreturn]] virtual TRANSLATORSTATE Parse([[maybe_unused]] boost::container::devector<PhysicsData>&);
	virtual void FinalizeFiles();
	/// keep the files in the order they were added, for translators that would sort split files
	void SetKeepFileOrder(bool);
	/// which files are read through pbzip2, call before FinalizeFiles
	void SetDecompress(Decompress::Mode);
	/// the files in the order they are read, once FinalizeFiles has been called
	const std::vector<std::string>& GetInputFiles() const;
	virtual bool OpenNextFile();
	virtual void SetChannelMap(const std::shared_ptr<ChannelMap>&);
	virtual void SetCorrelator(const std::shared_ptr<Correlator>&);

protected:
	/// puts PREFIX.ext, PREFIX-1.ext, PREFIX-2.ext, ... in order if all the files share one prefix
	void SortSplitFiles();

	std::string LogName;
	std::string TranslatorName;

	std::vector<std::string> InputFiles;
	std::vector<std::string> InputStems;
	std::vector<std::uintmax_t> FileSizes;
	bool KeepFileOrder;
	Decompress::Mode DecompressMode;
	/// the open file : a plain file or the output of pbzip2 (see DecompressStream), not opened before the first file
	std::unique_ptr<std::istream> CurrentFile;
	size_t NumTotalFiles;
	size_t NumFilesRemaining;
	size_t CurrentFileIndex;
	bool FinishedCurrentFile;
	/// when the first file was opened, for the files/min rate and the time remaining
	std::chrono::steady_clock::time_point FirstFileStart;

	bool LastReadEvtWithin;
	boost::container::devector<PhysicsData> Leftovers;
	boost::container::vector<boost::container::deque<PhysicsData>> CustomLeftovers;

	std::shared_ptr<spdlog::logger> console;
	std::shared_ptr<ChannelMap> CMap;
	std::shared_ptr<Correlator> correlator;

	XiaDecoder* CurrDecoder;

	uint64_t CurrExtTS;
};
/// @}

#endif
