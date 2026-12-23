#ifndef __DATA_PARSER_HPP__
#define __DATA_PARSER_HPP__

#include <memory>
#include <string>
#include <vector>

#include <spdlog/common.h>
#include <spdlog/spdlog.h>
#include <spdlog/cfg/env.h>
#include <spdlog/fmt/ostr.h>
#include <spdlog/sinks/basic_file_sink.h>
#include <spdlog/sinks/stdout_color_sinks.h>

#include <boost/container/devector.hpp>

#include "ChannelMap.hpp"

#include "Correlator.hpp"
#include "Translator.hpp"

#include "PhysicsData.hpp"

class DataParser {
public:
	enum DataFileType {
		Unknown,
		CAEN_ROOT,
		CAEN_BIN_SINGLE_FILE,
		CAEN_BIN_TIME_SORTED,
		CAEN_BIN_SINGLE_CHANNEL,
		LDF_PIXIE,
		PACMAN_LDF_PIXIE,
		PLD,
		EVT_PRESORT,
		EVT_BUILT,
		EVT_TO
	};
	DataParser(DataFileType, const std::string&);
	~DataParser() = default;
	/// call before SetInputFiles
	void SetKeepFileOrder(bool);
	/// auto, bzip2 or none : which files are read through pbzip2, call before SetInputFiles
	void SetDecompress(const std::string&);
	void SetInputFiles(std::vector<std::string>&);
	/// the files in the order the translator reads them
	const std::vector<std::string>& GetInputFiles() const;

	Translator::TRANSLATORSTATE Parse(boost::container::devector<PhysicsData>&);

	void SetChannelMap(const std::shared_ptr<ChannelMap>&);
	void SetCorrelator(const std::shared_ptr<Correlator>&);

private:
	DataFileType DataType;
	std::shared_ptr<spdlog::logger> console;
	std::string LogName;
	std::string ParserName;

	std::unique_ptr<Translator> DataTranslator;
	std::shared_ptr<ChannelMap> CMap;
	std::shared_ptr<Correlator> correlator;
};

#endif
