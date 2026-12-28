#ifndef __CUT_MANAGER_HPP__
#define __CUT_MANAGER_HPP__

#include <unordered_map>
#include <string>
#include <regex>
#include <tuple>
#include <vector>

#include <spdlog/common.h>
#include <spdlog/spdlog.h>
#include <spdlog/cfg/env.h>
#include <spdlog/fmt/ostr.h>
#include <spdlog/sinks/basic_file_sink.h>
#include <spdlog/sinks/stdout_color_sinks.h>

#include <boost/sort/spreadsort/string_sort.hpp>

#include "TCutG.h"

namespace CUTS {
	class CutRegistry {
	public:
		CutRegistry(const std::string&, const std::string&);
		~CutRegistry() = default;
		void AddCut(const std::string&, const std::string&);
		void AddCut(const std::string&, const std::vector<double>&, const std::vector<double>&);
		bool IsWithin(const std::string&, double, double);
		TCutG* GetCut(const std::string&);

		std::vector<std::string> GetCutSearchPath() const;

	private:
		bool CutIDExists(const std::string&) const;
		/// the points (index, x, y) of the first TCutG in the text of a .C/.cxx file : one SetPoint(index,x,y) per point
		/// (ROOT before 6.32, GenViewer) or two vectors given to the constructor (ROOT 6.32 on). Throws on a broken file
		std::vector<std::tuple<int, double, double>> ParseCutFile(const std::string&, const std::string&) const;
		std::vector<std::string> CutIDs;
		std::vector<std::string> Paths;
		std::string PathList;
		std::unordered_map<std::string, TCutG*> Cuts;
		std::string LogName;
		std::string RegistryName;
		std::shared_ptr<spdlog::logger> console;
	};

} // namespace CUTS

#endif
