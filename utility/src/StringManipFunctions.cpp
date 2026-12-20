#include <sstream>
#include <algorithm>
#include <filesystem>

#include "StringManipFunctions.hpp"

namespace StringManip {
	std::string StripFileExtension(const std::string& File) {
		auto basefile = GetFileBaseName(File);
		return GetFilePath(File) + basefile.substr(0, basefile.find_last_of("."));
	}

	std::string GetFileExtension(const std::string& File) {
		return File.substr(File.find_last_of(".") + 1);
	}

	std::string GetFileBaseName(const std::string& File) {
		return File.substr(File.find_last_of("/\\") + 1);
	}

	std::string GetFilePath(const std::string& File) {
		return File.substr(0, File.find_last_of("/\\") + 1);
	}

	namespace {
		// splits NAME-N into NAME and N, a leading zero means a run number (run-004) and not a piece of a run
		bool SplitPieceNumber(const std::string& stem, std::string& name, unsigned int& number) {
			const auto dash = stem.find_last_of('-');
			if (dash == std::string::npos or dash == 0) {
				return false;
			}
			const std::string digits = stem.substr(dash + 1);
			if (digits.empty() or digits.size() > 9 or digits.front() == '0' or digits.find_first_not_of("0123456789") != std::string::npos) {
				return false;
			}
			name = stem.substr(0, dash);
			number = std::stoul(digits);
			return true;
		}

		// empty if one of the files isn't a piece of prefix
		std::vector<unsigned int> NumbersForPrefix(const std::vector<std::string>& stems, const std::string& prefix) {
			std::vector<unsigned int> numbers;
			for (const auto& stem : stems) {
				std::string name;
				unsigned int number = 0;
				if (stem != prefix and (not SplitPieceNumber(stem, name, number) or name != prefix)) {
					return {};
				}
				numbers.push_back(number);
			}
			return numbers;
		}
	} // namespace

	std::vector<unsigned int> GetSplitFileNumbers(const std::vector<std::string>& files, std::string& prefix) {
		if (files.empty()) {
			return {};
		}
		std::vector<std::string> stems;
		const auto extension = std::filesystem::path(files.front()).extension();
		for (const auto& f : files) {
			const std::filesystem::path path(f);
			if (path.extension() != extension) {
				return {};
			}
			stems.push_back(path.stem().string());
		}

		// the first file of the run has the shortest name, and that name can end with a number itself (run-12.ldf, run-12-1.ldf)
		prefix = *std::min_element(stems.begin(), stems.end(), [](const auto& a, const auto& b) { return a.size() < b.size(); });
		auto numbers = NumbersForPrefix(stems, prefix);
		if (numbers.empty()) {
			// the first file can be missing from the list
			std::string name;
			unsigned int number = 0;
			if (SplitPieceNumber(prefix, name, number)) {
				prefix = name;
				numbers = NumbersForPrefix(stems, prefix);
			}
		}
		return numbers;
	}

	void ParseCalString(const std::string& calstring, std::vector<double>& vals) {
		double curr;
		std::stringstream ss;
		ss << calstring;
		do {
			ss >> curr;
			vals.push_back(curr);
		} while (ss);
		vals.pop_back();
	}

	std::string tolower(std::string s) {
		std::transform(s.begin(), s.end(), s.begin(), [](unsigned char c) {
			return std::tolower(c);
		});
		return s;
	}
} // namespace StringManip
