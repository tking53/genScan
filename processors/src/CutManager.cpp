#include <cmath>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <string>

#include <boost/algorithm/string.hpp>

#include "CutManager.hpp"

namespace {
	std::string Trim(const std::string& s) {
		const size_t b = s.find_first_not_of(" \t\r\n");
		if (b == std::string::npos) {
			return "";
		}
		return s.substr(b, s.find_last_not_of(" \t\r\n") - b + 1);
	}

	/// the text with // and /* */ comments blanked, strings kept
	std::string StripComments(const std::string& text) {
		std::string out(text);
		bool instring = false;
		for (size_t ii = 0; ii < out.size(); ++ii) {
			if (instring) {
				if (out[ii] == '\\') {
					++ii;
				} else if (out[ii] == '"') {
					instring = false;
				}
			} else if (out[ii] == '"') {
				instring = true;
			} else if (out.compare(ii, 2, "//") == 0) {
				const size_t end = out.find('\n', ii);
				for (size_t jj = ii; jj < (end == std::string::npos ? out.size() : end); ++jj) {
					out[jj] = ' ';
				}
			} else if (out.compare(ii, 2, "/*") == 0) {
				const size_t end = out.find("*/", ii + 2);
				const size_t stop = end == std::string::npos ? out.size() : end + 2;
				for (size_t jj = ii; jj < stop; ++jj) {
					if (out[jj] != '\n') {
						out[jj] = ' ';
					}
				}
			}
		}
		return out;
	}

	/// the arguments between commas, commas inside strings and brackets kept
	std::vector<std::string> SplitArguments(const std::string& s) {
		std::vector<std::string> out(1);
		int depth = 0;
		bool instring = false;
		for (size_t ii = 0; ii < s.size(); ++ii) {
			const char c = s[ii];
			if (instring) {
				if (c == '\\' and ii + 1 < s.size()) {
					out.back() += c;
					out.back() += s[++ii];
					continue;
				}
				instring = c != '"';
			} else if (c == '"') {
				instring = true;
			} else if (c == '(' or c == '{' or c == '[') {
				++depth;
			} else if (c == ')' or c == '}' or c == ']') {
				--depth;
			} else if (c == ',' and depth == 0) {
				out.emplace_back();
				continue;
			}
			out.back() += c;
		}
		return out;
	}

	/// the ) closing the ( at open, npos when there is none
	size_t MatchingParenthesis(const std::string& text, size_t open) {
		int depth = 0;
		bool instring = false;
		for (size_t ii = open; ii < text.size(); ++ii) {
			const char c = text[ii];
			if (instring) {
				if (c == '\\') {
					++ii;
				} else if (c == '"') {
					instring = false;
				}
			} else if (c == '"') {
				instring = true;
			} else if (c == '(') {
				++depth;
			} else if (c == ')' and --depth == 0) {
				return ii;
			}
		}
		return std::string::npos;
	}

	bool IsNameChar(char c) {
		return std::isalnum(static_cast<unsigned char>(c)) or c == '_';
	}

	/// the { that starts the values of name : name{ ... } or name[n] = { ... }, npos when there is none
	size_t FindInitializer(const std::string& text, const std::string& name) {
		if (name.empty()) {
			return std::string::npos;
		}
		for (size_t pos = text.find(name); pos != std::string::npos; pos = text.find(name, pos + 1)) {
			if ((pos > 0 and IsNameChar(text[pos - 1])) or (pos + name.size() < text.size() and IsNameChar(text[pos + name.size()]))) {
				continue;
			}
			size_t ii = text.find_first_not_of(" \t\r\n", pos + name.size());
			if (ii == std::string::npos) {
				return ii;
			}
			if (text[ii] == '[') {
				ii = text.find(']', ii);
				if (ii == std::string::npos) {
					return ii;
				}
				ii = text.find_first_not_of(" \t\r\n", ii + 1);
				if (ii == std::string::npos or text[ii] != '=') {
					continue;
				}
				ii = text.find_first_not_of(" \t\r\n", ii + 1);
			} else if (text[ii] == '=') {
				ii = text.find_first_not_of(" \t\r\n", ii + 1);
			}
			if (ii != std::string::npos and text[ii] == '{') {
				return ii;
			}
		}
		return std::string::npos;
	}
} // namespace

namespace CUTS {
	CutRegistry::CutRegistry(const std::string& log, const std::string& pathlist) {
		this->LogName = log;
		this->RegistryName = "CutRegistry";
		this->console = spdlog::get(this->LogName)->clone(this->RegistryName);
		this->console->info("Created CutRegistry [{}]", this->RegistryName);
		if (not pathlist.empty()) {
			std::vector<std::string> strs;
			boost::split(strs, pathlist, boost::is_any_of(":"));
			for (const auto& p : strs) {
				this->Paths.push_back(p);
				this->PathList += p + ":";
				this->console->info("Adding {} to searchpath", p);
			}
		}
		this->Paths.push_back(std::filesystem::current_path());
		this->console->info("Adding {} to searchpath", this->Paths.back());
		this->PathList += this->Paths.back();
		this->console->info("Full Search Path is: {}", this->PathList);
	}

	void CutRegistry::AddCut(const std::string& cutid, const std::string& filename) {
		if (this->CutIDExists(cutid)) {
			this->console->error("CutRegistry::AddCut(string,string) : Unable to add cut : {} as it already exists", cutid);
			throw std::runtime_error("CutRegistry::AddCut(string,string) : Unable to add cut " + cutid + " as it already exists");
		}
		std::filesystem::path filepath(filename);
		bool Exists = true;
		if (filepath.is_relative()) { // have relative path that we need to turn into an absolute one
			Exists = false;
			for (size_t ii = 0; ii < this->Paths.size(); ++ii) {
				std::filesystem::path currpath(std::filesystem::absolute(this->Paths[ii] + "/" + filename));
				if (std::filesystem::exists(currpath)) {
					Exists = true;
					filepath = currpath;
					this->console->info("Found Cut: {} at {}", cutid, currpath);
					break;
				}
			}
		} else {
			Exists = std::filesystem::exists(filepath);
		}

		if (not Exists) {
			this->console->error("{} does not exist in the search path: {}", filename, this->PathList);
			throw std::runtime_error("CutRegistry::AddCut(string,string) : Unable to add cut " +
						 cutid + " as it does not exist in the search path");
		}
		std::ifstream input(filepath);
		std::stringstream content;
		content << input.rdbuf();
		this->console->info("Attempting to Load Cut {} from {}", cutid, filename);
		const auto points = this->ParseCutFile(content.str(), filename);
		if (points.empty()) {
			this->console->error("CutRegistry::AddCut(string,string) : Unable to add cut listed in file : {}, because no points were parsed", filename);
			throw std::runtime_error("CutRegistry::AddCut(string,string) : Unable to add cut listed in file : " + filename + ", because no points were parsed");
		}
		this->CutIDs.push_back(cutid);
		this->Cuts[cutid] = new TCutG(cutid.c_str(), points.size());
		for (const auto& [idx, xval, yval] : points) {
			this->Cuts[cutid]->SetPoint(idx, xval, yval);
			this->console->debug("Registering point [{},{},{}] to cut [{}]", idx, xval, yval, cutid);
		}
	}

	std::vector<std::tuple<int, double, double>> CutRegistry::ParseCutFile(const std::string& raw, const std::string& filename) const {
		const std::string text = StripComments(raw);
		auto fail = [this, &filename](const std::string& why) {
			this->console->error("CutRegistry::AddCut(string,string) : Unable to read the cut in {} : {}", filename, why);
			throw std::runtime_error("CutRegistry::AddCut(string,string) : Unable to read the cut in " + filename + " : " + why);
		};
		auto number = [&fail](const std::string& s, const std::string& what) {
			const std::string t = Trim(s);
			size_t used = 0;
			double value = 0.0;
			try {
				value = std::stod(t, &used);
			} catch (const std::exception&) {
				used = 0;
			}
			if (t.empty() or used != t.size()) {
				fail("\"" + t + "\" is not a number (" + what + ")");
			}
			return value;
		};

		// the first cut of the file : from its constructor to the next one
		const std::string ctor = "new TCutG(";
		size_t first = text.find(ctor);
		size_t region_begin = first == std::string::npos ? 0 : first;
		size_t region_end = std::string::npos;
		if (first != std::string::npos) {
			region_end = text.find(ctor, first + ctor.size());
			if (region_end != std::string::npos) {
				this->console->warn("{} has more than one TCutG, only the first one is used", filename);
			}
		}
		const std::string region = text.substr(region_begin, region_end == std::string::npos ? std::string::npos : region_end - region_begin);

		std::vector<std::tuple<int, double, double>> points;
		// the old layout : cutg->SetPoint(index,x,y); for every point
		const std::string setpoint = "SetPoint(";
		for (size_t pos = region.find(setpoint); pos != std::string::npos; pos = region.find(setpoint, pos + setpoint.size())) {
			const size_t open = pos + setpoint.size();
			const size_t close = region.find(')', open);
			if (close == std::string::npos) {
				fail("a SetPoint( without its )");
			}
			const auto args = SplitArguments(region.substr(open, close - open));
			const std::string what = "SetPoint(" + region.substr(open, close - open) + ")";
			if (args.size() != 3) {
				fail(what + " does not have an index, x and y");
			}
			const double index = number(args[0], what);
			if (index < 0 or index != std::floor(index)) {
				fail("the index of " + what + " is not a whole number of 0 or more");
			}
			points.emplace_back(static_cast<int>(index), number(args[1], what), number(args[2], what));
			this->console->debug("While Parsing : {}, found this cutpoint {} : {} , {}", filename, std::get<0>(points.back()), std::get<1>(points.back()), std::get<2>(points.back()));
		}
		if (not points.empty() or first == std::string::npos) {
			return points;
		}

		// the new layout (ROOT 6.32 on) : the points in two vectors given to the constructor
		//   std::vector<Double_t> cutg_vect0{ x0, x1, ... };
		//   TCutG *cutg = new TCutG("CUTG", 6, cutg_vect0.data(), cutg_vect1.data());
		const size_t open = first + ctor.size();
		const size_t close = MatchingParenthesis(text, open - 1);
		if (close == std::string::npos) {
			fail("a new TCutG( without its )");
		}
		const auto args = SplitArguments(text.substr(open, close - open));
		if (args.size() < 4) {
			return points; // a constructor with only the number of points and no SetPoint : nothing to read
		}
		const double declared = number(args[1], "the number of points of the TCutG");
		auto values = [&](std::string name, const std::string& axis) {
			name = Trim(name);
			const std::string suffix = ".data()";
			if (name.size() > suffix.size() and name.compare(name.size() - suffix.size(), suffix.size(), suffix) == 0) {
				name = Trim(name.substr(0, name.size() - suffix.size()));
			}
			const size_t brace = FindInitializer(text, name);
			if (brace == std::string::npos) {
				fail("the " + axis + " values " + name + " of the TCutG are not in the file");
			}
			const size_t end = text.find('}', brace);
			if (end == std::string::npos) {
				fail("the " + axis + " values " + name + " have no closing }");
			}
			std::vector<double> out;
			const std::string inside = Trim(text.substr(brace + 1, end - brace - 1));
			if (not inside.empty()) {
				for (const auto& v : SplitArguments(inside)) {
					if (not Trim(v).empty()) { // a trailing comma
						out.push_back(number(v, "the " + axis + " values " + name));
					}
				}
			}
			return out;
		};
		const auto xs = values(args[2], "x");
		const auto ys = values(args[3], "y");
		if (xs.size() != ys.size()) {
			fail(fmt::format("{} x values and {} y values", xs.size(), ys.size()));
		}
		if (static_cast<double>(xs.size()) != declared) {
			fail(fmt::format("the TCutG has {} points but its vectors have {} values", Trim(args[1]), xs.size()));
		}
		for (size_t ii = 0; ii < xs.size(); ++ii) {
			points.emplace_back(static_cast<int>(ii), xs[ii], ys[ii]);
			this->console->debug("While Parsing : {}, found this cutpoint {} : {} , {}", filename, ii, xs[ii], ys[ii]);
		}
		return points;
	}

	void CutRegistry::AddCut(const std::string& cutid, const std::vector<double>& xvals, const std::vector<double>& yvals) {
		if (this->CutIDExists(cutid)) {
			this->console->error("CutRegistry::AddCut(string,vector,vector) : Unable to add cut : {} as it already exists", cutid);
			throw std::runtime_error("CutRegistry::AddCut(string,vector,vector) : Unable to add cut " + cutid + " as it already exists");
		}
		if (xvals.size() != yvals.size()) {
			this->console->error("CutRegistry::AddCut(string,vector,vector) : Unable to add cut {}, because it has mismatched size between x and y of sizes {} and {} respectively", cutid, xvals.size(), yvals.size());
			throw std::runtime_error("CutRegistry::AddCut(string,vector,vector) : Unable to add cut " + cutid + ", because it has mismatched size between x and y of sizes " + std::to_string(xvals.size()) + " and " + std::to_string(yvals.size()) + " respectively");
		} else {
			this->CutIDs.push_back(cutid);
			this->Cuts[cutid] = new TCutG(cutid.c_str(), xvals.size());
			for (size_t ii = 0; ii < xvals.size(); ++ii) {
				auto xval = xvals.at(ii);
				auto yval = yvals.at(ii);
				this->Cuts[cutid]->SetPoint(ii, xval, yval);
				this->console->debug("Registering point [{},{},{}] to cut [{}]", ii, xval, yval, cutid);
			}
		}
	}

	bool CutRegistry::IsWithin(const std::string& cutid, double xtest, double ytest) {
		if (this->CutIDExists(cutid)) {
			return this->Cuts[cutid]->IsInside(xtest, ytest);
		} else {
			this->console->error("CutRegistry::IsWithin() : Cut : {} does not exist", cutid);
			throw std::runtime_error("CutRegistry::IsWithin() : Cut " + cutid + " does not exist");
		}
	}

	bool CutRegistry::CutIDExists(const std::string& cutid) const {
		return (this->Cuts.find(cutid) != this->Cuts.end());
	}

	TCutG* CutRegistry::GetCut(const std::string& cutid) {
		return this->Cuts.at(cutid);
	}
	std::vector<std::string> CutRegistry::GetCutSearchPath() const {
		return this->Paths;
	}
} // namespace CUTS
