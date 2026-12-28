#include <cmath>
#include "BayesConfig.hpp"

#include <algorithm>
#include <cctype>
#include <filesystem>
#include <fnmatch.h>
#include <fstream>
#include <functional>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>

#include <spdlog/spdlog.h>
#include <yaml-cpp/yaml.h>

namespace Bayesian {
	BackgroundConfig::BackgroundConfig() :
		free(false),
		factor(1.0),
		resample(true) {
	}

	SpectrumConfig::SpectrumConfig() :
		triangle(false) {
	}

	Config::Config() :
		mode(ResponseMode::Matrix2D),
		statesx(false),
		normalize(false),
		maxiterations(1000),
		tolerance(1.0e-6),
		replicas(0),
		batch(64),
		seed(12345),
		startspread(1.0),
		replicatree(true),
		historyevery(0),
		writeresponses(false) {
	}

	namespace {
		[[noreturn]] void Fail(const std::string& path, const std::string& what) {
			throw std::runtime_error(path + " : " + what);
		}

		/// a key not in known : a warning, it may be misspelt
		void CheckKeys(const YAML::Node& node, const std::set<std::string>& known, const std::string& where, const std::string& path) {
			if (not node.IsMap()) {
				return;
			}
			for (const auto& kv : node) {
				const std::string key = kv.first.as<std::string>();
				if (not known.count(key)) {
					std::string list;
					for (const auto& k : known) {
						list += (list.empty() ? "" : ", ") + k;
					}
					spdlog::warn("{} : {}{} is not a key GenBayesUnfold knows ({}), it is left out", path, where.empty() ? "" : where + ".", key, list);
				}
			}
		}

		std::string Text(const YAML::Node& node, const std::string& key, const std::string& where, const std::string& path) {
			if (not node[key]) {
				Fail(path, where + "." + key + " is missing");
			}
			try {
				return node[key].as<std::string>();
			} catch (const YAML::Exception&) {
				Fail(path, where + "." + key + " must be a text");
			}
		}

		template <typename T>
		T Value(const YAML::Node& node, const std::string& key, const std::string& where, const std::string& path) {
			try {
				return node[key].as<T>();
			} catch (const YAML::Exception&) {
				Fail(path, where + key + " has a wrong value (" + YAML::Dump(node[key]) + ")");
			}
		}

		HistRef Ref(const YAML::Node& node, const std::string& where, const std::string& path) {
			if (not node or not node.IsMap()) {
				Fail(path, where + " is missing or not a map (File: ..., Hist: ...)");
			}
			CheckKeys(node, {"File", "Hist"}, where, path);
			return {Text(node, "File", where, path), Text(node, "Hist", where, path)};
		}

		std::pair<double, double> Interval(const YAML::Node& node, const std::string& key, const std::string& path) {
			if (not node.IsSequence() or node.size() != 2) {
				Fail(path, key + " must be [low, high]");
			}
			double lo = 0.0, hi = 0.0;
			try {
				lo = node[0].as<double>();
				hi = node[1].as<double>();
			} catch (const YAML::Exception&) {
				Fail(path, key + " must be two numbers [low, high]");
			}
			if (not (lo < hi)) {
				Fail(path, key + " : the low end must be below the high end");
			}
			return {lo, hi};
		}

		BackgroundConfig Component(const YAML::Node& node, const std::string& where, const std::string& path) {
			if (not node.IsMap()) {
				Fail(path, where + " must be a map {File: ..., Hist: ..., Scale: free | a number}");
			}
			CheckKeys(node, {"File", "Hist", "Scale", "Start", "Group", "Prior", "Resample"}, where, path);
			BackgroundConfig b;
			b.ref = {Text(node, "File", where, path), Text(node, "Hist", where, path)};
			if (node["Scale"]) {
				const std::string s = node["Scale"].as<std::string>();
				if (s == "free") {
					b.free = true;
				} else {
					b.factor = Value<double>(node, "Scale", where + ".", path);
					if (not (b.factor >= 0.0)) {
						Fail(path, where + ".Scale must be free or a factor of 0 or more");
					}
				}
			}
			for (const char* key : {"Start", "Group", "Prior"}) {
				if (node[key] and not b.free) {
					Fail(path, where + "." + key + " is for a free scale (Scale: free)");
				}
			}
			if (node["Start"]) {
				b.start = Value<double>(node, "Start", where + ".", path);
				if (not (*b.start > 0.0)) {
					Fail(path, where + ".Start must be more than 0");
				}
			}
			if (node["Group"]) {
				b.group = Text(node, "Group", where, path);
				if (b.group.empty() or b.group.find_first_of("/ ") != std::string::npos) {
					Fail(path, where + ".Group must not be empty nor have a / or a blank");
				}
			}
			if (const YAML::Node p = node["Prior"]) {
				if (not p.IsMap()) {
					Fail(path, where + ".Prior must be {Mean: m, Sigma: s}");
				}
				CheckKeys(p, {"Mean", "Sigma"}, where + ".Prior", path);
				if (not p["Mean"] or not p["Sigma"]) {
					Fail(path, where + ".Prior needs Mean and Sigma");
				}
				const double mean = Value<double>(p, "Mean", where + ".Prior.", path), sigma = Value<double>(p, "Sigma", where + ".Prior.", path);
				if (not (sigma > 0.0) or mean < 0.0) {
					Fail(path, where + ".Prior : Sigma must be more than 0, Mean 0 or more");
				}
				b.prior = std::make_pair(mean, sigma);
			}
			if (node["Resample"]) {
				b.resample = Value<bool>(node, "Resample", where + ".", path);
			}
			return b;
		}

		/// a background : one component (a map) or a list of them
		std::vector<BackgroundConfig> Components(const YAML::Node& node, const std::string& where, const std::string& path) {
			std::vector<BackgroundConfig> out;
			if (node.IsMap()) {
				out.push_back(Component(node, where, path));
			} else if (node.IsSequence() and node.size() > 0) {
				for (size_t ii = 0; ii < node.size(); ++ii) {
					out.push_back(Component(node[ii], where + "[" + std::to_string(ii) + "]", path));
				}
			} else {
				Fail(path, where + " must be a map {File:, Hist:, Scale:} or a list of them");
			}
			return out;
		}

		/// [lo, hi] for x, or [[xlo, xhi], [ylo, yhi]] for a TH2
		void Ranges(const YAML::Node& node, const std::string& key, SpectrumConfig& s, const std::string& path) {
			if (node.IsSequence() and node.size() == 2 and node[0].IsSequence()) {
				s.xrange = Interval(node[0], key + "[0]", path);
				s.yrange = Interval(node[1], key + "[1]", path);
			} else {
				s.xrange = Interval(node, key, path);
			}
		}

		SpectrumConfig Spectrum(const YAML::Node& node, const std::string& where, const std::string& path) {
			if (not node.IsMap()) {
				Fail(path, where + " must be a map (Name:, File:, Hist:, Range:, ...)");
			}
			CheckKeys(node, {"Name", "File", "Hist", "Range", "Background", "Triangle", "ResponseHist"}, where, path);
			SpectrumConfig s;
			s.data = {Text(node, "File", where, path), Text(node, "Hist", where, path)};
			s.name = node["Name"] ? Text(node, "Name", where, path) : s.data.hist;
			if (s.name.empty() or s.name.find('/') != std::string::npos) {
				Fail(path, where + ".Name must not be empty nor have a /");
			}
			if (node["Range"]) {
				Ranges(node["Range"], where + ".Range", s, path);
			}
			if (node["Background"]) {
				s.backgrounds = Components(node["Background"], where + ".Background", path);
			}
			if (node["Triangle"]) {
				const std::string t = Text(node, "Triangle", where, path);
				if (t != "lower") {
					Fail(path, where + ".Triangle " + t + " is not known : lower (only the cells with y <= x)");
				}
				s.triangle = true;
			}
			s.responsehist = node["ResponseHist"] ? Text(node, "ResponseHist", where, path) : s.data.hist;
			return s;
		}

		bool HasWildcard(const std::string& s) {
			return s.find_first_of("*?[") != std::string::npos;
		}
	}

	std::vector<std::string> ExpandGlob(const std::string& pattern) {
		const std::filesystem::path p(pattern);
		const std::string leaf = p.filename().string();
		const std::filesystem::path dir = p.has_parent_path() ? p.parent_path() : std::filesystem::path(".");
		if (HasWildcard(dir.string())) {
			throw std::runtime_error("the glob " + pattern + " : * and ? only in the file name, not in the directories");
		}
		std::vector<std::string> out;
		if (not HasWildcard(leaf)) {
			out.push_back(pattern);
			return out;
		}
		std::error_code ec;
		if (not std::filesystem::is_directory(dir, ec)) {
			return out;
		}
		for (const auto& e : std::filesystem::directory_iterator(dir, ec)) {
			const std::string name = e.path().filename().string();
			if (e.is_regular_file() and fnmatch(leaf.c_str(), name.c_str(), 0) == 0) {
				out.push_back((p.has_parent_path() ? (dir / name) : std::filesystem::path(name)).string());
			}
		}
		if (ec) {
			throw std::runtime_error("cannot read the directory " + dir.string() + " of " + pattern);
		}
		std::sort(out.begin(), out.end());
		return out;
	}

	std::string OutputPrefix(const std::string& name) {
		const std::string ext = ".root";
		if (name.size() > ext.size() and name.compare(name.size() - ext.size(), ext.size(), ext) == 0) {
			return name.substr(0, name.size() - ext.size());
		}
		return name;
	}

	namespace {
		/// the -f or -H values as spectrum index to value : spectrum=value for that spectrum, a bare value (at most one)
		/// for the spectra not named ; isbare says whether a value with an = but no known spectrum before it is bare
		std::map<size_t, std::string> ByName(const Config& c, const std::vector<std::string>& values, const std::string& option, const std::string& what, const std::function<bool(const std::string&)>& isbare, std::string& bare) {
			std::map<std::string, size_t> byname;
			std::string known;
			for (size_t k = 0; k < c.spectra.size(); ++k) {
				byname[c.spectra[k].name] = k;
				known += (known.empty() ? "" : ", ") + c.spectra[k].name + " (" + c.spectra[k].data.hist + " of " + c.spectra[k].data.file + ")";
			}
			std::map<size_t, std::string> named;
			bare.clear();
			for (const auto& v : values) {
				const size_t eq = v.find('=');
				const std::string name = eq == std::string::npos ? std::string() : v.substr(0, eq);
				if (eq != std::string::npos and byname.count(name)) {
					const size_t k = byname.at(name);
					if (named.count(k)) {
						throw std::runtime_error(option + " " + v + " : the spectrum " + name + " is given twice");
					}
					named[k] = v.substr(eq + 1);
				} else if (eq != std::string::npos and not isbare(v)) {
					throw std::runtime_error(option + " " + v + " : there is no spectrum " + name + " in " + c.path + " (the spectra : " + known + ")");
				} else if (not bare.empty()) {
					throw std::runtime_error(option + " " + bare + " and " + option + " " + v + " : only one " + what + " without a spectrum name ; give the others as spectrum=" + what + " (the spectra : " + known + ")");
				} else {
					bare = v;
				}
			}
			if (not bare.empty()) {
				std::vector<size_t> rest;
				std::set<std::string> theirs;
				for (size_t k = 0; k < c.spectra.size(); ++k) {
					if (not named.count(k)) {
						rest.push_back(k);
						theirs.insert(c.spectra[k].data.file);
					}
				}
				if (what == "file" and theirs.size() > 1) {
					throw std::runtime_error(option + " " + bare + " : the spectra are read from different files (" + known + ") : give spectrum=file for each to replace");
				}
				if (what == "histogram" and rest.size() > 1) {
					throw std::runtime_error(option + " " + bare + " : it would be the histogram of " + std::to_string(rest.size()) + " spectra (" + known + ") : give spectrum=histogram for each to replace");
				}
				for (size_t k : rest) {
					named[k] = bare;
				}
			}
			return named;
		}
	}

	void OverrideData(Config& c, const std::vector<std::string>& files, const std::vector<std::string>& hists) {
		std::string bare;
		// the histograms first : the file's line in the log then names the histogram read
		const auto newhists = ByName(c, hists, "-H", "histogram", [](const std::string&) { return false; }, bare);
		for (const auto& [k, to] : newhists) {
			SpectrumConfig& s = c.spectra[k];
			if (to.empty()) {
				throw std::runtime_error("-H : no histogram given for the spectrum " + s.name);
			}
			spdlog::info("Data {} : Hist {} replaced by {} (-H), the spectrum still called {}", s.name, s.data.hist, to, s.name);
			c.dataoverrides.push_back({s.name, "histogram", s.data.hist, to});
			s.data.hist = to;
		}
		const auto newfiles = ByName(c, files, "-f", "file", [](const std::string& v) { return std::filesystem::exists(v); }, bare);
		for (const auto& [k, to] : newfiles) {
			SpectrumConfig& s = c.spectra[k];
			if (to.empty() or not std::filesystem::exists(to)) {
				throw std::runtime_error("-f : the file " + to + " for the spectrum " + s.name + " does not exist");
			}
			spdlog::info("Data {} : {} replaced by {} (-f), {} read from it", s.name, s.data.file, to, s.data.hist);
			for (const auto& b : s.backgrounds) {
				if (b.ref.file == s.data.file) {
					spdlog::info("Data {} : its Background {} is read from {} still (-f replaces the data only)", s.name, b.ref.hist, b.ref.file);
				}
			}
			c.dataoverrides.push_back({s.name, "file", s.data.file, to});
			s.data.file = to;
		}
	}

	void CheckOutputs(const Config& c) {
		std::vector<std::pair<std::string, std::string>> inputs;
		for (const auto& s : c.spectra) {
			inputs.push_back({"the Data file of " + s.name, s.data.file});
			for (const auto& b : s.backgrounds) {
				inputs.push_back({"the Background file of " + s.name, b.ref.file});
			}
		}
		if (c.mode == ResponseMode::Matrix2D) {
			inputs.push_back({"the Response file", c.matrix.file});
		}
		for (size_t ii = 0; ii < c.list.size(); ++ii) {
			inputs.push_back({"the file of Response.Hists[" + std::to_string(ii) + "]", c.list[ii].ref.file});
		}
		if (c.mode == ResponseMode::Files) {
			for (const auto& f : ExpandGlob(c.files)) {
				inputs.push_back({"a response file", f});
			}
		}
		if (c.prior.given) {
			inputs.push_back({"the Prior file", c.prior.ref.file});
		}
		if (not c.levels.discretefile.empty()) {
			inputs.push_back({"the Levels.Discrete file", c.levels.discretefile});
		}
		if (not c.path.empty()) {
			inputs.push_back({"the config", c.path});
		}
		const std::string prefix = OutputPrefix(c.output);
		for (const std::string& out : {prefix + ".root", prefix + ".log"}) {
			std::error_code ec;
			const auto o = std::filesystem::weakly_canonical(out, ec);
			for (const auto& [what, in] : inputs) {
				if (in.empty()) {
					continue;
				}
				std::error_code e1, e2;
				const bool same = (std::filesystem::exists(out, e1) and std::filesystem::exists(in, e2) and std::filesystem::equivalent(out, in, ec)) or (not ec and std::filesystem::weakly_canonical(in, e2) == o and not e2);
				if (same) {
					throw std::runtime_error("the output " + out + " is " + what + " (" + in + ") : it would be overwritten, give another Output or -o prefix");
				}
			}
		}
	}

	namespace {
		/// the windows of Sums or Levels.Continuum : exactly one of Width, Edges, FWHM (with Factor)
		void Windows(const YAML::Node& su, const std::string& where, const std::string& path, Config::SumsConfig& s) {
			s.given = true;
		const int ways = (su["Width"] ? 1 : 0) + (su["Edges"] ? 1 : 0) + (su["FWHM"] ? 1 : 0);
		if (ways != 1) {
			Fail(path, where + " needs exactly one of Width (keV), Edges (a list, keV) or FWHM (a list of [energy, fwhm], keV)");
		}
		if (su["Width"]) {
			s.width = Value<double>(su, "Width", where + ".", path);
			if (not std::isfinite(s.width) or s.width <= 0.0) {
				Fail(path, where + ".Width must be above 0 (keV)");
			}
		}
		if (su["Edges"]) {
			s.edges = Value<std::vector<double>>(su, "Edges", where + ".", path);
			bool rising = s.edges.size() >= 2;
			for (size_t k = 0; k < s.edges.size(); ++k) {
				rising = rising and std::isfinite(s.edges[k]) and (k == 0 or s.edges[k] > s.edges[k - 1]);
			}
			if (not rising) {
				Fail(path, where + ".Edges must be 2 or more energies, rising (keV)");
			}
		}
		if (su["FWHM"]) {
			for (const auto& p : Value<std::vector<std::vector<double>>>(su, "FWHM", where + ".", path)) {
				if (p.size() != 2 or not std::isfinite(p[0]) or not std::isfinite(p[1]) or p[1] <= 0.0 or (not s.fwhm.empty() and p[0] <= s.fwhm.back().first)) {
					Fail(path, where + ".FWHM must be [energy, fwhm] pairs (keV), the energies rising, each fwhm above 0");
				}
				s.fwhm.emplace_back(p[0], p[1]);
			}
			if (s.fwhm.empty()) {
				Fail(path, where + ".FWHM is empty");
			}
		}
		if (su["Factor"]) {
			if (not su["FWHM"]) {
				Fail(path, where + ".Factor goes with FWHM (the windows are Factor x FWHM wide)");
			}
			s.factor = Value<double>(su, "Factor", where + ".", path);
			if (not std::isfinite(s.factor) or s.factor <= 0.0) {
				Fail(path, where + ".Factor must be above 0");
			}
		}
		}
	}

	std::vector<double> WindowEdges(const Config::SumsConfig& s, double first, double top) {
		if (not s.edges.empty()) {
			return s.edges;
		}
		std::vector<double> e{first};
		auto fwhm = [&s](double x) {
			const auto& t = s.fwhm;
			if (x <= t.front().first) {
				return t.front().second;
			}
			if (x >= t.back().first) {
				return t.back().second;
			}
			size_t k = 1;
			while (t[k].first < x) {
				++k;
			}
			const double f = (x - t[k - 1].first) / (t[k].first - t[k - 1].first);
			return t[k - 1].second + f * (t[k].second - t[k - 1].second);
		};
		while (e.back() <= top) {
			double w = s.width;
			if (w <= 0.0) {
				const double half = s.factor * fwhm(e.back());
				w = s.factor * fwhm(e.back() + 0.5 * half);
			}
			e.push_back(e.back() + w);
		}
		return e;
	}

	std::vector<double> ReadEnergies(const std::string& file) {
		std::ifstream in(file);
		if (not in) {
			throw std::runtime_error("cannot read the levels file " + file);
		}
		std::vector<double> e;
		std::string line;
		int n = 0;
		while (std::getline(in, line)) {
			++n;
			const size_t hash = line.find('#');
			if (hash != std::string::npos) {
				line.erase(hash);
			}
			std::replace(line.begin(), line.end(), ',', ' ');
			std::istringstream words(line);
			std::string w;
			while (words >> w) {
				size_t used = 0;
				double v = 0.0;
				try {
					v = std::stod(w, &used);
				} catch (const std::exception&) {
					used = 0;
				}
				if (used != w.size() or not std::isfinite(v)) {
					throw std::runtime_error(file + " line " + std::to_string(n) + " : " + w + " is not an energy (keV)");
				}
				e.push_back(v);
			}
		}
		return e;
	}

	Config LoadConfig(const std::string& path) {
		std::ifstream in(path);
		if (not in) {
			throw std::runtime_error("cannot read the config " + path);
		}
		std::stringstream text;
		text << in.rdbuf();
		return ParseConfig(text.str(), path);
	}

	Config ParseConfig(const std::string& text, const std::string& path) {
		Config c;
		c.text = text;
		c.path = path;
		YAML::Node doc;
		try {
			doc = YAML::Load(text);
		} catch (const YAML::Exception& e) {
			Fail(path, std::string("not valid yaml : ") + e.what());
		}
		if (not doc.IsMap()) {
			Fail(path, "the config must be a map of keys (Data:, Response:, ...)");
		}
		CheckKeys(doc, {"Data", "Response", "Range", "ResponseRange", "Normalize", "NormalizeOn", "Simulated", "Iterations", "Background", "Errors", "Sums", "Prior", "Levels", "History", "WriteResponses", "Compute", "Output"}, "", path);
		// the spectra : one map (Range and Background may be beside it) or a list
		const YAML::Node data = doc["Data"];
		if (not data) {
			Fail(path, "Data is missing");
		}
		if (data.IsMap()) {
			c.spectra.push_back(Spectrum(data, "Data", path));
			if (doc["Range"]) {
				if (c.spectra[0].xrange) {
					Fail(path, "Range is given both in Data and beside it");
				}
				Ranges(doc["Range"], "Range", c.spectra[0], path);
			}
			if (doc["Background"]) {
				if (not c.spectra[0].backgrounds.empty()) {
					Fail(path, "Background is given both in Data and beside it");
				}
				c.spectra[0].backgrounds = Components(doc["Background"], "Background", path);
			}
		} else if (data.IsSequence() and data.size() > 0) {
			if (doc["Range"] or doc["Background"]) {
				Fail(path, "with several spectra Range and Background go in each of them (Data[N].Range)");
			}
			std::set<std::string> names;
			for (size_t ii = 0; ii < data.size(); ++ii) {
				c.spectra.push_back(Spectrum(data[ii], "Data[" + std::to_string(ii) + "]", path));
				if (not names.insert(c.spectra.back().name).second) {
					Fail(path, "two spectra are called " + c.spectra.back().name + " : give each a Name");
				}
			}
		} else {
			Fail(path, "Data must be a map (File:, Hist:) or a list of them");
		}
		// the free scales : a group of its own by default ; a Start or a Prior given twice in a group must agree
		{
			std::map<std::string, const BackgroundConfig*> seen;
			for (auto& s : c.spectra) {
				for (size_t k = 0; k < s.backgrounds.size(); ++k) {
					BackgroundConfig& b = s.backgrounds[k];
					if (not b.free) {
						continue;
					}
					if (b.group.empty()) {
						b.group = s.name + "_bg" + std::to_string(k + 1);
					}
					const auto it = seen.find(b.group);
					if (it == seen.end()) {
						seen[b.group] = &b;
						continue;
					}
					const BackgroundConfig& a = *it->second;
					if (a.start and b.start and *a.start != *b.start) {
						Fail(path, "the backgrounds of Group " + b.group + " give two Starts");
					}
					if (a.prior and b.prior and *a.prior != *b.prior) {
						Fail(path, "the backgrounds of Group " + b.group + " give two Priors");
					}
				}
			}
		}
		auto spectrum = [&](const std::string& name) {
			for (const auto& s : c.spectra) {
				if (s.name == name) {
					return true;
				}
			}
			return false;
		};
		const YAML::Node resp = doc["Response"];
		if (not resp or not resp.IsMap()) {
			Fail(path, "Response is missing or not a map (Mode: Matrix2D, List or Files, ...)");
		}
		const std::string mode = Text(resp, "Mode", "Response", path);
		if (mode == "Matrix2D") {
			c.mode = ResponseMode::Matrix2D;
			CheckKeys(resp, {"Mode", "File", "Hist", "States"}, "Response", path);
			c.matrix = {Text(resp, "File", "Response", path), Text(resp, "Hist", "Response", path)};
			if (resp["States"]) {
				std::string s = Value<std::string>(resp, "States", "Response.", path);
				std::transform(s.begin(), s.end(), s.begin(), [](unsigned char ch) { return static_cast<char>(std::tolower(ch)); });
				if (s != "x" and s != "y") {
					Fail(path, "Response.States " + s + " is not known : y (the default, a response function per y bin) or x (per x bin, the measured energy along y)");
				}
				c.statesx = s == "x";
			}
			if (c.spectra.size() != 1) {
				Fail(path, "Response Mode Matrix2D unfolds one spectrum, there are " + std::to_string(c.spectra.size()) + " : Files or List");
			}
		} else if (resp["States"]) {
			Fail(path, "Response.States goes with Mode Matrix2D (which axis of the TH2 holds the states)");
		} else if (mode == "List") {
			c.mode = ResponseMode::List;
			CheckKeys(resp, {"Mode", "File", "Hists"}, "Response", path);
			const std::string file = resp["File"] ? Text(resp, "File", "Response", path) : std::string();
			const YAML::Node hists = resp["Hists"];
			if (not hists or not hists.IsSequence() or hists.size() == 0) {
				Fail(path, "Response.Hists must be a list of {Hist: name, Tag: value, File: file}");
			}
			for (size_t ii = 0; ii < hists.size(); ++ii) {
				const std::string where = "Response.Hists[" + std::to_string(ii) + "]";
				const YAML::Node h = hists[ii];
				if (not h.IsMap()) {
					Fail(path, where + " must be a map {Hist: name, Tag: value}");
				}
				CheckKeys(h, {"File", "Hist", "Hists", "Tag", "Name"}, where, path);
				ListEntry e;
				if (h["Hists"]) {
					if (not h["Hists"].IsMap()) {
						Fail(path, where + ".Hists must map each spectrum to its histogram {total: h1, imo: h2}");
					}
					for (const auto& kv : h["Hists"]) {
						const std::string sname = kv.first.as<std::string>();
						if (not spectrum(sname)) {
							Fail(path, where + ".Hists : there is no spectrum " + sname);
						}
						e.hists[sname] = kv.second.as<std::string>();
					}
					for (const auto& s : c.spectra) {
						if (not e.hists.count(s.name)) {
							Fail(path, where + ".Hists has no histogram for the spectrum " + s.name);
						}
					}
				} else {
					e.ref.hist = Text(h, "Hist", where, path);
					if (c.spectra.size() > 1) {
						Fail(path, where + " : with several spectra give Hists: {spectrum: histogram, ...}");
					}
				}
				e.ref.file = h["File"] ? Text(h, "File", where, path) : file;
				if (e.ref.file.empty()) {
					Fail(path, where + " has no File and Response.File is not given");
				}
				if (h["Tag"]) {
					e.tag = Value<double>(h, "Tag", where + ".", path);
				}
				e.name = h["Name"] ? Text(h, "Name", where, path) : (e.ref.hist.empty() ? std::filesystem::path(e.ref.file).stem().string() : e.ref.hist);
				c.list.push_back(e);
			}
		} else if (mode == "Files") {
			c.mode = ResponseMode::Files;
			CheckKeys(resp, {"Mode", "Files", "Hists"}, "Response", path);
			c.files = Text(resp, "Files", "Response", path);
			if (const YAML::Node h = resp["Hists"]) {
				if (not h.IsMap()) {
					Fail(path, "Response.Hists must map each spectrum to its histogram in the files {total: MTAS_total, ...}");
				}
				for (const auto& kv : h) {
					const std::string sname = kv.first.as<std::string>();
					bool found = false;
					for (auto& s : c.spectra) {
						if (s.name == sname) {
							s.responsehist = kv.second.as<std::string>();
							found = true;
						}
					}
					if (not found) {
						Fail(path, "Response.Hists : there is no spectrum " + sname);
					}
				}
			}
		} else {
			Fail(path, "Response.Mode " + mode + " is not known : Matrix2D, List or Files");
		}
		if (doc["ResponseRange"]) {
			c.responserange = Interval(doc["ResponseRange"], "ResponseRange", path);
		}
		if (doc["Normalize"]) {
			c.normalize = Value<bool>(doc, "Normalize", "", path);
		}
		c.normalizeon = c.spectra.front().name;
		if (doc["NormalizeOn"]) {
			c.normalizeon = Value<std::string>(doc, "NormalizeOn", "", path);
			if (not spectrum(c.normalizeon)) {
				Fail(path, "NormalizeOn " + c.normalizeon + " is not a spectrum of Data");
			}
		}
		if (const YAML::Node sim = doc["Simulated"]) {
			if (not sim.IsMap()) {
				Fail(path, "Simulated must be a map {Default: N, NAME: N, Object: name}");
			}
			c.simulated.given = true;
			for (const auto& kv : sim) {
				const std::string key = kv.first.as<std::string>();
				if (key == "Object") {
					c.simulated.object = kv.second.as<std::string>();
					continue;
				}
				double v = 0.0;
				try {
					v = kv.second.as<double>();
				} catch (const YAML::Exception&) {
					Fail(path, "Simulated." + key + " must be a number of events");
				}
				if (not (v > 0.0)) {
					Fail(path, "Simulated." + key + " must be more than 0");
				}
				if (key == "Default") {
					c.simulated.fallback = v;
				} else {
					c.simulated.byname[key] = v;
				}
			}
		}
		if (const YAML::Node it = doc["Iterations"]) {
			CheckKeys(it, {"Max", "Tolerance", "Chi2Target", "Chi2"}, "Iterations", path);
			if (it["Max"]) {
				c.maxiterations = Value<int>(it, "Max", "Iterations.", path);
			}
			if (it["Tolerance"]) {
				c.tolerance = Value<double>(it, "Tolerance", "Iterations.", path);
			}
			if (it["Chi2Target"]) {
				c.chi2target = Value<double>(it, "Chi2Target", "Iterations.", path);
			}
			if (it["Chi2"]) {
				std::string s = Value<std::string>(it, "Chi2", "Iterations.", path);
				std::transform(s.begin(), s.end(), s.begin(), [](unsigned char ch) { return static_cast<char>(std::tolower(ch)); });
				if (s != "pearson" and s != "deviance") {
					Fail(path, "Iterations.Chi2 " + s + " is not known : pearson ((d - f)^2 / f, the default) or deviance (the Poisson deviance, 2 (f - d + d ln(d / f)))");
				}
				c.deviance = s == "deviance";
			}
			if (c.maxiterations < 1) {
				Fail(path, "Iterations.Max must be 1 or more");
			}
			if (c.tolerance < 0.0) {
				Fail(path, "Iterations.Tolerance must be 0 (never) or more");
			}
		}
		if (const YAML::Node er = doc["Errors"]) {
			CheckKeys(er, {"Replicas", "Seed", "Batch", "StartSpread", "Tree"}, "Errors", path);
			if (er["Replicas"]) {
				c.replicas = Value<int>(er, "Replicas", "Errors.", path);
			}
			if (er["Seed"]) {
				c.seed = Value<unsigned int>(er, "Seed", "Errors.", path);
			}
			if (er["Batch"]) {
				c.batch = Value<int>(er, "Batch", "Errors.", path);
				if (c.batch < 1 or c.batch > 256) {
					Fail(path, "Errors.Batch must be from 1 (one by one) to 256");
				}
			}
			if (er["Tree"]) {
				c.replicatree = Value<bool>(er, "Tree", "Errors.", path);
			}
			if (er["StartSpread"]) {
				c.startspread = Value<double>(er, "StartSpread", "Errors.", path);
				if (not std::isfinite(c.startspread) or c.startspread < 1.0) {
					Fail(path, "Errors.StartSpread must be 1 (every replica starts flat) or more : 2 starts each state of each replica within a factor 2 of flat (one sigma)");
				}
			}
			if (c.replicas < 0 or c.replicas == 1) {
				Fail(path, "Errors.Replicas must be 0 (no errors) or 2 or more");
			}
		}
		if (const YAML::Node pr = doc["Prior"]) {
			CheckKeys(pr, {"File", "Hist", "Floor"}, "Prior", path);
			c.prior.given = true;
			c.prior.ref = {Text(pr, "File", "Prior", path), Text(pr, "Hist", "Prior", path)};
			if (pr["Floor"]) {
				c.prior.floor = Value<double>(pr, "Floor", "Prior.", path);
				if (not std::isfinite(c.prior.floor) or c.prior.floor < 0.0) {
					Fail(path, "Prior.Floor must be 0 (a level the prior leaves at 0 is refused) or more (times the prior's mean)");
				}
			}
		}
		if (const YAML::Node su = doc["Sums"]) {
			CheckKeys(su, {"Width", "Edges", "FWHM", "Factor"}, "Sums", path);
			Windows(su, "Sums", path, c.sums);
		}
		if (const YAML::Node lv = doc["Levels"]) {
			CheckKeys(lv, {"Discrete", "Continuum", "Density"}, "Levels", path);
			auto& l = c.levels;
			l.given = true;
			if (const YAML::Node d = lv["Discrete"]) {
				if (d.IsMap()) {
					CheckKeys(d, {"File"}, "Levels.Discrete", path);
					l.discretefile = Text(d, "File", "Levels.Discrete", path);
					try {
						l.discrete = ReadEnergies(l.discretefile);
					} catch (const std::runtime_error& e) {
						Fail(path, std::string("Levels.Discrete : ") + e.what());
					}
				} else {
					l.discrete = Value<std::vector<double>>(lv, "Discrete", "Levels.", path);
				}
				std::sort(l.discrete.begin(), l.discrete.end());
				for (size_t k = 0; k < l.discrete.size(); ++k) {
					if (not std::isfinite(l.discrete[k]) or l.discrete[k] < 0.0) {
						Fail(path, "Levels.Discrete : the level energies must be 0 or more (keV)");
					}
					if (k > 0 and l.discrete[k] == l.discrete[k - 1]) {
						Fail(path, fmt::format("Levels.Discrete : the level {:g} keV is listed twice", l.discrete[k]));
					}
				}
			}
			if (const YAML::Node co = lv["Continuum"]) {
				CheckKeys(co, {"From", "Width", "Edges", "FWHM", "Factor"}, "Levels.Continuum", path);
				l.continuum = true;
				Windows(co, "Levels.Continuum", path, l.windows);
				if (co["From"]) {
					l.from = Value<double>(co, "From", "Levels.Continuum.", path);
				} else if (not l.windows.edges.empty()) {
					l.from = l.windows.edges.front();
				} else {
					Fail(path, "Levels.Continuum needs From (keV), where the pseudo-levels start (with Edges, the first edge by default)");
				}
				if (not std::isfinite(l.from)) {
					Fail(path, "Levels.Continuum.From must be an energy (keV)");
				}
			}
			if (const YAML::Node de = lv["Density"]) {
				if (de.IsMap()) {
					CheckKeys(de, {"Temperature"}, "Levels.Density", path);
					l.temperature = Value<double>(de, "Temperature", "Levels.Density.", path);
					if (not std::isfinite(l.temperature) or l.temperature <= 0.0) {
						Fail(path, "Levels.Density.Temperature must be above 0 (keV)");
					}
				} else {
					std::string s = Value<std::string>(lv, "Density", "Levels.", path);
					std::transform(s.begin(), s.end(), s.begin(), [](unsigned char ch) { return static_cast<char>(std::tolower(ch)); });
					if (s != "flat") {
						Fail(path, "Levels.Density " + s + " is not known : flat (the default, equal incident counts per level) or {Temperature: T} (keV, e^(E / T))");
					}
				}
			}
			if (l.discrete.empty() and not l.continuum) {
				Fail(path, "Levels needs Discrete (the known levels), Continuum (the pseudo-levels) or both");
			}
		}
		if (const YAML::Node hi = doc["History"]) {
			CheckKeys(hi, {"Every"}, "History", path);
			if (hi["Every"]) {
				c.historyevery = Value<int>(hi, "Every", "History.", path);
			}
			if (c.historyevery < 0) {
				Fail(path, "History.Every must be 0 (automatic) or more");
			}
		}
		if (doc["WriteResponses"]) {
			c.writeresponses = Value<bool>(doc, "WriteResponses", "", path);
		}
		if (const YAML::Node cp = doc["Compute"]) {
			CheckKeys(cp, {"Device", "Platform", "Index", "Storage"}, "Compute", path);
			if (cp["Storage"]) {
				c.compute.storage = Value<std::string>(cp, "Storage", "Compute.", path);
				if (c.compute.storage != "auto" and c.compute.storage != "dense" and c.compute.storage != "sparse") {
					Fail(path, "Compute.Storage " + c.compute.storage + " is not known : auto, dense or sparse");
				}
			}
			if (cp["Device"]) {
				c.compute.device = Value<std::string>(cp, "Device", "Compute.", path);
				if (c.compute.device != "auto" and c.compute.device != "cpu" and c.compute.device != "gpu") {
					Fail(path, "Compute.Device " + c.compute.device + " is not known : auto, cpu or gpu");
				}
			}
			if (cp["Platform"]) {
				c.compute.platform = Value<int>(cp, "Platform", "Compute.", path);
			}
			if (cp["Index"]) {
				c.compute.index = Value<int>(cp, "Index", "Compute.", path);
				if (c.compute.index < 0) {
					Fail(path, "Compute.Index must be 0 or more");
				}
			}
		}
		// Output : the prefix, or {Prefix: ..., Originals: true|false}
		if (doc["Output"]) {
			const YAML::Node out = doc["Output"];
			if (out.IsMap()) {
				CheckKeys(out, {"Prefix", "Originals"}, "Output", path);
				if (out["Prefix"]) {
					c.output = OutputPrefix(Value<std::string>(out, "Prefix", "Output.", path));
				}
				if (out["Originals"]) {
					c.originals = Value<bool>(out, "Originals", "Output.", path);
				}
			} else {
				c.output = OutputPrefix(Value<std::string>(doc, "Output", "", path));
			}
		}
		return c;
	}
}
