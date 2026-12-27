#include "BayesConfig.hpp"

#include <filesystem>
#include <fstream>
#include <set>
#include <sstream>
#include <stdexcept>

#include <spdlog/spdlog.h>
#include <yaml-cpp/yaml.h>

namespace Bayesian {
	Config::Config() :
		mode(ResponseMode::Matrix2D),
		normalize(false),
		maxiterations(1000),
		tolerance(1.0e-6),
		replicas(0),
		seed(12345),
		historyevery(0) {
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
	}

	std::string OutputPrefix(const std::string& name) {
		const std::string ext = ".root";
		if (name.size() > ext.size() and name.compare(name.size() - ext.size(), ext.size(), ext) == 0) {
			return name.substr(0, name.size() - ext.size());
		}
		return name;
	}

	void CheckOutputs(const Config& c) {
		std::vector<std::pair<std::string, std::string>> inputs;
		inputs.push_back({"the Data file", c.data.file});
		if (c.mode == ResponseMode::Matrix2D) {
			inputs.push_back({"the Response file", c.matrix.file});
		}
		for (size_t ii = 0; ii < c.list.size(); ++ii) {
			inputs.push_back({"the file of Response.Hists[" + std::to_string(ii) + "]", c.list[ii].ref.file});
		}
		if (c.background) {
			inputs.push_back({"the Background file", c.background->file});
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
		CheckKeys(doc, {"Data", "Response", "Range", "ResponseRange", "Normalize", "Iterations", "Background", "Errors", "History", "Compute", "Output"}, "", path);
		c.data = Ref(doc["Data"], "Data", path);
		const YAML::Node resp = doc["Response"];
		if (not resp or not resp.IsMap()) {
			Fail(path, "Response is missing or not a map (Mode: Matrix2D or List, ...)");
		}
		const std::string mode = Text(resp, "Mode", "Response", path);
		if (mode == "Matrix2D") {
			c.mode = ResponseMode::Matrix2D;
			CheckKeys(resp, {"Mode", "File", "Hist"}, "Response", path);
			c.matrix = {Text(resp, "File", "Response", path), Text(resp, "Hist", "Response", path)};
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
				CheckKeys(h, {"File", "Hist", "Tag"}, where, path);
				ListEntry e;
				e.ref.hist = Text(h, "Hist", where, path);
				e.ref.file = h["File"] ? Text(h, "File", where, path) : file;
				if (e.ref.file.empty()) {
					Fail(path, where + " has no File and Response.File is not given");
				}
				if (h["Tag"]) {
					e.tag = Value<double>(h, "Tag", where + ".", path);
				}
				c.list.push_back(e);
			}
		} else {
			Fail(path, "Response.Mode " + mode + " is not known : Matrix2D or List");
		}
		if (doc["Range"]) {
			c.range = Interval(doc["Range"], "Range", path);
		}
		if (doc["ResponseRange"]) {
			c.responserange = Interval(doc["ResponseRange"], "ResponseRange", path);
		}
		if (doc["Normalize"]) {
			c.normalize = Value<bool>(doc, "Normalize", "", path);
		}
		if (const YAML::Node it = doc["Iterations"]) {
			CheckKeys(it, {"Max", "Tolerance", "Chi2Target"}, "Iterations", path);
			if (it["Max"]) {
				c.maxiterations = Value<int>(it, "Max", "Iterations.", path);
			}
			if (it["Tolerance"]) {
				c.tolerance = Value<double>(it, "Tolerance", "Iterations.", path);
			}
			if (it["Chi2Target"]) {
				c.chi2target = Value<double>(it, "Chi2Target", "Iterations.", path);
			}
			if (c.maxiterations < 1) {
				Fail(path, "Iterations.Max must be 1 or more");
			}
			if (c.tolerance < 0.0) {
				Fail(path, "Iterations.Tolerance must be 0 (never) or more");
			}
		}
		if (doc["Background"]) {
			c.background = Ref(doc["Background"], "Background", path);
		}
		if (const YAML::Node er = doc["Errors"]) {
			CheckKeys(er, {"Replicas", "Seed"}, "Errors", path);
			if (er["Replicas"]) {
				c.replicas = Value<int>(er, "Replicas", "Errors.", path);
			}
			if (er["Seed"]) {
				c.seed = Value<unsigned int>(er, "Seed", "Errors.", path);
			}
			if (c.replicas < 0 or c.replicas == 1) {
				Fail(path, "Errors.Replicas must be 0 (no errors) or 2 or more");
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
		if (const YAML::Node cp = doc["Compute"]) {
			CheckKeys(cp, {"Device", "Platform", "Index"}, "Compute", path);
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
		if (doc["Output"]) {
			c.output = OutputPrefix(Value<std::string>(doc, "Output", "", path));
		}
		return c;
	}
}
