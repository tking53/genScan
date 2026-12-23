// GenCaenSettings : print a CoMPASS settings.xml in a human readable form
//
// CoMPASS stores every board's parameters once at the board level (these are the defaults for all of the
// channels of that board) and then lists, per channel, only the parameters that the channel overrides.
// This tool prints, for each board, one line per parameter grouped by category with the board value, its
// unit and any channel overrides, the other board fields and the probes of the traces, followed by every other
// part of the file (acquisition, time correlation, event groups, virtual channels, ...). Only the parameter
// descriptors (limits and allowed values of each parameter) are left out.

#include <algorithm>
#include <cctype>
#include <cstdlib>
#include <map>
#include <set>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

#include <spdlog/spdlog.h>
#include <spdlog/fmt/fmt.h>

#include <boost/program_options.hpp>

#include <pugixml.hpp>

namespace {

struct ParamInfo {
	std::string key;      ///< full CoMPASS key, e.g. SRV_PARAM_CH_THRESHOLD
	std::string name;     ///< key with the SRV_PARAM_ / SW_PARAMETER_ / SW_PARAM_ prefix removed
	std::string category; ///< descriptor category, e.g. DISCRIMINATOR
	std::string unit;     ///< printable unit, empty if none
	std::string value;    ///< board level value
	std::string def;      ///< CoMPASS default value
	int priority = 0;     ///< GUI ordering inside the category
	bool software = false;///< SW_* parameters are CoMPASS software settings, not written to the digitizer
};

struct TraceInfo {
	int code = -1;               ///< traceCode, the trace slot
	bool analog = false;         ///< analogue : an analog probe, else a digital one
	std::string probe;           ///< probeCode, the signal shown in the slot
	std::vector<std::string> available; ///< availableProbeCodes
};

struct BoardInfo {
	std::string id;
	std::string label;
	std::string model;
	std::string serial;
	std::string dpp;
	std::string connection;
	std::string link;
	std::string node;
	std::string rocfw;
	std::string amcfw;
	int bits = 0;
	int nchannels = 0;
	double sampleps = 0.0; ///< sampleTime in ps
	std::vector<ParamInfo> params;
	std::map<std::string, std::vector<std::pair<int, std::string>>> overrides; ///< key -> (channel, value)
	std::vector<int> enabled;
	std::vector<TraceInfo> traces;
	std::vector<std::pair<std::string, std::string>> other; ///< every other board field, in file order
};

struct Options {
	std::vector<std::string> boards;
	std::set<std::string> categories; ///< upper case
	bool changed = false;
	bool hardware = false;
};

const std::vector<std::string> CategoryOrder = {
	"INPUT", "DISCRIMINATOR", "QDC", "TRAPEZOID", "TRIGGER_VETO_COINCIDENCE", "REJECTIONS",
	"SYNC", "ENERGY_CALIBRATION", "PARTICLE_ID", "SPECTRA", "MISC"
};

std::string ToUpper(std::string s) {
	std::transform(s.begin(), s.end(), s.begin(), [](unsigned char c) { return std::toupper(c); });
	return s;
}

// numbers are reprinted with 10 significant digits ("15.0" -> "15", "39.900000000000006" -> "39.9"),
// text values are untouched
std::string CleanValue(const std::string& v) {
	if (v.empty()) {
		return v;
	}
	char* end = nullptr;
	double d = std::strtod(v.c_str(), &end);
	if (end != v.c_str() + v.size()) {
		return v;
	}
	return fmt::format("{:.10g}", d);
}

std::string StripPrefix(const std::string& key) {
	for (const std::string prefix : {"SRV_PARAM_", "SW_PARAMETER_", "SW_PARAM_"}) {
		if (key.rfind(prefix, 0) == 0) {
			return key.substr(prefix.size());
		}
	}
	return key;
}

std::string Unit(const std::string& udm) {
	static const std::map<std::string, std::string> units = {
		{"NANOS", "ns"}, {"LSB", "LSB"}, {"SECOND", "s"}, {"PERCENT", "%"}, {"CELSIUS", "C"}, {"ADIMENSIONAL", ""}
	};
	auto it = units.find(udm);
	if (it != units.end()) {
		return it->second;
	}
	return udm;
}

std::string Join(const std::vector<int>& v) {
	if (v.empty()) {
		return "none";
	}
	std::string out;
	for (size_t ii = 0; ii < v.size(); ++ii) {
		out += (ii ? ", " : "") + std::to_string(v[ii]);
	}
	return out;
}

// the value of a node : its text ("-" when CoMPASS marks it unset), for a map of entries "key=value ...", else
// "name=value ..." of its children
std::string Flatten(const pugi::xml_node& node) {
	if (node.attribute("xsi:nil").as_bool(false)) {
		return "-";
	}
	if (not node.first_child() or node.first_child().type() != pugi::node_element) {
		return CleanValue(node.child_value());
	}
	std::string value;
	const bool map = static_cast<bool>(node.child("entry"));
	for (auto child : node.children()) {
		if (child.type() != pugi::node_element) {
			continue;
		}
		if (map) {
			value += fmt::format("{}{}={}", value.empty() ? "" : " ", child.child_value("key"), Flatten(child.child("value")));
		} else {
			value += fmt::format("{}{}={}", value.empty() ? "" : " ", child.name(), Flatten(child));
		}
	}
	return value;
}

// the element children of a node as (name, value), a name that repeats (one per channel or group) on one line
std::vector<std::pair<std::string, std::string>> Fields(const pugi::xml_node& node, const std::set<std::string>& skip = {}) {
	std::vector<std::pair<std::string, std::string>> fields;
	std::map<std::string, size_t> index;
	for (auto child : node.children()) {
		if (child.type() != pugi::node_element or skip.count(child.name())) {
			continue;
		}
		auto it = index.find(child.name());
		if (it == index.end()) {
			index[child.name()] = fields.size();
			fields.emplace_back(child.name(), Flatten(child));
		} else {
			fields[it->second].second += ", " + Flatten(child);
		}
	}
	return fields;
}

// name value lines, the names in one column
void PrintFields(const std::vector<std::pair<std::string, std::string>>& fields) {
	size_t width = 0;
	for (const auto& [name, value] : fields) {
		width = std::max(width, name.size());
	}
	for (const auto& [name, value] : fields) {
		auto line = fmt::format("    {:<{}}  {}", name, width, value);
		while (not line.empty() and line.back() == ' ') {
			line.pop_back();
		}
		fmt::print("{}\n", line);
	}
}

ParamInfo MakeParam(const std::string& key, const std::string& value, const pugi::xml_node& descriptor) {
	ParamInfo p;
	p.key = key;
	p.name = StripPrefix(key);
	p.value = CleanValue(value);
	p.software = key.rfind("SW_", 0) == 0;
	if (descriptor) {
		p.category = descriptor.child_value("category");
		p.unit = Unit(descriptor.child_value("udm"));
		p.def = CleanValue(descriptor.child_value("defaultValue"));
		p.priority = descriptor.child("priority").text().as_int(0);
	}
	if (p.category.empty()) {
		p.category = "OTHER";
	}
	return p;
}

BoardInfo ParseBoard(const pugi::xml_node& board, const std::map<std::string, pugi::xml_node>& globaldesc) {
	BoardInfo b;
	b.id = board.child_value("id");
	b.label = board.child_value("label");
	b.model = board.child_value("modelName");
	b.serial = board.child_value("serialNumber");
	b.dpp = board.child_value("dppType");
	b.connection = board.child_value("connectionType");
	b.link = board.child_value("linkNum");
	b.node = board.child_value("conetNode");
	for (auto [name, out] : {std::pair{"rocFirmware", &b.rocfw}, std::pair{"amcFirmware", &b.amcfw}}) {
		auto fw = board.child(name);
		if (fw) {
			*out = fmt::format("{}.{} ({})", fw.child_value("major"), fw.child_value("minor"), fw.child_value("build"));
		}
	}
	b.bits = board.child("adcBitCount").text().as_int(0);
	b.nchannels = board.child("channelCount").text().as_int(0);
	b.sampleps = board.child("sampleTime").text().as_double(0.0);

	// probes : one trace node per slot, the probe code it shows and the codes it could show
	for (auto trace : board.children("trace")) {
		TraceInfo t;
		t.code = trace.child("traceCode").text().as_int(-1);
		t.analog = trace.child("analogue").text().as_bool(false);
		t.probe = trace.child_value("probeCode");
		for (auto code : trace.children("availableProbeCodes")) {
			t.available.push_back(code.child_value());
		}
		b.traces.push_back(t);
	}
	std::stable_sort(b.traces.begin(), b.traces.end(), [](const TraceInfo& l, const TraceInfo& r) { return l.code < r.code; });

	// every board field the lines above and below don't print
	static const std::set<std::string> used = {
		"id", "label", "modelName", "serialNumber", "dppType", "connectionType", "linkNum", "conetNode", "rocFirmware",
		"amcFirmware", "adcBitCount", "channelCount", "sampleTime", "parameters", "channel", "trace"
	};
	b.other = Fields(board, used);

	std::map<std::string, size_t> index;
	for (auto entry : board.child("parameters").children("entry")) {
		std::string key = entry.child_value("key");
		auto value = entry.child("value");
		index[key] = b.params.size();
		b.params.push_back(MakeParam(key, value.child_value("value"), value.child("descriptor")));
	}

	for (auto channel : board.children("channel")) {
		int ch = channel.child("index").text().as_int(-1);
		for (auto entry : channel.child("values").children("entry")) {
			std::string key = entry.child_value("key");
			if (not entry.child("value")) {
				// CoMPASS keeps an entry without a value when an override was removed, the board value applies
				continue;
			}
			b.overrides[key].emplace_back(ch, CleanValue(entry.child_value("value")));
			if (index.find(key) == index.end()) {
				// a channel only parameter, take the unit and category from the global descriptor list
				auto gd = globaldesc.find(key);
				index[key] = b.params.size();
				b.params.push_back(MakeParam(key, "", gd != globaldesc.end() ? gd->second : pugi::xml_node()));
			}
		}
	}

	auto en = index.find("SRV_PARAM_CH_ENABLED");
	if (en != index.end()) {
		std::map<int, std::string> state;
		for (int ch = 0; ch < b.nchannels; ++ch) {
			state[ch] = b.params[en->second].value;
		}
		for (const auto& [ch, v] : b.overrides["SRV_PARAM_CH_ENABLED"]) {
			state[ch] = v;
		}
		for (const auto& [ch, v] : state) {
			if (v == "true") {
				b.enabled.push_back(ch);
			}
		}
	}
	return b;
}

bool BoardSelected(const BoardInfo& b, const Options& opt) {
	if (opt.boards.empty()) {
		return true;
	}
	for (const auto& want : opt.boards) {
		auto w = ToUpper(want);
		for (const auto& have : {b.label, b.model, b.id}) {
			if (ToUpper(have).find(w) != std::string::npos) {
				return true;
			}
		}
	}
	return false;
}

std::string NsPerSample(double ps) {
	if (ps <= 0.0) {
		return "? ns/sample";
	}
	return fmt::format("{:g} ns/sample", ps / 1000.0);
}

void PrintBoard(const BoardInfo& b, const Options& opt) {
	fmt::print("\n=== Board {} : {} serial {}, {}, {} channels, {} bit, {}", b.label, b.model, b.serial, b.dpp, b.nchannels, b.bits, NsPerSample(b.sampleps));
	if (b.sampleps > 0.0) {
		fmt::print(" ({:g} MS/s)", 1.0e6 / b.sampleps);
	}
	fmt::print("\n    id {}, connection {} link {} node {}, ROC fw {}, AMC fw {}\n", b.id, b.connection, b.link, b.node, b.rocfw, b.amcfw);
	fmt::print("    enabled channels: {}\n", Join(b.enabled));

	if (opt.categories.empty() or opt.categories.count("BOARD")) {
		fmt::print("\n  BOARD\n");
		PrintFields(b.other);
	}
	if (not b.traces.empty() and (opt.categories.empty() or opt.categories.count("PROBES"))) {
		// the slots in traceCode order; CoMPASS stores only the codes, not the names of the signals
		fmt::print("\n  PROBES\n");
		fmt::print("    {:<5}  {:<7}  {:<10}  {}\n", "Trace", "Type", "Probe code", "Available codes");
		for (const auto& t : b.traces) {
			std::string available;
			for (const auto& a : t.available) {
				available += (available.empty() ? "" : " ") + a;
			}
			fmt::print("    {:<5}  {:<7}  {:<10}  {}\n", t.code, t.analog ? "analog" : "digital", t.probe, available);
		}
	}

	std::vector<std::string> order = CategoryOrder;
	for (const auto& p : b.params) {
		if (std::find(order.begin(), order.end(), p.category) == order.end()) {
			order.push_back(p.category);
		}
	}

	size_t namewidth = 9;
	size_t valuewidth = 11;
	for (const auto& p : b.params) {
		namewidth = std::max(namewidth, p.name.size() + (p.software ? 5 : 0));
		valuewidth = std::max(valuewidth, p.value.size());
	}

	for (const auto& cat : order) {
		if (not opt.categories.empty() and opt.categories.find(cat) == opt.categories.end()) {
			continue;
		}
		std::vector<const ParamInfo*> rows;
		for (const auto& p : b.params) {
			if (p.category != cat) {
				continue;
			}
			if (opt.hardware and p.software) {
				continue;
			}
			bool overridden = b.overrides.find(p.key) != b.overrides.end();
			if (opt.changed and p.value == p.def and not overridden) {
				continue;
			}
			rows.push_back(&p);
		}
		if (rows.empty()) {
			continue;
		}
		std::stable_sort(rows.begin(), rows.end(), [](const ParamInfo* l, const ParamInfo* r) { return l->priority < r->priority; });
		fmt::print("\n  {}\n", cat);
		fmt::print("    {:<{}}  {:<{}}  {:<5}  {}\n", "Parameter", namewidth, "Board value", valuewidth, "Unit", "Channel overrides");
		for (const auto* p : rows) {
			std::string chans;
			auto ov = b.overrides.find(p->key);
			if (ov != b.overrides.end()) {
				for (const auto& [ch, v] : ov->second) {
					chans += fmt::format("{}ch{}={}", chans.empty() ? "" : " ", ch, v);
				}
			}
			std::string name = p->software ? p->name + " [sw]" : p->name;
			auto line = fmt::format("    {:<{}}  {:<{}}  {:<5}  {}", name, namewidth, p->value, valuewidth, p->unit, chans);
			while (not line.empty() and line.back() == ' ') {
				line.pop_back();
			}
			fmt::print("{}\n", line);
		}
	}
}

// print a memento as name value lines, "none" when it is empty
void PrintMemento(const std::string& title, const pugi::xml_node& node, const std::vector<BoardInfo>& boards) {
	fmt::print("\n=== {}\n", title);
	auto fields = Fields(node);
	if (fields.empty()) {
		fmt::print("    none\n");
		return;
	}
	for (auto& [name, value] : fields) {
		if (name == "referenceChannel") {
			// written as channel@boardid
			auto at = value.find('@');
			if (at != std::string::npos) {
				auto id = value.substr(at + 1);
				for (const auto& b : boards) {
					if (b.id == id) {
						value = fmt::format("channel {} of {}", value.substr(0, at), b.label);
					}
				}
			}
		}
	}
	PrintFields(fields);
}

int PrintFile(const std::string& filename, const Options& opt) {
	pugi::xml_document doc;
	auto result = doc.load_file(filename.c_str());
	if (not result) {
		spdlog::error("Unable to read {} : {}", filename, result.description());
		return EXIT_FAILURE;
	}
	auto config = doc.child("configuration");
	if (not config or not config.child("board")) {
		spdlog::error("{} does not look like a CoMPASS settings.xml (no configuration/board)", filename);
		return EXIT_FAILURE;
	}

	std::map<std::string, pugi::xml_node> globaldesc;
	for (auto desc : config.children("parameterDescriptor")) {
		globaldesc[desc.child_value("id")] = desc;
	}

	std::vector<BoardInfo> boards;
	for (auto board : config.children("board")) {
		boards.push_back(ParseBoard(board, globaldesc));
	}

	fmt::print("=== File {} : {} board{}\n", filename, boards.size(), boards.size() == 1 ? "" : "s");
	size_t lw = 5;
	size_t mw = 5;
	for (const auto& b : boards) {
		lw = std::max(lw, b.label.size());
		mw = std::max(mw, b.model.size());
	}
	for (const auto& b : boards) {
		fmt::print("    {:<{}}  {:<{}}  {:<8}  {:>2} ch  {:>2} bit  {:>14}  enabled: {}\n", b.label, lw, b.model, mw, b.dpp, b.nchannels, b.bits, NsPerSample(b.sampleps), Join(b.enabled));
	}

	for (const auto& b : boards) {
		if (BoardSelected(b, opt)) {
			PrintBoard(b, opt);
		}
	}

	// every other part of the file, in file order : the mementos under their own titles, single values together
	static const std::map<std::string, std::string> titles = {
		{"acquisitionMemento", "Acquisition"}, {"timeCorrelationsMemento", "Time correlation"},
		{"eventGroupMemento", "Event groups"}, {"virtualChannelMemento", "Virtual channels"},
		{"virtualChannelsMemento", "Virtual channels"}
	};
	std::vector<std::pair<std::string, std::string>> single;
	for (auto child : config.children()) {
		std::string name = child.name();
		if (child.type() != pugi::node_element or name == "board" or name == "parameterDescriptor") {
			continue;
		}
		auto title = titles.find(name);
		if (title != titles.end() or (child.first_child() and child.first_child().type() == pugi::node_element)) {
			PrintMemento(title != titles.end() ? title->second : name, child, boards);
		} else if (name.find("Memento") != std::string::npos) {
			PrintMemento(name, child, boards);
		} else {
			single.emplace_back(name, CleanValue(child.child_value()));
		}
	}
	if (not single.empty()) {
		fmt::print("\n=== Other\n");
		PrintFields(single);
	}
	fmt::print("\n");
	return EXIT_SUCCESS;
}

}

int main(int argc, char* argv[]) {
	std::vector<std::string> files;
	std::vector<std::string> categories;
	Options opt;

	// clang-format off
	boost::program_options::options_description cmdline_options("GenCaenSettings [options] settings.xml [more.xml ...]");
	cmdline_options.add_options()
		("input,i", boost::program_options::value<std::vector<std::string>>(&files), "CoMPASS settings.xml file(s)")
		("board,b", boost::program_options::value<std::vector<std::string>>(&opt.boards), "only print boards whose label, model or id contains this (repeatable)")
		("category,c", boost::program_options::value<std::vector<std::string>>(&categories), "only print this parameter category, e.g. discriminator, or board / probes (repeatable)")
		("changed", "only print parameters that differ from the CoMPASS default or are overridden by a channel")
		("hardware", "hide the CoMPASS software parameters (SW_*)")
		("help,h", "produce this message");
	// clang-format on

	boost::program_options::positional_options_description p;
	p.add("input", -1);

	try {
		boost::program_options::variables_map vm;
		store(boost::program_options::command_line_parser(argc, argv).options(cmdline_options).positional(p).run(), vm);
		notify(vm);
		if (vm.count("help") or files.empty()) {
			std::stringstream ss;
			ss << cmdline_options;
			fmt::print("{}\n", ss.str());
			return files.empty() and not vm.count("help") ? EXIT_FAILURE : EXIT_SUCCESS;
		}
		opt.changed = vm.count("changed");
		opt.hardware = vm.count("hardware");
	} catch (std::exception& e) {
		spdlog::error(e.what());
		return EXIT_FAILURE;
	}
	for (const auto& c : categories) {
		opt.categories.insert(ToUpper(c));
	}

	int status = EXIT_SUCCESS;
	for (const auto& f : files) {
		if (PrintFile(f, opt) != EXIT_SUCCESS) {
			status = EXIT_FAILURE;
		}
	}
	return status;
}
