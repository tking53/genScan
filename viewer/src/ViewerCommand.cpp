#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <sstream>
#include <stdexcept>

#include "ViewerCommand.hpp"

namespace Viewer {
	std::string ToUpper(std::string text) {
		for (auto& c : text) {
			c = static_cast<char>(std::toupper(static_cast<unsigned char>(c)));
		}
		return text;
	}

	std::string CommandLine::Upper(size_t ii) const {
		return ii < this->args.size() ? ToUpper(this->args[ii]) : std::string();
	}

	bool ParseNumber(const std::string& text, double& value) {
		if (text.empty()) {
			return false;
		}
		const char* begin = text.c_str();
		char* end = nullptr;
		double v = std::strtod(begin, &end);
		if (end == begin or *end != '\0' or not std::isfinite(v)) {
			return false;
		}
		value = v;
		return true;
	}

	bool IsFloatLiteral(const std::string& text) {
		double v = 0.0;
		if (not ParseNumber(text, v)) {
			return false;
		}
		return text.find_first_of(".eE") != std::string::npos;
	}

	CommandLine ParseLine(const std::string& line) {
		CommandLine cmd;
		cmd.raw = line;
		std::string text = line;
		auto semi = text.find(';');
		if (semi != std::string::npos) {
			text = text.substr(0, semi);
		}
		// the verb ends at the first delimiter
		size_t pos = 0;
		while (pos < text.size() and std::isspace(static_cast<unsigned char>(text[pos]))) {
			++pos;
		}
		size_t start = pos;
		while (pos < text.size() and not std::isspace(static_cast<unsigned char>(text[pos])) and text[pos] != ',' and text[pos] != '(' and text[pos] != ')') {
			++pos;
		}
		cmd.verb = ToUpper(text.substr(start, pos - start));
		std::string rest = text.substr(pos);
		auto first = rest.find_first_not_of(" \t,");
		auto last = rest.find_last_not_of(" \t\r\n");
		cmd.rest = (first == std::string::npos) ? "" : rest.substr(first, last - first + 1);
		std::string current;
		for (char c : rest) {
			if (std::isspace(static_cast<unsigned char>(c)) or c == ',' or c == '(' or c == ')') {
				if (not current.empty()) {
					cmd.args.push_back(current);
					current.clear();
				}
			} else {
				current += c;
			}
		}
		if (not current.empty()) {
			cmd.args.push_back(current);
		}
		return cmd;
	}

	bool IsAssignment(const std::string& line, std::string& name, std::string& expr) {
		std::string text = line;
		auto semi = text.find(';');
		if (semi != std::string::npos) {
			text = text.substr(0, semi);
		}
		auto eq = text.find('=');
		if (eq == std::string::npos) {
			return false;
		}
		std::string lhs = text.substr(0, eq);
		std::string rhs = text.substr(eq + 1);
		auto trim = [](std::string s) {
			auto a = s.find_first_not_of(" \t");
			auto b = s.find_last_not_of(" \t\r\n");
			return a == std::string::npos ? std::string() : s.substr(a, b - a + 1);
		};
		lhs = trim(lhs);
		rhs = trim(rhs);
		if (lhs.empty() or rhs.empty() or lhs.size() > 8 or not std::isalpha(static_cast<unsigned char>(lhs[0]))) {
			return false;
		}
		for (char c : lhs) {
			if (not std::isalnum(static_cast<unsigned char>(c)) and c != '_') {
				return false;
			}
		}
		name = ToUpper(lhs);
		expr = rhs;
		return true;
	}

	namespace {
		/// a [...] class at pattern[p] : [0-4], [01234], [!5] or [^5] ; true with end past the ] when it is one,
		/// false when there is no closing ] (the [ is then a plain character)
		bool ClassAt(const std::string& pattern, size_t p, char c, bool& matched, size_t& end) {
			size_t q = p + 1;
			bool negate = false;
			if (q < pattern.size() and (pattern[q] == '!' or pattern[q] == '^')) {
				negate = true;
				++q;
			}
			const size_t first = q;
			matched = false;
			// a ] right after the [ (or [!) is a member
			while (q < pattern.size() and (pattern[q] != ']' or q == first)) {
				if (q + 2 < pattern.size() and pattern[q + 1] == '-' and pattern[q + 2] != ']') {
					if (pattern[q] <= c and c <= pattern[q + 2]) {
						matched = true;
					}
					q += 3;
				} else {
					if (pattern[q] == c) {
						matched = true;
					}
					++q;
				}
			}
			if (q >= pattern.size()) {
				return false;
			}
			matched = matched != negate;
			end = q + 1;
			return true;
		}
	} // namespace

	bool HasGlob(const std::string& text) {
		if (text.find_first_of("*?") != std::string::npos) {
			return true;
		}
		const size_t open = text.find('[');
		return open != std::string::npos and text.find(']', open + 2) != std::string::npos;
	}

	bool GlobMatch(const std::string& pattern_in, const std::string& text_in, bool blind) {
		// case blind : both in upper case, a class range [a-c] becomes [A-C]
		const std::string pattern = blind ? ToUpper(pattern_in) : pattern_in;
		const std::string text = blind ? ToUpper(text_in) : text_in;
		size_t p = 0, t = 0, star = std::string::npos, mark = 0;
		while (t < text.size()) {
			bool matched = false;
			size_t end = 0;
			if (p < pattern.size() and pattern[p] == '[' and ClassAt(pattern, p, text[t], matched, end)) {
				if (matched) {
					p = end;
					++t;
				} else if (star != std::string::npos) {
					p = star + 1;
					t = ++mark;
				} else {
					return false;
				}
			} else if (p < pattern.size() and (pattern[p] == '?' or pattern[p] == text[t])) {
				++p;
				++t;
			} else if (p < pattern.size() and pattern[p] == '*') {
				star = p++;
				mark = t;
			} else if (star != std::string::npos) {
				p = star + 1;
				t = ++mark;
			} else {
				return false;
			}
		}
		while (p < pattern.size() and pattern[p] == '*') {
			++p;
		}
		return p == pattern.size();
	}

	std::string FormatValue(double value, int precision) {
		if (std::isfinite(value) and std::fabs(value) < 1e15 and value == std::round(value)) {
			std::ostringstream out;
			out << static_cast<long long>(std::llround(value));
			return out.str();
		}
		std::ostringstream out;
		out.precision(precision);
		out << value;
		return out.str();
	}

	//------------------------------------------------------------------ Symbols

	Symbols::Symbols() {
	}

	void Symbols::Set(const std::string& name, double value) {
		this->Values[ToUpper(name)] = value;
	}

	bool Symbols::Has(const std::string& name) const {
		return this->Values.count(ToUpper(name)) > 0;
	}

	double Symbols::Get(const std::string& name) const {
		auto it = this->Values.find(ToUpper(name));
		if (it == this->Values.end()) {
			throw std::runtime_error("symbol " + name + " is not defined");
		}
		return it->second;
	}

	void Symbols::Clear() {
		this->Values.clear();
	}

	bool Symbols::Number(const std::string& text, double& value) const {
		if (ParseNumber(text, value)) {
			return true;
		}
		auto it = this->Values.find(ToUpper(text));
		if (it != this->Values.end()) {
			value = it->second;
			return true;
		}
		return false;
	}

	namespace {
		/// recursive descent over + - * / and ( )
		class ExpressionParser {
		public:
			ExpressionParser(const std::string& t, const Symbols& s) :
				text(t),
				symbols(s),
				pos(0) {
			}
			double Parse() {
				double v = this->Sum();
				this->Skip();
				if (this->pos != this->text.size()) {
					throw std::runtime_error("unexpected " + this->text.substr(this->pos) + " in " + this->text);
				}
				return v;
			}

		private:
			void Skip() {
				while (this->pos < this->text.size() and std::isspace(static_cast<unsigned char>(this->text[this->pos]))) {
					++this->pos;
				}
			}
			double Sum() {
				double v = this->Product();
				while (true) {
					this->Skip();
					if (this->pos < this->text.size() and (this->text[this->pos] == '+' or this->text[this->pos] == '-')) {
						char op = this->text[this->pos++];
						double r = this->Product();
						v = (op == '+') ? v + r : v - r;
					} else {
						return v;
					}
				}
			}
			double Product() {
				double v = this->Unary();
				while (true) {
					this->Skip();
					if (this->pos < this->text.size() and (this->text[this->pos] == '*' or this->text[this->pos] == '/')) {
						char op = this->text[this->pos++];
						double r = this->Unary();
						if (op == '/' and r == 0.0) {
							throw std::runtime_error("division by zero in " + this->text);
						}
						v = (op == '*') ? v * r : v / r;
					} else {
						return v;
					}
				}
			}
			double Unary() {
				this->Skip();
				if (this->pos < this->text.size() and this->text[this->pos] == '-') {
					++this->pos;
					return -this->Unary();
				}
				if (this->pos < this->text.size() and this->text[this->pos] == '+') {
					++this->pos;
					return this->Unary();
				}
				return this->Atom();
			}
			double Atom() {
				this->Skip();
				if (this->pos >= this->text.size()) {
					throw std::runtime_error("expression " + this->text + " ends too early");
				}
				char c = this->text[this->pos];
				if (c == '(') {
					++this->pos;
					double v = this->Sum();
					this->Skip();
					if (this->pos >= this->text.size() or this->text[this->pos] != ')') {
						throw std::runtime_error("missing ) in " + this->text);
					}
					++this->pos;
					return v;
				}
				if (std::isdigit(static_cast<unsigned char>(c)) or c == '.') {
					const char* begin = this->text.c_str() + this->pos;
					char* end = nullptr;
					double v = std::strtod(begin, &end);
					this->pos += static_cast<size_t>(end - begin);
					return v;
				}
				if (std::isalpha(static_cast<unsigned char>(c))) {
					size_t start = this->pos;
					while (this->pos < this->text.size() and (std::isalnum(static_cast<unsigned char>(this->text[this->pos])) or this->text[this->pos] == '_')) {
						++this->pos;
					}
					return this->symbols.Get(this->text.substr(start, this->pos - start));
				}
				throw std::runtime_error(std::string("unexpected ") + c + " in " + this->text);
			}
			const std::string& text;
			const Symbols& symbols;
			size_t pos;
		};
	} // namespace

	double Symbols::Evaluate(const std::string& expr) const {
		ExpressionParser parser(expr, *this);
		return parser.Parse();
	}

	std::string Symbols::Substitute(const std::string& text) const {
		std::string out;
		size_t pos = 0;
		while (pos < text.size()) {
			auto open = text.find('"', pos);
			if (open == std::string::npos) {
				out += text.substr(pos);
				break;
			}
			auto close = text.find('"', open + 1);
			if (close == std::string::npos) {
				out += text.substr(pos);
				break;
			}
			out += text.substr(pos, open - pos);
			std::string name = text.substr(open + 1, close - open - 1);
			out += FormatValue(this->Get(name));
			pos = close + 1;
		}
		return out;
	}

	const std::vector<std::pair<std::string, int>>& PaletteNames() {
		// TColor.h EColorPalette, ROOT 6
		static const std::vector<std::pair<std::string, int>> names = {{"DEEPSEA", 51}, {"GREYSCALE", 52}, {"DARKBODYRADIATOR", 53}, {"BLUEYELLOW", 54}, {"RAINBOW", 55}, {"INVERTEDDARKBODYRADIATOR", 56}, {"BIRD", 57}, {"CUBEHELIX", 58}, {"GREENREDVIOLET", 59}, {"BLUEREDYELLOW", 60}, {"OCEAN", 61}, {"COLORPRINTABLEONGREY", 62}, {"ALPINE", 63}, {"AQUAMARINE", 64}, {"ARMY", 65}, {"ATLANTIC", 66}, {"AURORA", 67}, {"AVOCADO", 68}, {"BEACH", 69}, {"BLACKBODY", 70}, {"BLUEGREENYELLOW", 71}, {"BROWNCYAN", 72}, {"CMYK", 73}, {"CANDY", 74}, {"CHERRY", 75}, {"COFFEE", 76}, {"DARKRAINBOW", 77}, {"DARKTERRAIN", 78}, {"FALL", 79}, {"FRUITPUNCH", 80}, {"FUCHSIA", 81}, {"GREYYELLOW", 82}, {"GREENBROWNTERRAIN", 83}, {"GREENPINK", 84}, {"ISLAND", 85}, {"LAKE", 86}, {"LIGHTTEMPERATURE", 87}, {"LIGHTTERRAIN", 88}, {"MINT", 89}, {"NEON", 90}, {"PASTEL", 91}, {"PEARL", 92}, {"PIGEON", 93}, {"PLUM", 94}, {"REDBLUE", 95}, {"ROSE", 96}, {"RUST", 97}, {"SANDYTERRAIN", 98}, {"SIENNA", 99}, {"SOLAR", 100}, {"SOUTHWEST", 101}, {"STARRYNIGHT", 102}, {"SUNSET", 103}, {"TEMPERATUREMAP", 104}, {"THERMOMETER", 105}, {"VALENTINE", 106}, {"VISIBLESPECTRUM", 107}, {"WATERMELON", 108}, {"COOL", 109}, {"COPPER", 110}, {"GISTEARTH", 111}, {"VIRIDIS", 112}, {"CIVIDIS", 113}};
		return names;
	}

	int PaletteNumber(const std::string& text) {
		const std::string up = ToUpper(text);
		if (up == "COLR") {
			return 57;
		}
		if (up == "GREY" or up == "GRAY") {
			return 52;
		}
		double value = 0.0;
		if (ParseNumber(text, value)) {
			const int n = static_cast<int>(value);
			return (n == value and n >= 51 and n <= 113) ? n : -1;
		}
		for (const auto& [name, number] : PaletteNames()) {
			if (name == up) {
				return number;
			}
		}
		return -1;
	}

	int NameHash(const std::string& name) {
		std::uint32_t h = 2166136261u;
		for (unsigned char c : name) {
			h ^= c;
			h *= 16777619u;
		}
		return static_cast<int>(h % static_cast<std::uint32_t>(IdCount));
	}

	std::string FormatId(int id) {
		std::string text = std::to_string(id);
		if (static_cast<int>(text.size()) < IdDigits) {
			text.insert(0, static_cast<size_t>(IdDigits) - text.size(), '0');
		}
		return text;
	}

	int SearchHistory(const std::vector<std::string>& history, const std::string& text, int before, const std::string& skip) {
		if (text.empty()) {
			return -1;
		}
		const std::string wanted = ToUpper(text);
		for (int ii = std::min(before, static_cast<int>(history.size())) - 1; ii >= 0; --ii) {
			const std::string& entry = history[static_cast<size_t>(ii)];
			if (entry != skip and ToUpper(entry).find(wanted) != std::string::npos) {
				return ii;
			}
		}
		return -1;
	}

	int PrefixHistory(const std::vector<std::string>& history, const std::string& prefix, int from, int step, const std::string& skip) {
		const std::string wanted = ToUpper(prefix);
		const int size = static_cast<int>(history.size());
		for (int ii = from + step; ii >= 0 and ii < size; ii += step) {
			const std::string& entry = history[static_cast<size_t>(ii)];
			if (entry != skip and ToUpper(entry).compare(0, wanted.size(), wanted) == 0) {
				return ii;
			}
		}
		return -1;
	}

	std::string LastWord(const std::string& line) {
		std::string text = line.substr(0, line.find(';'));
		const auto gap = [](char c) { return c == ' ' or c == '\t' or c == ','; };
		size_t end = text.size();
		while (end > 0 and gap(text[end - 1])) {
			--end;
		}
		size_t start = end;
		while (start > 0 and not gap(text[start - 1])) {
			--start;
		}
		return text.substr(start, end - start);
	}
} // namespace Viewer
