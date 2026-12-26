#ifndef __GENVIEWER_VIEWERCOMMAND_HPP__
#define __GENVIEWER_VIEWERCOMMAND_HPP__

#include <map>
#include <string>
#include <vector>

namespace Viewer {
	/// one command line split the damm way
	///   the verb is upper case, the arguments are split at blanks , ( and )
	///   ; starts a comment, / is not a delimiter so paths and directory/name plot names stay whole
	struct CommandLine {
		std::string verb;
		std::vector<std::string> args;
		/// the text after the verb as typed, for file names and text
		std::string rest;
		/// the line as typed
		std::string raw;
		bool Empty() const { return this->verb.empty(); }
		/// argument ii in upper case, "" past the end
		std::string Upper(size_t ii) const;
	};

	/// the symbols of SYM=EXPR, LOOP counts and "SYM" in file names
	class Symbols {
	public:
		Symbols();
		void Set(const std::string& name, double value);
		bool Has(const std::string& name) const;
		double Get(const std::string& name) const;
		void Clear();
		const std::map<std::string, double>& All() const { return this->Values; }
		/// + - * / ( ) unary minus, numbers and symbols, throws std::runtime_error on a bad expression
		double Evaluate(const std::string& expr) const;
		/// replaces "SYM" by the value of SYM, as in damm's FIL"I".SPK
		std::string Substitute(const std::string& text) const;
		/// a number or a symbol, false if text is neither
		bool Number(const std::string& text, double& value) const;

	private:
		std::map<std::string, double> Values;
	};

	/// splits a line, the ; comment is removed
	CommandLine ParseLine(const std::string& line);
	/// SYM=EXPR, true with the name and the expression
	bool IsAssignment(const std::string& line, std::string& name, std::string& expr);
	/// a plain number (no symbols)
	bool ParseNumber(const std::string& text, double& value);
	/// a number written with a decimal point or exponent, damm's norm factor in ID lists
	bool IsFloatLiteral(const std::string& text);
	std::string ToUpper(std::string text);
	/// shell style * ? and [...] match : [01234], [0-4], [!5] or [^5] for one character
	/// blind : upper and lower case are the same, as the plot names in commands
	bool GlobMatch(const std::string& pattern, const std::string& text, bool blind = false);
	bool HasGlob(const std::string& text);
	/// a value without trailing zeros, 12 for 12.0
	std::string FormatValue(double value, int precision = 6);
	/// ROOT's palettes by name (VIRIDIS, BIRD, GREYSCALE ...) and number, 51 to 113
	const std::vector<std::pair<std::string, int>>& PaletteNames();
	/// a palette name (any case, COLR and GREY / GRAY too) or number, -1 for none
	int PaletteNumber(const std::string& text);
	/// the plot IDs have 4 digits, 0000 to 9999
	constexpr int IdCount = 10000;
	constexpr int IdDigits = 4;
	/// the stable ID of a plot : FNV-1a of its exact name, mod IdCount, the same in every file and scan
	int NameHash(const std::string& name);
	/// an ID with its leading zeros, 0042
	std::string FormatId(int id);
	/// ctrl-r : the newest history entry before entry 'before' that holds text (case blind), -1 for none ;
	/// entries equal to 'skip' are passed over, so that ctrl-r again does not show the same command twice
	int SearchHistory(const std::vector<std::string>& history, const std::string& text, int before, const std::string& skip = std::string());
	/// UP / DOWN with text typed : the next command starting with prefix (case blind) from the one at from, older (step -1)
	/// or newer (step 1), passing over one equal to skip (the line shown) ; -1 when there is none
	int PrefixHistory(const std::vector<std::string>& history, const std::string& prefix, int from, int step, const std::string& skip = std::string());
	/// alt-. : the last word of a command, a ; comment left out, empty when it has none
	std::string LastWord(const std::string& line);
} // namespace Viewer

#endif
