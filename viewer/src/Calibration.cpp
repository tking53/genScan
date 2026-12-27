#include <iomanip>
#include <cctype>
#include "Calibration.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <limits>
#include <set>
#include <sstream>

#include "ViewerCommand.hpp"

namespace Viewer {
	namespace {
		/// solves m a = v, m becomes its inverse ; false when singular
		bool Solve(std::vector<std::vector<double>>& m, std::vector<double>& v) {
			const size_t k = v.size();
			std::vector<std::vector<double>> inv(k, std::vector<double>(k, 0.0));
			for (size_t ii = 0; ii < k; ++ii) {
				inv[ii][ii] = 1.0;
			}
			for (size_t col = 0; col < k; ++col) {
				size_t pivot = col;
				for (size_t r = col + 1; r < k; ++r) {
					if (std::fabs(m[r][col]) > std::fabs(m[pivot][col])) {
						pivot = r;
					}
				}
				if (std::fabs(m[pivot][col]) < 1e-300) {
					return false;
				}
				std::swap(m[pivot], m[col]);
				std::swap(inv[pivot], inv[col]);
				std::swap(v[pivot], v[col]);
				const double d = m[col][col];
				for (size_t j = 0; j < k; ++j) {
					m[col][j] /= d;
					inv[col][j] /= d;
				}
				v[col] /= d;
				for (size_t r = 0; r < k; ++r) {
					if (r == col) {
						continue;
					}
					const double f = m[r][col];
					for (size_t j = 0; j < k; ++j) {
						m[r][j] -= f * m[col][j];
						inv[r][j] -= f * inv[col][j];
					}
					v[r] -= f * v[col];
				}
			}
			m = inv;
			return true;
		}
	} // namespace

	CalSolution SolveCalibration(const std::vector<CalPoint>& points, int degree, bool scaling) {
		CalSolution out;
		// the powers of x fitted : 0 (unless SCALE) to degree
		const size_t p0 = scaling ? 1 : 0;
		const size_t k = static_cast<size_t>(degree) + 1 - p0;
		if (points.size() < k) {
			out.error = "DEG " + std::to_string(degree) + (scaling ? " SCALE" : "") + " needs " + std::to_string(k) + " peaks with energies, there " + (points.size() == 1 ? "is " : "are ") + std::to_string(points.size());
			return out;
		}
		double scale = 0.0;
		for (const auto& p : points) {
			scale = std::max(scale, std::fabs(p.x));
		}
		scale = scale > 0.0 ? scale : 1.0;
		auto lo = std::min_element(points.begin(), points.end(), [](const CalPoint& a, const CalPoint& b) { return a.x < b.x; });
		auto hi = std::max_element(points.begin(), points.end(), [](const CalPoint& a, const CalPoint& b) { return a.x < b.x; });
		const double slope0 = hi->x != lo->x ? (hi->e - lo->e) / (hi->x - lo->x) : (hi->x != 0.0 ? hi->e / hi->x : 1.0);
		std::vector<double> coef(k, 0.0);
		std::vector<std::vector<double>> cov;
		// the error of each energy is the error of its position times the slope : the ends first, then the first fit
		for (int pass = 0; pass < 2; ++pass) {
			std::vector<std::vector<double>> m(k, std::vector<double>(k, 0.0));
			std::vector<double> v(k, 0.0);
			for (const auto& p : points) {
				double slope = slope0;
				if (pass == 1) {
					// dE/dx of the first fit : the sum of j c_j x^(j-1)
					slope = 0.0;
					for (size_t j = 0; j < k; ++j) {
						const size_t power = j + p0;
						if (power > 0) {
							slope += static_cast<double>(power) * coef[j] * std::pow(p.x / scale, static_cast<double>(power - 1)) / scale;
						}
					}
				}
				const double se = std::fabs(slope) * p.dx;
				const double w = 1.0 / std::max(se * se, 1e-300);
				const double t = p.x / scale;
				std::vector<double> f(k, 1.0);
				for (size_t j = 0; j < k; ++j) {
					f[j] = std::pow(t, static_cast<double>(j + p0));
				}
				for (size_t a = 0; a < k; ++a) {
					v[a] += w * f[a] * p.e;
					for (size_t b = 0; b < k; ++b) {
						m[a][b] += w * f[a] * f[b];
					}
				}
			}
			if (not Solve(m, v)) {
				out.error = "the peaks do not fix the calibration (two at the same position ?)";
				return out;
			}
			coef = v;
			cov = m;
		}
		if (p0 == 1) {
			out.coef.push_back(0.0);
			out.err.push_back(0.0);
		}
		for (size_t j = 0; j < k; ++j) {
			const double s = std::pow(scale, static_cast<double>(j + p0));
			out.coef.push_back(coef[j] / s);
			out.err.push_back(std::sqrt(std::max(cov[j][j], 0.0)) / s);
		}
		while (out.coef.size() < 3) {
			out.coef.push_back(0.0);
			out.err.push_back(0.0);
		}
		for (const auto& p : points) {
			const double fit = out.coef[0] + out.coef[1] * p.x + out.coef[2] * p.x * p.x;
			const double se = std::fabs(out.coef[1] + 2.0 * out.coef[2] * p.x) * p.dx;
			const double off = p.e - fit;
			const double sig = se > 0.0 ? off / se : 0.0;
			out.fit.push_back(fit);
			out.off.push_back(off);
			out.sigma.push_back(sig);
			out.chi2 += sig * sig;
		}
		out.ndf = static_cast<int>(points.size()) - static_cast<int>(k);
		out.ok = true;
		return out;
	}

	std::string InstalledDataPath(const std::string& name) {
		const std::string installed = std::string(GENVIEWER_DATA_DIR) + "/" + name;
		if (std::filesystem::exists(installed)) {
			return installed;
		}
		const std::string tree = std::string(GENVIEWER_SOURCE_DATA_DIR) + "/" + name;
		if (std::filesystem::exists(tree)) {
			return tree;
		}
		return installed;
	}

	std::string InstalledSourcesPath() {
		return InstalledDataPath("gamma_sources.txt");
	}

	bool ReadSources(const std::string& path, std::map<std::string, std::vector<GammaLine>>& table, std::vector<std::string>& problems) {
		std::ifstream in(path);
		if (not in) {
			return false;
		}
		std::map<std::string, std::vector<GammaLine>> mine;
		std::map<std::string, double> halflives;
		std::string line;
		int number = 0;
		while (std::getline(in, line)) {
			++number;
			const auto semi = line.find_first_of(";#");
			if (semi != std::string::npos) {
				line = line.substr(0, semi);
			}
			std::istringstream words(line);
			std::vector<std::string> w;
			std::string word;
			while (words >> word) {
				w.push_back(word);
			}
			if (w.empty()) {
				continue;
			}
			GammaLine g;
			g.source = ToUpper(w[0]);
			g.file = path;
			double value = 0.0;
			// SOURCE HALFLIFE 5.2714 y
			if (w.size() >= 2 and ToUpper(w[1]) == "HALFLIFE") {
				static const std::map<std::string, double> units = {{"NS", 1e-9}, {"US", 1e-6}, {"MS", 1e-3}, {"S", 1.0}, {"M", 60.0}, {"MIN", 60.0}, {"H", 3600.0}, {"D", 86400.0}, {"Y", DaysPerYear * 86400.0}};
				const auto unit = w.size() >= 4 ? units.find(ToUpper(w[3])) : units.end();
				if (w.size() < 4 or not ParseNumber(w[2], value) or value <= 0.0 or unit == units.end()) {
					problems.push_back(path + " line " + std::to_string(number) + " : SOURCE HALFLIFE VALUE s|m|h|d|y");
					continue;
				}
				halflives[g.source] = value * unit->second;
				continue;
			}
			if (w.size() < 2 or not ParseNumber(w[1], value) or value <= 0.0) {
				problems.push_back(path + " line " + std::to_string(number) + " : SOURCE ENERGY [UNCERTAINTY] [INTENSITY] [sum]");
				continue;
			}
			g.e = value;
			if (w.size() > 2 and ParseNumber(w[2], value)) {
				g.de = value;
			}
			if (w.size() > 3 and ParseNumber(w[3], value)) {
				g.intensity = value;
				if (w.size() > 4 and ParseNumber(w[4], value)) {
					g.dintensity = value;
				}
			}
			for (size_t ii = 2; ii < w.size(); ++ii) {
				if (ToUpper(w[ii]) == "SUM") {
					g.sum = true;
				}
			}
			mine[g.source].push_back(g);
		}
		for (auto& [name, lines] : mine) {
			std::sort(lines.begin(), lines.end(), [](const GammaLine& a, const GammaLine& b) { return a.e < b.e; });
			// the half-life of this file, else the one the source had
			std::optional<double> half;
			if (halflives.count(name)) {
				half = halflives.at(name);
			} else if (table.count(name) and not table.at(name).empty()) {
				half = table.at(name).front().halflife;
			}
			for (auto& l : lines) {
				l.halflife = half;
			}
			table[name] = lines;
		}
		// a HALFLIFE alone changes the half-life of a source of an earlier file
		for (const auto& [name, half] : halflives) {
			if (mine.count(name)) {
				continue;
			}
			if (table.count(name) == 0) {
				problems.push_back(path + " : HALFLIFE of " + name + ", which has no lines");
				continue;
			}
			for (auto& l : table.at(name)) {
				l.halflife = half;
			}
		}
		return true;
	}

	std::map<std::string, std::vector<GammaLine>> LoadSources(std::vector<std::string>& files, std::vector<std::string>& problems) {
		std::map<std::string, std::vector<GammaLine>> table;
		const std::string installed = InstalledSourcesPath();
		if (ReadSources(installed, table, problems)) {
			files.push_back(installed);
		}
		std::string user;
		if (const char* env = std::getenv("GENVIEWER_SOURCES"); env != nullptr and *env != '\0') {
			user = env;
		} else if (const char* home = std::getenv("HOME"); home != nullptr) {
			user = std::string(home) + "/.genviewer_sources";
		}
		if (not user.empty() and ReadSources(user, table, problems)) {
			files.push_back(user);
		}
		return table;
	}

	std::map<std::string, std::vector<GammaLine>> LoadIdentLines(const std::vector<std::string>& extra, std::vector<std::string>& files, std::vector<std::string>& problems) {
		std::map<std::string, std::vector<GammaLine>> table;
		for (const std::string& name : {std::string("gamma_sources.txt"), std::string("background_lines.txt")}) {
			const std::string path = InstalledDataPath(name);
			if (ReadSources(path, table, problems)) {
				files.push_back(path);
			} else {
				problems.push_back(path + " was not found");
			}
		}
		std::string user;
		if (const char* env = std::getenv("GENVIEWER_SOURCES"); env != nullptr and *env != '\0') {
			user = env;
		} else if (const char* home = std::getenv("HOME"); home != nullptr) {
			user = std::string(home) + "/.genviewer_sources";
		}
		if (not user.empty() and ReadSources(user, table, problems)) {
			files.push_back(user);
		}
		// the lines IDENT GET fetched
		if (const std::string got = IdentLinesPath(); std::filesystem::exists(got) and ReadSources(got, table, problems)) {
			files.push_back(got);
		}
		for (const auto& path : extra) {
			if (ReadSources(path, table, problems)) {
				files.push_back(path);
			} else {
				problems.push_back("unable to read " + path);
			}
		}
		return table;
	}

	std::string IdentLinesPath() {
		if (const char* env = std::getenv("GENVIEWER_IDENT_LINES"); env != nullptr and *env != '\0') {
			return env;
		}
		if (const char* home = std::getenv("HOME"); home != nullptr) {
			return std::string(home) + "/.genviewer_ident_lines";
		}
		return ".genviewer_ident_lines";
	}

	bool NuclideNames(const std::string& in, std::string& api, std::string& name) {
		std::string letters, digits;
		for (char c : in) {
			if (std::isalpha(static_cast<unsigned char>(c))) {
				letters += static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
			} else if (std::isdigit(static_cast<unsigned char>(c))) {
				digits += c;
			} else {
				return false;
			}
		}
		// 132SN, SN132, 132Sn : one or two letters of the element and the mass, nothing else
		const bool lettersfirst = not in.empty() and std::isalpha(static_cast<unsigned char>(in[0]));
		const std::string again = lettersfirst ? letters + digits : digits + letters;
		std::string lower;
		for (char c : in) {
			lower += static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
		}
		if (letters.empty() or letters.size() > 2 or digits.empty() or digits.size() > 3 or again != lower) {
			return false;
		}
		api = digits + letters;
		name = ToUpper(letters) + digits;
		return true;
	}

	namespace {
		std::vector<std::string> SplitCsv(const std::string& line) {
			std::vector<std::string> out;
			std::string cell;
			bool quoted = false;
			for (char c : line) {
				if (c == '"') {
					quoted = not quoted;
				} else if (c == ',' and not quoted) {
					out.push_back(cell);
					cell.clear();
				} else if (c != '\r') {
					cell += c;
				}
			}
			out.push_back(cell);
			return out;
		}
	} // namespace

	std::vector<FetchedSource> ParseLiveChart(const std::string& csv, const std::string& name, double minimum, std::string& error) {
		std::istringstream in(csv);
		std::string line;
		std::vector<std::string> head;
		if (not std::getline(in, line) or line.find("energy") == std::string::npos) {
			error = "no gamma-ray data (an unknown nuclide, or one without gamma rays)";
			return {};
		}
		head = SplitCsv(line);
		auto col = [&](const std::string& k) {
			const auto it = std::find(head.begin(), head.end(), k);
			return it == head.end() ? -1 : static_cast<int>(it - head.begin());
		};
		const int ce = col("energy"), cde = col("unc_en"), ci = col("intensity"), cdi = col("unc_i"), cstart = col("start_level_energy"), cp = col("p_energy"), chl = col("half_life"), cu = col("unit_hl"), ca = col("ensdf_authors"), cc = col("ensdf_publication_cut-off");
		if (ce < 0 or ci < 0 or cp < 0) {
			error = "the answer has no energy, intensity or p_energy column";
			return {};
		}
		// the decays of each parent level : 0 the ground state, the isomers after it
		std::map<double, FetchedSource> bylevel;
		while (std::getline(in, line)) {
			const auto c = SplitCsv(line);
			auto at = [&](int k) { return (k >= 0 and static_cast<size_t>(k) < c.size()) ? c[static_cast<size_t>(k)] : std::string(); };
			double e = 0.0, i = 0.0, p = 0.0;
			if (not ParseNumber(at(ce), e) or not ParseNumber(at(cp), p)) {
				continue;
			}
			FetchedSource& s = bylevel[p];
			if (s.evaluation.empty()) {
				s.evaluation = at(ca) + (at(cc).empty() ? std::string() : ", cut-off " + at(cc));
				double hl = 0.0;
				if (ParseNumber(at(chl), hl) and hl > 0.0 and not at(cu).empty()) {
					std::string u = at(cu);
					for (auto& ch : u) {
						ch = static_cast<char>(std::tolower(static_cast<unsigned char>(ch)));
					}
					s.halflife = std::make_pair(hl, u);
				}
			}
			// an X-ray : no level and no error of its energy
			if (at(cstart).empty() and at(cde).empty()) {
				++s.xrays;
				continue;
			}
			if (not ParseNumber(at(ci), i) or i < minimum) {
				++s.weak;
				continue;
			}
			GammaLine g;
			g.e = e;
			double v = 0.0;
			if (ParseNumber(at(cde), v)) {
				g.de = v;
			}
			g.intensity = i;
			if (ParseNumber(at(cdi), v)) {
				g.dintensity = v;
			}
			s.lines.push_back(g);
		}
		std::vector<FetchedSource> out;
		const size_t isomers = bylevel.size() - (bylevel.count(0.0) ? 1 : 0);
		int m = 0;
		for (auto& [level, s] : bylevel) {
			s.name = level == 0.0 ? name : name + "M" + (isomers > 1 ? std::to_string(++m) : std::string());
			s.level = level;
			std::sort(s.lines.begin(), s.lines.end(), [](const GammaLine& a, const GammaLine& b) { return a.e < b.e; });
			for (auto& g : s.lines) {
				g.source = s.name;
			}
			out.push_back(s);
		}
		if (out.empty()) {
			error = "no gamma-ray data (an unknown nuclide, or one without gamma rays)";
		}
		return out;
	}

	std::string LineBlock(const FetchedSource& s, const std::string& stamp) {
		std::ostringstream o;
		// as many digits as the data have (10 at most) : 1173.228 stays 1173.228
		auto num = [](double v) {
			std::ostringstream t;
			t << std::setprecision(10) << v;
			return t.str();
		};
		// an error with two digits
		auto err = [](double v) {
			std::ostringstream t;
			t << std::setprecision(2) << v;
			return t.str();
		};
		o << "; " << s.name << " : " << stamp << (s.level > 0.0 ? ", the isomer at " + num(s.level) + " keV" : std::string()) << ", ENSDF : " << s.evaluation << "\n";
		if (s.halflife) {
			o << std::left << std::setw(8) << s.name << " HALFLIFE  " << num(s.halflife->first) << " " << s.halflife->second << "\n";
		}
		for (const auto& g : s.lines) {
			o << std::left << std::setw(8) << s.name << std::right << std::setw(10) << num(g.e) << "  " << std::left << std::setw(8) << (g.de > 0.0 ? err(g.de) : std::string("-")) << std::right << std::setw(9) << num(g.intensity.value_or(0.0)) << "  " << (g.dintensity and *g.dintensity > 0.0 ? err(*g.dintensity) : std::string()) << "\n";
		}
		return o.str();
	}

	bool UpdateLineFile(const std::string& path, const std::vector<FetchedSource>& blocks, const std::string& stamp, std::string& error) {
		std::vector<std::string> keep;
		bool had = false;
		{
			std::ifstream in(path);
			had = static_cast<bool>(in);
			std::string line;
			while (std::getline(in, line)) {
				std::istringstream w(line);
				std::string first;
				w >> first;
				bool drop = false;
				for (const auto& b : blocks) {
					drop = drop or ToUpper(first) == b.name or line.rfind("; " + b.name + " : ", 0) == 0;
				}
				if (not drop) {
					keep.push_back(line);
				}
			}
		}
		// no two blank lines in a row where blocks were taken out, none at the end
		auto blank = [](const std::string& l) { return l.find_first_not_of(" \t") == std::string::npos; };
		std::vector<std::string> tidy;
		for (const auto& l : keep) {
			if (not (blank(l) and (tidy.empty() or blank(tidy.back())))) {
				tidy.push_back(l);
			}
		}
		keep = tidy;
		while (not keep.empty() and blank(keep.back())) {
			keep.pop_back();
		}
		std::ofstream out(path);
		if (not out) {
			error = "unable to write " + path;
			return false;
		}
		if (not had) {
			out << "; GenViewer : the lines of IDENT GET (the format of gamma_sources.txt), read by IDENT after ~/.genviewer_sources\n";
			out << "; a nuclide fetched again replaces its block ; the rest of the file is kept as it is\n";
		}
		for (const auto& l : keep) {
			out << l << "\n";
		}
		for (const auto& b : blocks) {
			out << "\n" << LineBlock(b, stamp);
		}
		return true;
	}

	MatchResult MatchLines(const std::vector<MatchPeak>& peaks, const std::vector<GammaLine>& lines, const MatchOptions& opt) {
		MatchResult best;
		const size_t need = opt.scale ? 1 : 2;
		if (lines.size() < need) {
			best.error = opt.scale ? "MATCH needs a line" : "MATCH needs two lines at least (one with SCALE)";
			return best;
		}
		if (peaks.size() < need) {
			best.error = "MATCH needs " + std::string(opt.scale ? "a peak" : "two peaks at least") + ", there " + std::string(peaks.size() == 1 ? "is one" : "are none");
			return best;
		}
		std::vector<size_t> order(peaks.size());
		for (size_t ii = 0; ii < order.size(); ++ii) {
			order[ii] = ii;
		}
		std::sort(order.begin(), order.end(), [&](size_t a, size_t b) { return peaks[a].x < peaks[b].x; });
		std::vector<double> xs;
		for (size_t ii : order) {
			xs.push_back(peaks[ii].x);
		}
		struct Candidate {
			std::vector<int> line;
			int matched = 0;
			double rms = 0.0, strength = 0.0, area = 0.0, gain = 0.0, offset = 0.0;
		};
		// the lines on peaks for gain g and offset o : each line to the nearest peak in its window, a peak to one line
		auto assign = [&](double g, double o) {
			Candidate c;
			c.line.assign(peaks.size(), -1);
			std::vector<double> dist(peaks.size(), std::numeric_limits<double>::max());
			for (size_t k = 0; k < lines.size(); ++k) {
				const double px = (lines[k].e - o) / g;
				auto it = std::lower_bound(xs.begin(), xs.end(), px);
				size_t near = 0;
				double d = std::numeric_limits<double>::max();
				for (auto jt : {it, it == xs.begin() ? it : it - 1}) {
					if (jt == xs.end()) {
						continue;
					}
					const double dd = std::fabs(*jt - px);
					if (dd < d) {
						d = dd;
						near = static_cast<size_t>(jt - xs.begin());
					}
				}
				if (d == std::numeric_limits<double>::max()) {
					continue;
				}
				const size_t p = order[near];
				const double tol = opt.tol ? *opt.tol / g : std::max(peaks[p].fwhm, 0.01 * std::fabs(lines[k].e) / g);
				const double rel = d / std::max(tol, 1e-12);
				if (rel <= 1.0 and rel < dist[p]) {
					c.line[p] = static_cast<int>(k);
					dist[p] = rel;
				}
			}
			double sum2 = 0.0;
			for (size_t p = 0; p < peaks.size(); ++p) {
				if (c.line[p] >= 0) {
					++c.matched;
					sum2 += dist[p] * dist[p];
					const auto& l = lines[static_cast<size_t>(c.line[p])];
					c.strength += l.intensity ? *l.intensity : 1.0;
					c.area += peaks[p].area;
				}
			}
			c.rms = c.matched > 0 ? std::sqrt(sum2 / c.matched) : 0.0;
			c.gain = g;
			c.offset = o;
			return c;
		};
		auto better = [](const Candidate& a, const Candidate& b) {
			if (a.matched != b.matched) {
				return a.matched > b.matched;
			}
			if (std::fabs(a.rms - b.rms) > 0.05) {
				return a.rms < b.rms;
			}
			if (std::fabs(a.strength - b.strength) > 1e-9 * std::max(1.0, a.strength)) {
				return a.strength > b.strength;
			}
			return a.area > b.area;
		};
		std::vector<Candidate> found;
		auto gainok = [&](double g) { return g > 0.0 and not (opt.gainlo and g < *opt.gainlo) and not (opt.gainhi and g > *opt.gainhi); };
		if (opt.scale) {
			// E = g x : each peak against each line sets g, then g from all it matched
			for (size_t i = 0; i < xs.size(); ++i) {
				for (size_t a = 0; a < lines.size(); ++a) {
					if (xs[i] <= 0.0) {
						continue;
					}
					const double g = lines[a].e / xs[i];
					if (not gainok(g)) {
						continue;
					}
					Candidate c = assign(g, 0.0);
					if (c.matched < 1) {
						continue;
					}
					double sxx = 0, sxy = 0;
					for (size_t p = 0; p < peaks.size(); ++p) {
						if (c.line[p] >= 0) {
							sxx += peaks[p].x * peaks[p].x;
							sxy += peaks[p].x * lines[static_cast<size_t>(c.line[p])].e;
						}
					}
					if (sxx > 0.0 and gainok(sxy / sxx)) {
						Candidate c2 = assign(sxy / sxx, 0.0);
						if (c2.matched >= c.matched) {
							c = c2;
						}
					}
					found.push_back(std::move(c));
				}
			}
		}
		for (size_t i = 0; i < xs.size() and not opt.scale; ++i) {
			for (size_t j = i + 1; j < xs.size(); ++j) {
				for (size_t a = 0; a < lines.size(); ++a) {
					for (size_t b = a + 1; b < lines.size(); ++b) {
						const double g = (lines[b].e - lines[a].e) / (xs[j] - xs[i]);
						if (not (g > 0.0) or (opt.gainlo and g < *opt.gainlo) or (opt.gainhi and g > *opt.gainhi)) {
							continue;
						}
						const double o = lines[a].e - g * xs[i];
						auto offok = [&](double off) { return not ((opt.offlo and off < *opt.offlo) or (opt.offhi and off > *opt.offhi)); };
						if (not offok(o)) {
							continue;
						}
						Candidate c = assign(g, o);
						if (c.matched < 2) {
							continue;
						}
						// a straight line through the lines it matched, and the lines again
						double sx = 0, sy = 0, sxx = 0, sxy = 0;
						int n = 0;
						for (size_t p = 0; p < peaks.size(); ++p) {
							if (c.line[p] >= 0) {
								const double x = peaks[p].x, y = lines[static_cast<size_t>(c.line[p])].e;
								sx += x;
								sy += y;
								sxx += x * x;
								sxy += x * y;
								++n;
							}
						}
						const double den = n * sxx - sx * sx;
						if (n >= 2 and den > 0.0) {
							const double g2 = (n * sxy - sx * sy) / den;
							if (g2 > 0.0 and not (opt.gainlo and g2 < *opt.gainlo) and not (opt.gainhi and g2 > *opt.gainhi) and offok((sy - g2 * sx) / n)) {
								Candidate c2 = assign(g2, (sy - g2 * sx) / n);
								if (c2.matched >= c.matched) {
									c = c2;
								}
							}
						}
						found.push_back(std::move(c));
					}
				}
			}
		}
		if (found.empty()) {
			best.error = std::string(opt.scale ? "no gain puts a line on a peak" : "no gain puts two of the lines on peaks") + std::string(opt.gainlo or opt.gainhi or opt.offlo or opt.offhi ? " within GAIN and OFFSET" : "");
			return best;
		}
		std::sort(found.begin(), found.end(), better);
		const Candidate& top = found.front();
		best.ok = true;
		best.line = top.line;
		best.gain = top.gain;
		best.offset = top.offset;
		best.matched = top.matched;
		best.rms = top.rms;
		// another assignment of as many lines, nearly as good : say so
		for (size_t ii = 1; ii < found.size(); ++ii) {
			const Candidate& c = found[ii];
			if (c.matched < top.matched) {
				break;
			}
			if (c.line != top.line and c.rms < top.rms + 0.25 and c.strength > 0.8 * top.strength and c.area > 0.5 * top.area) {
				best.ambiguous = true;
				std::ostringstream alt;
				alt << "gain " << FormatValue(c.gain, 6) << " offset " << FormatValue(c.offset, 6) << " also puts " << c.matched << " lines on peaks";
				best.alternative = alt.str();
				break;
			}
		}
		return best;
	}

	std::vector<double> ComposePoly(const std::vector<double>& outer, const std::vector<double>& inner) {
		// Horner : ((o_n inner + o_n-1) inner + ...) + o_0
		std::vector<double> out;
		for (size_t ii = outer.size(); ii-- > 0;) {
			std::vector<double> next(out.size() + inner.size(), 0.0);
			for (size_t a = 0; a < out.size(); ++a) {
				for (size_t b = 0; b < inner.size(); ++b) {
					next[a + b] += out[a] * inner[b];
				}
			}
			if (next.empty()) {
				next.push_back(0.0);
			}
			next[0] += outer[ii];
			out = next;
		}
		while (out.size() > 1 and out.back() == 0.0) {
			out.pop_back();
		}
		return out;
	}

	LinearSolution LinearFit(const std::vector<std::vector<double>>& rows, const std::vector<double>& y, const std::vector<double>& sigma) {
		LinearSolution out;
		const size_t n = rows.size();
		const size_t k = n == 0 ? 0 : rows.front().size();
		if (n < k or k == 0) {
			out.error = std::to_string(k) + " parameters need " + std::to_string(k) + " points, there " + (n == 1 ? "is " : "are ") + std::to_string(n);
			return out;
		}
		// each column scaled to 1 at most, so x^2 and 1 sit together
		std::vector<double> scale(k, 0.0);
		for (const auto& r : rows) {
			for (size_t j = 0; j < k; ++j) {
				scale[j] = std::max(scale[j], std::fabs(r[j]));
			}
		}
		for (auto& s : scale) {
			s = s > 0.0 ? s : 1.0;
		}
		std::vector<std::vector<double>> a(k, std::vector<double>(2 * k, 0.0));
		std::vector<double> b(k, 0.0);
		for (size_t i = 0; i < n; ++i) {
			if (not (sigma[i] > 0.0)) {
				out.error = "a point without an error";
				return out;
			}
			const double w = 1.0 / (sigma[i] * sigma[i]);
			for (size_t j = 0; j < k; ++j) {
				const double fj = rows[i][j] / scale[j];
				b[j] += w * fj * y[i];
				for (size_t l = 0; l < k; ++l) {
					a[j][l] += w * fj * rows[i][l] / scale[l];
				}
			}
		}
		// the inverse by Gauss-Jordan, the largest pivot first
		for (size_t j = 0; j < k; ++j) {
			a[j][k + j] = 1.0;
		}
		double biggest = 0.0;
		for (size_t j = 0; j < k; ++j) {
			biggest = std::max(biggest, std::fabs(a[j][j]));
		}
		for (size_t c = 0; c < k; ++c) {
			size_t p = c;
			for (size_t r = c + 1; r < k; ++r) {
				if (std::fabs(a[r][c]) > std::fabs(a[p][c])) {
					p = r;
				}
			}
			if (std::fabs(a[p][c]) <= 1e-13 * biggest) {
				out.error = "the points do not fix every parameter (two at the same place ?)";
				return out;
			}
			std::swap(a[p], a[c]);
			const double piv = a[c][c];
			for (auto& v : a[c]) {
				v /= piv;
			}
			for (size_t r = 0; r < k; ++r) {
				if (r != c and a[r][c] != 0.0) {
					const double f = a[r][c];
					for (size_t l = 0; l < 2 * k; ++l) {
						a[r][l] -= f * a[c][l];
					}
				}
			}
		}
		out.coef.assign(k, 0.0);
		out.cov.assign(k, std::vector<double>(k, 0.0));
		for (size_t j = 0; j < k; ++j) {
			double c = 0.0;
			for (size_t l = 0; l < k; ++l) {
				c += a[j][k + l] * b[l];
				out.cov[j][l] = a[j][k + l] / (scale[j] * scale[l]);
			}
			out.coef[j] = c / scale[j];
		}
		for (size_t i = 0; i < n; ++i) {
			double f = 0.0;
			for (size_t j = 0; j < k; ++j) {
				f += rows[i][j] * out.coef[j];
			}
			out.fit.push_back(f);
			out.chi2 += (y[i] - f) * (y[i] - f) / (sigma[i] * sigma[i]);
		}
		out.ndf = static_cast<int>(n - k);
		out.ok = true;
		return out;
	}

	double Variance(const std::vector<std::vector<double>>& cov, const std::vector<double>& g) {
		double v = 0.0;
		for (size_t j = 0; j < g.size() and j < cov.size(); ++j) {
			for (size_t l = 0; l < g.size() and l < cov[j].size(); ++l) {
				v += g[j] * cov[j][l] * g[l];
			}
		}
		return std::max(v, 0.0);
	}

	bool ParseDate(const std::string& text, double& seconds) {
		int y = 0, m = 0, d = 0, hh = 0, mm = 0, ss = 0;
		char extra = 0;
		const int n = std::sscanf(text.c_str(), "%d-%d-%d%c", &y, &m, &d, &extra);
		if (n < 3 or m < 1 or m > 12 or d < 1 or d > 31) {
			return false;
		}
		if (n == 4) {
			if (extra != 'T' and extra != 't') {
				return false;
			}
			const size_t at = text.find_first_of("Tt");
			const int k = std::sscanf(text.c_str() + at + 1, "%d:%d:%d", &hh, &mm, &ss);
			if (k < 2 or hh < 0 or hh > 23 or mm < 0 or mm > 59 or ss < 0 or ss > 60) {
				return false;
			}
		}
		// days from 1970-01-01 of a date of the Gregorian calendar
		const int yy = y - (m <= 2 ? 1 : 0);
		const int era = (yy >= 0 ? yy : yy - 399) / 400;
		const int yoe = yy - era * 400;
		const int doy = (153 * (m + (m > 2 ? -3 : 9)) + 2) / 5 + d - 1;
		const int doe = yoe * 365 + yoe / 4 - yoe / 100 + doy;
		const double days = static_cast<double>(era) * 146097.0 + doe - 719468.0;
		seconds = days * 86400.0 + hh * 3600.0 + mm * 60.0 + ss;
		return true;
	}
} // namespace Viewer
