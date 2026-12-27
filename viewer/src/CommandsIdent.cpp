#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdio>
#include <ctime>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <limits>
#include <set>
#include <sstream>
#include <stdexcept>

#include <sys/wait.h>

#include "Calibration.hpp"
#include "Render.hpp"
#include "Session.hpp"

namespace Viewer {
	namespace {
		/// TL208 -> ^{208}Tl, PA234M -> ^{234m}Pa ; other names as they are
		std::string Latex(const std::string& source) {
			size_t ii = 0;
			while (ii < source.size() and std::isalpha(static_cast<unsigned char>(source[ii]))) {
				++ii;
			}
			size_t jj = ii;
			while (jj < source.size() and std::isdigit(static_cast<unsigned char>(source[jj]))) {
				++jj;
			}
			if (ii == 0 or jj == ii) {
				return source;
			}
			std::string el = source.substr(0, ii);
			for (size_t k = 1; k < el.size(); ++k) {
				el[k] = static_cast<char>(std::tolower(static_cast<unsigned char>(el[k])));
			}
			std::string mass = source.substr(ii, jj - ii);
			std::string rest = source.substr(jj);
			for (auto& c : rest) {
				c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
			}
			return "^{" + mass + rest + "}" + el;
		}
	} // namespace

	//------------------------------------------------------------------ IDENT

	void Session::IdentCommand(const CommandLine& cmd) {
		const std::string what = cmd.args.empty() ? std::string() : cmd.Upper(0);
		if (what == "LIB") {
			if (cmd.args.size() == 1) {
				std::string text = "IDENT LIB : " + std::string(this->IdentLibs.empty() ? "no files of your own" : "");
				for (const auto& f : this->IdentLibs) {
					text += "\n  " + f;
				}
				this->Out(text + "\n(read after gamma_sources.txt, background_lines.txt and ~/.genviewer_sources ; IDENT LIB CLR forgets them)");
				return;
			}
			if (cmd.Upper(1) == "CLR") {
				this->IdentLibs.clear();
				this->Out("IDENT LIB : no files of your own");
				return;
			}
			const std::string path = cmd.args[1];
			if (not std::filesystem::exists(path)) {
				throw std::runtime_error("IDENT LIB " + path + " : no such file");
			}
			this->IdentLibs.push_back(path);
			this->Out("IDENT LIB : " + path + " is read after the others (the format of gamma_sources.txt)");
			return;
		}
		if (what == "DRAW") {
			this->IdentDraw();
			return;
		}
		if (what == "GET") {
			this->IdentGet(cmd);
			return;
		}
		if (what == "WRITE") {
			if (cmd.args.size() < 2) {
				throw std::runtime_error("IDENT WRITE file.txt [REPL]");
			}
			if (this->IdentText.empty()) {
				throw std::runtime_error("no IDENT yet");
			}
			const std::string path = cmd.args[1];
			if (std::filesystem::exists(path) and not (cmd.args.size() > 2 and cmd.Upper(2) == "REPL")) {
				throw std::runtime_error(path + " is there already, IDENT WRITE " + path + " REPL writes over it");
			}
			std::ofstream o(path);
			if (not o) {
				throw std::runtime_error("unable to write " + path);
			}
			o << this->IdentText << "\n";
			this->Out("IDENT : the tables to " + path);
			return;
		}
		this->IdentRun(cmd);
	}

	void Session::IdentRun(const CommandLine& cmd) {
		static const std::set<std::string> words = {"PLOT", "FIND", "TOL", "ONLY", "NOESC"};
		std::string plot;
		bool find = false, noesc = false;
		std::optional<double> tol;
		std::set<std::string> only;
		for (size_t ii = 0; ii < cmd.args.size(); ++ii) {
			const std::string up = cmd.Upper(ii);
			double v = 0.0;
			if (up == "PLOT" and ii + 1 < cmd.args.size()) {
				plot = cmd.args[++ii];
			} else if (up == "FIND") {
				find = true;
			} else if (up == "NOESC") {
				noesc = true;
			} else if (up == "TOL" and ii + 1 < cmd.args.size() and this->Syms.Number(cmd.args[ii + 1], v) and v >= 0.0) {
				tol = v;
				++ii;
			} else if (up == "ONLY") {
				while (ii + 1 < cmd.args.size() and words.count(cmd.Upper(ii + 1)) == 0) {
					only.insert(cmd.Upper(++ii));
				}
				if (only.empty()) {
					throw std::runtime_error("IDENT ONLY SRC,SRC ... : the sources to try");
				}
			} else {
				throw std::runtime_error("IDENT [PLOT name] [FIND] [TOL keV] [ONLY SRC,...] [NOESC]  IDENT DRAW  IDENT WRITE file.txt [REPL]  IDENT LIB [file|CLR]  IDENT GET NUC ... [MIN %] [SHOW]");
			}
		}
		// the energy of a position : ECAL of the fits, else CAL, and its slope
		const FitSetup& f = this->Fit;
		auto energy = [&](double x) {
			return f.hasecal ? f.eco + f.eca * x + f.ecb * x * x : this->Energy(x);
		};
		auto slope = [&](double x) {
			return std::fabs(f.hasecal ? f.eca + 2.0 * f.ecb * x : this->Settings.cal[1] + 2.0 * this->Settings.cal[2] * x);
		};
		const bool nocal = not f.hasecal and this->Settings.cal[0] == 0.0 and this->Settings.cal[1] == 1.0 and this->Settings.cal[2] == 0.0;

		// the peaks : the CALF list (the energy from the position, not the one CALF gave it) or the FIND marks
		std::vector<IdentPeak> peaks;
		std::string from;
		if (find) {
			if (this->Windows.empty() or this->Windows[this->ActiveWindow].found.empty()) {
				throw std::runtime_error("IDENT FIND : the active window has no FIND marks (FIND BIAS,FWHM, then show the plot)");
			}
			const Window& w = this->Windows[this->ActiveWindow];
			for (double x : w.found) {
				IdentPeak p;
				p.plot = w.layers.empty() ? std::string() : w.layers.front().name;
				p.x = x;
				p.e = energy(x);
				p.fwhm = slope(x) * this->Settings.findfwhm;
				peaks.push_back(p);
			}
			from = "the FIND marks of window " + std::to_string(this->ActiveWindow + 1);
		} else {
			for (size_t ii = 0; ii < this->CalPeaks.size(); ++ii) {
				const CalPeak& c = this->CalPeaks[ii];
				if (not plot.empty() and c.plot != plot) {
					continue;
				}
				IdentPeak p;
				p.entry = ii + 1;
				p.plot = c.plot;
				p.x = c.x;
				p.e = energy(c.x);
				p.de = slope(c.x) * c.dx;
				p.fwhm = slope(c.x) * c.fwhm;
				p.area = c.area;
				p.darea = c.darea;
				peaks.push_back(p);
			}
			if (peaks.empty()) {
				throw std::runtime_error(this->CalPeaks.empty() ? std::string("the CALF list is empty : FIT or GFIT the peaks, or IDENT FIND for the FIND marks") : "no CALF peak is from plot " + plot);
			}
			from = "the CALF list";
		}
		std::sort(peaks.begin(), peaks.end(), [](const IdentPeak& a, const IdentPeak& b) { return a.e < b.e; });

		// the lines
		std::vector<std::string> files, problems;
		auto table = LoadIdentLines(this->IdentLibs, files, problems);
		if (not only.empty()) {
			for (const auto& s : only) {
				if (table.count(s) == 0) {
					throw std::runtime_error("IDENT ONLY : " + s + " is in none of the files (" + std::to_string(files.size()) + " read)");
				}
			}
			for (auto it = table.begin(); it != table.end();) {
				it = only.count(it->first) ? std::next(it) : table.erase(it);
			}
		}
		if (table.empty()) {
			throw std::runtime_error("IDENT : no lines (" + std::to_string(problems.size()) + " problems reading the files)");
		}
		auto tolerance = [&](const IdentPeak& p) {
			return tol ? *tol : p.fwhm / 6.0;
		};
		auto sigma = [&](const IdentPeak& p, double dline) {
			return std::sqrt(p.de * p.de + dline * dline + std::pow(tolerance(p), 2));
		};
		auto add = [&](IdentPeak& p, const std::string& source, const std::string& kind, double e, double de, std::optional<double> intensity) {
			const double s = sigma(p, de);
			const double d = s > 0.0 ? (p.e - e) / s : (p.e == e ? 0.0 : 1e9);
			if (std::fabs(d) <= 3.0) {
				p.cands.push_back({source, kind, e, de, d, intensity});
				return true;
			}
			return false;
		};
		for (auto& p : peaks) {
			for (const auto& [source, lines] : table) {
				for (const auto& l : lines) {
					add(p, source, l.sum ? "sum" : "", l.e, l.de, l.intensity);
				}
			}
		}

		// the energy range the peaks could be seen in : the calibrated axis of their plot, else the peaks
		double emin = peaks.front().e - peaks.front().fwhm, emax = peaks.back().e + peaks.back().fwhm;
		if (find and this->Windows[this->ActiveWindow].hasview) {
			const Window& w = this->Windows[this->ActiveWindow];
			const double a = energy(w.xlo), b = energy(w.xhi);
			emin = std::max(0.0, std::min(a, b));
			emax = std::max(a, b);
		} else try {
			auto his = this->Fetch('N', peaks.front().plot);
			if (his) {
				const double a = energy(his->GetXaxis()->GetXmin()), b = energy(his->GetXaxis()->GetXmax());
				emin = std::max(0.0, std::min(a, b));
				emax = std::max(a, b);
			}
		} catch (const std::exception&) {
		}

		// each source : its lines on the peaks, the strong lines with no peak, with EFF how the areas follow the intensities
		const bool haveeff = this->EffResult.has_value() and not find;
		auto effat = [&](double e, double& rel) {
			const EffFit& ef = *this->EffResult;
			std::vector<double> g(ef.coef.size(), 0.0);
			const double x = std::log(e / 1000.0);
			double v = 1.0, s = 0.0;
			for (int i = 0; i <= ef.degree and static_cast<size_t>(i) < g.size(); ++i) {
				g[static_cast<size_t>(i)] = v;
				s += ef.coef[static_cast<size_t>(i)] * v;
				v *= x;
			}
			rel = std::sqrt(Variance(ef.cov, g));
			return std::exp(s);
		};
		// the smallest area of the list : about what a peak needs to be seen
		std::optional<double> seen;
		for (const auto& p : peaks) {
			if (p.area > 0.0) {
				seen = seen ? std::min(*seen, p.area) : p.area;
			}
		}
		std::vector<IdentIsotope> isotopes;
		for (const auto& [source, lines] : table) {
			IdentIsotope iso;
			iso.source = source;
			std::vector<const GammaLine*> matchedlines;
			for (const auto& l : lines) {
				if (l.sum) {
					continue;
				}
				// the line to its nearest peak
				std::optional<size_t> best;
				double bd = std::numeric_limits<double>::max();
				for (size_t k = 0; k < peaks.size(); ++k) {
					const double s = sigma(peaks[k], l.de);
					const double d = std::fabs(peaks[k].e - l.e) / s;
					if (d <= 3.0 and d < bd) {
						bd = d;
						best = k;
					}
				}
				const bool inrange = l.e >= emin and l.e <= emax;
				if (inrange) {
					++iso.inrange;
				}
				if (best) {
					iso.matched.push_back({*best, l.e});
					iso.matchedI += l.intensity.value_or(0.0);
					matchedlines.push_back(&l);
				}
			}
			if (iso.matched.empty()) {
				continue;
			}
			// the strong lines missing : the area a line would have from the lines seen (area per % of intensity, times
			// the efficiency with EFF) at least the smallest peak of the list (half of it with EFF) ; without areas
			// (FIND) half as strong as the strongest line seen or more
			std::optional<double> weakest, strongest, perdecay;
			double sumarea = 0.0, sumie = 0.0;
			for (size_t m = 0; m < iso.matched.size(); ++m) {
				const GammaLine& l = *matchedlines[m];
				const IdentPeak& p = peaks[iso.matched[m].first];
				if (l.intensity) {
					weakest = weakest ? std::min(*weakest, *l.intensity) : *l.intensity;
					strongest = strongest ? std::max(*strongest, *l.intensity) : *l.intensity;
					if (p.area > 0.0) {
						double rel = 0.0;
						sumarea += p.area;
						sumie += *l.intensity * (haveeff ? effat(l.e, rel) : 1.0);
					}
				}
			}
			if (sumie > 0.0 and seen) {
				perdecay = sumarea / sumie;
			}
			iso.weighed = weakest.has_value();
			for (const auto& l : lines) {
				if (l.sum or not l.intensity or l.e < emin or l.e > emax) {
					continue;
				}
				if (std::find(matchedlines.begin(), matchedlines.end(), &l) != matchedlines.end()) {
					continue;
				}
				bool strong = false;
				if (perdecay) {
					double rel = 0.0;
					strong = *perdecay * *l.intensity * (haveeff ? effat(l.e, rel) : 1.0) >= (haveeff ? 0.5 : 1.0) * *seen;
				} else if (strongest) {
					strong = *l.intensity >= 0.5 * *strongest;
				}
				if (strong) {
					iso.missing.push_back({l.e, *l.intensity});
					iso.missingI += *l.intensity;
				}
			}
			iso.score = iso.matchedI - 2.0 * iso.missingI + 1e-3 * static_cast<double>(iso.matched.size());
			// with EFF : area / (I eff) the same for every line
			if (haveeff) {
				std::vector<std::pair<double, double>> r;
				std::vector<double> es;
				for (size_t m = 0; m < iso.matched.size(); ++m) {
					const GammaLine& l = *matchedlines[m];
					const IdentPeak& p = peaks[iso.matched[m].first];
					if (not l.intensity or not (p.area > 0.0) or *l.intensity <= 0.0) {
						continue;
					}
					double rel = 0.0;
					const double eff = effat(l.e, rel);
					const double v = p.area / (*l.intensity * eff);
					const double dv = v * std::sqrt(std::pow(p.darea / p.area, 2) + std::pow(l.dintensity.value_or(0.0) / *l.intensity, 2) + rel * rel);
					r.push_back({v, dv});
					es.push_back(l.e);
				}
				if (r.size() >= 2) {
					double sw = 0.0, sv = 0.0;
					for (const auto& [v, dv] : r) {
						sw += 1.0 / (dv * dv);
						sv += v / (dv * dv);
					}
					const double mean = sv / sw;
					double chi2 = 0.0, worst = 0.0;
					size_t wi = 0;
					for (size_t k = 0; k < r.size(); ++k) {
						const double c = std::pow((r[k].first - mean) / r[k].second, 2);
						chi2 += c;
						if (c > worst) {
							worst = c;
							wi = k;
						}
					}
					iso.chi2 = chi2;
					iso.ndf = static_cast<int>(r.size()) - 1;
					if (chi2 / iso.ndf > 4.0) {
						iso.note = "the areas do not follow the intensities (chi2/ndf " + FormatValue(chi2 / iso.ndf, 3) + ") : the " + FormatValue(es[wi], 7) + " keV peak has " + FormatValue(r[wi].first / mean, 3) + " times its share, another line in it ?";
					}
				}
			}
			isotopes.push_back(iso);
		}
		std::stable_sort(isotopes.begin(), isotopes.end(), [](const IdentIsotope& a, const IdentIsotope& b) { return a.score > b.score; });

		// the peaks the identified lines make : escapes above 1022 keV, sums of two lines of a source
		for (const auto& iso : isotopes) {
			if ((iso.weighed and iso.missingI >= 0.5 * iso.matchedI)) {
				continue;
			}
			for (const auto& [k, el] : iso.matched) {
				const double de = peaks[k].de;
				if (not noesc and el > 1022.0 + 2.0 * peaks[k].fwhm) {
					for (auto& p : peaks) {
						add(p, iso.source, "SE of " + FormatValue(el, 7), el - 510.999, de, std::nullopt);
						add(p, iso.source, "DE of " + FormatValue(el, 7), el - 1021.998, de, std::nullopt);
					}
				}
			}
			for (size_t a = 0; a < iso.matched.size(); ++a) {
				for (size_t b = a + 1; b < iso.matched.size(); ++b) {
					const double ea = iso.matched[a].second, eb = iso.matched[b].second;
					const double de = std::hypot(peaks[iso.matched[a].first].de, peaks[iso.matched[b].first].de);
					for (auto& p : peaks) {
						if (p.e > std::max(ea, eb) + p.fwhm) {
							add(p, iso.source, "sum " + FormatValue(ea, 7) + " + " + FormatValue(eb, 7), ea + eb, de, std::nullopt);
						}
					}
				}
			}
		}
		std::map<std::string, size_t> rank;
		for (size_t ii = 0; ii < isotopes.size(); ++ii) {
			rank[isotopes[ii].source] = ii;
		}
		for (auto& p : peaks) {
			// the lines of the likely sources first, then escapes and sums, then the lines of the unlikely ones ;
			// within each the most likely source, then the nearest
			auto group = [&](const IdentCand& c) {
				if (c.kind.rfind("SE", 0) == 0 or c.kind.rfind("DE", 0) == 0 or c.kind.rfind("sum ", 0) == 0) {
					return 1;
				}
				const auto it = rank.find(c.source);
				const bool unlikely = it == rank.end() or (isotopes[it->second].weighed and isotopes[it->second].missingI >= 0.5 * isotopes[it->second].matchedI);
				return unlikely ? 2 : 0;
			};
			std::stable_sort(p.cands.begin(), p.cands.end(), [&](const IdentCand& a, const IdentCand& b) {
				const int ga = group(a), gb = group(b);
				if (ga != gb) {
					return ga < gb;
				}
				const size_t ra = rank.count(a.source) ? rank.at(a.source) : isotopes.size(), rb = rank.count(b.source) ? rank.at(b.source) : isotopes.size();
				return ra != rb ? ra < rb : std::fabs(a.sigmas) < std::fabs(b.sigmas);
			});
		}

		// the tables
		std::ostringstream out;
		out << "IDENT : " << peaks.size() << (peaks.size() == 1 ? " peak" : " peaks") << " of " << from << (plot.empty() ? std::string() : " (" + plot + ")") << ", " << table.size() << " sources from " << files.size() << " files, " << (tol ? "TOL " + FormatValue(*tol, 4) + " keV" : std::string("TOL FWHM / 6")) << ", within 3 sigma\n";
		out << "  NR         E       +-   candidates : source line keV (difference in sigma, intensity %)\n";
		for (size_t ii = 0; ii < peaks.size(); ++ii) {
			const IdentPeak& p = peaks[ii];
			out << std::setw(4) << (p.entry > 0 ? p.entry : ii + 1) << std::setw(10) << FormatValue(p.e, 7) << std::setw(9) << (p.de > 0.0 ? FormatValue(p.de, 2) : std::string("-")) << "   ";
			if (p.cands.empty()) {
				out << "none";
			}
			for (size_t c = 0; c < p.cands.size() and c < 4; ++c) {
				const IdentCand& q = p.cands[c];
				out << (c > 0 ? " ; " : "") << q.source << " " << (q.kind.empty() ? std::string() : q.kind + (q.kind == "sum" ? " " : " = ")) << FormatValue(q.eline, 7) << " (" << (q.sigmas >= 0.0 ? "+" : "") << FormatValue(q.sigmas, 2) << (q.intensity ? ", " + FormatValue(*q.intensity, 4) + " %" : std::string()) << ")";
			}
			if (p.cands.size() > 4) {
				out << " ; " << p.cands.size() - 4 << " more";
			}
			out << "\n";
		}
		out << "sources, the most likely first (seen : lines on a peak ; missing : lines in " << FormatValue(emin, 5) << " to " << FormatValue(emax, 5) << " keV that would have an area at least the smallest peak's" << (haveeff ? " (half of it, with EFF)" : find ? std::string(" (FIND, no areas : half the intensity of the strongest line seen)") : " (without EFF : the area per % of the lines seen)") << ", with no peak ; unlikely : the missing lines have half the intensity of those seen or more) :";
		for (size_t ii = 0; ii < isotopes.size(); ++ii) {
			const IdentIsotope& iso = isotopes[ii];
			out << "\n" << std::setw(4) << ii + 1 << "  " << std::left << std::setw(8) << iso.source << std::right << " " << iso.matched.size() << " of " << iso.inrange << " lines :";
			for (const auto& [k, el] : iso.matched) {
				out << " " << FormatValue(el, 7);
			}
			if (iso.weighed) {
				out << " (" << FormatValue(iso.matchedI, 4) << " %)";
			}
			if (not iso.missing.empty()) {
				out << " ; missing :";
				for (size_t m = 0; m < iso.missing.size() and m < 5; ++m) {
					out << " " << FormatValue(iso.missing[m].first, 7) << " (" << FormatValue(iso.missing[m].second, 3) << " %)";
				}
				if (iso.missing.size() > 5) {
					out << " ...";
				}
			}
			if ((iso.weighed and iso.missingI >= 0.5 * iso.matchedI)) {
				out << " : unlikely";
			} else if (not iso.weighed) {
				out << " (no intensities : named, not weighed)";
			}
			if (iso.chi2 and iso.note.empty()) {
				out << " ; EFF : the areas follow the intensities (chi2/ndf " << FormatValue(*iso.chi2 / iso.ndf, 3) << ")";
			}
			if (not iso.note.empty()) {
				out << "\n      warning : " << iso.note;
			}
		}
		if (nocal) {
			out << "\nwarning : no CAL and no ECAL : the energies are the positions";
		}
		for (const auto& pr : problems) {
			out << "\nwarning : " << pr;
		}
		this->IdentPeaks = peaks;
		this->IdentIsotopes = isotopes;
		this->IdentText = out.str();
		this->Out(out.str());
		this->ToLog(out.str());
	}

	void Session::IdentGet(const CommandLine& cmd) {
		double minimum = 0.5;
		bool show = false;
		std::vector<std::pair<std::string, std::string>> nuclides;
		for (size_t ii = 1; ii < cmd.args.size(); ++ii) {
			const std::string up = cmd.Upper(ii);
			if (up == "MIN") {
				if (ii + 1 >= cmd.args.size() or not this->Syms.Number(cmd.args[ii + 1], minimum) or minimum < 0.0) {
					throw std::runtime_error("IDENT GET ... MIN %  : the gamma rays of at least that intensity per 100 decays");
				}
				++ii;
			} else if (up == "SHOW") {
				show = true;
			} else {
				std::string api, name;
				if (not NuclideNames(cmd.args[ii], api, name)) {
					throw std::runtime_error("IDENT GET : " + cmd.args[ii] + " is not a nuclide (132SN, SN132 or 132Sn)");
				}
				nuclides.push_back({api, name});
			}
		}
		if (nuclides.empty()) {
			throw std::runtime_error("IDENT GET NUC [NUC ...] [MIN %] [SHOW] : the gamma rays of the nuclides from the IAEA LiveChart (ENSDF)");
		}
		// the answer of the LiveChart : curl, or the saved answers of a directory (GENVIEWER_IDENT_FETCH_DIR, the tests)
		auto fetch = [&](const std::string& api) {
			std::string text;
			if (const char* dir = std::getenv("GENVIEWER_IDENT_FETCH_DIR"); dir != nullptr and *dir != '\0') {
				std::ifstream in(std::string(dir) + "/" + api + "_g.csv");
				if (not in) {
					throw std::runtime_error("IDENT GET : no saved answer " + std::string(dir) + "/" + api + "_g.csv");
				}
				std::ostringstream s;
				s << in.rdbuf();
				return s.str();
			}
			// api is digits and letters only (NuclideNames), nothing else goes into the command
			const std::string command = "curl -s -f -m 30 -A GenViewer 'https://nds.iaea.org/relnsd/v1/data?fields=decay_rads&nuclides=" + api + "&rad_types=g' 2>/dev/null";
			FILE* pipe = popen(command.c_str(), "r");
			if (pipe == nullptr) {
				throw std::runtime_error("IDENT GET : unable to run curl");
			}
			char buffer[4096];
			size_t n = 0;
			while ((n = fread(buffer, 1, sizeof(buffer), pipe)) > 0) {
				text.append(buffer, n);
			}
			const int status = pclose(pipe);
			if (status != 0) {
				throw std::runtime_error("IDENT GET : curl failed for " + api + " (" + (WIFEXITED(status) and WEXITSTATUS(status) == 127 ? std::string("curl is not installed") : "no network, or the LiveChart did not answer, exit " + std::to_string(WIFEXITED(status) ? WEXITSTATUS(status) : status)) + ")");
			}
			return text;
		};
		char date[16] = {0};
		const std::time_t now = std::time(nullptr);
		std::strftime(date, sizeof(date), "%Y-%m-%d", std::localtime(&now));
		const std::string stamp = "IAEA LiveChart (nds.iaea.org/relnsd), fetched " + std::string(date) + " by IDENT GET, gamma rays of " + FormatValue(minimum, 3) + " % or more";
		std::vector<FetchedSource> all;
		std::ostringstream out;
		for (const auto& [api, name] : nuclides) {
			std::string error;
			auto got = ParseLiveChart(fetch(api), name, minimum, error);
			if (got.empty()) {
				throw std::runtime_error("IDENT GET " + name + " : " + error + ", nothing written");
			}
			for (const auto& s : got) {
				out << s.name << (s.level > 0.0 ? " (the isomer at " + FormatValue(s.level, 6) + " keV)" : std::string()) << (s.halflife ? ", T1/2 " + FormatValue(s.halflife->first, 6) + " " + s.halflife->second : std::string()) << ", ENSDF " << s.evaluation << " : " << s.lines.size() << " gamma rays of " << FormatValue(minimum, 3) << " % or more (" << s.weak << " weaker, " << s.xrays << " X-rays left out)";
				for (size_t k = 0; k < s.lines.size() and k < 12; ++k) {
					out << (k == 0 ? "\n   " : " ") << FormatValue(s.lines[k].e, 7) << " (" << FormatValue(s.lines[k].intensity.value_or(0.0), 4) << " %)";
				}
				if (s.lines.size() > 12) {
					out << " ...";
				}
				out << "\n";
				all.push_back(s);
			}
		}
		const std::string path = IdentLinesPath();
		if (show) {
			out << "SHOW : nothing written (IDENT GET without SHOW writes them to " << path << ")";
		} else {
			std::string error;
			if (not UpdateLineFile(path, all, stamp, error)) {
				throw std::runtime_error("IDENT GET : " + error);
			}
			out << "written to " << path << " (IDENT reads it ; edit it as you like, a nuclide fetched again replaces its block)";
		}
		this->Out(out.str());
		this->ToLog(out.str());
	}

	void Session::IdentDraw() {
		if (this->IdentPeaks.empty()) {
			throw std::runtime_error("no IDENT yet");
		}
		const std::string plot = this->IdentPeaks.front().plot;
		if (this->Windows.empty() or this->Windows[this->ActiveWindow].layers.empty() or this->Windows[this->ActiveWindow].layers.front().name != plot) {
			const Ref ref{'N', plot, 1.0};
			this->LastDS = {ref};
			this->Display({ref}, false, false, false);
		}
		Window& w = this->Windows[this->ActiveWindow];
		const TH1* h = w.layers.empty() ? nullptr : w.layers.front().hist.get();
		int n = 0;
		for (const auto& p : this->IdentPeaks) {
			if (p.cands.empty() or p.plot != plot) {
				continue;
			}
			const IdentCand& q = p.cands.front();
			std::string text = q.source == "ANNIH" ? std::string("511") : q.source == "PBXRAY" ? std::string("Pb X") : Latex(q.source);
			if (q.kind.rfind("SE", 0) == 0 or q.kind.rfind("DE", 0) == 0) {
				text = q.kind.substr(0, 2) + " " + text;
			} else if (q.kind.rfind("sum", 0) == 0) {
				text = "sum " + text;
			}
			double y = 1.0;
			if (h != nullptr) {
				const int b = h->GetXaxis()->FindFixBin(p.x);
				for (int bb = std::max(1, b - 3); bb <= std::min(h->GetNbinsX(), b + 3); ++bb) {
					y = std::max(y, h->GetBinContent(bb) * w.layers.front().coef);
				}
			}
			w.notes.push_back({0, p.x, 1.15 * y, {text}, this->LabelColor, false});
			++n;
		}
		this->ShowWindow(this->ActiveWindow, true);
		this->Out("IDENT DRAW : " + std::to_string(n) + " labels on " + plot + " (LAJ takes them off)");
	}
} // namespace Viewer
