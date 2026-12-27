#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <set>
#include <sstream>
#include <stdexcept>

#include "TH2.h"
#include "pugixml.hpp"

#include "PeakLocator.hpp"
#include "Render.hpp"
#include "Session.hpp"

namespace Viewer {
	namespace {
		std::string Full(double value) {
			std::ostringstream out;
			out << std::setprecision(10) << value;
			return out.str();
		}

		std::string Coefs(const std::vector<double>& c) {
			std::string text;
			for (size_t ii = 0; ii < c.size(); ++ii) {
				text += (ii == 0 ? "" : " ") + Full(c[ii]);
			}
			return text;
		}

		/// the coefficients that matter : a quadratic with C = 0 is a line
		std::vector<double> Trim(std::vector<double> c, int degree) {
			c.resize(static_cast<size_t>(degree) + 1, 0.0);
			return c;
		}

		std::string LineName(const GammaLine& l) {
			return FormatValue(l.e, 8) + (l.source.empty() ? std::string() : " " + l.source) + (l.sum ? " sum" : "");
		}

		double Median(std::vector<double> v) {
			std::sort(v.begin(), v.end());
			const size_t n = v.size();
			return n == 0 ? 0.0 : (n % 2 ? v[n / 2] : 0.5 * (v[n / 2 - 1] + v[n / 2]));
		}
	} // namespace

	const std::map<std::string, std::vector<GammaLine>>& Session::GammaTable() {
		if (not this->GammaLoaded) {
			std::vector<std::string> problems;
			this->Gammas = LoadSources(this->GammaFiles, problems);
			this->GammaLoaded = true;
			for (const auto& p : problems) {
				this->Out("warning : " + p);
			}
		}
		return this->Gammas;
	}

	Session::CalArgs Session::ParseCalArgs(const CommandLine& cmd, size_t start) {
		CalArgs a;
		std::vector<std::string> sources;
		auto number = [&](size_t ii, const std::string& what) {
			double value = 0.0;
			if (ii >= cmd.args.size() or not this->Syms.Number(cmd.args[ii], value)) {
				throw std::runtime_error(what);
			}
			return value;
		};
		for (size_t ii = start; ii < cmd.args.size(); ++ii) {
			const std::string up = cmd.Upper(ii);
			if (up == "GAIN") {
				const double lo = number(ii + 1, "GAIN LO,HI : the range of the gain (energy per x unit)");
				const double hi = number(ii + 2, "GAIN LO,HI : the range of the gain (energy per x unit)");
				a.match.gainlo = std::min(lo, hi);
				a.match.gainhi = std::max(lo, hi);
				ii += 2;
			} else if (up == "OFFSET") {
				const double lo = number(ii + 1, "OFFSET LO,HI : the range of the energy at x = 0");
				const double hi = number(ii + 2, "OFFSET LO,HI : the range of the energy at x = 0");
				a.match.offlo = std::min(lo, hi);
				a.match.offhi = std::max(lo, hi);
				ii += 2;
			} else if (up == "TOL") {
				a.match.tol = number(ii + 1, "TOL E : the match window in energy");
				++ii;
			} else if (up == "DEG") {
				const double d = number(ii + 1, "DEG 1 (linear) or DEG 2 (quadratic)");
				if (d != 1.0 and d != 2.0) {
					throw std::runtime_error("DEG 1 (linear) or DEG 2 (quadratic)");
				}
				a.degree = static_cast<int>(d);
				++ii;
			} else if (up == "MIN") {
				a.min = number(ii + 1, "MIN N : the counts a channel needs");
				++ii;
			} else if (up == "FWHM") {
				a.fwhm = number(ii + 1, "FWHM W : the width of the peaks to look for, in x units");
				++ii;
			} else if (up == "X") {
				const double lo = number(ii + 1, "X LO,HI : look for peaks there");
				const double hi = number(ii + 2, "X LO,HI : look for peaks there");
				a.xrange = std::make_pair(std::min(lo, hi), std::max(lo, hi));
				ii += 2;
			} else if (up == "ROWS") {
				const double lo = number(ii + 1, "ROWS LO,HI : the channels (y values) to calibrate");
				const double hi = number(ii + 2, "ROWS LO,HI : the channels (y values) to calibrate");
				a.rows = std::make_pair(std::min(lo, hi), std::max(lo, hi));
				ii += 2;
			} else if (up == "SLOTS") {
				a.slots = static_cast<int>(number(ii + 1, "SLOTS N : GenScanor's --max_slots (13)"));
				++ii;
			} else if (up == "CHANNELS") {
				a.channels = static_cast<int>(number(ii + 1, "CHANNELS N : GenScanor's --max_channels (16)"));
				++ii;
			} else if (up == "SCALE") {
				a.scale = true;
				a.match.scale = true;
			} else if (up == "FREE") {
				a.free = true;
			} else if (up == "SUM") {
				a.sum = true;
			} else if (up == "REL") {
				a.rel = true;
			} else {
				double e = 0.0;
				if (this->Syms.Number(cmd.args[ii], e)) {
					if (e <= 0.0) {
						throw std::runtime_error("the energies are above 0, not " + cmd.args[ii]);
					}
					GammaLine g;
					g.e = e;
					a.lines.push_back(g);
				} else {
					const auto& table = this->GammaTable();
					if (table.count(up) == 0) {
						std::string known;
						for (const auto& [name, lines] : table) {
							known += (known.empty() ? "" : " ") + name;
						}
						throw std::runtime_error("no source " + cmd.args[ii] + (table.empty() ? std::string(", no sources file was found (") + InstalledSourcesPath() + ")" : ", CALF MATCH SRC lists them : " + known));
					}
					sources.push_back(up);
				}
			}
		}
		for (const auto& name : sources) {
			a.names.push_back(name);
			for (const auto& l : this->GammaTable().at(name)) {
				if (not l.sum or a.sum) {
					a.lines.push_back(l);
				}
			}
		}
		std::sort(a.lines.begin(), a.lines.end(), [](const GammaLine& x, const GammaLine& y) { return x.e < y.e; });
		// the same line from two sources once
		a.lines.erase(std::unique(a.lines.begin(), a.lines.end(), [](const GammaLine& x, const GammaLine& y) { return std::fabs(x.e - y.e) < 1e-6; }), a.lines.end());
		return a;
	}

	void Session::CalfMatch(const CommandLine& cmd) {
		if (cmd.args.size() == 2 and cmd.Upper(1) == "SRC") {
			const auto& table = this->GammaTable();
			if (table.empty()) {
				this->Out("no sources file was found, GenViewer looked for " + InstalledSourcesPath() + " and ~/.genviewer_sources (or GENVIEWER_SOURCES)");
				return;
			}
			std::ostringstream out;
			out << "calibration sources from";
			for (const auto& f : this->GammaFiles) {
				out << " " << f;
			}
			for (const auto& [name, lines] : table) {
				out << "\n  " << std::left << std::setw(8) << name << std::right;
				for (const auto& l : lines) {
					out << " " << FormatValue(l.e, 8) << (l.intensity ? "(" + FormatValue(*l.intensity, 4) + "%)" : std::string()) << (l.sum ? " sum" : "");
				}
				if (not lines.empty() and lines.front().file != this->GammaFiles.front()) {
					out << "   [" << lines.front().file << "]";
				}
			}
			out << "\n(sum lines only with SUM)";
			this->Out(out.str());
			return;
		}
		CalArgs a = this->ParseCalArgs(cmd, 1);
		if (a.scale or a.free) {
			this->CalScale = a.scale;
		}
		a.match.scale = this->CalScale;
		const size_t need = this->CalScale ? 1 : 2;
		if (a.lines.size() < need) {
			throw std::runtime_error("CALF MATCH E1,E2,... or source names (CALF MATCH SRC lists them) : two lines at least, one with SCALE");
		}
		if (this->CalPeaks.size() < need) {
			throw std::runtime_error("CALF MATCH needs " + std::string(this->CalScale ? "a fitted peak" : "two fitted peaks at least") + " in the CALF list, FIT or GFIT them first");
		}
		std::vector<MatchPeak> peaks;
		for (const auto& p : this->CalPeaks) {
			peaks.push_back({p.x, p.fwhm, p.area});
		}
		const MatchResult m = MatchLines(peaks, a.lines, a.match);
		if (not m.ok) {
			throw std::runtime_error("CALF MATCH : " + m.error);
		}
		std::ostringstream out;
		out << "CALF MATCH : gain " << FormatValue(m.gain, 6) << ", offset " << (this->CalScale ? std::string("0 (SCALE)") : FormatValue(m.offset, 6)) << ", " << m.matched << " of " << a.lines.size() << " lines on peaks\n";
		std::set<int> used;
		for (size_t ii = 0; ii < this->CalPeaks.size(); ++ii) {
			CalPeak& p = this->CalPeaks[ii];
			if (m.line[ii] >= 0) {
				const GammaLine& l = a.lines[static_cast<size_t>(m.line[ii])];
				p.energy = l.e;
				used.insert(m.line[ii]);
				out << "  entry " << ii + 1 << " at " << FormatValue(p.x, 7) << " is " << LineName(l) << "\n";
			} else {
				p.energy.reset();
				out << "  entry " << ii + 1 << " at " << FormatValue(p.x, 7) << " : no line (left out)\n";
			}
		}
		std::string missed;
		for (size_t k = 0; k < a.lines.size(); ++k) {
			if (used.count(static_cast<int>(k)) == 0) {
				missed += (missed.empty() ? "" : ", ") + LineName(a.lines[k]);
			}
		}
		if (not missed.empty()) {
			out << "  no peak for " << missed << "\n";
		}
		if (m.ambiguous) {
			out << "warning : " << m.alternative << ", check the assignment (GAIN LO,HI narrows it)\n";
		}
		std::string text = out.str();
		text.pop_back();
		this->Out(text);
		this->ToLog(text);
		if (a.degree) {
			this->CalDegree = *a.degree;
		}
		this->CalibrationFit();
	}

	void Session::CalxRun(const CommandLine& cmd) {
		// CALX [kf] ID LINES ... : the plot first
		CommandLine idpart;
		size_t start = 0;
		char kf = 'N';
		if (not cmd.args.empty() and cmd.Upper(0).size() == 1 and std::string("NOPQRSMT").find(cmd.Upper(0)[0]) != std::string::npos) {
			kf = cmd.Upper(0)[0];
			start = 1;
		}
		if (start >= cmd.args.size()) {
			throw std::runtime_error("CALX [kf] ID LINES [DEG 2] [MIN N] [FWHM W] [X LO,HI] [ROWS LO,HI] [GAIN LO,HI] [TOL E] [SUM] [REL]");
		}
		idpart.args = {std::string(1, kf), cmd.args[start]};
		const auto refs = this->ResolveIDs(idpart, 0, kf, false);
		if (refs.size() != 1) {
			throw std::runtime_error("CALX takes one 2D plot, " + cmd.args[start] + " is " + std::to_string(refs.size()));
		}
		CalArgs a = this->ParseCalArgs(cmd, start + 1);
		if (a.lines.size() < (a.scale ? 1u : 2u)) {
			throw std::runtime_error("CALX needs two lines at least (one with SCALE) : energies or source names (CALF MATCH SRC lists them)");
		}
		auto his = this->FetchRef(refs.front());
		auto* h2 = dynamic_cast<TH2*>(his.get());
		if (h2 == nullptr or his->InheritsFrom("TH2Poly")) {
			throw std::runtime_error(refs.front().name + " is not a 2D plot with bins, CALX calibrates its y rows (channels)");
		}
		const int degree = a.degree.value_or(1);
		const double minimum = a.min.value_or(1000.0);
		const TAxis* ax = h2->GetXaxis();
		const TAxis* ay = h2->GetYaxis();
		const std::string xtitle = ax->GetTitle();
		if (not a.rel and (xtitle.find("keV") != std::string::npos or xtitle.find("MeV") != std::string::npos)) {
			this->Out("note : the x axis of " + refs.front().name + " is " + xtitle + ", if it is already calibrated add REL so that CALX XML puts the correction on top of the old calibration");
		}
		const int bx1 = a.xrange ? std::max(1, ax->FindFixBin(a.xrange->first)) : 1;
		const int bx2 = a.xrange ? std::min(ax->GetNbins(), ax->FindFixBin(a.xrange->second)) : ax->GetNbins();
		const int by1 = a.rows ? std::max(1, ay->FindFixBin(a.rows->first)) : 1;
		const int by2 = a.rows ? std::min(ay->GetNbins(), ay->FindFixBin(a.rows->second)) : ay->GetNbins();
		const double width = ax->GetBinWidth(bx1);
		const double fwhm = a.fwhm.value_or(this->Settings.findfwhm);
		PeakFinding::Parameters pp;
		pp.sigma = std::max(2, static_cast<int>(std::lround(fwhm / width)));
		pp.length = std::max(4, 2 * pp.sigma);
		pp.significance = this->Settings.findbias;
		this->Calx.clear();
		this->CalxPlot = refs.front().name;
		this->CalxCode = refs.front().code;
		this->CalxRelative = a.rel;
		this->CalxScale = a.scale;
		this->CalxDegree = degree;
		this->CalxLines = a.lines;
		if (a.slots) {
			this->CalxSlots = *a.slots;
		}
		if (a.channels) {
			this->CalxChannels = *a.channels;
		}
		std::vector<double> x, y;
		for (int by = by1; by <= by2; ++by) {
			CalxRow row;
			row.ybin = by;
			row.channel = static_cast<int>(std::floor(ay->GetBinLowEdge(by) + 1e-9));
			x.clear();
			y.clear();
			for (int bx = bx1; bx <= bx2; ++bx) {
				x.push_back(ax->GetBinCenter(bx));
				y.push_back(h2->GetBinContent(bx, by));
				row.counts += y.back();
			}
			if (row.counts < minimum) {
				row.status = "low counts";
				this->Calx.push_back(row);
				continue;
			}
			PeakFinding::PeakLocator locator(x, y, pp);
			std::vector<MatchPeak> peaks;
			for (const auto& pk : locator.peaks) {
				peaks.push_back({pk.centroid, pk.fwhm > 0.0 ? pk.fwhm : fwhm, pk.area});
			}
			row.found = static_cast<int>(peaks.size());
			const MatchResult m = MatchLines(peaks, a.lines, a.match);
			if (not m.ok) {
				row.status = "no match";
				this->Calx.push_back(row);
				continue;
			}
			row.matched = m.matched;
			// each matched peak fitted on the row alone : one gaussian on a line
			std::unique_ptr<TH1D> proj(h2->ProjectionX("__calx_row", by, by));
			proj->SetDirectory(nullptr);
			std::vector<CalPoint> pts;
			for (size_t k = 0; k < peaks.size(); ++k) {
				if (m.line[k] < 0) {
					continue;
				}
				// FIT from the found width (GFIT would start from the tallest bin), the position free over the window
				FitSetup fs;
				FitPeak fp;
				fp.x = peaks[k].x;
				fp.w = peaks[k].fwhm;
				fs.peaks = {fp};
				const double lo = peaks[k].x - 1.5 * peaks[k].fwhm, hi = peaks[k].x + 1.5 * peaks[k].fwhm;
				fs.dxmax = 0.5 * (hi - lo);
				fs.xstep = std::max(0.2, 0.02 * peaks[k].fwhm);
				fs.fwlo = 0.25;
				fs.fwhi = 4.0;
				std::string message;
				FitResult r = DoFit(*proj, lo, hi, fs, FitMethod::FIT, message);
				if (not r.valid or r.peaks.empty() or not (r.peaks.front().dx > 0.0) or r.peaks.front().x < lo or r.peaks.front().x > hi) {
					continue;
				}
				const GammaLine& l = a.lines[static_cast<size_t>(m.line[k])];
				pts.push_back({r.peaks.front().x, r.peaks.front().dx, l.e});
				row.points.push_back({l.e, r.peaks.front().x, r.peaks.front().dx, r.peaks.front().w, 0.0, r.peaks.front().dw});
			}
			std::sort(row.points.begin(), row.points.end(), [](const CalxPoint& p, const CalxPoint& q) { return p.x < q.x; });
			std::sort(pts.begin(), pts.end(), [](const CalPoint& p, const CalPoint& q) { return p.x < q.x; });
			const CalSolution s = SolveCalibration(pts, degree, a.scale);
			if (not s.ok) {
				row.status = "too few fits";
				this->Calx.push_back(row);
				continue;
			}
			row.coef = Trim(s.coef, degree);
			row.err = Trim(s.err, degree);
			row.chi2 = s.chi2;
			row.ndf = s.ndf;
			for (size_t k = 0; k < row.points.size() and k < s.sigma.size(); ++k) {
				row.points[k].sigma = s.sigma[k];
				row.worst = std::max(row.worst, std::fabs(s.sigma[k]));
			}
			// a line through two peaks (a quadratic through three) : nothing checks it
			// SCALE with one line : one peak gives the gain, which is what was asked for
			const bool oneline = a.scale and a.lines.size() == 1;
			row.status = row.ndf < 1 and not oneline ? "unchecked" : row.worst > 5.0 ? "poor fit" : "ok";
			// the resolution of the row : FWHM^2 = a + b E (+ c E^2 from four peaks)
			{
				std::vector<std::vector<double>> rr;
				std::vector<double> yy, ss;
				const size_t terms = row.points.size() >= 4 ? 3 : 2;
				for (const auto& p : row.points) {
					const double slope = std::fabs(row.coef[1] + 2.0 * (row.coef.size() > 2 ? row.coef[2] : 0.0) * p.x);
					const double f = slope * p.fwhm, df = slope * p.dfwhm;
					if (f > 0.0 and df > 0.0) {
						rr.push_back(terms == 3 ? std::vector<double>{1.0, p.e, p.e * p.e} : std::vector<double>{1.0, p.e});
						yy.push_back(f * f);
						ss.push_back(2.0 * f * df);
					}
				}
				if (rr.size() >= 2) {
					const LinearSolution ls = LinearFit(rr, yy, ss);
					if (ls.ok) {
						row.res = ls.coef;
					}
				}
			}
			this->Calx.push_back(row);
		}
		// a gain far from the others : more than 3 spreads (1.4826 MAD) from the median
		std::vector<double> gains;
		for (const auto& r : this->Calx) {
			if (not r.coef.empty() and r.status == "ok") {
				gains.push_back(r.coef[1]);
			}
		}
		if (gains.size() >= 5) {
			const double med = Median(gains);
			std::vector<double> dev;
			for (double g : gains) {
				dev.push_back(std::fabs(g - med));
			}
			const double spread = 1.4826 * Median(dev);
			for (auto& r : this->Calx) {
				if (not r.coef.empty() and r.status == "ok" and spread > 0.0 and std::fabs(r.coef[1] - med) > 3.0 * spread) {
					r.status = "outlier";
				}
			}
		}
		std::map<std::string, int> counts;
		for (const auto& r : this->Calx) {
			++counts[r.status];
		}
		std::ostringstream out;
		out << "CALX " << this->CalxCode << " " << this->CalxPlot << " : " << this->Calx.size() << " channels";
		for (const auto& [status, n] : counts) {
			out << ", " << n << " " << status;
		}
		if (gains.size() >= 2) {
			const auto [glo, ghi] = std::minmax_element(gains.begin(), gains.end());
			out << "\nthe gains of the ok channels go from " << FormatValue(*glo, 5) << " to " << FormatValue(*ghi, 5) << " (median " << FormatValue(Median(gains), 5) << ")";
			if (*ghi > 2.0 * *glo and not a.match.gainlo) {
				out << ", GAIN LO,HI keeps MATCH to the gains the detectors can have";
			}
			if (not a.match.offlo and not a.scale) {
				out << " ; OFFSET LO,HI keeps the energy at x = 0 to what it can be";
			}
		}
		out << "\nCALX shows the table, CALX DRAW the gains, CALX SHOW N one channel ; unchecked : as many peaks as parameters, CALX OK N takes one";
		this->Out(out.str());
		this->ToLog(out.str());
	}

	void Session::CalxTable() {
		if (this->Calx.empty()) {
			this->Out("no CALX yet, CALX [kf] ID LINES ... calibrates the rows of a 2D plot");
			return;
		}
		std::ostringstream out;
		out << "CALX " << this->CalxCode << " " << this->CalxPlot << (this->CalxRelative ? " (REL : corrections to the old calibration)" : "") << (this->CalxScale ? ", SCALE (A = 0)" : "") << ", DEG " << this->CalxDegree << ", lines";
		for (const auto& l : this->CalxLines) {
			out << " " << FormatValue(l.e, 8);
		}
		out << ", crate:module:channel for " << this->CalxSlots << " slots of " << this->CalxChannels << " channels\n";
		out << std::setw(5) << "ch" << std::setw(9) << "c:m:ch" << std::setw(12) << "counts" << std::setw(6) << "found" << std::setw(6) << "lines" << std::setw(14) << "A" << std::setw(10) << "dA" << std::setw(13) << "B" << std::setw(10) << "dB";
		if (this->CalxDegree > 1) {
			out << std::setw(13) << "C";
		}
		out << std::setw(10) << "chi2/ndf" << std::setw(8) << "worst" << std::setw(11) << "FWHM keV" << "  status";
		for (const auto& r : this->Calx) {
			const int per = this->CalxSlots * this->CalxChannels;
			const std::string cmc = std::to_string(r.channel / per) + ":" + std::to_string((r.channel % per) / this->CalxChannels) + ":" + std::to_string(r.channel % this->CalxChannels);
			out << "\n" << std::setw(5) << r.channel << std::setw(9) << cmc << std::setw(12) << FormatValue(r.counts, 8) << std::setw(6) << r.found << std::setw(6) << r.points.size();
			if (r.coef.empty()) {
				out << std::setw(14) << "-" << std::setw(10) << "" << std::setw(13) << "-" << std::setw(10) << "";
				if (this->CalxDegree > 1) {
					out << std::setw(13) << "";
				}
				out << std::setw(10) << "" << std::setw(8) << "" << std::setw(11) << "";
			} else {
				auto err = [&](size_t k) { return k < r.err.size() and r.err[k] > 0.0 ? FormatValue(r.err[k], 3) : std::string("-"); };
				out << std::setw(14) << FormatValue(r.coef[0], 7) << std::setw(10) << err(0) << std::setw(13) << FormatValue(r.coef[1], 7) << std::setw(10) << err(1);
				if (this->CalxDegree > 1) {
					out << std::setw(13) << FormatValue(r.coef.size() > 2 ? r.coef[2] : 0.0, 5);
				}
				const double b = r.coef[1], c = r.coef.size() > 2 ? r.coef[2] : 0.0;
				const std::string fw = r.points.empty() ? std::string("-") : FormatValue(std::fabs(b + 2.0 * c * r.points.front().x) * r.points.front().fwhm, 4);
				out << " " << std::setw(9) << (r.ndf > 0 ? FormatValue(r.chi2 / r.ndf, 4) : std::string("-")) << " " << std::setw(7) << (r.ndf > 0 ? FormatValue(r.worst, 3) : std::string("-")) << " " << std::setw(10) << fw;
			}
			out << "  " << r.status << (r.accepted ? " (accepted)" : "");
		}
		this->Out(out.str());
	}

	CalxRow& Session::CalxFind(const CommandLine& cmd, size_t ii) {
		double n = 0.0;
		if (ii >= cmd.args.size() or not this->Syms.Number(cmd.args[ii], n)) {
			throw std::runtime_error("CALX " + cmd.Upper(0) + " N : N is a channel of the table (CALX lists them)");
		}
		for (auto& r : this->Calx) {
			if (r.channel == static_cast<int>(n)) {
				return r;
			}
		}
		throw std::runtime_error("channel " + cmd.args[ii] + " is not in the CALX table");
	}

	void Session::CalxXml(const std::string& in, const std::string& out, bool replace) {
		if (this->Calx.empty()) {
			throw std::runtime_error("no CALX yet");
		}
		if (std::filesystem::exists(out) and std::filesystem::equivalent(in, out)) {
			throw std::runtime_error("CALX XML writes a new file, not over " + in);
		}
		if (std::filesystem::exists(out) and not replace) {
			throw std::runtime_error(out + " is there already, CALX XML " + in + " " + out + " REPL writes over it");
		}
		pugi::xml_document doc;
		const pugi::xml_parse_result parsed = doc.load_file(in.c_str(), pugi::parse_full);
		if (not parsed) {
			throw std::runtime_error("unable to read " + in + " : " + parsed.description());
		}
		std::map<int, const CalxRow*> good;
		for (const auto& r : this->Calx) {
			if (r.Good()) {
				good[r.channel] = &r;
			}
		}
		std::vector<std::string> changes;
		std::set<int> written;
		for (const auto& xn : doc.select_nodes("//Map/Crate")) {
			const pugi::xml_node crate = xn.node();
			const int crid = crate.attribute("number").as_int();
			for (pugi::xml_node module : crate.children("Module")) {
				const int bid = module.attribute("number").as_int();
				for (pugi::xml_node channel : module.children("Channel")) {
					const int cid = channel.attribute("number").as_int();
					const int gcid = this->CalxSlots * this->CalxChannels * crid + this->CalxChannels * bid + cid;
					auto it = good.find(gcid);
					if (it == good.end()) {
						continue;
					}
					pugi::xml_node cal = channel.child("Calibration");
					if (not cal) {
						changes.push_back("channel " + std::to_string(gcid) + " (" + std::to_string(crid) + ":" + std::to_string(bid) + ":" + std::to_string(cid) + ") has no Calibration, left out");
						continue;
					}
					// the text as it was, its blanks around the numbers kept
					std::string text = cal.text().get();
					std::vector<double> old;
					std::istringstream words(text);
					double value = 0.0;
					while (words >> value) {
						old.push_back(value);
					}
					std::vector<double> next = Trim(it->second->coef, this->CalxDegree);
					if (this->CalxRelative) {
						if (old.empty()) {
							changes.push_back("channel " + std::to_string(gcid) + " : no old calibration to correct, left out");
							continue;
						}
						next = ComposePoly(next, old);
					}
					const size_t first = text.find_first_not_of(" \t\r\n");
					const size_t last = text.find_last_not_of(" \t\r\n");
					const std::string before = first == std::string::npos ? std::string() : text.substr(0, first);
					const std::string after = last == std::string::npos ? std::string() : text.substr(last + 1);
					cal.text().set((before + Coefs(next) + after).c_str());
					// the model the file says, when it says one (genScan reads the number of values)
					if (pugi::xml_attribute model = cal.attribute("model")) {
						const std::string m = model.value();
						if (m == "linear" or m == "quadratic") {
							model.set_value(next.size() == 2 ? "linear" : next.size() == 3 ? "quadratic" : "polynomial");
						}
					}
					changes.push_back("channel " + std::to_string(gcid) + " (" + std::to_string(crid) + ":" + std::to_string(bid) + ":" + std::to_string(cid) + ") : " + Coefs(old) + " -> " + Coefs(next));
					written.insert(gcid);
				}
			}
		}
		if (written.empty()) {
			throw std::runtime_error("none of the good CALX channels is in " + in + " (SLOTS " + std::to_string(this->CalxSlots) + " CHANNELS " + std::to_string(this->CalxChannels) + " : are those the scan's --max_slots and --max_channels ?)");
		}
		if (not doc.save_file(out.c_str(), "", pugi::format_raw)) {
			throw std::runtime_error("unable to write " + out);
		}
		std::string missing;
		for (const auto& [ch, r] : good) {
			if (written.count(ch) == 0) {
				missing += " " + std::to_string(ch);
			}
		}
		std::string kept;
		for (const auto& r : this->Calx) {
			if (not r.Good()) {
				kept += " " + std::to_string(r.channel);
			}
		}
		std::ostringstream text;
		text << "CALX XML : " << written.size() << " calibrations in " << out << (this->CalxRelative ? " (the corrections on top of the old ones)" : "") << ", " << in << " is as it was";
		for (const auto& c : changes) {
			text << "\n  " << c;
		}
		if (not missing.empty()) {
			text << "\nnot in the config :" << missing;
		}
		if (not kept.empty()) {
			text << "\nkept as they were (not ok, CALX OK N or CALX SET N to take one) :" << kept;
		}
		this->Out(text.str());
		this->ToLog(text.str());
	}

	bool Session::CalibCommand(const CommandLine& cmd) {
		const std::string& v = cmd.verb;
		if (v == "CALW") {
			this->CalwCommand(cmd);
			return true;
		}
		if (v == "EFF") {
			return this->EffCommand(cmd);
		}
		if (v == "DGATE") {
			this->DgateCommand(cmd);
			return true;
		}
		if (v == "FCSV") {
			this->FcsvCommand(cmd);
			return true;
		}
		if (v == "IDENT") {
			this->IdentCommand(cmd);
			return true;
		}
		if (v == "PEAKS") {
			this->PeaksCommand(cmd);
			return true;
		}
		if (v == "DRIFT") {
			this->DriftCommand(cmd);
			return true;
		}
		if (v == "MFIT") {
			this->MfitCommand(cmd);
			return true;
		}
		if (v == "SNIP") {
			this->SnipCommand(cmd);
			return true;
		}
		if (v == "DECAY") {
			this->DecayCommand(cmd);
			return true;
		}
		if (v == "CALF" and not cmd.args.empty() and cmd.Upper(0) == "MATCH") {
			this->CalfMatch(cmd);
			return true;
		}
		if (v != "CALX") {
			return false;
		}
		const std::string what = cmd.args.empty() ? std::string() : cmd.Upper(0);
		if (what.empty()) {
			this->CalxTable();
		} else if (what == "CLR") {
			this->Calx.clear();
			this->Out("the CALX table is empty");
		} else if (what == "SHOW") {
			CalxRow& r = this->CalxFind(cmd, 1);
			auto his = this->Fetch(this->CalxCode, this->CalxPlot);
			auto* h2 = dynamic_cast<TH2*>(his.get());
			if (h2 == nullptr) {
				throw std::runtime_error(this->CalxPlot + " is not 2D any more");
			}
			const std::string name = this->CalxPlot + "_ch" + std::to_string(r.channel);
			std::unique_ptr<TH1D> proj(h2->ProjectionX(name.c_str(), r.ybin, r.ybin));
			proj->SetDirectory(nullptr);
			this->Projections->Put(name, *proj);
			// its peaks go to the CALF list with their energies, so CALF, CALF MATCH and FIT work on it
			this->CalPeaks.clear();
			for (const auto& p : r.points) {
				this->CalPeaks.push_back({name, p.x, p.dx, p.fwhm, p.e, 0.0, p.dfwhm, 0.0});
			}
			this->CalDegree = this->CalxDegree;
			this->Fit.peaks.clear();
			for (const auto& p : r.points) {
				this->Fit.AddPeak(p.x);
			}
			this->LastDS = {{'P', name, 1.0}};
			this->Display({{'P', name, 1.0}}, false, false, true);
			this->Out("CALX channel " + std::to_string(r.channel) + " : " + r.status + ", " + std::to_string(r.points.size()) + " peaks in the CALF list and the peak library ; GFIT P " + name + ",LO,HI fits one again, CALX SET " + std::to_string(r.channel) + " takes the CALF result");
			if (this->CalPeaks.size() >= static_cast<size_t>(this->CalDegree) + 1) {
				this->CalibrationFit();
			}
		} else if (what == "SET") {
			CalxRow& r = this->CalxFind(cmd, 1);
			if (not this->CalResult) {
				throw std::runtime_error("no CALF result to take, CALX SHOW " + std::to_string(r.channel) + " then CALF");
			}
			const std::string name = this->CalxPlot + "_ch" + std::to_string(r.channel);
			if (std::any_of(this->CalPeaks.begin(), this->CalPeaks.end(), [&](const CalPeak& p) { return p.energy and p.plot != name; })) {
				throw std::runtime_error("the CALF list has peaks of other plots than " + name + ", CALX SHOW " + std::to_string(r.channel) + " starts it again");
			}
			const auto& c = *this->CalResult;
			r.coef = Trim({c[0], c[1], c[2]}, this->CalxDegree);
			if (this->CalxDegree == 1 and c[2] != 0.0) {
				r.coef = {c[0], c[1], c[2]};
			}
			r.err.clear();
			r.manual = true;
			r.dropped = false;
			r.status = "set by hand";
			this->Out("CALX channel " + std::to_string(r.channel) + " : " + Coefs(r.coef) + " (set by hand)");
		} else if (what == "OK" and cmd.args.size() > 1 and cmd.Upper(1) == "ALL") {
			int n = 0;
			for (auto& r : this->Calx) {
				if (not r.coef.empty() and not r.dropped and not r.Good()) {
					r.accepted = true;
					++n;
				}
			}
			this->Out("CALX : " + std::to_string(n) + " more channels accepted for CALX XML (unchecked, poor fits and outliers too : CALX DROP N leaves one out)");
		} else if (what == "DROP" or what == "OK") {
			CalxRow& r = this->CalxFind(cmd, 1);
			if (what == "DROP") {
				r.dropped = true;
				r.status = "dropped";
			} else {
				if (r.coef.empty()) {
					throw std::runtime_error("channel " + std::to_string(r.channel) + " has no calibration to accept (" + r.status + ")");
				}
				r.accepted = true;
				r.dropped = false;
			}
			this->Out("CALX channel " + std::to_string(r.channel) + " : " + (what == "DROP" ? std::string("left as it is in CALX XML") : std::string("accepted for CALX XML")));
		} else if (what == "DRAW") {
			if (this->Calx.empty()) {
				throw std::runtime_error("no CALX yet");
			}
			const std::string q = cmd.args.size() > 1 ? cmd.Upper(1) : std::string("B");
			// CALX DRAW FWHM E : the resolution of each row at E
			std::optional<double> at;
			if (q == "FWHM" and cmd.args.size() > 2) {
				double e = 0.0;
				if (not this->Syms.Number(cmd.args[2], e) or e <= 0.0) {
					throw std::runtime_error("CALX DRAW FWHM E : E in keV");
				}
				at = e;
			}
			if (q != "A" and q != "B" and q != "C" and q != "SIG" and q != "FWHM") {
				throw std::runtime_error("CALX DRAW B (the gain), A, C, SIG (the worst peak off, in sigma) or FWHM (keV, at the first line)");
			}
			RateCurve good, flagged;
			good.label = "ok";
			flagged.label = "flagged (CALX lists why)";
			for (const auto& r : this->Calx) {
				if (r.coef.empty()) {
					continue;
				}
				double value = 0.0;
				if (q == "A") {
					value = r.coef[0];
				} else if (q == "B") {
					value = r.coef[1];
				} else if (q == "C") {
					value = r.coef.size() > 2 ? r.coef[2] : 0.0;
				} else if (q == "SIG") {
					value = r.worst;
				} else if (at) {
					if (r.res.empty()) {
						continue;
					}
					const double f2 = r.res[0] + r.res[1] * *at + (r.res.size() > 2 ? r.res[2] * *at * *at : 0.0);
					if (f2 <= 0.0) {
						continue;
					}
					value = std::sqrt(f2);
				} else {
					if (r.points.empty()) {
						continue;
					}
					const double c = r.coef.size() > 2 ? r.coef[2] : 0.0;
					value = std::fabs(r.coef[1] + 2.0 * c * r.points.front().x) * r.points.front().fwhm;
				}
				RateCurve& to = r.Good() ? good : flagged;
				to.t.push_back(r.channel);
				to.r.push_back(value);
			}
			if (this->Windows.empty()) {
				this->Windows.resize(this->Draw->NumWindows() == 0 ? 1 : this->Draw->NumWindows());
			}
			Window& w = this->Windows[this->ActiveWindow];
			w = Window();
			w.graphs.push_back(good);
			if (not flagged.t.empty()) {
				w.graphs.push_back(flagged);
			}
			w.graphx = "channel";
			w.graphy = q == "A" ? "A (offset)" : q == "B" ? "B (gain)" : q == "C" ? "C" : q == "SIG" ? "worst peak off (sigma)" : at ? "FWHM at " + FormatValue(*at, 6) + " keV (keV)" : "FWHM (keV)";
			w.title = "CALX " + this->CalxPlot + " : " + w.graphy;
			this->ShowWindow(this->ActiveWindow, true);
		} else if (what == "WRITE") {
			if (cmd.args.size() < 2) {
				throw std::runtime_error("CALX WRITE file.txt [REPL]");
			}
			const std::string path = cmd.args[1];
			if (std::filesystem::exists(path) and not (cmd.args.size() > 2 and cmd.Upper(2) == "REPL")) {
				throw std::runtime_error(path + " is there already, CALX WRITE " + path + " REPL writes over it");
			}
			std::ofstream f(path);
			if (not f) {
				throw std::runtime_error("unable to write " + path);
			}
			f << "# CALX " << this->CalxCode << " " << this->CalxPlot << (this->CalxRelative ? " REL" : "") << " DEG " << this->CalxDegree << "\n";
			f << "# channel crate module chan counts found lines A dA B dB C chi2 ndf worst status\n";
			for (const auto& r : this->Calx) {
				const int per = this->CalxSlots * this->CalxChannels;
				f << r.channel << " " << r.channel / per << " " << (r.channel % per) / this->CalxChannels << " " << r.channel % this->CalxChannels << " " << Full(r.counts) << " " << r.found << " " << r.points.size();
				for (size_t k = 0; k < 3; ++k) {
					f << " " << (k < r.coef.size() ? Full(r.coef[k]) : std::string("nan"));
					if (k < 2) {
						f << " " << (k < r.err.size() ? Full(r.err[k]) : std::string("nan"));
					}
				}
				f << " " << Full(r.chi2) << " " << r.ndf << " " << Full(r.worst) << " " << (r.Good() ? "ok" : "no") << " \"" << r.status << "\"\n";
			}
			this->Out("CALX : " + std::to_string(this->Calx.size()) + " channels to " + path);
		} else if (what == "XML") {
			if (cmd.args.size() < 3) {
				throw std::runtime_error("CALX XML config.xml new.xml [SLOTS N] [CHANNELS M] [REPL] : a copy of the config with the calibrations");
			}
			bool replace = false;
			for (size_t ii = 3; ii < cmd.args.size(); ++ii) {
				const std::string up = cmd.Upper(ii);
				double n = 0.0;
				if (up == "REPL") {
					replace = true;
				} else if ((up == "SLOTS" or up == "CHANNELS") and ii + 1 < cmd.args.size() and this->Syms.Number(cmd.args[ii + 1], n) and n >= 1) {
					(up == "SLOTS" ? this->CalxSlots : this->CalxChannels) = static_cast<int>(n);
					++ii;
				} else {
					throw std::runtime_error("CALX XML config.xml new.xml [SLOTS N] [CHANNELS M] [REPL], not " + cmd.args[ii]);
				}
			}
			this->CalxXml(cmd.args[1], cmd.args[2], replace);
		} else {
			this->CalxRun(cmd);
		}
		return true;
	}
} // namespace Viewer
