#ifndef __GENVIEWER_CALIBRATION_HPP__
#define __GENVIEWER_CALIBRATION_HPP__

#include <map>
#include <optional>
#include <string>
#include <vector>

namespace Viewer {
	/// a peak position with its error and the energy it is
	struct CalPoint {
		double x = 0.0, dx = 0.0, e = 0.0;
	};

	/// E = coef[0] + coef[1] x (+ coef[2] x^2), weighted by the position errors through the slope
	struct CalSolution {
		bool ok = false;
		std::string error;
		std::vector<double> coef, err;
		double chi2 = 0.0;
		int ndf = 0;
		/// each point : the energy of the fit, off in keV and in sigma
		std::vector<double> fit, off, sigma;
	};
	/// scale : the offset fixed at 0 (MTAS's scaling calibration), E = B x (+ C x^2), one point is enough for a line
	CalSolution SolveCalibration(const std::vector<CalPoint>& points, int degree, bool scale = false);

	/// a gamma line of a calibration source ; sum : a true coincidence sum peak, used only when asked
	struct GammaLine {
		std::string source;
		double e = 0.0, de = 0.0;
		std::optional<double> intensity, dintensity;
		/// the half-life of the source in seconds (a HALFLIFE line), for the decay correction of EFF
		std::optional<double> halflife;
		bool sum = false;
		std::string file;
	};

	/// the lines of every source : the installed file, then GENVIEWER_SOURCES (or ~/.genviewer_sources) ; a source of
	/// a later file replaces the one of the same name ; files : those read, problems : lines that could not be read
	std::map<std::string, std::vector<GammaLine>> LoadSources(std::vector<std::string>& files, std::vector<std::string>& problems);
	/// IDENT : gamma_sources.txt, background_lines.txt, the user's file, then the files of IDENT LIB, in that order
	std::map<std::string, std::vector<GammaLine>> LoadIdentLines(const std::vector<std::string>& extra, std::vector<std::string>& files, std::vector<std::string>& problems);
	/// IDENT GET : the decays of one parent level (0 : the ground state) from the IAEA LiveChart, the gamma rays kept
	/// and how many X-rays and weaker lines were left out
	struct FetchedSource {
		std::string name, evaluation;
		double level = 0.0;
		std::optional<std::pair<double, std::string>> halflife;
		std::vector<GammaLine> lines;
		int xrays = 0, weak = 0;
	};
	/// the file of IDENT GET : GENVIEWER_IDENT_LINES, else ~/.genviewer_ident_lines
	std::string IdentLinesPath();
	/// 132SN, SN132, 132Sn : api 132sn (the LiveChart's name), name SN132 ; false for anything else
	bool NuclideNames(const std::string& in, std::string& api, std::string& name);
	/// the CSV of the LiveChart (fields=decay_rads, rad_types=g) : the ground state as name, the isomers as nameM (M1, M2 ...)
	std::vector<FetchedSource> ParseLiveChart(const std::string& csv, const std::string& name, double minimum, std::string& error);
	/// the lines of a source in the format of gamma_sources.txt, with a comment line naming where they come from
	std::string LineBlock(const FetchedSource& s, const std::string& stamp);
	/// the blocks of these sources replaced (or added) in the file, the rest kept
	bool UpdateLineFile(const std::string& path, const std::vector<FetchedSource>& blocks, const std::string& stamp, std::string& error);
	/// a file of the installed data (share/genviewer), or of the source tree when GenViewer runs from its build
	std::string InstalledDataPath(const std::string& name);
	/// the installed gamma_sources.txt, or the one of the source tree when GenViewer runs from its build
	std::string InstalledSourcesPath();
	/// reads one file into table, replacing the sources it has
	bool ReadSources(const std::string& path, std::map<std::string, std::vector<GammaLine>>& table, std::vector<std::string>& problems);

	/// a peak found or fitted, for MATCH
	struct MatchPeak {
		double x = 0.0, fwhm = 0.0;
		/// the counts in the peak : with one line (SCALE) the biggest peak in GAIN wins
		double area = 0.0;
	};
	struct MatchOptions {
		std::optional<double> gainlo, gainhi;
		/// the energy at x = 0 allowed, OFFSET LO,HI
		std::optional<double> offlo, offhi;
		/// the window in energy, unset : the larger of the peak's FWHM and 1% of the energy
		std::optional<double> tol;
		/// the offset is 0 : each peak against each line sets the gain, one line is enough
		bool scale = false;
	};
	struct MatchResult {
		bool ok = false;
		std::string error;
		/// for each peak the line it is (index into the lines), -1 none
		std::vector<int> line;
		double gain = 0.0, offset = 0.0;
		int matched = 0;
		/// the residual of the matched lines in units of their windows
		double rms = 0.0;
		/// another assignment matched as many lines almost as well
		bool ambiguous = false;
		std::string alternative;
	};
	/// which peaks are which lines : every pair of peaks against every pair of lines sets a gain and an offset, the one
	/// that puts the most lines on peaks (then the smallest residual, then the strongest lines) wins
	MatchResult MatchLines(const std::vector<MatchPeak>& peaks, const std::vector<GammaLine>& lines, const MatchOptions& opt);

	/// a weighted linear least-squares fit : y = sum coef_j rows_j, with the covariance of the coefficients
	struct LinearSolution {
		bool ok = false;
		std::string error;
		std::vector<double> coef, fit;
		std::vector<std::vector<double>> cov;
		double chi2 = 0.0;
		int ndf = 0;
	};
	LinearSolution LinearFit(const std::vector<std::vector<double>>& rows, const std::vector<double>& y, const std::vector<double>& sigma);
	/// g' C g : the variance of a sum g_j coef_j
	double Variance(const std::vector<std::vector<double>>& cov, const std::vector<double>& g);
	/// YYYY-MM-DD or YYYY-MM-DDTHH:MM[:SS] as seconds (UTC, only differences matter), false when it is neither
	bool ParseDate(const std::string& text, double& seconds);
	/// the days of a year in half-lives (y)
	constexpr double DaysPerYear = 365.2422;

	/// the polynomial outer(inner(x)), coefficients from the constant term
	std::vector<double> ComposePoly(const std::vector<double>& outer, const std::vector<double>& inner);
} // namespace Viewer

#endif
