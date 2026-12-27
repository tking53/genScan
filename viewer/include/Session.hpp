#ifndef __GENVIEWER_SESSION_HPP__
#define __GENVIEWER_SESSION_HPP__

#include <array>
#include <chrono>
#include <cmath>
#include <deque>
#include <functional>
#include <future>
#include <map>
#include <memory>
#include <optional>
#include <string>
#include <utility>
#include <vector>

#include <spdlog/spdlog.h>

#include "TCutG.h"
#include "TFile.h"
#include "TH1.h"
#include "TH2.h"

#include "Buffers.hpp"
#include "PlotSource.hpp"
#include "ViewerCommand.hpp"
#include "ViewerFit.hpp"
#include "Calibration.hpp"
#include "Decay.hpp"

class TPad;

namespace Viewer {

	class Render;

	/// one plot in a window, from file code + name, times the norm factor of the ID list
	struct Layer {
		char code = 'N';
		std::string name;
		double coef = 1.0;
		std::unique_ptr<TH1> hist;
	};

	/// a peak marked with the C or P cursor key
	struct Mark {
		double x;
		double y;
		bool energy;
	};

	/// a peak of the fits kept for CALF : where it was found and, once given, its energy
	struct CalPeak {
		std::string plot;
		double x = 0.0, dx = 0.0, fwhm = 0.0;
		std::optional<double> energy;
		double area = 0.0;
		double dfwhm = 0.0, darea = 0.0;
		/// the fit ended at DXMAX, WLIM or ALIM
		bool atlimit = false;
	};

	/// DGATE : one gate (or plot) with its own DECAY
	struct DgateRow {
		std::string name, plot;
		char code = 'N';
		/// a gate of a 2D plot : its window on the energy axis and its BG windows (scaled by the widths : scale)
		bool gate = false;
		double glo = 0.0, ghi = 0.0, scale = 0.0;
		std::vector<std::pair<double, double>> bg;
		std::vector<DecayBin> bins;
		double counts = 0.0;
		DecayResult result;
		/// ok, empty, fit failed, at a limit, low counts
		std::string status, note;
		bool dropped = false;
	};

	/// IDENT : a line within 3 sigma of a peak (kind : empty for a line, sum, SE of E, DE of E, sum E + E)
	struct IdentCand {
		std::string source, kind;
		double eline = 0.0, deline = 0.0, sigmas = 0.0;
		std::optional<double> intensity;
	};
	struct IdentPeak {
		size_t entry = 0;
		std::string plot;
		double x = 0.0, e = 0.0, de = 0.0, fwhm = 0.0, area = 0.0, darea = 0.0;
		std::vector<IdentCand> cands;
	};
	/// IDENT : a source with lines on the peaks : seen (peak, line keV), missing (keV, %), the EFF check
	struct IdentIsotope {
		std::string source;
		std::vector<std::pair<size_t, double>> matched;
		std::vector<std::pair<double, double>> missing;
		double matchedI = 0.0, missingI = 0.0, score = 0.0;
		int inrange = 0, ndf = 0;
		bool weighed = true;
		std::optional<double> chi2;
		std::string note;
	};

	/// PEAKS : a CALF peak, its efficiency and the gamma rays it stands for
	struct PeaksRow {
		size_t entry = 0;
		std::string plot;
		double x = 0.0, e = 0.0, de = 0.0, area = 0.0, darea = 0.0;
		/// the efficiency, N = area / eff (per s with LIVE), relative errors
		double eff = 0.0, deff = 0.0, n = 0.0, dn = 0.0;
		/// with REF : SCALE N / N_ref and its relative error
		std::optional<double> rel, drel;
		bool given = false, extrapolated = false, atlimit = false, skipped = false;
	};

	/// EFF : one source measurement, its activity at the measurement (Bq) with the decay correction applied
	struct EffSource {
		std::string name, plot;
		bool hasact = false;
		double activity = 0.0, dact = 0.0;
		double live = 0.0;
		std::string decay;
	};
	/// EFF : a peak of a source line, its efficiency (area / (intensity activity live))
	struct EffPoint {
		size_t source = 0;
		std::string plot;
		double e = 0.0, area = 0.0, darea = 0.0, intensity = 0.0, dintensity = 0.0;
		double eff = 0.0, deff = 0.0;
	};
	/// ln eff = sum a_i ln(E / 1000 keV)^i, + ln of the scale of each source after the first (REL)
	struct EffFit {
		std::vector<double> coef;
		std::vector<std::vector<double>> cov;
		int degree = 3;
		bool relative = false;
		/// the column of each source (REL), -1 for the first, which sets the scale
		std::map<size_t, int> column;
		double chi2 = 0.0;
		int ndf = 0;
		double emin = 0.0, emax = 0.0;
	};
	/// DRIFT : one time slice, the peak (and the second peak) fitted in it, the correction x -> factor x + offset
	struct DriftSlice {
		int blo = 0, bhi = 0;
		double tlo = 0.0, thi = 0.0, counts = 0.0;
		bool fitted = false;
		double x = 0.0, dx = 0.0, fwhm = 0.0, area = 0.0;
		double x2 = 0.0, dx2 = 0.0;
		double factor = 1.0, dfactor = 0.0, offset = 0.0;
		/// ok, low counts, fit failed, jump, dropped
		std::string status;
		bool dropped = false, accepted = false;
		bool Good() const { return this->fitted and not this->dropped and (this->status == "ok" or this->accepted); }
	};

	/// MFIT : one library peak fitted in one plot
	struct MfitPeak {
		size_t lib = 0;
		double x = 0.0, dx = 0.0, w = 0.0, dw = 0.0, area = 0.0, darea = 0.0;
		std::optional<double> e;
		/// WOOD ON : the step under the peak in % of its height
		std::optional<double> step, dstep;
		bool pinned = false;
	};
	/// MFIT : the fit of one plot ; ok, empty, fit failed, pinned, poor fit, not 1D, dropped
	struct MfitRow {
		char code = 'N';
		std::string name;
		double counts = 0.0, shift = 0.0, chi2 = 0.0;
		int ndf = 0;
		std::vector<MfitPeak> peaks;
		std::string status;
		bool dropped = false;
		bool Good() const { return not this->dropped and this->status == "ok"; }
	};

	/// CALW : damm's W(x) = A + B sqrt(x) + C x in x units, and FWHM(E)^2 = a + b E + c E^2 in keV
	struct CalwFit {
		std::vector<double> fw, kev;
		std::vector<std::vector<double>> kevcov;
		int degree = 3;
		double emin = 0.0, emax = 0.0;
		/// the points : E, FWHM keV and its error
		std::vector<double> e, f, df;
	};

	/// CALX : a peak of one channel, the line it is, where it was fitted and how far off the calibration
	struct CalxPoint {
		double e = 0.0, x = 0.0, dx = 0.0, fwhm = 0.0, sigma = 0.0, dfwhm = 0.0;
	};

	/// CALX : the calibration of one channel (one y row of the 2D plot)
	struct CalxRow {
		int channel = 0;
		int ybin = 0;
		double counts = 0.0;
		int found = 0, matched = 0;
		std::vector<double> coef, err;
		double chi2 = 0.0;
		int ndf = 0;
		double worst = 0.0;
		std::vector<CalxPoint> points;
		/// FWHM(E)^2 = res[0] + res[1] E (+ res[2] E^2) in keV, empty when it could not be fitted
		std::vector<double> res;
		/// ok, low counts, no match, too few fits, poor fit, outlier, set by hand, dropped
		std::string status;
		bool dropped = false, accepted = false, manual = false;
		/// written by CALX XML : a calibration that was ok, or accepted (CALX OK), or set by hand (CALX SET)
		bool Good() const { return not this->dropped and not this->coef.empty() and (this->status == "ok" or this->accepted or this->manual); }
	};

	/// one window of the FIG layout and what is shown in it
	/// LA7 LA8 LA9 placed in a window (7 8 9 keys, LAP) : the lines with their upper left corner at x, y (data coordinates) ;
	/// one not locked follows LA7-9 as they change, a locked one (key 0, LAP 0) keeps its text
	struct Note {
		int block = 7;
		double x = 0.0, y = 0.0;
		std::vector<std::string> lines;
		int color = 1;
		bool locked = false;
	};

	/// a pointer line of the = - ; keys (LAV) : the last one takes new points until it is locked
	struct Pointer {
		std::vector<std::pair<double, double>> points;
		int color = 1;
		bool locked = false;
	};

	/// a set of an XY file (XYF) : XYDATA ID [XLEN YLEN] and its X Y lines
	struct XYSet {
		double xlen = 0.0, ylen = 0.0;
		std::vector<double> x, y;
	};

	/// an XY set drawn over a window (XYD, XYP with markers), with the colour of XYC at the time
	struct XYShown {
		int id = 0;
		bool points = false;
		int color = 1;
		XYSet data;
	};

	/// RATE : the counts per second coming into a region of a live plot, sampled in the background
	struct RateMonitor {
		int id = 0;
		char code = 'N';
		std::string name;
		/// the region in axis values, the whole plot (no overflows) when whole
		bool twod = false;
		bool whole = false;
		double xlo = 0.0, xhi = 0.0, ylo = 0.0, yhi = 0.0;
		/// MIN : a warning when the rate stays below it for two samples
		std::optional<double> min;
		bool started = false;
		double firstsum = 0.0, lastsum = 0.0;
		std::chrono::steady_clock::time_point firstt, lastt;
		std::chrono::system_clock::time_point since;
		/// the last rate, the lowest and highest, the samples with a rate
		double now = 0.0, lo = 0.0, hi = 0.0;
		int samples = 0;
		/// samples in a row below MIN, warned and not yet back
		int low = 0;
		bool warning = false;
		int warnings = 0;
		/// the scan ended (or the plot went away), no more samples
		bool stopped = false;
		/// bytes read for each sample
		size_t bytes = 0;
		/// the rates, time of day (s since 1970) and counts / s, the last 1000
		std::deque<std::pair<double, double>> history;
	};

	/// DRATE : the rate history of a monitor as drawn in a window
	struct RateCurve {
		int id = 0;
		std::string label;
		std::vector<double> t, r;
		/// graphs : the errors of r (error bars), and a curve drawn as a line without markers
		std::vector<double> dr;
		bool line = false;
	};

	struct Window {
		std::vector<Layer> layers;
		/// shown above the plot, file code, ID and name
		std::string title;
		bool is2d = false;
		/// shown with DS/DSX, the cursor keys are the fit keys
		bool fitdisplay = false;
		/// shown with DF/DC, the fit curves are drawn
		bool showfit = false;
		int showpeak = 0;
		/// the part of the plot shown
		double xlo = 0, xhi = 0, ylo = 0, yhi = 0;
		bool hasview = false;
		/// region markers
		std::optional<double> explo, exphi, sumlo, sumhi;
		/// XLAB YLAB ZLAB TLAB : the axis titles and the title of this window instead of the histogram's,
		/// kept through redraws, dropped when the window shows another plot
		std::optional<std::string> xlab, ylab, zlab, tlab;
		/// LEGL N TEXT : the legend entry N (from 1) instead of the plot name, dropped with the labels
		std::map<int, std::string> leglabels;
		/// LEGM : the legend moved right / up by these fractions of the window, kept for the next plots
		double legdx = 0.0, legdy = 0.0;
		/// KRUD N : a 1D window shows its plots with N bins summed into one (RebinX), 1 the bins as they are ;
		/// a 2D window : XKRUD, YKRUD and KRUD2 set krud (x) and krudy (y)
		int krud = 1;
		int krudy = 1;
		/// labels, pointer lines and XY lines over the plot, kept through redraws, dropped when the window shows another plot
		std::vector<Note> notes;
		std::vector<Pointer> pointers;
		std::vector<XYShown> xy;
		/// AXON / AXOF : the axes drawn, kept for the next plots of the window
		bool axes = true;
		/// DRATE : the monitors drawn in the window instead of plots, with their histories
		std::vector<int> rates;
		std::vector<RateCurve> ratecurves;
		/// CALX DRAW : points (t is the channel) with the titles of the axes
		std::vector<RateCurve> graphs;
		std::string graphx, graphy;
		bool graphlogx = false, graphlogy = false;
		/// DECAY DRAW : curves drawn over the 1D plot (t is x, r the counts per bin)
		std::vector<RateCurve> overlays;
		/// plots, rate histories or CALX graphs to draw
		bool Shown() const { return not this->layers.empty() or not this->rates.empty() or not this->graphs.empty(); }
		/// the cursor y when , and . set the expand limits, their lines reach up to it
		std::optional<double> explotop, exphitop;
		/// the cursor y when the sum region limits were set (A key), and when the fit region limits were set
		double sumylo = 0, sumyhi = 0;
		std::optional<double> expylo, expyhi;
		bool markers = true;
		std::vector<Mark> marks;
		std::vector<double> found;
		/// the 2D cursor list being built (damm's active X,Y-list) and the banana it was opened from
		std::vector<std::pair<double, double>> active;
		int activeid = 0;
		bool showbananas = false;
		std::chrono::steady_clock::time_point updated;
		std::string message;
	};

	/// settings that apply to the next displays, as in damm they are global
	struct DisplaySettings {
		bool log = false;
		/// CTIT : the axis titles drawn at the middle of their axis, x y z
		bool centerx = false, centery = false, centerz = false;
		/// TOFS : the axis title offsets (ROOT's factors, 1 the usual distance), unset : the histogram's own
		std::optional<double> xoffset, yoffset, zoffset;
		bool stacked = false;
		/// LEG : the legend of the 1D windows in this corner (TL TR BL BR), none when unset
		std::optional<std::string> legend;
		double cal[3] = {0.0, 1.0, 0.0};
		bool hascal = false;
		std::vector<int> colors = {1, 2, 3, 4, 5, 6, 7};
		double gwid = 5.0;
		std::optional<std::pair<double, double>> dl;
		std::optional<double> dmmlo, dmmhi;
		std::optional<std::pair<double, double>> dnor;
		std::optional<std::pair<double, double>> suml;
		bool find = false;
		double findbias = 5.0;
		double findfwhm = 5.0;
		bool peaklog = false;
		int zlev = 10;
		/// ZINT : the colour palette of the 2D plots, ROOT's number (57 Bird, 52 grey), and reversed
		int palette = 57;
		bool invert = false;
		bool zlog = true;
		bool zscale = true;
		/// ZCON / ZCOL : the 2D plots as contour lines (ROOT's cont1z, cont1 with ZSOF) or colour boxes (colz)
		bool contour = false;
		std::optional<std::pair<double, double>> xc, yc;
		std::optional<double> zmmlo, zmmhi;
		/// ZC on a 2D window : the colour axis limits as drawn (SetMinimum / SetMaximum), summed bins and all ;
		/// ZMM and ZC each clear the other
		std::optional<double> zclo, zchi;
	};

	/// a banana : a TCutG on a 2D plot, with the plot and the projection angle it was made for
	struct Banana {
		int id = 0;
		std::string hist;
		double degr = 0.0;
		std::vector<std::pair<double, double>> points;
		/// a closed TCutG of the points
		std::unique_ptr<TCutG> MakeCut() const;
	};

	/// a plot asked for and the window it goes into, the live plots come in the background
	struct PendingFetch {
		size_t window;
		std::future<std::vector<std::unique_ptr<TH1>>> result;
		bool keepview;
	};

	/// the state of a live source after its scan closed the connection
	struct ScanEnd {
		char code;
		std::shared_ptr<LiveSource> live;
		std::chrono::steady_clock::time_point since;
		long long lastsize = -1;
		std::chrono::steady_clock::time_point sizesince;
		bool told = false;
	};

	/// the cursor readout shown in the status line
	struct CursorInfo {
		bool valid = false;
		size_t window = 0;
		double x = 0, y = 0, counts = 0;
	};

	/// everything GenViewer knows, the commands and the cursor keys
	/// what Tab gives : the line up to the word, the words it could be, and whether one match ends the word
	struct Completion {
		std::string head;
		std::vector<std::string> options;
		bool complete = false;
	};

	class Session {
	public:
		using Output = std::function<void(const std::string&)>;
		/// out gets every line of text, batch says ROOT runs without windows and nothing waits for a key
		Session(Output out, bool batch);
		~Session();

		/// a command line, LOOP bodies are gathered until ENDL
		void Execute(const std::string& line);
		/// reads and runs a command file
		void RunFile(const std::string& path);
		/// background work : live plots that came in, LIVE refresh, the switch to the output file at the end of a scan
		void Poll();
		/// a key or a mouse event on the canvas (EEventType, px, py as in TCanvas::HandleInput), true if it was used
		bool CanvasEvent(int event, int px, int py);
		bool WantsQuit() const { return this->Quit; }
		/// the errors so far, the exit code of batch mode
		int ErrorCount() const { return this->Errors; }
		/// a command or key that waits for one more line (the banana ID of S and G), shown in the console
		bool Prompting() const { return static_cast<bool>(this->PromptAction); }
		const std::string& PromptText() const { return this->PromptLabel; }
		/// plot names that start with prefix in the IN source, for tab completion
		/// tab completion of the last word of a command line : the command names for the first word, file paths
		/// after IN QF RF SF OU BAN CMD PRINT, else the plot names of the file code in the line (N without one)
		Completion CompleteLine(const std::string& line);
		std::string StatusLine();
		const CursorInfo& GetCursor() const { return this->Cursor; }
		bool CursorMode() const { return this->CursorOn; }
		/// waits for every live plot asked for, batch mode and tests
		void Flush();

		/// the parts the tests look at
		Buffers& GetBuffers() { return this->Buf; }
		FitSetup& GetFit() { return this->Fit; }
		std::map<int, Banana>& GetBananas() { return this->Bananas; }
		std::vector<Window>& GetWindows() { return this->Windows; }
		const std::vector<RateMonitor>& GetRates() const { return this->Rates; }
		const std::vector<CalPeak>& GetCalPeaks() const { return this->CalPeaks; }
		/// the last CALF fit, A B C of E = A + B x + C x^2
		const std::optional<std::array<double, 3>>& GetCalResult() const { return this->CalResult; }
		const std::vector<CalxRow>& GetCalx() const { return this->Calx; }
		const std::optional<EffFit>& GetEff() const { return this->EffResult; }
		const std::vector<EffSource>& GetEffSources() const { return this->EffSources; }
		const std::vector<EffPoint>& GetEffPoints() const { return this->EffPoints; }
		const std::vector<PeaksRow>& GetPeaks() const { return this->PeaksTable; }
		const std::vector<IdentPeak>& GetIdentPeaks() const { return this->IdentPeaks; }
		const std::vector<IdentIsotope>& GetIdentIsotopes() const { return this->IdentIsotopes; }
		const std::optional<CalwFit>& GetCalw() const { return this->CalwResult; }
		const std::vector<DriftSlice>& GetDrift() const { return this->Drift; }
		const std::vector<MfitRow>& GetMfit() const { return this->Mfit; }
		const std::optional<DecayResult>& GetDecay() const { return this->DecayLast; }
		const std::vector<DgateRow>& GetDgate() const { return this->Dgate; }
		const std::optional<std::pair<double, double>>& GetDgateMean() const { return this->DgateMean; }
		const std::optional<DecayJointResult>& GetDgateJoint() const { return this->DgateJointResult; }
		DisplaySettings& GetSettings() { return this->Settings; }
		Render* GetRender() { return this->Draw.get(); }
		std::shared_ptr<PlotSource> GetSource(char code);
		/// the window of a 2D cursor event in tests, the event goes to window ii at x,y
		bool CursorKey(size_t ii, char key, double x, double y);

		/// a plot and its stable ID ; moved : its hash was taken by a name sorting before it, it has the next free number
		struct PlotId {
			int id;
			std::string name;
			bool moved;
		};
		/// the plots of file code in name order with their IDs
		std::vector<PlotId> IdsOf(char code);
		/// the ID of one plot, -1 when file code has no such plot
		int IdOf(char code, const std::string& name);

	private:
		struct Ref {
			char code;
			std::string name;
			double coef;
		};

		void Out(const std::string& text);
		void Error(const std::string& text);
		/// to genviewer.log whatever LON says
		void ToLog(const std::string& text);
		void RunQueue();
		void ExecuteOne(const std::string& line);
		bool MiscCommand(const CommandLine& cmd);
		void Dispatch(const CommandLine& cmd);
		void Prompt(const std::string& label, std::function<void(const std::string&)> action);

		// files and sources, CommandsFiles.cpp
		bool FileCommand(const CommandLine& cmd);
		/// what is file.root or host:port, rollover also reads file_1.root, file_2.root ... (IN file.root ROLL)
		void Open(char code, const std::string& what, bool rollover);
		void OpenOutput(const std::string& path);
		void Directory(char code, bool detail, bool sums, bool log, const std::vector<std::string>& patterns);
		/// a plot name of file code as typed, or the one plot whose name differs only in case
		std::string MatchName(char code, const std::string& name);
		std::vector<Ref> ResolveIDs(const CommandLine& cmd, size_t start, char code = 'N', bool allowcoef = true);
		std::unique_ptr<TH1> Fetch(char code, const std::string& name);
		std::unique_ptr<TH1> FetchRef(const Ref& ref);
		std::string Describe(const Ref& ref);
		void WriteOutput(const TH1& his, const std::string& name);
		void CheckScanEnd();
		void Refresh(bool all);

		// display, CommandsDisplay.cpp
		bool DisplayCommand(const CommandLine& cmd);
		void Display(const std::vector<Ref>& refs, bool is2d, bool expand, bool fitdisplay);
		void ShowWindow(size_t ii, bool keepview);
		void SetView(Window& w, bool keepview);
		void FindPeaks(Window& w);
		void SumRegion(Window& w, double lo, double hi, bool cursorbgd, double ylo, double yhi);
		std::vector<std::string> NamesOf(char code);
		double Energy(double x) const;

		// labels, pointer lines, XY lines and axes, CommandsLabels.cpp
		bool LabelCommand(const CommandLine& cmd);
		/// the cursor keys 7 8 9 0 = - ; of every kind of window, false for other keys
		bool KeyLabel(Window& w, char key, double x, double y);
		/// the placed labels of block (7 8 9) not locked take its lines again, the windows are redrawn
		void UpdateNotes(int block);
		void ReadXY(const std::string& path);

		// SNAP (file code T), RATE and DRATE, CommandsLive.cpp
		bool LiveCommand(const CommandLine& cmd);
		/// starts a sample of the rate monitors when one is due, takes in one that came ; sync : read now in this thread
		void PollRates(bool sync);
		/// the windows that draw rate histories get them again and are redrawn
		void UpdateRateWindows();
		/// a live source that still runs, or a snapshot of one
		bool Running(const std::shared_ptr<PlotSource>& src) const;

		// CALF MATCH and CALX, CommandsCalib.cpp
		bool CalibCommand(const CommandLine& cmd);
		/// the calibration sources, read once
		const std::map<std::string, std::vector<GammaLine>>& GammaTable();
		/// the energies, source names and options of CALF MATCH and CALX from argument start
		struct CalArgs {
			std::vector<GammaLine> lines;
			MatchOptions match;
			std::optional<int> degree;
			std::optional<double> min, fwhm;
			std::optional<std::pair<double, double>> xrange, rows;
			bool sum = false, rel = false, scale = false, free = false;
			std::optional<int> slots, channels;
			std::vector<std::string> names;
		};
		CalArgs ParseCalArgs(const CommandLine& cmd, size_t start);
		void CalfMatch(const CommandLine& cmd);
		void CalxRun(const CommandLine& cmd);
		void CalxTable();
		void CalxXml(const std::string& in, const std::string& out, bool replace);
		CalxRow& CalxFind(const CommandLine& cmd, size_t ii);
		/// CALW and EFF (CommandsEff.cpp)
		bool EffCommand(const CommandLine& cmd);
		void CalwCommand(const CommandLine& cmd);
		void CalwFitNow();
		void EffAdd(const CommandLine& cmd);
		void EffFitNow(bool quiet);
		void EffDraw();
		/// PEAKS (CommandsPeaks.cpp)
		void PeaksCommand(const CommandLine& cmd);
		void PeaksWrite(const CommandLine& cmd);
		/// IDENT (CommandsIdent.cpp)
		void IdentCommand(const CommandLine& cmd);
		void IdentRun(const CommandLine& cmd);
		void IdentDraw();
		void IdentGet(const CommandLine& cmd);
		/// DRIFT (CommandsDrift.cpp)
		void DriftCommand(const CommandLine& cmd);
		void DriftRun(const CommandLine& cmd);
		void DriftTable();
		DriftSlice& DriftFind(const CommandLine& cmd);
		std::unique_ptr<TH1D> DriftProjection(const DriftSlice& s, const std::string& name);
		void DriftFix();
		/// MFIT (CommandsMfit.cpp)
		void MfitCommand(const CommandLine& cmd);
		void MfitRun(const CommandLine& cmd);
		void MfitTable();
		/// DECAY (CommandsDecay.cpp)
		void DecayCommand(const CommandLine& cmd);
		void DecayReport();
		/// the DECAY options (MODEL T FIX LIM BKG MINOS CHI2 UNIT) from argument from on
		void DecayOptions(const CommandLine& cmd, size_t from, DecaySpec& spec, std::string& unit);
		/// FCSV (CommandsFcsv.cpp) : the rows of a fit, kept for FCSV ADD and written when FCSV ON
		void FcsvCommand(const CommandLine& cmd);
		void FcsvRecord(const FitResult& r, char code, const std::string& plot, FitMethod method);
		void FcsvWrite(const std::string& path);
		/// DGATE (CommandsDgate.cpp)
		void DgateCommand(const CommandLine& cmd);
		void DgateRun(const CommandLine& cmd);
		void DgateSummary();
		void DgateReport();
		/// SNIP (CommandsSnip.cpp)
		void SnipCommand(const CommandLine& cmd);

		// CALF, SAVE and VIEW, CommandsSave.cpp
		bool SaveCommand(const CommandLine& cmd);
		/// the peaks of a fit go to the CALF list, a peak fitted again replaces its entry
		void AddCalPeaks(const FitResult& r);
		/// fits E = A + B x (+ C x^2) to the CALF peaks with energies and reports it, CAL and ECAL are not changed
		void CalibrationFit();
		/// the commands that rebuild the screen, warnings : what they can not
		std::string SaveText(std::vector<std::string>& warnings);
		/// the part of window ii shown, with a zoom made in the canvas
		void ShownRange(size_t ii, double& xlo, double& xhi, double& ylo, double& yhi);

		// HADD HDIV : whole 1D and 2D plots into the OU file, CommandsHis.cpp
		bool HisCommand(const CommandLine& cmd);

		// buffers, gates and projections, CommandsBuffers.cpp
		bool BufferCommand(const CommandLine& cmd);
		void OutputBuffer(int which, const std::string& name);
		std::unique_ptr<TH1D> Input1D(const Ref& ref);
		std::unique_ptr<TH1D> Gate(const Ref& ref, bool onx, double lo, double hi);
		std::unique_ptr<TH1D> Project(const Ref& ref, int bid, double degr, double& total);
		void SyncMemory();

		// bananas, CommandsBanana.cpp
		bool BananaCommand(const CommandLine& cmd);
		void OpenBananaFile(const std::string& prefix);
		void SaveBanana(const Banana& b);
		bool LoadBanana(int id);
		void DeleteBananaFile(int id);
		std::string BananaPath(int id) const;
		int NearestBanana(const Window& w, double x, double y);
		double Totalize(const Window& w, int id);
		void BananaProjections(const Window& w, int id);
		void StoreActive(Window& w, int id);

		// fitting, CommandsFit.cpp
		bool FitCommand(const CommandLine& cmd);
		void RunFit(const CommandLine& cmd, FitMethod method);
		void ShowFit(int peak, std::optional<std::pair<double, double>> range);

		// cursor keys, Cursor.cpp
		bool Key1D(Window& w, size_t ii, char key, double x, double y);
		bool Key2D(Window& w, size_t ii, char key, double x, double y);
		bool KeyFit(Window& w, size_t ii, char key, double x, double y);
		void Readout(Window& w, double x, double y, bool log);
		void PanTo(Window& w, double x, bool left);
		std::pair<double, double> CursorXY(int px, int py, size_t& window, bool& ok);

		Output Print;
		bool Batch;
		bool Quit;
		int Errors;
		std::map<char, std::shared_ptr<PlotSource>> Sources;
		std::shared_ptr<MemorySource> Memory;
		std::shared_ptr<MemorySource> Projections;
		std::unique_ptr<TFile> OutputFile;
		std::string OutputPath;
		std::vector<Window> Windows;
		size_t ActiveWindow;
		int Fig;
		DisplaySettings Settings;
		std::unique_ptr<Render> Draw;
		std::vector<PendingFetch> Pending;
		std::vector<ScanEnd> Ending;
		double LiveSeconds;
		std::chrono::steady_clock::time_point LastLive;
		Symbols Syms;
		/// the lines waiting to run, LOOP bodies and CMD files go here, WAIT and WO stop it for a while
		std::deque<std::string> Queue;
		std::chrono::steady_clock::time_point WaitUntil;
		bool WaitingForReturn;
		/// RunQueue is running, the queue is not started again from inside it
		bool InQueue;
		/// LOOP gathering
		int LoopDepth;
		int LoopCount;
		std::vector<std::string> LoopBody;
		/// the log file genviewer.log (damm.log), LON logs everything, some commands always log
		std::shared_ptr<spdlog::logger> Log;
		bool LogOn;
		double FitYLo, FitYHi;
		std::chrono::steady_clock::time_point LastPing;
		std::function<void(const std::string&)> PromptAction;
		std::string PromptLabel;
		/// the D, DD and DS lists, used again when the command has no list
		std::vector<Ref> Last1D, Last2D, LastDS;
		Buffers Buf;
		int NextID;
		int IDStep;
		std::map<int, Banana> Bananas;
		std::string BananaPrefix;
		FitSetup Fit;
		CursorInfo Cursor;
		bool CursorOn;
		/// the two key commands UP, UX, UW, UL, UH, UO, UB
		bool PendingU;
		int LastPx, LastPy;
		/// LA7 LA8 LA9 : the lines of the three label blocks, LAC their colour for the next placed
		std::array<std::vector<std::string>, 3> LabelBlocks;
		int LabelColor;
		/// XYF : the sets of the XY file, XYC the colour of the next XYD, the IDs XYD drew last
		std::map<int, XYSet> XYSets;
		std::string XYPath;
		int XYColor;
		std::vector<int> XYLast;
		/// GSX GSY : XI1 XI2 XF1 XF2 of the gain shifts of SHIF and SHAD, unset : none on that axis
		std::optional<std::array<double, 4>> GainX, GainY;
		/// the command that opened each source (IN file ROLL, QF host:port ...), for SAVE
		std::map<char, std::string> Opened;
		/// CALF : the fitted peaks, the degree of the calibration (1 linear, 2 quadratic) and its last result
		std::vector<CalPeak> CalPeaks;
		int CalDegree;
		/// CALF SCALE : the offset fixed at 0 (E = B x), CALF FREE : fitted again
		bool CalScale;
		std::optional<std::array<double, 3>> CalResult;
		/// CALX : the channels, the plot and file code they came from, a fit on calibrated energies (REL), the
		/// degree and lines used, the slots and channels of the scan's channel map (GenScanor --max_slots --max_channels)
		std::vector<CalxRow> Calx;
		std::string CalxPlot;
		char CalxCode;
		bool CalxRelative;
		bool CalxScale;
		std::vector<EffSource> EffSources;
		std::vector<EffPoint> EffPoints;
		int EffDegree;
		bool EffRelative;
		std::optional<EffFit> EffResult;
		std::vector<PeaksRow> PeaksTable;
		std::string PeaksText;
		double PeaksLive;
		bool PeaksRelative;
		std::vector<IdentPeak> IdentPeaks;
		std::vector<IdentIsotope> IdentIsotopes;
		std::vector<std::string> IdentLibs;
		std::string IdentText;
		int CalwDegree;
		std::optional<CalwFit> CalwResult;
		std::vector<DriftSlice> Drift;
		std::string DriftPlot;
		char DriftCode;
		/// the time on the x axis (X), else on y (the MTAS plots)
		bool DriftTimeX;
		bool DriftTwo;
		double DriftRef, DriftRef2;
		/// the fit windows of the peaks, in x units of the energy axis
		double DriftLo, DriftHi, DriftLo2, DriftHi2;
		std::vector<MfitRow> Mfit;
		double MfitLo, MfitHi;
		FitMethod MfitMethod;
		bool MfitTrack;
		/// the library peaks MFIT fitted, the order of its columns
		std::vector<size_t> MfitLib;
		std::optional<DecayResult> DecayLast;
		char DecayCode;
		std::string DecayPlot, DecayUnit;
		/// FCSV : the file, on, the rows written to it, the rows of the last fit
		std::string FcsvPath;
		bool FcsvOn;
		int FcsvRows;
		std::vector<std::string> FcsvLast;
		std::vector<DgateRow> Dgate;
		DecaySpec DgateSpec;
		double DgateLo, DgateHi, DgateChi2;
		int DgateNdf;
		std::string DgateUnit;
		bool DgateJointOn;
		std::vector<std::string> DgateWarnings;
		std::optional<std::pair<double, double>> DgateMean;
		std::optional<DecayJointResult> DgateJointResult;
		/// the plot of the last SNIP, for SNIP DRAW
		std::optional<Ref> SnipPlot;
		int CalxDegree;
		std::vector<GammaLine> CalxLines;
		int CalxSlots, CalxChannels;
		/// the gamma lines of the calibration sources and the files they came from
		std::map<std::string, std::vector<GammaLine>> Gammas;
		std::vector<std::string> GammaFiles;
		bool GammaLoaded;
		/// SNAP : the copies behind file code T
		std::shared_ptr<SnapshotSource> Snapshot;
		/// RATE : the monitors, the next ID, the sampling period, the last sample and the one being read
		struct RateSums {
			std::vector<std::pair<int, std::optional<double>>> sums;
			std::vector<std::pair<int, size_t>> bytes;
			std::chrono::steady_clock::time_point at;
			std::chrono::system_clock::time_point wall;
		};
		std::vector<RateMonitor> Rates;
		int NextRate;
		double RateSeconds;
		std::chrono::steady_clock::time_point LastRate;
		std::future<RateSums> RateFetch;
		bool RateReading;
		void TakeRates(RateSums sums);
	};
} // namespace Viewer

#endif
