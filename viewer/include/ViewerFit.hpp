#ifndef __GENVIEWER_VIEWERFIT_HPP__
#define __GENVIEWER_VIEWERFIT_HPP__

#include <cmath>
#include <optional>
#include <string>
#include <utility>
#include <vector>

#include "TH1.h"

namespace Viewer {
	/// how a kind of peak parameter varies in the non linear search (damm VX, VW, VALO, VAHI)
	///   UIND vary each peak, CIND vary each peak unless the peak holds it fixed
	///   ULOC vary all peaks together, CLOC vary together the peaks that do not hold it fixed, FIX keep it
	enum class Vary {
		FIX,
		UIND,
		CIND,
		ULOC,
		CLOC
	};

	enum class FitMethod {
		FIT,
		GFIT,
		RFIT,
		LFIT
	};

	/// a peak of the library (damm PK)
	struct FitPeak {
		double x = 0.0;
		double w = 5.0;
		double aslo = 0.0;
		double ashi = 0.0;
		bool fixx = false;
		bool fixw = false;
		bool fixl = false;
		bool fixh = false;
		bool on = true;
		std::optional<double> reli;
	};

	struct FitResultPeak {
		size_t lib = 0;
		double x = 0.0;
		double dx = 0.0;
		double w = 0.0;
		double dw = 0.0;
		double aslo = 0.0;
		double ashi = 0.0;
		double height = 0.0;
		double area = 0.0;
		double darea = 0.0;
		/// the fit left it at a limit : the position DXMAX from its start, the width at WLIM, an asymmetry at ALIM
		bool atx = false, atw = false, atasym = false;
	};

	/// the last fit, enough to draw it and to SAV its parameters
	struct FitResult {
		bool valid = false;
		std::string hist;
		FitMethod method = FitMethod::FIT;
		double lo = 0.0;
		double hi = 0.0;
		double binwidth = 1.0;
		std::vector<FitResultPeak> peaks;
		/// background power series in t = (x - center) / scale, or the fixed background points
		std::vector<double> bkg;
		double center = 0.0;
		double scale = 1.0;
		bool fixedbkg = false;
		std::vector<std::pair<double, double>> bkgpoints;
		/// SB : the SNIP background at the points of the fit, times snipscale (free with SB SCALE), plus bkg as ADD terms
		bool snip = false;
		std::vector<std::pair<double, double>> snippoints;
		double snipscale = 1.0, dsnipscale = 0.0;
		bool snipfree = false;
		int snipiter = 0, snipsmooth = 0;
		/// SB : data less the fitted background beside the peaks (1.5 FWHM away), below [0] and above [1] them :
		/// its mean per bin, error, the mean background, points
		double besidemean[2] = {0.0, 0.0}, besideerr[2] = {0.0, 0.0}, besidebkg[2] = {0.0, 0.0};
		int besiden[2] = {0, 0};
		double wood = 0.0;
		/// WOOD ON in this fit, the error of wood
		bool woodon = false;
		double dwood = 0.0;
		double chi2 = 0.0;
		double qfn = 0.0;
		int npoints = 0;
		int nfree = 0;
		bool converged = true;

		double Background(double x) const;
		/// SB : the data beside the peaks on side s (0 below, 1 above) off the background by more than 3 sigma and 3 %
		bool BesideOff(int s, double& rel, double& sigma) const;
		double Peak(size_t k, double x) const;
		double Wood(double x) const;
		/// WOOD : the step under peak k (the jog far above it less far below) in % of the peak's height, and its error ;
		/// above 0 the background is higher above the peak
		bool Step(size_t k, double& percent, double& error) const;
		double Total(double x) const;
	};

	/// the fit specification of damm SEC 420-470
	struct FitSetup {
		FitSetup();
		std::vector<FitPeak> peaks;
		std::vector<std::pair<double, double>> bkgpoints;
		std::vector<std::pair<double, double>> skip;
		double fwa, fwb, fwc;
		double fwlo, fwhi;
		double aslo, ashi;
		double falo, fahi;
		int nbc;
		bool wood;
		double eco, eca, ecb;
		bool hasecal;
		double xstep, dxmax;
		double del, delfac;
		int ndel;
		bool fixedbkg;
		/// SB : the background is the SNIP background of the whole plot ; 0 for ITER and SMOOTH : 2 FWHM, 3/4 ITER
		bool snipbkg;
		int snipiter, snipsmooth, snipadd;
		bool snipdec, snipscale;
		Vary vx, vw, valo, vahi;
		bool markers;
		/// DFI 0, DPK 1, DPPB 2
		int dispmode;
		/// PKBASE LOW : the peaks drawn on their own start at the lowest point of the background, PKBASE ZERO at 0
		bool peaklow;
		/// KPPL NONE 0, FITS 1, ALL 2
		int kppl;
		bool relion;
		/// the fit region set by the [ and ] keys
		std::optional<double> fitlo, fithi;
		/// the cursor y when [ and ] set the fit region, its lines reach up to it
		std::optional<double> fitlotop, fithitop;
		FitResult last;

		/// FWHM = FWA + FWB sqrt(x) + FWC x
		double StdWidth(double x) const;
		/// the library peak nearest x, -1 if there are none
		int Nearest(double x) const;
		/// adds a peak at x with the standard width and asymmetries
		void AddPeak(double x);
	};

	/// damm's peak shape, a gaussian with exponential lo and hi side tails, 1 at x0
	///   YL = exp(-(x - x0)^2 / (A^2 (1 + ASLO (x0 - x) / A))), A = FWHM / (2 sqrt(ln 2))
	double PeakShape(double x, double x0, double fwhm, double aslo, double ashi);
	/// the integral of the shape over x
	double ShapeIntegral(double fwhm, double aslo, double ashi);

	/// the SNIP background (PeakLocator's SNIPBackground), the spectrum averaged over smooth bins first when smooth > 1
	std::vector<double> SnipBackground(const std::vector<double>& y, int iter, bool decreasing, int smooth);
	/// the default SMOOTH for an ITER : 3/4 of it, odd
	int SnipSmooth(int iter);

	/// fits his between lo and hi (axis values), message tells why it failed
	FitResult DoFit(const TH1& his, double lo, double hi, const FitSetup& setup, FitMethod method, std::string& message);
	std::string VaryName(Vary v);
	bool ParseVary(const std::string& text, Vary& v);
} // namespace Viewer

#endif
