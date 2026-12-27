#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <map>
#include <stdexcept>

#include <Eigen/Dense>

#include "Math/Functor.h"
#include "Minuit2/Minuit2Minimizer.h"

#include "PeakLocator.hpp"
#include "ViewerCommand.hpp"
#include "ViewerFit.hpp"

namespace Viewer {
	namespace {
		const double FWHMToA = 1.0 / (2.0 * std::sqrt(std::log(2.0)));

		/// damm's Woods-Saxon jog under a peak, 1 / (1 + exp(4.714 (x0 - x) / FWHM))
		double Jog(double x, double x0, double fwhm) {
			return 1.0 / (1.0 + std::exp(4.714 * (x0 - x) / fwhm));
		}

		double Interpolate(const std::vector<std::pair<double, double>>& pts, double x) {
			if (pts.empty()) {
				return 0.0;
			}
			if (x <= pts.front().first) {
				return pts.front().second;
			}
			if (x >= pts.back().first) {
				return pts.back().second;
			}
			auto it = std::upper_bound(pts.begin(), pts.end(), x, [](double v, const std::pair<double, double>& p) { return v < p.first; });
			const auto& b = *it;
			const auto& a = *(it - 1);
			if (b.first == a.first) {
				return a.second;
			}
			return a.second + (b.second - a.second) * (x - a.first) / (b.first - a.first);
		}

		struct Point {
			double x;
			double y;
			double w;
		};

		/// a parameter of the non linear search and the peaks it moves
		struct NonLinear {
			char kind;
			std::vector<size_t> peaks;
			double init;
			double lo;
			double hi;
			double step;
		};

		struct Linear {
			double chi2 = std::numeric_limits<double>::max();
			std::vector<double> coef;
			std::vector<double> err2;
			bool ok = false;
		};
	} // namespace

	double PeakShape(double x, double x0, double fwhm, double aslo, double ashi) {
		const double a = fwhm * FWHMToA;
		if (a <= 0.0) {
			return 0.0;
		}
		const double d = x - x0;
		double denom = 1.0;
		if (d < 0.0) {
			denom = 1.0 + aslo * (-d) / a;
		} else {
			denom = 1.0 + ashi * d / a;
		}
		if (denom <= 0.0) {
			return 0.0;
		}
		return std::exp(-d * d / (a * a * denom));
	}

	double ShapeIntegral(double fwhm, double aslo, double ashi) {
		if (aslo == 0.0 and ashi == 0.0) {
			return fwhm * FWHMToA * std::sqrt(M_PI);
		}
		const double a = fwhm * FWHMToA;
		const double step = a / 25.0;
		const double reach = a * 60.0 * std::max(1.0, std::max(aslo, ashi));
		double sum = 0.0;
		for (double d = -reach; d <= reach; d += step) {
			sum += PeakShape(d, 0.0, fwhm, aslo, ashi);
		}
		return sum * step;
	}

	std::string VaryName(Vary v) {
		switch (v) {
		case Vary::FIX:
			return "FIX";
		case Vary::UIND:
			return "UIND";
		case Vary::CIND:
			return "CIND";
		case Vary::ULOC:
			return "ULOC";
		case Vary::CLOC:
			return "CLOC";
		}
		return "?";
	}

	bool ParseVary(const std::string& text, Vary& v) {
		static const std::map<std::string, Vary> names = {{"FIX", Vary::FIX}, {"UIND", Vary::UIND}, {"CIND", Vary::CIND}, {"ULOC", Vary::ULOC}, {"CLOC", Vary::CLOC}};
		auto it = names.find(ToUpper(text));
		if (it == names.end()) {
			return false;
		}
		v = it->second;
		return true;
	}

	//------------------------------------------------------------------ FitSetup

	FitSetup::FitSetup() :
		fwa(5.0),
		fwb(0.0),
		fwc(0.0),
		fwlo(0.5),
		fwhi(2.0),
		aslo(0.0),
		ashi(0.0),
		falo(0.5),
		fahi(2.0),
		nbc(2),
		wood(false),
		eco(0.0),
		eca(1.0),
		ecb(0.0),
		hasecal(false),
		xstep(0.2),
		dxmax(5.0),
		del(0.05),
		delfac(0.25),
		ndel(3),
		fixedbkg(false),
		snipbkg(false),
		snipiter(0),
		snipsmooth(0),
		snipadd(0),
		snipdec(false),
		snipscale(false),
		vx(Vary::CIND),
		vw(Vary::CLOC),
		valo(Vary::FIX),
		vahi(Vary::FIX),
		markers(true),
		dispmode(0),
		peaklow(true),
		kppl(1),
		relion(true) {
	}

	double FitSetup::StdWidth(double x) const {
		return this->fwa + this->fwb * std::sqrt(std::max(x, 0.0)) + this->fwc * x;
	}

	int FitSetup::Nearest(double x) const {
		int best = -1;
		double dist = std::numeric_limits<double>::max();
		for (size_t ii = 0; ii < this->peaks.size(); ++ii) {
			double d = std::fabs(this->peaks[ii].x - x);
			if (d < dist) {
				dist = d;
				best = static_cast<int>(ii);
			}
		}
		return best;
	}

	void FitSetup::AddPeak(double x) {
		FitPeak p;
		p.x = x;
		p.w = this->StdWidth(x);
		p.aslo = this->aslo;
		p.ashi = this->ashi;
		this->peaks.push_back(p);
		std::sort(this->peaks.begin(), this->peaks.end(), [](const FitPeak& a, const FitPeak& b) { return a.x < b.x; });
	}

	//------------------------------------------------------------------ FitResult

	double FitResult::Background(double x) const {
		if (this->fixedbkg) {
			return Interpolate(this->bkgpoints, x);
		}
		const double t = (x - this->center) / this->scale;
		double sum = this->snip ? this->snipscale * Interpolate(this->snippoints, x) : 0.0;
		double p = 1.0;
		for (double c : this->bkg) {
			sum += c * p;
			p *= t;
		}
		return sum;
	}

	bool FitResult::BesideOff(int s, double& rel, double& sigma) const {
		rel = 0.0;
		sigma = 0.0;
		if (not this->snip or s < 0 or s > 1 or this->besiden[s] < 5 or this->besideerr[s] <= 0.0) {
			return false;
		}
		rel = this->besidebkg[s] > 0.0 ? this->besidemean[s] / this->besidebkg[s] : 0.0;
		sigma = this->besidemean[s] / this->besideerr[s];
		return std::fabs(sigma) > 3.0 and std::fabs(rel) > 0.03;
	}

	double FitResult::Peak(size_t k, double x) const {
		const auto& p = this->peaks.at(k);
		return p.height * PeakShape(x, p.x, p.w, p.aslo, p.ashi);
	}

	double FitResult::Wood(double x) const {
		if (this->wood == 0.0) {
			return 0.0;
		}
		double sum = 0.0;
		for (const auto& p : this->peaks) {
			sum += p.height * ShapeIntegral(p.w, p.aslo, p.ashi) * Jog(x, p.x, p.w);
		}
		return this->wood * sum;
	}

	bool FitResult::Step(size_t k, double& percent, double& error) const {
		percent = 0.0;
		error = 0.0;
		if (not this->woodon or k >= this->peaks.size()) {
			return false;
		}
		const auto& p = this->peaks[k];
		const double integral = ShapeIntegral(p.w, p.aslo, p.ashi);
		percent = 100.0 * this->wood * integral;
		error = 100.0 * this->dwood * integral;
		return true;
	}

	double FitResult::Total(double x) const {
		double sum = this->Background(x) + this->Wood(x);
		for (size_t k = 0; k < this->peaks.size(); ++k) {
			sum += this->Peak(k, x);
		}
		return sum;
	}

	//------------------------------------------------------------------ SNIP

	std::vector<double> SnipBackground(const std::vector<double>& y, int iter, bool decreasing, int smooth) {
		std::vector<double> in(y);
		if (smooth > 1) {
			// a moving average over smooth bins (shorter at the edges) before the clipping
			const int h = smooth / 2;
			const int n = static_cast<int>(y.size());
			std::vector<double> cs(y.size() + 1, 0.0);
			for (int ii = 0; ii < n; ++ii) {
				cs[ii + 1] = cs[ii] + y[ii];
			}
			for (int ii = 0; ii < n; ++ii) {
				const int a = std::max(0, ii - h), b = std::min(n - 1, ii + h);
				in[ii] = (cs[b + 1] - cs[a]) / static_cast<double>(b - a + 1);
			}
		}
		return PeakFinding::SNIPBackground(in, iter, decreasing);
	}

	int SnipSmooth(int iter) {
		return std::max(1, static_cast<int>(std::lround(0.75 * iter)) | 1);
	}

	//------------------------------------------------------------------ the fit

	FitResult DoFit(const TH1& his, double lo, double hi, const FitSetup& setup, FitMethod method, std::string& message) {
		FitResult result;
		result.hist = his.GetName();
		result.method = method;
		if (hi < lo) {
			std::swap(lo, hi);
		}
		result.lo = lo;
		result.hi = hi;
		if (his.GetDimension() != 1) {
			message = "only 1D histograms can be fitted";
			return result;
		}
		const TAxis* ax = his.GetXaxis();
		result.binwidth = ax->GetBinWidth(std::max(1, ax->FindFixBin(lo)));

		// the data, without the SKIP regions
		std::vector<Point> pts;
		for (int ii = std::max(1, ax->FindFixBin(lo)); ii <= std::min(ax->GetNbins(), ax->FindFixBin(hi)); ++ii) {
			if (ii < 1 or ii > ax->GetNbins()) {
				continue;
			}
			const double x = ax->GetBinCenter(ii);
			if (x < lo or x > hi) {
				continue;
			}
			bool skipped = false;
			for (const auto& s : setup.skip) {
				if (x >= std::min(s.first, s.second) and x <= std::max(s.first, s.second)) {
					skipped = true;
				}
			}
			if (skipped) {
				continue;
			}
			const double y = his.GetBinContent(ii);
			pts.push_back({x, y, 1.0 / std::max(std::fabs(y), 1.0)});
		}

		// the peaks : the library peaks that are on and inside the range, RFIT starts from the last fit
		struct Work {
			size_t lib;
			double x, w, aslo, ashi;
			bool fixx, fixw, fixl, fixh;
			std::optional<double> reli;
		};
		std::vector<Work> peaks;
		for (size_t ii = 0; ii < setup.peaks.size(); ++ii) {
			const auto& p = setup.peaks[ii];
			if (not p.on or p.x < lo or p.x > hi) {
				continue;
			}
			Work wk{ii, p.x, p.w, p.aslo, p.ashi, p.fixx, p.fixw, p.fixl, p.fixh, p.reli};
			if (method == FitMethod::RFIT and setup.last.valid) {
				for (const auto& r : setup.last.peaks) {
					if (r.lib == ii) {
						wk.x = r.x;
						wk.w = r.w;
						wk.aslo = r.aslo;
						wk.ashi = r.ashi;
					}
				}
			}
			if (method == FitMethod::GFIT) {
				wk.aslo = 0.0;
				wk.ashi = 0.0;
			}
			peaks.push_back(wk);
		}
		if (method == FitMethod::GFIT and peaks.size() > 5) {
			message = "GFIT fits at most 5 peaks, there are " + std::to_string(peaks.size()) + " in the range";
			return result;
		}
		const bool snip = setup.snipbkg;
		const bool fixedbkg = not snip and setup.fixedbkg and not setup.bkgpoints.empty();
		if (not snip and setup.fixedbkg and setup.bkgpoints.empty()) {
			message = "FB needs background points (BACK or the B cursor key), using a variable background";
		}
		const int nbc = snip ? std::clamp(setup.snipadd, 0, 3) : fixedbkg ? 0 : (method == FitMethod::GFIT ? 2 : std::max(0, setup.nbc));
		// SB : the SNIP background of the whole plot (its edges are less reliable), at the points of the fit
		std::vector<double> snipat;
		if (snip) {
			const int n = ax->GetNbins();
			int iter = setup.snipiter;
			if (iter <= 0) {
				iter = std::max(1, static_cast<int>(std::lround(2.0 * setup.StdWidth(0.5 * (lo + hi)) / result.binwidth)));
			}
			const int smooth = setup.snipsmooth > 0 ? setup.snipsmooth : SnipSmooth(iter);
			if (3 * iter > n) {
				message = "SB : ITER " + std::to_string(iter) + " is too wide for " + std::to_string(n) + " bins (a third of them at most)";
				return result;
			}
			std::vector<double> y(static_cast<size_t>(n));
			for (int bb = 1; bb <= n; ++bb) {
				y[static_cast<size_t>(bb - 1)] = his.GetBinContent(bb);
			}
			const auto bkg = SnipBackground(y, iter, setup.snipdec, smooth);
			for (const auto& p : pts) {
				const int bb = std::clamp(ax->FindFixBin(p.x), 1, n);
				snipat.push_back(bkg[static_cast<size_t>(bb - 1)]);
				result.snippoints.push_back({p.x, bkg[static_cast<size_t>(bb - 1)]});
			}
			result.snipiter = iter;
			result.snipsmooth = smooth;
		}
		std::vector<std::pair<double, double>> bkgpoints = setup.bkgpoints;
		std::sort(bkgpoints.begin(), bkgpoints.end());

		// GFIT starts every width from the width of the tallest peak in the data when it can measure it
		if (method == FitMethod::GFIT and not peaks.empty() and not pts.empty()) {
			size_t top = 0;
			for (size_t ii = 0; ii < pts.size(); ++ii) {
				if (pts[ii].y > pts[top].y) {
					top = ii;
				}
			}
			const double base = 0.5 * (pts.front().y + pts.back().y);
			const double half = base + 0.5 * (pts[top].y - base);
			size_t left = top, right = top;
			while (left > 0 and pts[left].y > half) {
				--left;
			}
			while (right + 1 < pts.size() and pts[right].y > half) {
				++right;
			}
			if (left < top and right > top and pts[left].y <= half and pts[right].y <= half) {
				const double width = pts[right].x - pts[left].x;
				if (width > 0.0) {
					for (auto& p : peaks) {
						p.w = width;
					}
				}
			}
		}

		// the RELI peaks share one intensity, the others have their own
		std::vector<size_t> relipeaks;
		if (setup.relion) {
			for (size_t k = 0; k < peaks.size(); ++k) {
				if (peaks[k].reli) {
					relipeaks.push_back(k);
				}
			}
			if (relipeaks.size() < 2) {
				relipeaks.clear();
			}
		}
		std::vector<int> column(peaks.size(), -1);
		int ncol = 0;
		for (size_t k = 0; k < peaks.size(); ++k) {
			if (std::find(relipeaks.begin(), relipeaks.end(), k) == relipeaks.end()) {
				column[k] = ncol++;
			}
		}
		int relicol = -1;
		if (not relipeaks.empty()) {
			relicol = ncol++;
			for (size_t k : relipeaks) {
				column[k] = relicol;
			}
		}
		const int bkgcol = ncol;
		ncol += nbc;
		const int snipcol = (snip and setup.snipscale) ? ncol++ : -1;
		const int woodcol = setup.wood and not peaks.empty() ? ncol++ : -1;

		const int nlinear = ncol;
		const double center = 0.5 * (lo + hi);
		const double scale = (hi > lo) ? 0.5 * (hi - lo) : 1.0;

		// the non linear parameters
		std::vector<NonLinear> nonlinear;
		if (method != FitMethod::LFIT) {
			auto build = [&](char kind, Vary v, double init, double plo, double phi, double step) {
				if (v == Vary::FIX) {
					return;
				}
				auto fixed = [&](const Work& p) {
					switch (kind) {
					case 'X':
						return p.fixx;
					case 'W':
						return p.fixw;
					case 'L':
						return p.fixl;
					default:
						return p.fixh;
					}
				};
				auto matters = [&](const Work& p) {
					return (kind == 'L') ? p.aslo != 0.0 : (kind == 'H') ? p.ashi != 0.0 : true;
				};
				const bool conditional = (v == Vary::CIND or v == Vary::CLOC);
				const bool locked = (v == Vary::ULOC or v == Vary::CLOC);
				std::vector<size_t> together;
				for (size_t k = 0; k < peaks.size(); ++k) {
					if ((conditional and fixed(peaks[k])) or not matters(peaks[k])) {
						continue;
					}
					if (locked) {
						together.push_back(k);
					} else {
						nonlinear.push_back({kind, {k}, init, plo, phi, step});
					}
				}
				if (locked and not together.empty()) {
					nonlinear.push_back({kind, together, init, plo, phi, step});
				}
			};
			build('X', setup.vx, 0.0, -setup.dxmax, setup.dxmax, setup.xstep);
			build('W', method == FitMethod::GFIT and setup.vw == Vary::ULOC ? Vary::ULOC : setup.vw, 1.0, setup.fwlo, setup.fwhi, setup.del);
			if (method != FitMethod::GFIT) {
				build('L', setup.valo, 1.0, setup.falo, setup.fahi, setup.del);
				build('H', setup.vahi, 1.0, setup.falo, setup.fahi, setup.del);
			}
		}
		const int nnonlinear = static_cast<int>(nonlinear.size());
		const int nfree = nlinear + nnonlinear;
		if (static_cast<int>(pts.size()) <= nfree) {
			message = "the range has " + std::to_string(pts.size()) + " points for " + std::to_string(nfree) + " parameters";
			return result;
		}

		// the peaks for a set of non linear parameters
		auto apply = [&](const double* par) {
			std::vector<Work> now = peaks;
			for (int ii = 0; ii < nnonlinear; ++ii) {
				for (size_t k : nonlinear[ii].peaks) {
					switch (nonlinear[ii].kind) {
					case 'X':
						now[k].x = peaks[k].x + par[ii];
						break;
					case 'W':
						now[k].w = peaks[k].w * par[ii];
						break;
					case 'L':
						now[k].aslo = peaks[k].aslo * par[ii];
						break;
					default:
						now[k].ashi = peaks[k].ashi * par[ii];
						break;
					}
				}
			}
			return now;
		};

		// the intensities and the background for fixed peak shapes, a weighted linear least squares fit
		auto solve = [&](const std::vector<Work>& now) {
			Linear lin;
			const size_t np = pts.size();
			std::vector<double> target(np);
			for (size_t ii = 0; ii < np; ++ii) {
				target[ii] = pts[ii].y - (fixedbkg ? Interpolate(bkgpoints, pts[ii].x) : 0.0) - ((snip and snipcol < 0) ? snipat[ii] : 0.0);
			}
			auto fill = [&](Eigen::MatrixXd& a, int ncols, const std::vector<double>& woodheights) {
				a = Eigen::MatrixXd::Zero(static_cast<long>(np), ncols);
				for (size_t ii = 0; ii < np; ++ii) {
					const double x = pts[ii].x;
					for (size_t k = 0; k < now.size(); ++k) {
						const double s = PeakShape(x, now[k].x, now[k].w, now[k].aslo, now[k].ashi);
						const double factor = (column[k] == relicol and relicol >= 0) ? *now[k].reli : 1.0;
						a(static_cast<long>(ii), column[k]) += factor * s;
					}
					const double t = (x - center) / scale;
					double p = 1.0;
					for (int j = 0; j < nbc; ++j) {
						a(static_cast<long>(ii), bkgcol + j) = p;
						p *= t;
					}
					if (snipcol >= 0) {
						a(static_cast<long>(ii), snipcol) = snipat[ii];
					}
					if (woodcol >= 0 and ncols > woodcol) {
						double sum = 0.0;
						for (size_t k = 0; k < now.size(); ++k) {
							sum += woodheights[k] * ShapeIntegral(now[k].w, now[k].aslo, now[k].ashi) * Jog(x, now[k].x, now[k].w);
						}
						a(static_cast<long>(ii), woodcol) = sum;
					}
				}
			};
			auto lsq = [&](const Eigen::MatrixXd& a, Linear& out) {
				const long nc = a.cols();
				Eigen::MatrixXd normal = Eigen::MatrixXd::Zero(nc, nc);
				Eigen::VectorXd rhs = Eigen::VectorXd::Zero(nc);
				for (long ii = 0; ii < a.rows(); ++ii) {
					const double w = pts[static_cast<size_t>(ii)].w;
					normal.noalias() += w * a.row(ii).transpose() * a.row(ii);
					rhs.noalias() += w * target[static_cast<size_t>(ii)] * a.row(ii).transpose();
				}
				Eigen::FullPivLU<Eigen::MatrixXd> lu(normal);
				if (nc > 0 and not lu.isInvertible()) {
					out.ok = false;
					return;
				}
				Eigen::VectorXd b = nc > 0 ? Eigen::VectorXd(lu.solve(rhs)) : Eigen::VectorXd();
				Eigen::MatrixXd inv = nc > 0 ? Eigen::MatrixXd(lu.inverse()) : Eigen::MatrixXd();
				double chi2 = 0.0;
				for (long ii = 0; ii < a.rows(); ++ii) {
					const double model = nc > 0 ? a.row(ii).dot(b) : 0.0;
					const double r = target[static_cast<size_t>(ii)] - model;
					chi2 += pts[static_cast<size_t>(ii)].w * r * r;
				}
				out.chi2 = chi2;
				out.coef.assign(b.data(), b.data() + nc);
				out.err2.resize(static_cast<size_t>(nc));
				for (long j = 0; j < nc; ++j) {
					out.err2[static_cast<size_t>(j)] = inv(j, j);
				}
				out.ok = true;
			};
			Eigen::MatrixXd a;
			std::vector<double> none(now.size(), 0.0);
			if (woodcol >= 0) {
				// the jog follows the intensities, so they come from a first fit without it
				fill(a, woodcol, none);
				Linear first;
				lsq(a, first);
				if (not first.ok) {
					return lin;
				}
				std::vector<double> heights(now.size());
				for (size_t k = 0; k < now.size(); ++k) {
					heights[k] = first.coef[static_cast<size_t>(column[k])] * ((column[k] == relicol and relicol >= 0) ? *now[k].reli : 1.0);
				}
				fill(a, nlinear, heights);
				lsq(a, lin);
				return lin;
			}
			fill(a, nlinear, none);
			lsq(a, lin);
			return lin;
		};

		std::vector<double> best(static_cast<size_t>(nnonlinear));
		std::vector<double> errors(static_cast<size_t>(nnonlinear), 0.0);
		for (int ii = 0; ii < nnonlinear; ++ii) {
			best[static_cast<size_t>(ii)] = nonlinear[static_cast<size_t>(ii)].init;
		}
		if (nnonlinear > 0) {
			auto chi2 = [&](const double* par) {
				Linear lin = solve(apply(par));
				return lin.ok ? lin.chi2 : 1e300;
			};
			ROOT::Minuit2::Minuit2Minimizer minimizer(ROOT::Minuit2::kMigrad);
			ROOT::Math::Functor functor(chi2, static_cast<unsigned int>(nnonlinear));
			minimizer.SetFunction(functor);
			minimizer.SetPrintLevel(-1);
			minimizer.SetMaxFunctionCalls(20000);
			minimizer.SetTolerance(0.01);
			minimizer.SetErrorDef(1.0);
			for (int ii = 0; ii < nnonlinear; ++ii) {
				const auto& nl = nonlinear[static_cast<size_t>(ii)];
				std::string name = std::string(1, nl.kind) + std::to_string(ii);
				minimizer.SetLimitedVariable(static_cast<unsigned int>(ii), name, nl.init, nl.step, nl.lo, nl.hi);
			}
			result.converged = minimizer.Minimize();
			minimizer.Hesse();
			for (int ii = 0; ii < nnonlinear; ++ii) {
				best[static_cast<size_t>(ii)] = minimizer.X()[ii];
				errors[static_cast<size_t>(ii)] = minimizer.Errors()[ii];
			}
		}

		// the parameters the search left at a limit (within 0.1 % of its range)
		std::vector<std::array<bool, 3>> atlimit(peaks.size(), {false, false, false});
		for (int ii = 0; ii < nnonlinear; ++ii) {
			const auto& nl = nonlinear[static_cast<size_t>(ii)];
			const double v = best[static_cast<size_t>(ii)];
			const double tol = 1e-3 * (nl.hi - nl.lo);
			if (v - nl.lo > tol and nl.hi - v > tol) {
				continue;
			}
			for (size_t k : nl.peaks) {
				atlimit[k][nl.kind == 'X' ? 0 : nl.kind == 'W' ? 1 : 2] = true;
			}
		}
		std::vector<Work> fitted = apply(best.data());
		Linear lin = solve(fitted);
		if (not lin.ok) {
			message = "the linear fit is singular, are two peaks on top of each other ?";
			return result;
		}
		result.npoints = static_cast<int>(pts.size());
		result.nfree = nfree;
		result.chi2 = lin.chi2;
		result.qfn = lin.chi2 / std::max(1, result.npoints - nfree);
		result.center = center;
		result.scale = scale;
		result.fixedbkg = fixedbkg;
		result.bkgpoints = bkgpoints;
		for (int j = 0; j < nbc; ++j) {
			result.bkg.push_back(lin.coef[static_cast<size_t>(bkgcol + j)]);
		}
		result.wood = (woodcol >= 0) ? lin.coef[static_cast<size_t>(woodcol)] : 0.0;
		result.woodon = woodcol >= 0;
		result.dwood = (woodcol >= 0) ? std::sqrt(std::max(lin.err2[static_cast<size_t>(woodcol)], 0.0) * result.qfn) : 0.0;
		result.snip = snip;
		result.snipfree = snipcol >= 0;
		if (snipcol >= 0) {
			result.snipscale = lin.coef[static_cast<size_t>(snipcol)];
			result.dsnipscale = std::sqrt(std::max(lin.err2[static_cast<size_t>(snipcol)], 0.0) * result.qfn);
		}
		const double errscale = std::sqrt(result.qfn);
		for (size_t k = 0; k < fitted.size(); ++k) {
			FitResultPeak rp;
			rp.lib = fitted[k].lib;
			rp.x = fitted[k].x;
			rp.w = fitted[k].w;
			rp.aslo = fitted[k].aslo;
			rp.ashi = fitted[k].ashi;
			const double factor = (column[k] == relicol and relicol >= 0) ? *fitted[k].reli : 1.0;
			const size_t col = static_cast<size_t>(column[k]);
			rp.height = lin.coef[col] * factor;
			const double integral = ShapeIntegral(rp.w, rp.aslo, rp.ashi) / result.binwidth;
			rp.area = rp.height * integral;
			rp.atx = atlimit[k][0];
			rp.atw = atlimit[k][1];
			rp.atasym = atlimit[k][2];
			rp.darea = std::sqrt(std::max(lin.err2[col], 0.0) * result.qfn) * factor * integral;
			for (int ii = 0; ii < nnonlinear; ++ii) {
				const auto& nl = nonlinear[static_cast<size_t>(ii)];
				if (std::find(nl.peaks.begin(), nl.peaks.end(), k) == nl.peaks.end()) {
					continue;
				}
				if (nl.kind == 'X') {
					rp.dx = errors[static_cast<size_t>(ii)] * errscale;
				} else if (nl.kind == 'W') {
					rp.dw = errors[static_cast<size_t>(ii)] * errscale * peaks[k].w;
				}
			}
			result.peaks.push_back(rp);
		}
		if (snip) {
			// the background against the data where there are no peaks, below and above them : an edge within ITER
			// pulls SNIP under the data, a free size then leaves it over on one side and under on the other
			double first = hi, last = lo;
			for (const auto& q : result.peaks) {
				first = std::min(first, q.x - 1.5 * q.w);
				last = std::max(last, q.x + 1.5 * q.w);
			}
			double sum[2] = {0.0, 0.0}, var[2] = {0.0, 0.0}, bsum[2] = {0.0, 0.0};
			int n[2] = {0, 0};
			for (const auto& p : pts) {
				const int side = p.x < first ? 0 : p.x > last ? 1 : -1;
				if (side < 0) {
					continue;
				}
				const double b = result.Background(p.x) + result.Wood(p.x);
				sum[side] += p.y - b;
				var[side] += std::max(p.y, 1.0);
				bsum[side] += b;
				++n[side];
			}
			for (int s = 0; s < 2; ++s) {
				result.besiden[s] = n[s];
				if (n[s] > 0) {
					result.besidemean[s] = sum[s] / n[s];
					result.besideerr[s] = std::sqrt(var[s]) / n[s];
					result.besidebkg[s] = bsum[s] / n[s];
				}
			}
		}
		result.valid = true;
		return result;
	}
} // namespace Viewer
