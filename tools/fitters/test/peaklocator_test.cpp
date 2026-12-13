/// @file peaklocator_test.cpp
/// @brief synthetic spectrum tests for PeakLocator.hpp (SNIP + CFAR), run via ctest

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <random>
#include <string>
#include <vector>
#include <algorithm>
#include <numeric>

#include "PeakLocator.hpp"

namespace {
	int failures = 0;

	void Check(bool cond, const std::string& msg) {
		if (cond) {
			std::printf("[PASS] %s\n", msg.c_str());
		} else {
			std::printf("[FAIL] %s\n", msg.c_str());
			++failures;
		}
	}

	struct TruePeak {
		double mean;
		double sigma;
		double area;
	};

	struct Spectrum {
		std::vector<double> x;
		std::vector<double> y;
	};

	/// exponential background + gaussians, poisson sampled with a fixed seed
	Spectrum MakeSpectrum(size_t nbins, const std::vector<TruePeak>& peaks, double bkgamp, double bkgtau, double bkgflat, unsigned seed) {
		Spectrum s;
		std::mt19937 gen(seed);
		for (size_t ii = 0; ii < nbins; ++ii) {
			const double xx = static_cast<double>(ii) + 0.5;
			double mu = bkgamp * std::exp(-xx / bkgtau) + bkgflat;
			for (const auto& p : peaks) {
				mu += p.area / (p.sigma * std::sqrt(2.0 * M_PI)) * std::exp(-0.5 * std::pow((xx - p.mean) / p.sigma, 2));
			}
			std::poisson_distribution<long> pois(mu);
			s.x.push_back(xx);
			s.y.push_back(static_cast<double>(pois(gen)));
		}
		return s;
	}

	/// frozen copy of the pre-improve-peak-finding algorithm, used only for comparison
	std::vector<double> LegacyLocate(const std::vector<double>& xv, const std::vector<double>& yv, size_t length, size_t sigma, double threshold) {
		// SNIP as it was (window starts at 0)
		std::vector<double> prev(yv);
		for (auto& p : prev) {
			p = std::log(std::log(std::sqrt(p + 1) + 1) + 1);
		}
		std::vector<double> curr(prev);
		for (size_t pp = 0; pp < length; ++pp) {
			for (size_t ii = pp; ii < (yv.size() - pp); ++ii) {
				curr[ii] = std::min(prev[ii], (prev[ii - pp] + prev[ii + pp]) / 2.0);
			}
			prev = curr;
		}
		std::vector<double> clipped(yv.size());
		for (size_t ii = 0; ii < yv.size(); ++ii) {
			auto dd = std::exp(std::exp(curr[ii]) - 1.0) - 1.0;
			clipped[ii] = yv[ii] - (dd * dd - 1.0);
		}
		auto boxcar = [&clipped](size_t b, size_t sz, double w) {
			std::vector<double> out;
			for (size_t ii = b; ii + sz <= clipped.size(); ++ii) {
				double s = 0.0;
				for (size_t jj = ii; jj < ii + sz; ++jj) {
					s += clipped[jj] * w;
				}
				out.push_back(s);
			}
			return out;
		};
		auto pre = boxcar(0, sigma, 1.0);
		auto mid = boxcar(sigma, sigma, 2.0);
		auto post = boxcar(2 * sigma, sigma, 1.0);
		std::vector<double> cfar(sigma + (sigma - 1) / 2, 0.0);
		for (size_t ii = 0; ii < std::min({pre.size(), mid.size(), post.size()}); ++ii) {
			cfar.push_back(mid[ii] - (pre[ii] + post[ii]));
		}
		for (size_t ii = 0; ii < (sigma + sigma / 2); ++ii) {
			cfar.push_back(0.0);
		}
		std::vector<std::pair<double, double>> locs;
		std::vector<size_t> run;
		auto flush = [&]() {
			if (run.empty()) {
				return;
			}
			double pk = 0.0;
			double h = 0.0;
			for (auto jj : run) {
				pk += xv[std::min(jj, xv.size() - 1)];
				h += cfar[jj];
			}
			locs.push_back({pk / run.size(), h / run.size()});
			run.clear();
		};
		for (size_t ii = 0; ii < cfar.size(); ++ii) {
			if (cfar[ii] > 0.0) {
				run.push_back(ii);
			} else {
				flush();
			}
		}
		flush();
		std::vector<double> out;
		if (locs.empty()) {
			return out;
		}
		double maxh = 0.0;
		for (const auto& l : locs) {
			maxh = std::max(maxh, l.second);
		}
		for (const auto& l : locs) {
			if (l.second > maxh * threshold) {
				out.push_back(l.first);
			}
		}
		return out;
	}

	/// number of found positions not within tol of any true peak
	size_t CountFalsePositives(const std::vector<double>& found, const std::vector<TruePeak>& truth, double nsigma) {
		size_t fp = 0;
		for (auto f : found) {
			bool matched = false;
			for (const auto& t : truth) {
				if (std::abs(f - t.mean) < nsigma * t.sigma) {
					matched = true;
				}
			}
			if (not matched) {
				++fp;
			}
		}
		return fp;
	}

	/// number of true peaks with nothing found within tol
	size_t CountMissed(const std::vector<double>& found, const std::vector<TruePeak>& truth, double nsigma) {
		size_t missed = 0;
		for (const auto& t : truth) {
			bool matched = false;
			for (auto f : found) {
				if (std::abs(f - t.mean) < nsigma * t.sigma) {
					matched = true;
				}
			}
			if (not matched) {
				++missed;
			}
		}
		return missed;
	}
} // namespace

int main() {
	const std::vector<TruePeak> truth = {
		{400.0, 8.0, 20000.0},  // strong
		{1000.0, 10.0, 1500.0}, // weak
		{1500.0, 8.0, 15000.0}, // doublet
		{1560.0, 8.0, 10000.0}  // doublet partner, 7.5 sigma away
	};
	const size_t nbins = 2048;

	PeakFinding::Parameters params;
	params.length = 30;
	params.sigma = 10;

	// 1. synthetic spectrum with the default detector settings, several seeds
	for (unsigned seed : {1u, 2u, 3u}) {
		auto spec = MakeSpectrum(nbins, truth, 200.0, 600.0, 20.0, seed);
		PeakFinding::PeakLocator loc(spec.x, spec.y, params);
		const std::string tag = "seed " + std::to_string(seed) + ": ";
		Check(loc.status == PeakFinding::Status::OK, tag + "status OK");

		std::vector<double> found;
		for (const auto& p : loc.peaks) {
			found.push_back(p.centroid);
			std::printf("    peak %.2f sig %.1f height %.1f fwhm %.2f area %.0f +/- %.0f\n", p.centroid, p.significance, p.height, p.fwhm, p.area, p.areaerr);
		}
		Check(CountMissed(found, truth, 0.5) == 0, tag + "every true peak found within 0.5 sigma");
		Check(CountFalsePositives(found, truth, 3.0) == 0, tag + "no false positives");

		for (const auto& t : truth) {
			for (const auto& p : loc.peaks) {
				if (std::abs(p.centroid - t.mean) < 0.5 * t.sigma) {
					const double truefwhm = 2.3548 * t.sigma;
					// strong peaks within 15%, weak (noisy) peaks within 30%
					const double ftol = p.significance > 20.0 ? 0.15 : 0.30;
					Check(std::abs(p.fwhm - truefwhm) < ftol * truefwhm, tag + "FWHM within tolerance at " + std::to_string(t.mean) + " (" + std::to_string(p.fwhm) + " vs " + std::to_string(truefwhm) + ")");
					Check(std::abs(p.area - t.area) < 3.0 * p.areaerr, tag + "area within 3 err at " + std::to_string(t.mean) + " (" + std::to_string(p.area) + " vs " + std::to_string(t.area) + ")");
				}
			}
		}

		// peaks are sorted by significance
		bool sorted = std::is_sorted(loc.peaks.begin(), loc.peaks.end(), [](const auto& a, const auto& b) { return a.significance > b.significance; });
		Check(sorted, tag + "peaks sorted by significance");
	}

	// 2. compare with the legacy algorithm at its old defaults (-l 10 -s 10 -t 0.05)
	{
		size_t newfp = 0;
		size_t oldfp = 0;
		size_t newmiss = 0;
		size_t oldmiss = 0;
		for (unsigned seed = 10; seed < 20; ++seed) {
			auto spec = MakeSpectrum(nbins, truth, 200.0, 600.0, 20.0, seed);
			PeakFinding::PeakLocator loc(spec.x, spec.y, params);
			std::vector<double> found;
			for (const auto& p : loc.peaks) {
				found.push_back(p.centroid);
			}
			auto legacy = LegacyLocate(spec.x, spec.y, 10, 10, 0.05);
			newfp += CountFalsePositives(found, truth, 3.0);
			oldfp += CountFalsePositives(legacy, truth, 3.0);
			newmiss += CountMissed(found, truth, 0.5);
			oldmiss += CountMissed(legacy, truth, 0.5);
		}
		std::printf("    10 spectra: new fp %zu missed %zu, legacy fp %zu missed %zu\n", newfp, newmiss, oldfp, oldmiss);
		Check(newfp <= oldfp, "new defaults have no more false positives than legacy");
		Check(newmiss == 0, "new defaults miss no true peaks over 10 spectra");
	}

	// 3. edge cases
	{
		std::vector<double> x(nbins);
		std::iota(x.begin(), x.end(), 0.5);
		std::vector<double> zeros(nbins, 0.0);
		PeakFinding::PeakLocator empty(x, zeros, params);
		Check(empty.status == PeakFinding::Status::EMPTY_SPECTRUM and empty.peaks.empty(), "all zero spectrum gives EMPTY_SPECTRUM");

		std::vector<double> flat(nbins, 100.0);
		PeakFinding::PeakLocator flatloc(x, flat, params);
		Check(flatloc.status == PeakFinding::Status::NO_PEAKS and flatloc.peaks.empty(), "flat spectrum gives NO_PEAKS");

		auto bkgonly = MakeSpectrum(nbins, {}, 200.0, 600.0, 20.0, 42);
		PeakFinding::PeakLocator bkgloc(bkgonly.x, bkgonly.y, params);
		Check(bkgloc.peaks.empty(), "background only spectrum gives no peaks (found " + std::to_string(bkgloc.peaks.size()) + ")");

		std::vector<double> shortx(20, 0.0);
		std::iota(shortx.begin(), shortx.end(), 0.5);
		std::vector<double> shorty(20, 5.0);
		PeakFinding::PeakLocator shortloc(shortx, shorty, params);
		Check(shortloc.status == PeakFinding::Status::TOO_SHORT, "too few bins gives TOO_SHORT");

		PeakFinding::Parameters bad = params;
		bad.sigma = 0;
		PeakFinding::PeakLocator badloc(x, flat, bad);
		Check(badloc.status == PeakFinding::Status::BAD_PARAMETERS, "sigma 0 gives BAD_PARAMETERS");

		auto spec = MakeSpectrum(nbins, truth, 200.0, 600.0, 20.0, 1);
		PeakFinding::Parameters ranged = params;
		ranged.range = std::make_pair(1400.0, 1700.0);
		PeakFinding::PeakLocator rangeloc(spec.x, spec.y, ranged);
		bool inrange = not rangeloc.peaks.empty();
		for (const auto& p : rangeloc.peaks) {
			inrange = inrange and p.centroid >= 1400.0 and p.centroid <= 1700.0;
		}
		Check(inrange and rangeloc.peaks.size() == 2, "range keeps only the doublet");

		PeakFinding::Parameters one = params;
		one.maxpeaks = 1;
		PeakFinding::PeakLocator oneloc(spec.x, spec.y, one);
		Check(oneloc.peaks.size() == 1 and std::abs(oneloc.peaks[0].centroid - 400.0) < 4.0, "maxpeaks 1 keeps the most significant peak");

		PeakFinding::Parameters maxc = params;
		maxc.centroid = PeakFinding::CentroidMethod::MAX;
		PeakFinding::PeakLocator maxloc(spec.x, spec.y, maxc);
		std::vector<double> found;
		for (const auto& p : maxloc.peaks) {
			found.push_back(p.centroid);
		}
		Check(CountMissed(found, truth, 0.5) == 0, "max centroid method finds every peak within 0.5 sigma");
	}

	std::printf("%d failure(s)\n", failures);
	return failures == 0 ? EXIT_SUCCESS : EXIT_FAILURE;
}
