/// @file PeakLocator.hpp
/// @brief ROOT independent 1D peak locator using a SNIP background estimate followed by a
/// noise scaled CFAR (constant false alarm rate) detector.
/// @details
///   1. SNIP (Sensitive Nonlinear Iterative Peak clipping) estimates the smooth background
///      using the LLS (log-log-sqrt) transform.
///   2. The background is subtracted to give the clipped spectrum.
///   3. A CFAR kernel slides over the clipped spectrum: a central window of width sigma is
///      compared against two reference windows (one on each side, separated by guard bins).
///      response = 2*mid - pre - post, and the Poisson noise of that response is computed from
///      the raw (unclipped) counts, giving a significance = response/noise for every bin.
///   4. Contiguous runs of bins above the significance threshold become peaks, which are
///      characterised (centroid, height, FWHM, net area) on the clipped spectrum.
/// No ROOT dependency so it can be unit tested with plain vectors.

#ifndef __PEAK_LOCATOR_HPP__
#define __PEAK_LOCATOR_HPP__

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <optional>
#include <tuple>
#include <string>
#include <utility>
#include <vector>

namespace PeakFinding {
	enum class Status {
		OK,
		NO_PEAKS,
		EMPTY_SPECTRUM,
		TOO_SHORT,
		BAD_PARAMETERS
	};

	inline std::string StatusToString(Status s) {
		switch (s) {
		case Status::OK:
			return "OK";
		case Status::NO_PEAKS:
			return "NO_PEAKS";
		case Status::EMPTY_SPECTRUM:
			return "EMPTY_SPECTRUM";
		case Status::TOO_SHORT:
			return "TOO_SHORT";
		case Status::BAD_PARAMETERS:
			return "BAD_PARAMETERS";
		}
		return "UNKNOWN";
	}

	enum class CentroidMethod {
		WEIGHTED,
		MAX
	};

	struct Parameters {
		/// number of SNIP clipping windows (largest window half-width in bins)
		int length = 10;
		/// rough sigma of the peaks in bins, used as the CFAR window width
		int sigma = 10;
		/// bins between the central and reference CFAR windows, negative means sigma/2
		int guard = -1;
		/// number of noise sigmas the CFAR response must exceed, 0 means response > 0
		/// 5 keeps the false alarm rate low given the ~N/sigma independent windows searched
		double significance = 5.0;
		/// fraction [0,1] of the tallest peak's height a peak must reach to be kept
		double threshold = 0.0;
		/// minimum width in bins of a run above threshold, negative means max(2,sigma/3)
		int minwidth = -1;
		/// runs separated by fewer than this many bins are merged, negative means the guard size
		int mergegap = -1;
		/// keep only the N most significant peaks, 0 keeps all of them
		int maxpeaks = 0;
		CentroidMethod centroid = CentroidMethod::WEIGHTED;
		/// SNIP windows run from large to small instead of small to large
		bool snipdecreasing = false;
		/// only report peaks whose centroid is within [first,second] (x units)
		std::optional<std::pair<double, double>> range;

		int GetGuard() const {
			return this->guard < 0 ? this->sigma / 2 : this->guard;
		}

		int GetMinWidth() const {
			return this->minwidth < 0 ? std::max(2, this->sigma / 3) : this->minwidth;
		}

		int GetMergeGap() const {
			return this->mergegap < 0 ? this->GetGuard() : this->mergegap;
		}
	};

	struct Peak {
		/// position of the peak in x units
		double centroid = 0.0;
		/// height at the local maximum above the local side band baseline
		double height = 0.0;
		/// largest CFAR significance within the peak
		double significance = 0.0;
		/// raw counts in the bin at the local maximum
		double counts = 0.0;
		/// full width at half maximum in x units, measured on the clipped spectrum
		double fwhm = 0.0;
		/// net counts within centroid +/- 1.27*fwhm (~ +/- 3 sigma) above SNIP + local side band baseline
		double area = 0.0;
		/// poisson uncertainty of the area (gross counts + side band baseline)
		double areaerr = 0.0;
		/// bin index of the local maximum
		size_t maxbin = 0;
		/// first and last bin of the run that crossed the threshold
		size_t firstbin = 0;
		size_t lastbin = 0;
	};

	/// @brief SNIP background estimate using the LLS transform
	/// @param[in] y spectrum counts
	/// @param[in] length largest clipping window half-width in bins, windows run 1..length
	/// @param[in] decreasing run windows from length down to 1 instead
	/// @details Near the edges the window shrinks to what is available so every bin is clipped
	template<class T>
	std::vector<T> SNIPBackground(const std::vector<T>& y, int length, bool decreasing = false) {
		const size_t n = y.size();
		std::vector<T> v(n);
		for (size_t ii = 0; ii < n; ++ii) {
			const T yy = std::max<T>(y[ii], static_cast<T>(0));
			v[ii] = std::log(std::log(std::sqrt(yy + 1) + 1) + 1);
		}
		std::vector<T> w(v);
		for (int it = 0; it < length; ++it) {
			const size_t p = static_cast<size_t>(decreasing ? (length - it) : (it + 1));
			for (size_t ii = 0; ii < n; ++ii) {
				const size_t pp = std::min({p, ii, n - 1 - ii});
				if (pp == 0) {
					w[ii] = v[ii];
					continue;
				}
				w[ii] = std::min<T>(v[ii], (v[ii - pp] + v[ii + pp]) / static_cast<T>(2));
			}
			v.swap(w);
		}
		std::vector<T> bkg(n);
		for (size_t ii = 0; ii < n; ++ii) {
			const T dd = std::exp(std::exp(v[ii]) - 1) - 1;
			bkg[ii] = std::max<T>(dd * dd - 1, static_cast<T>(0));
		}
		return bkg;
	}

	/// @brief Noise scaled CFAR detector on a background subtracted spectrum
	/// @details For bin i the central window covers [i-h, i-h+s-1] with h = s/2, the reference
	/// windows sit guard bins away on each side and are also s bins wide.
	/// response = 2*mid - pre - post on the clipped spectrum,
	/// variance = 4*mid + pre + post on the raw spectrum (Poisson).
	/// Bins where the full kernel does not fit have response = noise = significance = 0.
	template<class T>
	struct CFARKernel {
		std::vector<T> response;
		std::vector<T> noise;
		std::vector<T> significance;

		CFARKernel(const std::vector<T>& clipped, const std::vector<T>& raw, int sigma, int guard) {
			const size_t n = clipped.size();
			this->response.assign(n, 0);
			this->noise.assign(n, 0);
			this->significance.assign(n, 0);
			if (sigma < 1 or guard < 0 or n == 0) {
				return;
			}
			// prefix sums so each window sum is O(1)
			std::vector<double> cs(n + 1, 0.0);
			std::vector<double> rs(n + 1, 0.0);
			for (size_t ii = 0; ii < n; ++ii) {
				cs[ii + 1] = cs[ii] + clipped[ii];
				rs[ii + 1] = rs[ii] + std::max<T>(raw[ii], static_cast<T>(0));
			}
			auto sum = [](const std::vector<double>& s, long lo, long hi) {
				return s[hi + 1] - s[lo];
			};
			const long s = sigma;
			const long g = guard;
			const long h = s / 2;
			const long nn = static_cast<long>(n);
			for (long ii = 0; ii < nn; ++ii) {
				const long midlo = ii - h;
				const long midhi = midlo + s - 1;
				const long prelo = midlo - g - s;
				const long prehi = midlo - g - 1;
				const long postlo = midhi + g + 1;
				const long posthi = postlo + s - 1;
				if (prelo < 0 or posthi >= nn) {
					continue;
				}
				const double resp = 2.0 * sum(cs, midlo, midhi) - sum(cs, prelo, prehi) - sum(cs, postlo, posthi);
				const double var = 4.0 * sum(rs, midlo, midhi) + sum(rs, prelo, prehi) + sum(rs, postlo, posthi);
				const double sd = std::sqrt(std::max(var, 1.0));
				this->response[ii] = static_cast<T>(resp);
				this->noise[ii] = static_cast<T>(sd);
				this->significance[ii] = static_cast<T>(resp / sd);
			}
		}
	};

	/// @brief full SNIP + CFAR pipeline on a single 1D spectrum
	/// @details All intermediate vectors are kept so they can be written out as diagnostics.
	struct PeakLocator {
		Parameters params;
		std::vector<double> x;
		std::vector<double> y;
		std::vector<double> background;
		std::vector<double> clipped;
		/// clipped spectrum smoothed with a boxcar of half width max(1,sigma/4), used for FWHM
		std::vector<double> smoothed;
		std::vector<double> response;
		std::vector<double> noise;
		std::vector<double> significance;
		std::vector<Peak> peaks;
		Status status = Status::OK;

		PeakLocator(const std::vector<double>& xvals, const std::vector<double>& yvals, const Parameters& p)
			: params(p)
			, x(xvals)
			, y(yvals) {
			this->Run();
		}

		/// minimum number of bins needed for the CFAR kernel to fit at least once
		size_t MinimumBins() const {
			return static_cast<size_t>(3 * this->params.sigma + 2 * this->params.GetGuard() + 1);
		}

	private:
		double BinWidth() const {
			if (this->x.size() < 2) {
				return 1.0;
			}
			return (this->x.back() - this->x.front()) / static_cast<double>(this->x.size() - 1);
		}

		void Run() {
			if (this->x.size() != this->y.size() or this->params.sigma < 1 or this->params.length < 1 or this->params.significance < 0.0) {
				this->status = Status::BAD_PARAMETERS;
				return;
			}
			if (this->y.size() < this->MinimumBins()) {
				this->status = Status::TOO_SHORT;
				return;
			}
			bool allzero = std::all_of(this->y.begin(), this->y.end(), [](double v) { return v <= 0.0; });
			if (allzero) {
				this->status = Status::EMPTY_SPECTRUM;
				return;
			}

			this->background = SNIPBackground(this->y, this->params.length, this->params.snipdecreasing);
			this->clipped.resize(this->y.size());
			for (size_t ii = 0; ii < this->y.size(); ++ii) {
				this->clipped[ii] = this->y[ii] - this->background[ii];
			}

			const long sh = std::max(1, this->params.sigma / 4);
			const long nn = static_cast<long>(this->clipped.size());
			this->smoothed.assign(this->clipped.size(), 0.0);
			for (long ii = 0; ii < nn; ++ii) {
				double s = 0.0;
				long num = 0;
				for (long jj = std::max(0L, ii - sh); jj <= std::min(nn - 1, ii + sh); ++jj) {
					s += this->clipped[jj];
					++num;
				}
				this->smoothed[ii] = s / static_cast<double>(num);
			}

			CFARKernel<double> cfar(this->clipped, this->y, this->params.sigma, this->params.GetGuard());
			this->response = std::move(cfar.response);
			this->noise = std::move(cfar.noise);
			this->significance = std::move(cfar.significance);

			this->FindRuns();
			this->FilterPeaks();

			this->status = this->peaks.empty() ? Status::NO_PEAKS : Status::OK;
		}

		bool Above(size_t ii) const {
			if (this->noise[ii] <= 0.0) {
				return false;
			}
			if (this->params.significance > 0.0) {
				return this->significance[ii] > this->params.significance;
			}
			return this->response[ii] > 0.0;
		}

		void FindRuns() {
			// collect [first,last] runs of bins above threshold
			std::vector<std::pair<size_t, size_t>> runs;
			const size_t n = this->y.size();
			size_t ii = 0;
			while (ii < n) {
				if (not this->Above(ii)) {
					++ii;
					continue;
				}
				size_t first = ii;
				while (ii < n and this->Above(ii)) {
					++ii;
				}
				runs.push_back({first, ii - 1});
			}

			// merge runs separated by small gaps (noise dipping below threshold inside a peak)
			std::vector<std::pair<size_t, size_t>> merged;
			const size_t gap = static_cast<size_t>(std::max(0, this->params.GetMergeGap()));
			for (const auto& r : runs) {
				if (not merged.empty() and r.first - merged.back().second - 1 < gap) {
					merged.back().second = r.second;
				} else {
					merged.push_back(r);
				}
			}

			const size_t minwidth = static_cast<size_t>(std::max(1, this->params.GetMinWidth()));
			for (const auto& r : merged) {
				if (r.second - r.first + 1 < minwidth) {
					continue;
				}
				this->peaks.push_back(this->Characterize(r.first, r.second));
			}
		}

		/// mean of the clipped spectrum in the side bands just outside [lo,hi] (x units),
		/// this removes the residual SNIP bias (SNIP follows the lower envelope of the noise)
		std::pair<double, double> SideBand(double lo, double hi, double width) const {
			double sum = 0.0;
			double rawsum = 0.0;
			size_t num = 0;
			for (size_t ii = 0; ii < this->x.size(); ++ii) {
				const double xx = this->x[ii];
				if ((xx < lo and xx >= lo - width) or (xx > hi and xx <= hi + width)) {
					sum += this->clipped[ii];
					rawsum += std::max(this->y[ii], 0.0);
					++num;
				}
			}
			if (num == 0) {
				return {0.0, 0.0};
			}
			return {sum / static_cast<double>(num), rawsum / static_cast<double>(num)};
		}

		/// FWHM by walking out from im on the smoothed clipped spectrum to half height above baseline
		double MeasureFWHM(size_t im, double baseline) const {
			const size_t n = this->smoothed.size();
			const double top = this->smoothed[im];
			if (top <= baseline) {
				return 0.0;
			}
			const double half = baseline + 0.5 * (top - baseline);
			const auto& s = this->smoothed;
			size_t il = im;
			while (il > 0 and s[il - 1] > half) {
				--il;
			}
			double xl = this->x[0];
			if (il > 0) {
				const double f = (s[il] != s[il - 1]) ? (half - s[il - 1]) / (s[il] - s[il - 1]) : 0.5;
				xl = this->x[il - 1] + f * (this->x[il] - this->x[il - 1]);
			}
			size_t ir = im;
			while (ir + 1 < n and s[ir + 1] > half) {
				++ir;
			}
			double xr = this->x[n - 1];
			if (ir + 1 < n) {
				const double f = (s[ir] != s[ir + 1]) ? (s[ir] - half) / (s[ir] - s[ir + 1]) : 0.5;
				xr = this->x[ir] + f * (this->x[ir + 1] - this->x[ir]);
			}
			return xr - xl;
		}

		Peak Characterize(size_t first, size_t last) const {
			Peak pk;
			pk.firstbin = first;
			pk.lastbin = last;
			const size_t n = this->y.size();
			const double bw = this->BinWidth();

			// local maximum of the clipped spectrum within the run
			size_t im = first;
			size_t ims = first;
			for (size_t ii = first; ii <= last; ++ii) {
				if (this->clipped[ii] > this->clipped[im]) {
					im = ii;
				}
				if (this->smoothed[ii] > this->smoothed[ims]) {
					ims = ii;
				}
				pk.significance = std::max(pk.significance, this->significance[ii]);
			}
			pk.maxbin = im;
			pk.counts = this->y[im];

			// centroid
			if (this->params.centroid == CentroidMethod::WEIGHTED) {
				double sw = 0.0;
				double swx = 0.0;
				for (size_t ii = first; ii <= last; ++ii) {
					if (this->clipped[ii] > 0.0) {
						sw += this->clipped[ii];
						swx += this->clipped[ii] * this->x[ii];
					}
				}
				pk.centroid = sw > 0.0 ? swx / sw : this->x[im];
			} else {
				pk.centroid = this->x[im];
				if (im > 0 and im + 1 < n) {
					const double ym = this->clipped[im - 1];
					const double y0 = this->clipped[im];
					const double yp = this->clipped[im + 1];
					const double denom = ym - 2.0 * y0 + yp;
					if (denom < 0.0) {
						const double delta = 0.5 * (ym - yp) / denom;
						if (std::abs(delta) <= 1.0) {
							pk.centroid += delta * bw;
						}
					}
				}
			}

			// FWHM and local baseline, iterate once so the side bands sit outside the peak
			double fwhm = this->MeasureFWHM(ims, 0.0);
			double baseline = 0.0;
			double rawside = 0.0;
			double halfwindow = std::max(1.27 * fwhm, bw);
			for (int iter = 0; iter < 2; ++iter) {
				const double sidewidth = std::max(0.5 * halfwindow, 3.0 * bw);
				std::tie(baseline, rawside) = this->SideBand(pk.centroid - halfwindow, pk.centroid + halfwindow, sidewidth);
				fwhm = this->MeasureFWHM(ims, baseline);
				halfwindow = std::max(1.27 * fwhm, bw);
			}
			pk.fwhm = fwhm;
			pk.height = this->clipped[im] - baseline;

			// net area within centroid +/- 1.27*FWHM (~ +/- 3 sigma for a gaussian) above the local baseline
			double net = 0.0;
			double gross = 0.0;
			size_t inwindow = 0;
			for (size_t ii = 0; ii < n; ++ii) {
				if (std::abs(this->x[ii] - pk.centroid) <= halfwindow) {
					net += this->clipped[ii] - baseline;
					gross += std::max(this->y[ii], 0.0);
					++inwindow;
				}
			}
			const double sidewidth = std::max(0.5 * halfwindow, 3.0 * bw);
			const double nside = std::max(1.0, 2.0 * sidewidth / bw);
			const double ratio = static_cast<double>(inwindow) / nside;
			pk.area = net;
			// gross counts in the window plus the scaled uncertainty of the side band baseline
			pk.areaerr = std::sqrt(gross + ratio * ratio * rawside * nside);
			return pk;
		}

		void FilterPeaks() {
			if (this->params.range.has_value()) {
				const auto [lo, hi] = this->params.range.value();
				this->peaks.erase(std::remove_if(this->peaks.begin(), this->peaks.end(), [lo, hi](const Peak& p) { return p.centroid < lo or p.centroid > hi; }), this->peaks.end());
			}
			this->peaks.erase(std::remove_if(this->peaks.begin(), this->peaks.end(), [](const Peak& p) { return p.height <= 0.0; }), this->peaks.end());
			if (this->params.threshold > 0.0 and not this->peaks.empty()) {
				double maxheight = 0.0;
				for (const auto& p : this->peaks) {
					maxheight = std::max(maxheight, p.height);
				}
				const double cut = this->params.threshold * maxheight;
				this->peaks.erase(std::remove_if(this->peaks.begin(), this->peaks.end(), [cut](const Peak& p) { return p.height < cut; }), this->peaks.end());
			}
			std::sort(this->peaks.begin(), this->peaks.end(), [](const Peak& a, const Peak& b) {
				return a.significance > b.significance;
			});
			if (this->params.maxpeaks > 0 and this->peaks.size() > static_cast<size_t>(this->params.maxpeaks)) {
				this->peaks.resize(static_cast<size_t>(this->params.maxpeaks));
			}
		}
	};
} // namespace PeakFinding

#endif
