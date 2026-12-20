#ifndef __DIGITAL_CFD_HPP__
#define __DIGITAL_CFD_HPP__

/// @file DigitalCFD.hpp
/// @brief Fraction of peak digital constant fraction timing of a digitized pulse.
/// @details
///   1. The baseline (mean and standard deviation of the first blen samples) is subtracted.
///   2. The trace is made positive going (polarity +1/-1, or 0 = sign of the largest deviation).
///   3. An m sample trailing moving average reduces the noise; it delays the pulse by (m-1)/2
///      samples, which is removed from the result so the time does not depend on m.
///   4. The peak is the largest sample inside [lo, hi).
///   5. The crossing is the last point before the peak where the pulse rises through
///      fraction * peak, linearly interpolated between the two samples around it.
///   The crossing is in samples from the start of the trace. CFDCorrectedTime turns it into an
///   absolute time : timestamp - tracedelay + crossing * ns/sample + offset.

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <vector>

template<class T>
struct DigitalCFD {
	double fraction; ///< constant fraction of the peak, 0 < fraction < 1
	int average; ///< samples in the trailing moving average (1 = none)
	int blen; ///< samples at the start of the trace used for the baseline
	int polarity; ///< +1 positive pulses, -1 negative pulses, 0 decide from the largest deviation

	// buffers and results of the last call, public like TrapezoidFilter so tools can dump them
	std::vector<T> bltrace; ///< baseline subtracted, polarity corrected trace
	std::vector<T> smoothed; ///< bltrace after the moving average
	double baseline = 0.0;
	double baselinesigma = 0.0;
	double peak = 0.0; ///< peak height of the smoothed trace above the baseline
	size_t peakidx = 0;
	double crossing = -1.0; ///< samples from the start of the trace, moving average delay removed
	int usedpolarity = 1;

	DigitalCFD(double f, int m, int b, int pol = 0)
		: fraction(f)
		, average(m)
		, blen(b)
		, polarity(pol) {
	}
	~DigitalCFD() = default;
	DigitalCFD(const DigitalCFD&) = default;
	DigitalCFD(DigitalCFD&&) = default;
	DigitalCFD& operator=(const DigitalCFD&) = default;
	DigitalCFD& operator=(DigitalCFD&&) = default;

	/// @return true when a crossing was found, the result is in this->crossing
	/// @param[in] trace the raw samples
	/// @param[in] lo,hi the peak is searched in [lo, hi) (hi is clamped to the trace length)
	/// @param[in] minpeak the peak must be at least max(minpeak, 5 * baseline sigma)
	template<class U>
	bool RunFilter(const std::vector<U>& trace, size_t lo = 0, size_t hi = std::numeric_limits<size_t>::max(), double minpeak = 0.0) {
		this->crossing = -1.0;
		this->peak = 0.0;
		this->peakidx = 0;
		const size_t n = trace.size();
		hi = std::min(hi, n);
		if (this->blen < 1 or static_cast<size_t>(this->blen) >= n or this->average < 1 or lo >= hi or not(this->fraction > 0.0 and this->fraction < 1.0)) {
			return false;
		}
		double sum = 0.0;
		double sum2 = 0.0;
		for (int ii = 0; ii < this->blen; ++ii) {
			double v = static_cast<double>(trace[ii]);
			sum += v;
			sum2 += v * v;
		}
		this->baseline = sum / this->blen;
		this->baselinesigma = std::sqrt(std::max(sum2 / this->blen - this->baseline * this->baseline, 0.0));

		this->bltrace.resize(n);
		double largest = 0.0;
		for (size_t ii = 0; ii < n; ++ii) {
			double v = static_cast<double>(trace[ii]) - this->baseline;
			this->bltrace[ii] = static_cast<T>(v);
			if (std::abs(v) > std::abs(largest)) {
				largest = v;
			}
		}
		this->usedpolarity = this->polarity != 0 ? (this->polarity > 0 ? 1 : -1) : (largest < 0.0 ? -1 : 1);
		if (this->usedpolarity < 0) {
			for (auto& v : this->bltrace) {
				v = -v;
			}
		}

		return this->FindCrossing(lo, hi, minpeak);
	}

	/// The same for a trace with the baseline already subtracted and a positive pulse (from the WaveformAnalyzer)
	/// @param[in] sigma standard deviation of the baseline
	template<class U>
	bool RunSubtracted(const std::vector<U>& trace, double sigma, size_t lo = 0, size_t hi = std::numeric_limits<size_t>::max(), double minpeak = 0.0) {
		this->crossing = -1.0;
		this->peak = 0.0;
		this->peakidx = 0;
		hi = std::min(hi, trace.size());
		if (this->average < 1 or lo >= hi or not(this->fraction > 0.0 and this->fraction < 1.0)) {
			return false;
		}
		this->baseline = 0.0;
		this->baselinesigma = sigma;
		this->usedpolarity = 1;
		this->bltrace.assign(trace.begin(), trace.end());
		return this->FindCrossing(lo, hi, minpeak);
	}

private:
	/// steps 3 to 5 on bltrace
	bool FindCrossing(size_t lo, size_t hi, double minpeak) {
		const size_t n = this->bltrace.size();
		// trailing moving average, the first samples average what is available
		this->smoothed.resize(n);
		double run = 0.0;
		for (size_t ii = 0; ii < n; ++ii) {
			run += static_cast<double>(this->bltrace[ii]);
			if (ii >= static_cast<size_t>(this->average)) {
				run -= static_cast<double>(this->bltrace[ii - this->average]);
			}
			size_t cnt = std::min(ii + 1, static_cast<size_t>(this->average));
			this->smoothed[ii] = static_cast<T>(run / static_cast<double>(cnt));
		}

		auto it = std::max_element(this->smoothed.begin() + lo, this->smoothed.begin() + hi);
		this->peakidx = static_cast<size_t>(std::distance(this->smoothed.begin(), it));
		this->peak = static_cast<double>(*it);
		if (not(this->peak > 0.0) or this->peak < std::max(minpeak, 5.0 * this->baselinesigma)) {
			return false;
		}
		const double level = this->fraction * this->peak;
		for (size_t ii = this->peakidx; ii > lo; --ii) {
			double below = static_cast<double>(this->smoothed[ii - 1]);
			double above = static_cast<double>(this->smoothed[ii]);
			if (below < level and above >= level) {
				this->crossing = static_cast<double>(ii - 1) + (level - below) / (above - below) - 0.5 * (this->average - 1);
				return true;
			}
		}
		return false;
	}
};

/// absolute time of the crossing : the trace starts tracedelayns before the timestamp
inline double CFDCorrectedTime(double timestamp, double tracedelayns, double nspersample, double crossing, double offset = 0.0) {
	return timestamp - tracedelayns + crossing * nspersample + offset;
}

#endif
