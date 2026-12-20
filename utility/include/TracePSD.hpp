#ifndef __TRACE_PSD_HPP__
#define __TRACE_PSD_HPP__

/// @file TracePSD.hpp
/// @brief Pulse shape discrimination value of a digitized pulse.
/// @details
///   1. DigitalCFD gives the baseline, the polarity and the half height point of the leading edge.
///   2. The trace is added up in slices at fixed distances from that point. The edges of the slices
///      may fall between two samples, the sample is then shared between both slices.
///   3. psd = sum(weight * slice) / total, the total is the integral from begin to end.
///   A gate (tail / total) is the same formula with weight 0 before the tail and 1 from there on.
///   Weights that depend on the pulse size are made by GenPSDOptimizer and read from a file.
///   All positions are in trace samples and relative to the half height point.
///   4. llr = ln(likelihood of the psd for a neutron / for a gamma), when the weight file has the bands.
///   The neutron to gamma ratio R of the run is not in it : P(neutron) = 1 / (1 + exp(-llr) / R)

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <fstream>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "DigitalCFD.hpp"
#include "MovingBaseline.hpp"

/// gamma (lower) and neutron (upper) band at one pulse size
struct PSDBand {
	double integral = 0.0; ///< total integral of the pulses
	double mean[2] = {0.0, 0.0};
	double sigma[2] = {0.0, 0.0};
	double background = 0.0; ///< probability per unit of PSD of hits in neither band

	/// -999 when the psd is too far away from both bands
	double LLR(double psd) const {
		constexpr double maxsigma = 5.0;
		double u[2], density[2];
		for (int k = 0; k < 2; ++k) {
			u[k] = (psd - this->mean[k]) / this->sigma[k];
			density[k] = std::exp(-0.5 * u[k] * u[k]) / (this->sigma[k] * std::sqrt(2.0 * M_PI)) + this->background;
		}
		if (not(std::min(std::abs(u[0]), std::abs(u[1])) <= maxsigma)) {
			return -999.0;
		}
		return std::log(density[1] / density[0]);
	}
};

/// weights of the slices, one set per pulse size
struct PSDWeights {
	double begin = 0.0; ///< start of the total
	double end = 0.0; ///< end of the total
	std::vector<double> edges; ///< slice ii is edges[ii] to edges[ii + 1]
	std::vector<double> integrals; ///< total integral each set was made for, ascending
	std::vector<std::vector<double>> weights; ///< [set][slice]
	std::vector<PSDBand> bands; ///< ascending in the integral, empty when there is no llr
	double llrmin = 0.0; ///< smallest total integral with a llr

	static PSDWeights Gate(double begin, double tail, double end) {
		if (not(begin < tail and tail < end)) {
			throw std::runtime_error("PSD gate needs begin < tail < end");
		}
		PSDWeights w;
		w.begin = begin;
		w.end = end;
		w.edges = {begin, tail, end};
		w.integrals = {1.0};
		w.weights = {{0.0, 1.0}};
		return w;
	}

	void Check() const {
		if (not(this->begin < this->end) or this->edges.size() < 2 or this->integrals.empty() or this->integrals.size() != this->weights.size()) {
			throw std::runtime_error("PSD weights are incomplete");
		}
		if (not std::is_sorted(this->edges.begin(), this->edges.end()) or not std::is_sorted(this->integrals.begin(), this->integrals.end()) or this->integrals.front() <= 0.0) {
			throw std::runtime_error("PSD weights : edges and integrals must be positive and ascending");
		}
		for (const auto& w : this->weights) {
			if (w.size() + 1 != this->edges.size()) {
				throw std::runtime_error("PSD weights : every range needs one weight per slice");
			}
		}
		double last = 0.0;
		for (const auto& b : this->bands) {
			if (not(b.integral > last and b.mean[0] < b.mean[1] and b.sigma[0] > 0.0 and b.sigma[1] > 0.0 and b.background > 0.0)) {
				throw std::runtime_error("PSD bands : integrals must be ascending, the neutron band above the gamma band, sigma and background positive");
			}
			last = b.integral;
		}
	}

	/// The bands at a total integral. The means change linearly with the logarithm of the total, the logarithm of
	/// the widths as well. Below the first one the widths go on like between the first two, above the last one
	/// nothing changes.
	PSDBand BandAt(double total) const {
		size_t hi = 0;
		while (hi < this->bands.size() and this->bands[hi].integral < total) {
			++hi;
		}
		if (hi == this->bands.size() or this->bands.size() == 1) {
			return this->bands.back();
		}
		const bool below = hi == 0;
		hi = std::max<size_t>(hi, 1);
		const auto& a = this->bands[hi - 1];
		const auto& b = this->bands[hi];
		const double f = std::log(total / a.integral) / std::log(b.integral / a.integral);
		PSDBand r = a;
		r.integral = total;
		for (int k = 0; k < 2; ++k) {
			r.sigma[k] = a.sigma[k] * std::pow(b.sigma[k] / a.sigma[k], f);
			if (not below) {
				r.mean[k] = a.mean[k] + f * (b.mean[k] - a.mean[k]);
			}
		}
		if (not below) {
			r.background = a.background + f * (b.background - a.background);
		}
		return r;
	}

	/// -999 when there are no bands, the pulse is too small or the psd is in neither band
	double LLR(double psd, double total) const {
		if (this->bands.empty() or not(total >= this->llrmin) or not(total > 0.0)) {
			return -999.0;
		}
		return this->BandAt(total).LLR(psd);
	}

	/// the file also holds the settings the weights were made with
	struct FileSettings {
		int step = 1;
		int baseline = 0;
		size_t min = 0;
		size_t max = 0;
		size_t cmahalfwidth = 0; ///< 0 : mean of the first samples, otherwise a moving baseline (MovingBaseline.hpp)
		float cmathreshold = 0.0f;
	};

	void Write(const std::string& filename, const FileSettings& s, const std::string& comment) const {
		this->Check();
		std::ofstream out(filename);
		if (not out.is_open()) {
			throw std::runtime_error("unable to open " + filename + " for writing");
		}
		out.precision(8);
		out << "# " << comment << "\n";
		out << "# positions in trace samples from the half height point, 'range' lines : total integral, one weight per slice\n";
		out << "step " << s.step << "\nbaseline " << s.baseline << "\nmin " << s.min << "\nmax " << s.max << "\n";
		if (s.cmahalfwidth > 0) {
			out << "cma " << s.cmahalfwidth << " " << s.cmathreshold << "\n";
		}
		out << "begin " << this->begin << "\nend " << this->end << "\nedges";
		for (double e : this->edges) {
			out << " " << e;
		}
		out << "\n";
		for (size_t ii = 0; ii < this->integrals.size(); ++ii) {
			out << "range " << this->integrals[ii];
			for (double w : this->weights[ii]) {
				out << " " << w;
			}
			out << "\n";
		}
		if (not this->bands.empty()) {
			out << "# 'band' lines : total integral, gamma mean and sigma, neutron mean and sigma, background per unit of PSD\n";
			out << "llrmin " << this->llrmin << "\n";
			for (const auto& b : this->bands) {
				out << "band " << b.integral << " " << b.mean[0] << " " << b.sigma[0] << " " << b.mean[1] << " " << b.sigma[1] << " " << b.background << "\n";
			}
		}
		if (not out.good()) {
			throw std::runtime_error("unable to write " + filename);
		}
	}

	static PSDWeights Read(const std::string& filename, FileSettings& s) {
		std::ifstream in(filename);
		if (not in.is_open()) {
			throw std::runtime_error("unable to open PSD weight file " + filename);
		}
		PSDWeights w;
		std::string line;
		while (std::getline(in, line)) {
			std::istringstream ss(line.substr(0, line.find('#')));
			std::string key;
			if (not(ss >> key)) {
				continue;
			}
			std::vector<double> vals;
			double v;
			while (ss >> v) {
				vals.push_back(v);
			}
			if (not ss.eof() or vals.empty()) {
				throw std::runtime_error("can't read this line of the PSD weight file " + filename + " : " + line);
			}
			if (key == "step") {
				s.step = static_cast<int>(vals[0]);
			} else if (key == "baseline") {
				s.baseline = static_cast<int>(vals[0]);
			} else if (key == "min") {
				s.min = static_cast<size_t>(vals[0]);
			} else if (key == "max") {
				s.max = static_cast<size_t>(vals[0]);
			} else if (key == "cma" and vals.size() == 2 and vals[0] >= 1.0 and vals[1] > 0.0) {
				s.cmahalfwidth = static_cast<size_t>(vals[0]);
				s.cmathreshold = static_cast<float>(vals[1]);
			} else if (key == "begin") {
				w.begin = vals[0];
			} else if (key == "end") {
				w.end = vals[0];
			} else if (key == "edges") {
				w.edges = vals;
			} else if (key == "range") {
				w.integrals.push_back(vals[0]);
				w.weights.emplace_back(vals.begin() + 1, vals.end());
			} else if (key == "llrmin") {
				w.llrmin = vals[0];
			} else if (key == "band" and vals.size() == 6) {
				PSDBand b;
				b.integral = vals[0];
				b.mean[0] = vals[1];
				b.sigma[0] = vals[2];
				b.mean[1] = vals[3];
				b.sigma[1] = vals[4];
				b.background = vals[5];
				w.bands.push_back(b);
			} else {
				throw std::runtime_error("unknown entry " + key + " in the PSD weight file " + filename);
			}
		}
		w.Check();
		return w;
	}
};

/// running sum of a baseline subtracted trace, and the half height point in it
struct PulseIntegral {
	std::vector<float> sum; ///< sum[ii] = integral of the first ii used samples
	double crossing = 0.0; ///< half height point in used samples
	int step = 1; ///< trace samples per used sample

	/// integral from a to b, trace samples from the half height point
	double Integral(double a, double b) const {
		return this->step * (this->At(b) - this->At(a));
	}

	/// is a to b inside of the trace
	bool Contains(double a, double b) const {
		return this->crossing + a / this->step >= 0.0 and this->crossing + b / this->step <= static_cast<double>(this->sum.size() - 1);
	}

	/// false when the total is not positive
	bool Evaluate(const PSDWeights& w, double& psd, double& total) const {
		total = this->Integral(w.begin, w.end);
		if (not(total > 0.0)) {
			return false;
		}
		// between two sets the weights change linearly with the logarithm of the total
		size_t hi = std::upper_bound(w.integrals.begin(), w.integrals.end(), total) - w.integrals.begin();
		size_t lo = hi > 0 ? hi - 1 : 0;
		hi = std::min(hi, w.integrals.size() - 1);
		double f = lo == hi ? 0.0 : std::log(total / w.integrals[lo]) / std::log(w.integrals[hi] / w.integrals[lo]);
		const auto& wlo = w.weights[lo];
		const auto& whi = w.weights[hi];
		double s = 0.0;
		double last = this->At(w.edges.front());
		for (size_t ii = 0; ii < wlo.size(); ++ii) {
			double next = this->At(w.edges[ii + 1]);
			s += (wlo[ii] + f * (whi[ii] - wlo[ii])) * (next - last);
			last = next;
		}
		psd = this->step * s / total;
		return true;
	}

private:
	double At(double pos) const {
		double p = this->crossing + pos / this->step;
		if (p <= 0.0) {
			return 0.0;
		}
		if (p >= static_cast<double>(this->sum.size() - 1)) {
			return static_cast<double>(this->sum.back());
		}
		size_t ii = static_cast<size_t>(p);
		return this->sum[ii] + (p - static_cast<double>(ii)) * (this->sum[ii + 1] - this->sum[ii]);
	}
};

class TracePSD {
public:
	enum Status {
		OK = 0,
		NO_TRACE = 1,
		NO_CROSSING = 2, ///< no pulse above the noise in the search window
		OUTSIDE = 3 ///< the slices don't fit in the trace, or the total is not positive
	};

	/// @param[in] baseline samples at the start of the trace used for the baseline
	/// @param[in] lo,hi the peak is searched in [lo, hi)
	/// @param[in] step use every step-th sample, 2 when the digitizer software wrote every value twice
	/// @param[in] threshold minimum peak height above the baseline
	/// @param[in] polarity +1, -1 or 0 (sign of the largest deviation)
	TracePSD(const PSDWeights& w, int baseline, size_t lo, size_t hi, int step = 1, double threshold = 0.0, int polarity = 0)
		: cfd(0.5, 1, step > 0 ? baseline / step : 0, polarity)
		, weights(w)
		, lo(lo)
		, hi(hi)
		, threshold(threshold)
		, psd(-999.0)
		, total(0.0)
		, llr(-999.0)
		, cmahalfwidth(0)
		, cmathreshold(0.0f) {
		this->weights.Check();
		this->pulse.step = step;
		if (step < 1 or this->cfd.blen < 1 or hi <= lo) {
			throw std::runtime_error("TracePSD needs step >= 1, baseline >= step and min < max");
		}
		this->lo /= step;
		this->hi = (hi + step - 1) / step;
	}

	/// Use a moving baseline (MovingBaseline.hpp) in Load and Run and not the mean of the first samples.
	/// These are still used for the noise and for the polarity.
	void SetCMA(size_t halfwidth, float rejectthreshold) {
		this->cmahalfwidth = halfwidth;
		this->cmathreshold = rejectthreshold;
	}

	/// baseline, half height point and running sum, without the PSD value
	template<class U>
	Status Load(const std::vector<U>& trace) {
		if (this->cmahalfwidth > 0) {
			return this->LoadCMA(trace);
		}
		if (not this->SelectSamples(trace)) {
			return NO_TRACE;
		}
		if (not this->cfd.RunFilter(this->used, this->lo, this->hi, this->threshold)) {
			return NO_CROSSING;
		}
		this->SumUp();
		return OK;
	}

	template<class U>
	Status Run(const std::vector<U>& trace) {
		auto status = this->Load(trace);
		return status == OK ? this->Evaluate() : status;
	}

	/// The same for a trace with the baseline already subtracted and a positive pulse (from the WaveformAnalyzer)
	/// @param[in] sigma standard deviation of the baseline
	template<class U>
	Status RunSubtracted(const std::vector<U>& trace, double sigma) {
		auto status = this->LoadSubtracted(trace, sigma);
		return status == OK ? this->Evaluate() : status;
	}

	double GetPSD() const { return this->psd; }
	double GetTotal() const { return this->total; }
	double GetLLR() const { return this->llr; }
	const PulseIntegral& GetPulse() const { return this->pulse; }
	const DigitalCFD<float>& GetCFD() const { return this->cfd; }

private:
	template<class U>
	Status LoadSubtracted(const std::vector<U>& trace, double sigma) {
		if (not this->SelectSamples(trace)) {
			return NO_TRACE;
		}
		if (not this->cfd.RunSubtracted(this->used, sigma, this->lo, this->hi, this->threshold)) {
			return NO_CROSSING;
		}
		this->SumUp();
		return OK;
	}

	/// the same as the Baseline (from sample 0 on) and CMA nodes of the WaveformAnalyzer
	template<class U>
	Status LoadCMA(const std::vector<U>& trace) {
		if (not this->SelectSamples(trace)) {
			return NO_TRACE;
		}
		const size_t n = static_cast<size_t>(this->cfd.blen * this->pulse.step);
		if (n > trace.size()) {
			return NO_CROSSING;
		}
		const double mean = std::accumulate(trace.begin(), trace.begin() + n, 0.0) / static_cast<double>(n);
		double sum2 = 0.0;
		for (size_t ii = 0; ii < n; ++ii) {
			const double diff = static_cast<double>(trace[ii]) - mean;
			sum2 += diff * diff;
		}
		const double sigma = n > 1 ? std::sqrt(sum2 / static_cast<double>(n - 1)) : 0.0;
		int polarity = this->cfd.polarity;
		if (polarity == 0) {
			const auto [lowest, highest] = std::minmax_element(trace.begin(), trace.end());
			polarity = mean - static_cast<double>(*lowest) > static_cast<double>(*highest) - mean ? -1 : 1;
		}
		if (not SubtractMovingBaseline(trace, this->cmahalfwidth, this->cmathreshold, polarity, this->subtracted)) {
			return NO_CROSSING;
		}
		return this->LoadSubtracted(this->subtracted, sigma);
	}

	/// resets the results and keeps every step-th sample, false without a trace
	template<class U>
	bool SelectSamples(const std::vector<U>& trace) {
		this->psd = -999.0;
		this->total = 0.0;
		this->llr = -999.0;
		const size_t step = static_cast<size_t>(this->pulse.step);
		this->used.clear();
		for (size_t ii = 0; ii < trace.size(); ii += step) {
			this->used.push_back(static_cast<float>(trace[ii]));
		}
		return not trace.empty();
	}

	/// half height point and running sum of the baseline subtracted trace
	void SumUp() {
		this->pulse.crossing = this->cfd.crossing;
		this->pulse.sum.resize(this->used.size() + 1);
		double s = 0.0;
		this->pulse.sum[0] = 0.0f;
		for (size_t ii = 0; ii < this->used.size(); ++ii) {
			s += this->cfd.bltrace[ii];
			this->pulse.sum[ii + 1] = static_cast<float>(s);
		}
	}

	Status Evaluate() {
		if (not this->pulse.Contains(std::min(this->weights.begin, this->weights.edges.front()), std::max(this->weights.end, this->weights.edges.back())) or not this->pulse.Evaluate(this->weights, this->psd, this->total)) {
			this->psd = -999.0;
			return OUTSIDE;
		}
		this->llr = this->weights.LLR(this->psd, this->total);
		return OK;
	}

	DigitalCFD<float> cfd;
	PulseIntegral pulse;
	PSDWeights weights;
	size_t lo;
	size_t hi;
	double threshold;
	double psd;
	double total;
	double llr;
	size_t cmahalfwidth; ///< 0 without a moving baseline
	float cmathreshold;
	std::vector<float> used;
	std::vector<float> subtracted; ///< only with a moving baseline
};

#endif
