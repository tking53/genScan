#ifndef __PILEUP_FINDER_HPP__
#define __PILEUP_FINDER_HPP__

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

/// Other pulses in a trace, found by PileupFinder
struct PileupResult {
	static constexpr size_t MaxStored = 4;

	PileupResult() {
		this->Reset();
	}

	void Reset() {
		this->after = -1;
		this->before = 0;
		this->crossing = -1.0f;
		this->height = 0.0f;
		this->distance.fill(-1.0f);
		this->ratio.fill(0.0f);
	}

	/// @brief false when the trace was not searched or had no main pulse
	bool Found() const {
		return this->after >= 0;
	}

	/// @brief number of other pulses, before and after the main one, -1 when there is no main pulse
	int Total() const {
		return this->after < 0 ? -1 : this->after + this->before;
	}

	int after; ///< pulses after the main pulse, -1 when there is no main pulse
	int before; ///< pulses that start before the main pulse, it may sit on their tail
	float crossing; ///< sample where the filter of the main pulse goes above the threshold
	float height; ///< highest filter value of the main pulse (ADC)
	std::array<float, MaxStored> distance; ///< samples from the main pulse to the first pulses after it
	std::array<float, MaxStored> ratio; ///< their highest filter value (above the expected shape) / the one of the main pulse
};

/// Settings of PileupFinder, and the shape of the filter after the main pulse learned by GenPileupTester.
/// Without a shape (empty mean) the filter itself is compared with the threshold after the main pulse.
struct PileupShape {
	PileupShape() {
		this->step = 1;
		this->rise = 2;
		this->gap = 2;
		this->lo = 0;
		this->hi = 1000000;
		this->k = 5.0;
		this->noise = 0.0;
		this->photon = 0.0;
	}

	size_t step; ///< use every step-th sample, positions are in samples of the trace
	size_t rise; ///< samples in each of the two means of the filter
	size_t gap; ///< samples between them
	size_t lo; ///< window for the start of the main pulse [lo, hi), samples of the trace
	size_t hi;
	double k; ///< threshold in units of the noise
	double noise; ///< noise of the filter (ADC), 0 : from the standard deviation of the baseline of each trace
	double photon; ///< variance of a sample per ADC of signal (ADC)
	std::vector<float> mean; ///< filter / its highest value of the main pulse, at 1, 2, ... used samples after that highest value
	std::vector<float> spread; ///< pulse to pulse variation of mean (standard deviation, same units)

	/// @brief error for settings that can't work
	void Check() const {
		if (this->rise < 1 or this->step < 1 or not(this->k > 0.0) or this->photon < 0.0 or this->noise < 0.0 or this->hi <= this->lo or this->mean.size() != this->spread.size()) {
			throw std::invalid_argument("PileupFinder needs rise >= 1, step >= 1, k > 0, photon >= 0, noise >= 0, min < max and a spread for every value of the shape");
		}
	}

	void Write(const std::string& filename, const std::string& comment) const {
		std::ofstream out(filename);
		if (not out) {
			throw std::runtime_error("unable to write " + filename);
		}
		out.precision(8);
		out << "# " << comment << "\n";
		out << "# shape : filter after its highest value / that value, spread : its standard deviation from pulse to pulse\n";
		out << "step " << this->step << "\nrise " << this->rise << "\ngap " << this->gap << "\nmin " << this->lo << "\nmax " << this->hi << "\n";
		out << "k " << this->k << "\nnoise " << this->noise << "\nphoton " << this->photon << "\nshape";
		for (float v : this->mean) {
			out << " " << v;
		}
		out << "\nspread";
		for (float v : this->spread) {
			out << " " << v;
		}
		out << "\n";
	}

	static PileupShape Read(const std::string& filename) {
		std::ifstream in(filename);
		if (not in) {
			throw std::runtime_error("unable to open the pileup shape file " + filename);
		}
		PileupShape s;
		std::string line;
		while (std::getline(in, line)) {
			if (line.empty() or line[0] == '#') {
				continue;
			}
			std::istringstream ss(line);
			std::string key;
			ss >> key;
			std::vector<double> vals;
			double v;
			while (ss >> v) {
				vals.push_back(v);
			}
			if (key == "shape" or key == "spread") {
				auto& dest = key == "shape" ? s.mean : s.spread;
				dest.assign(vals.begin(), vals.end());
				continue;
			}
			if (vals.size() != 1) {
				throw std::runtime_error("wrong line in the pileup shape file " + filename + " : " + line);
			}
			if (key == "step") {
				s.step = static_cast<size_t>(vals[0]);
			} else if (key == "rise") {
				s.rise = static_cast<size_t>(vals[0]);
			} else if (key == "gap") {
				s.gap = static_cast<size_t>(vals[0]);
			} else if (key == "min") {
				s.lo = static_cast<size_t>(vals[0]);
			} else if (key == "max") {
				s.hi = static_cast<size_t>(vals[0]);
			} else if (key == "k") {
				s.k = vals[0];
			} else if (key == "noise") {
				s.noise = vals[0];
			} else if (key == "photon") {
				s.photon = vals[0];
			} else {
				throw std::runtime_error("unknown entry " + key + " in the pileup shape file " + filename);
			}
		}
		s.Check();
		return s;
	}
};

/// Finds pulses in a baseline subtracted trace with a positive pulse.
/// A difference filter (mean of rise samples minus the mean of rise samples gap samples earlier) is compared with
/// k times its noise : the electronic noise plus photon statistics, var(sample) = noise^2 + photon * signal.
/// The highest pulse that starts in [min, max) is the main pulse, the pulses that start before it are counted in before.
/// After its highest filter value the expected shape (scaled to the main pulse) is subtracted, and the threshold is
/// raised by k times its spread, so reflections and undershoots of every pulse are not taken for other pulses.
/// A pulse ends when the filter drops below half of the threshold.
/// Used by the Pileup node of the WaveformAnalyzer and by GenPileupTester.
class PileupFinder {
public:
	explicit PileupFinder(const PileupShape& shape)
		: settings(shape)
		, maintop(0) {
		this->settings.Check();
	}

	const PileupShape& GetSettings() const {
		return this->settings;
	}

	/// @brief samples a trace needs at least
	size_t GetMinLength() const {
		return std::max(this->settings.lo + 1, (2 * this->settings.rise + this->settings.gap + 1) * this->settings.step);
	}

	/// @param[in] trace baseline subtracted, positive pulse
	/// @param[in] sigma standard deviation of the baseline, used when the noise is 0
	template<class U>
	const PileupResult& Run(const std::vector<U>& trace, double sigma) {
		const auto& s = this->settings;
		this->result.Reset();
		this->maintop = 0;
		const size_t n = trace.size() / s.step;
		this->filter.assign(n, 0.0f);
		this->threshold.assign(n, 0.0f);
		this->expected.assign(n, 0.0f);
		this->pulses.clear();
		if (n <= 2 * s.rise + s.gap) {
			return this->result;
		}
		this->sums.resize(n + 1);
		this->sums[0] = 0.0;
		for (size_t jj = 0; jj < n; ++jj) {
			this->sums[jj + 1] = this->sums[jj] + static_cast<double>(trace[jj * s.step]);
		}
		const double r = static_cast<double>(s.rise);
		const double noisevar = s.noise > 0.0 ? s.noise * s.noise : 2.0 * sigma * sigma / r;
		const size_t first = s.rise + s.gap;
		const size_t last = n - s.rise + 1; // filter exists for [first, last)
		for (size_t jj = first; jj < last; ++jj) {
			const double later = (this->sums[jj + s.rise] - this->sums[jj]) / r;
			const double earlier = (this->sums[jj - s.gap] - this->sums[jj - s.gap - s.rise]) / r;
			this->filter[jj] = static_cast<float>(later - earlier);
			this->threshold[jj] = static_cast<float>(s.k * std::sqrt(noisevar + s.photon * (std::max(0.0, later) + std::max(0.0, earlier)) / r));
		}
		this->FindPulses(first, last);

		// the main pulse
		const size_t mainlo = (s.lo + s.step - 1) / s.step;
		const size_t mainhi = (s.hi + s.step - 1) / s.step;
		const Pulse* main = nullptr;
		for (const auto& p : this->pulses) {
			if (p.start >= mainlo and p.start < mainhi and (main == nullptr or p.top > main->top)) {
				main = &p;
			}
		}
		if (main == nullptr) {
			return this->result;
		}
		const Pulse mainpulse = *main;
		this->maintop = mainpulse.toppos;
		this->result.after = 0;
		this->result.crossing = static_cast<float>(mainpulse.start * s.step);
		this->result.height = mainpulse.top;
		for (const auto& p : this->pulses) {
			if (p.start < mainpulse.start) {
				++(this->result.before);
			}
		}

		// after the main pulse : without a shape the pulses found above, with one the filter minus the expected shape
		size_t from = mainpulse.end;
		if (not s.mean.empty()) {
			// noise moves the highest value by a sample in small pulses, the shape is placed where it fits best
			size_t top = mainpulse.toppos;
			double best = -1.0;
			for (size_t cand = mainpulse.toppos > mainpulse.start ? mainpulse.toppos - 1 : mainpulse.toppos; cand <= mainpulse.toppos + 1; ++cand) {
				double sse = 0.0;
				for (size_t off = 0; off < std::min<size_t>(AlignLength, s.mean.size()) and cand + 1 + off < last; ++off) {
					const double diff = this->filter[cand + 1 + off] - mainpulse.top * s.mean[off];
					sse += diff * diff;
				}
				if (best < 0.0 or sse < best) {
					best = sse;
					top = cand;
				}
			}
			from = top + 1;
			for (size_t jj = from; jj < last; ++jj) {
				const size_t off = jj - top - 1;
				if (off < s.mean.size()) {
					const double expect = mainpulse.top * s.mean[off];
					const double spr = s.k * mainpulse.top * s.spread[off];
					this->expected[jj] = static_cast<float>(expect);
					this->filter[jj] -= static_cast<float>(expect);
					this->threshold[jj] = static_cast<float>(std::sqrt(this->threshold[jj] * this->threshold[jj] + spr * spr));
				}
			}
			this->FindPulses(from, last);
		}
		for (const auto& p : this->pulses) {
			if (p.start < from) {
				continue;
			}
			const auto idx = static_cast<size_t>(this->result.after);
			if (idx < PileupResult::MaxStored) {
				this->result.distance[idx] = static_cast<float>(p.start * s.step) - this->result.crossing;
				this->result.ratio[idx] = p.top / mainpulse.top;
			}
			++(this->result.after);
		}
		return this->result;
	}

	const PileupResult& GetResult() const {
		return this->result;
	}
	/// values of the last trace, one per used sample : the filter (minus the expected shape after the main pulse),
	/// the threshold, and the expected shape
	const std::vector<float>& GetFilter() const {
		return this->filter;
	}
	const std::vector<float>& GetThreshold() const {
		return this->threshold;
	}
	const std::vector<float>& GetExpected() const {
		return this->expected;
	}

	/// used sample with the highest filter value of the main pulse of the last trace, 0 without one
	size_t GetMainTop() const {
		return this->maintop;
	}

private:
	static constexpr size_t AlignLength = 8; ///< used samples after the highest value that place the shape

	struct Pulse {
		size_t start; ///< used sample where the filter goes above the threshold
		size_t end; ///< first used sample below half of the threshold
		size_t toppos;
		float top;
	};

	/// fills pulses with the parts of [from, to) above the threshold
	void FindPulses(size_t from, size_t to) {
		this->pulses.clear();
		bool inside = false;
		Pulse p{0, 0, 0, 0.0f};
		for (size_t jj = from; jj < to; ++jj) {
			const float d = this->filter[jj];
			if (not inside) {
				if (d > this->threshold[jj]) {
					inside = true;
					p = Pulse{jj, jj, jj, d};
				}
			} else if (d < 0.5f * this->threshold[jj]) {
				inside = false;
				p.end = jj;
				this->pulses.push_back(p);
			} else if (d > p.top) {
				p.top = d;
				p.toppos = jj;
			}
		}
		if (inside) {
			p.end = to;
			this->pulses.push_back(p);
		}
	}

	PileupShape settings;
	PileupResult result;
	std::vector<double> sums;
	std::vector<float> filter;
	std::vector<float> threshold;
	std::vector<float> expected;
	std::vector<Pulse> pulses;
	size_t maintop;
};

#endif
