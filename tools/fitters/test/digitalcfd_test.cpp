// Test of DigitalCFD.hpp (the TimingAnalyzer's fraction of peak digital CFD).
// Exact cases: a linear ramp gives the analytic crossing for both polarities and any moving
// average length, flat traces and windows without the pulse are rejected.
// Simulated digitizer: double exponential pulses with a Gaussian anti-alias, white noise, integer
// ADC values, a timestamp quantized to the FPGA tick (8 ns at 250 MHz, 10 ns at 500 MHz) and a trace
// starting TraceDelay before it. The CFD corrected time must recover the true pulse time to well
// below a sample, independent of where the pulse falls within a tick and of its amplitude.

#include <cmath>
#include <cstdint>
#include <cstdio>
#include <vector>

#include "DigitalCFD.hpp"

namespace {
	int failures = 0;

	void Check(bool ok, const char* what) {
		if (not ok) {
			++failures;
			std::printf("FAIL : %s\n", what);
		}
	}

	struct RNG {
		uint64_t s;
		double U() {
			s = s * 6364136223846793005ULL + 1442695040888963407ULL;
			return ((s >> 11) + 0.5) / 9007199254740992.0;
		}
		double G() { return std::sqrt(-2.0 * std::log(U())) * std::cos(2.0 * M_PI * U()); }
	};

	/// unit peak double exponential pulse starting at t = 0, smoothed by a Gaussian of sigma (ns)
	struct Pulse {
		double rise;
		double decay;
		double sigma;
		double norm = 1.0;
		double Raw(double t) const { return t <= 0.0 ? 0.0 : std::exp(-t / this->decay) - std::exp(-t / this->rise); }
		double At(double t) const {
			double s = 0.0;
			double w = 0.0;
			const int n = 40;
			for (int i = -n; i <= n; ++i) {
				double x = 4.0 * this->sigma * i / n;
				double g = std::exp(-0.5 * x * x / (this->sigma * this->sigma));
				s += g * this->Raw(t - x);
				w += g;
			}
			return s / w / this->norm;
		}
		void Normalise() {
			double m = 0.0;
			for (double t = 0.0; t < 5.0 * this->decay; t += 0.05) {
				m = std::max(m, this->At(t));
			}
			this->norm *= m;
		}
	};

	struct Digitizer {
		double dt; ///< ns per sample
		double tick; ///< timestamp tick in ns
		int delay; ///< trace delay in samples
		int length;
		double noise;
		double threshold; ///< trigger threshold (ADC)
	};

	/// one event : the timestamp is the tick holding the first sample over threshold, the trace starts delay samples before it
	double MakeEvent(const Digitizer& d, const Pulse& p, double amp, int polarity, double ttrue, RNG& rng, std::vector<uint16_t>& trace) {
		const double base = polarity < 0 ? 12000.0 : 1000.0;
		int m = static_cast<int>(std::floor((ttrue - 100.0) / d.dt));
		while (amp * p.At(m * d.dt - ttrue) <= d.threshold) {
			++m;
		}
		double ts = std::floor(m * d.dt / d.tick) * d.tick;
		int m0 = static_cast<int>(std::llround(ts / d.dt)) - d.delay;
		trace.resize(d.length);
		for (int k = 0; k < d.length; ++k) {
			double v = base + polarity * amp * p.At((m0 + k) * d.dt - ttrue) + d.noise * rng.G();
			trace[k] = static_cast<uint16_t>(std::lround(std::clamp(v, 0.0, 65535.0)));
		}
		return ts;
	}

	struct Result {
		double mean = 0.0;
		double rms = 0.0;
		double rawrms = 0.0;
		int rejected = 0;
		double phasespread = 0.0; ///< max - min of the mean error in 8 bins of the phase within a tick
	};

	Result Measure(const Digitizer& d, const Pulse& p, DigitalCFD<float>& cfd, double amp, int polarity, int nev, uint64_t seed) {
		RNG rng{seed};
		std::vector<uint16_t> trace;
		std::vector<double> err;
		std::vector<double> raw;
		double bins[8] = {};
		double counts[8] = {};
		Result r;
		for (int i = 0; i < nev; ++i) {
			double ttrue = 1000.0 + rng.U() * 4.0 * d.tick;
			double ts = MakeEvent(d, p, amp, polarity, ttrue, rng, trace);
			raw.push_back(ts - ttrue);
			if (not cfd.RunFilter(trace)) {
				++r.rejected;
				continue;
			}
			double e = CFDCorrectedTime(ts, d.delay * d.dt, d.dt, cfd.crossing) - ttrue;
			err.push_back(e);
			int b = std::min(7, static_cast<int>(std::fmod(ttrue, d.tick) / d.tick * 8.0));
			bins[b] += e;
			counts[b] += 1.0;
		}
		auto stats = [](const std::vector<double>& v, double& mean, double& rms) {
			mean = 0.0;
			for (double x : v) {
				mean += x;
			}
			mean /= static_cast<double>(v.size());
			rms = 0.0;
			for (double x : v) {
				rms += (x - mean) * (x - mean);
			}
			rms = std::sqrt(rms / static_cast<double>(v.size() - 1));
		};
		double rawmean = 0.0;
		stats(err, r.mean, r.rms);
		stats(raw, rawmean, r.rawrms);
		double lo = 1e300;
		double hi = -1e300;
		for (int b = 0; b < 8; ++b) {
			if (counts[b] > 0.0) {
				lo = std::min(lo, bins[b] / counts[b]);
				hi = std::max(hi, bins[b] / counts[b]);
			}
		}
		r.phasespread = hi - lo;
		return r;
	}

	void ExactCases() {
		std::printf("---- exact\n");
		// baseline 100 for 30 samples, ramp of 10 per sample to 300 (sample 50), flat to 80, then back down
		std::vector<float> ramp(120, 100.0f);
		for (int i = 30; i < 120; ++i) {
			ramp[i] = i <= 50 ? 100.0f + 10.0f * (i - 30) : (i <= 80 ? 300.0f : std::max(100.0f, 300.0f - 10.0f * (i - 80)));
		}
		std::vector<float> neg(ramp.size());
		for (size_t i = 0; i < ramp.size(); ++i) {
			neg[i] = 1000.0f - ramp[i];
		}
		for (int m = 1; m <= 4; ++m) {
			for (int pol : {0, 1, -1}) {
				DigitalCFD<float> cfd(0.5, m, 20, pol);
				bool okp = cfd.RunFilter(pol < 0 ? neg : ramp);
				std::printf("m %d polarity %+d : ok %d crossing %.6f peak %.2f used polarity %+d\n", m, pol, okp, cfd.crossing, cfd.peak, cfd.usedpolarity);
				Check(okp and std::abs(cfd.crossing - 40.0) < 1e-4, "ramp crossing at sample 40 for every average length");
				Check(std::abs(cfd.peak - 200.0) < 1e-3, "ramp peak 200 above baseline");
			}
			DigitalCFD<float> autoneg(0.5, m, 20, 0);
			Check(autoneg.RunFilter(neg) and autoneg.usedpolarity == -1 and std::abs(autoneg.crossing - 40.0) < 1e-4, "auto polarity finds the negative pulse");
		}
		DigitalCFD<float> f25(0.25, 1, 20, 0);
		Check(f25.RunFilter(ramp) and std::abs(f25.crossing - 35.0) < 1e-4, "fraction 0.25 crossing at sample 35");

		DigitalCFD<float> cfd(0.5, 2, 20, 0);
		std::vector<float> flat(120, 500.0f);
		Check(not cfd.RunFilter(flat), "flat trace rejected");
		Check(not cfd.RunFilter(ramp, 0, 25), "window before the pulse rejected");
		Check(not cfd.RunFilter(ramp, 0, 120, 500.0), "peak below the threshold rejected");
		Check(not cfd.RunFilter(std::vector<float>(10, 1.0f)), "trace shorter than the baseline rejected");
		DigitalCFD<float> bad(1.5, 2, 20, 0);
		Check(not bad.RunFilter(ramp), "fraction outside (0, 1) rejected");
	}

	void Simulated() {
		std::printf("---- simulated\n");
		struct Case {
			const char* name;
			Digitizer d;
			Pulse p;
		};
		std::vector<Case> cases = {
			{"Pixie 250 MHz LaBr", {4.0, 8.0, 40, 200, 3.0, 20.0}, {3.0, 35.0, 2.0}},
			{"Pixie 500 MHz NaI", {2.0, 10.0, 40, 300, 3.0, 20.0}, {10.0, 250.0, 1.0}},
			{"Pixie 250 MHz plastic", {4.0, 8.0, 40, 200, 3.0, 20.0}, {1.0, 5.0, 2.0}},
		};
		for (auto& c : cases) {
			c.p.Normalise();
			DigitalCFD<float> cfd(0.5, 2, 20, 0);
			Result r1000 = Measure(c.d, c.p, cfd, 1000.0, -1, 2000, 11);
			Result r200 = Measure(c.d, c.p, cfd, 200.0, -1, 2000, 12);
			Result r5000 = Measure(c.d, c.p, cfd, 5000.0, -1, 2000, 13);
			Result rpos = Measure(c.d, c.p, cfd, 1000.0, +1, 2000, 11);
			std::printf("%-22s raw timestamp rms %.2f ns | CFD rms %.3f ns at 1000 ADC (%.3f at 200), offset %.2f ns, phase spread %.3f ns, walk 200->5000 %.3f ns, rejected %d/%d/%d, positive rms %.3f\n",
				    c.name, r1000.rawrms, r1000.rms, r200.rms, r1000.mean, r1000.phasespread, std::abs(r5000.mean - r200.mean), r200.rejected, r1000.rejected, r5000.rejected, rpos.rms);
			Check(r1000.rawrms > 2.0, "raw timestamp error is the tick quantization (sanity)");
			Check(r1000.rms < 0.1, "CFD rms below 0.1 ns at 1000 ADC");
			Check(r200.rms < 0.3, "CFD rms below 0.3 ns at 200 ADC");
			// the tick quantization (several ns) must be gone; what remains is the small error of linear
			// interpolation on a curved rising edge, which repeats every sample (about 0.1 ns at 4 ns/sample)
			Check(r1000.phasespread < 0.2, "phase within a tick changes the mean time by less than 0.2 ns");
			Check(std::abs(r5000.mean - r200.mean) < 0.1, "amplitude walk below 0.1 ns from 200 to 5000 ADC");
			Check(r200.rejected == 0 and r1000.rejected == 0 and r5000.rejected == 0, "no event rejected");
			Check(std::abs(rpos.mean - r1000.mean) < 0.02 and std::abs(rpos.rms - r1000.rms) < 0.02, "positive and negative pulses give the same timing");
		}
		// determinism
		DigitalCFD<float> a(0.5, 2, 20, 0);
		DigitalCFD<float> b(0.5, 2, 20, 0);
		Result x = Measure(cases[0].d, cases[0].p, a, 1000.0, -1, 200, 5);
		Result y = Measure(cases[0].d, cases[0].p, b, 1000.0, -1, 200, 5);
		Check(x.mean == y.mean and x.rms == y.rms, "deterministic");
	}
} // namespace

int main() {
	ExactCases();
	Simulated();
	std::printf("%s (%d failures)\n", failures == 0 ? "PASS" : "FAIL", failures);
	return failures == 0 ? 0 : 1;
}
