// Test of TracePSD.hpp (PSD value of a trace, used by GenPSDOptimizer).
// Pulses with a straight leading edge and a flat top followed by a flat tail have integrals that can be
// written down, so the gate fractions are exact. Checked as well : pulses shifted by parts of a sample,
// both polarities, every value written twice, weights that depend on the pulse size, the weight file,
// and traces that can't be used.

#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <stdexcept>
#include <string>
#include <vector>

#include "TracePSD.hpp"

namespace {
	int failures = 0;

	void Check(bool ok, const std::string& what) {
		if (not ok) {
			++failures;
			std::printf("FAIL : %s\n", what.c_str());
		}
	}

	bool Near(double a, double b, double tol) { return std::abs(a - b) < tol; }

	template<class F>
	bool Throws(F func) {
		try {
			func();
		} catch (const std::runtime_error&) {
			return true;
		}
		return false;
	}

	/// Baseline 1000, edge from 0 to height in samples 40 to 42 (half height at 41), top until 50,
	/// then a tail of tailfraction * height until 90
	std::vector<double> Box(double height, double tailfraction, int polarity) {
		std::vector<double> t(120, 1000.0);
		t[41] += polarity * 0.5 * height;
		for (int ii = 42; ii < 90; ++ii) {
			t[ii] += polarity * height * (ii < 50 ? 1.0 : tailfraction);
		}
		return t;
	}

	void Gates() {
		// half height at 41, so the tail starts at 50 for tail = 9 and the total ends at 90 for end = 49
		const auto gate = PSDWeights::Gate(-5.0, 9.0, 49.0);
		const double head = 0.5 + 8.0;
		for (double fraction : {0.05, 0.2, 0.4}) {
			const double expected = 40.0 * fraction / (head + 40.0 * fraction);
			for (int polarity : {1, -1}) {
				TracePSD psd(gate, 30, 30, 60);
				auto status = psd.Run(Box(800.0, fraction, polarity));
				Check(status == TracePSD::OK, "box pulse is accepted");
				Check(Near(psd.GetPulse().crossing, 41.0, 1.0e-6), "half height point of the box pulse");
				Check(Near(psd.GetPSD(), expected, 1.0e-5), "gate fraction of the box pulse");
				Check(Near(psd.GetTotal(), 800.0 * (head + 40.0 * fraction), 0.1), "total of the box pulse");
			}
		}
		// an edge between two samples shares the sample : half of sample 50 goes to the head
		TracePSD psd(PSDWeights::Gate(-5.0, 9.5, 49.0), 30, 30, 60);
		psd.Run(Box(800.0, 0.2, 1));
		Check(Near(psd.GetPSD(), 39.5 * 0.2 / (head + 8.0), 1.0e-5), "gate edge inside of a sample");
		// the height of the pulse does not matter
		TracePSD small(gate, 30, 30, 60);
		small.Run(Box(50.0, 0.2, 1));
		TracePSD large(gate, 30, 30, 60);
		large.Run(Box(10000.0, 0.2, 1));
		Check(Near(small.GetPSD(), large.GetPSD(), 1.0e-5), "PSD does not depend on the pulse height");
	}

	/// smooth pulse starting at t0, mean value over each sample
	std::vector<double> Smooth(double t0, double slowfraction, size_t n, double spacing) {
		auto integral = [slowfraction](double t) {
			if (t <= 0.0) {
				return 0.0;
			}
			auto part = [t](double rise, double decay) { return decay * (1.0 - std::exp(-t / decay)) - rise * (1.0 - std::exp(-t / rise)); };
			return part(3.0, 8.0) + slowfraction * part(3.0, 60.0);
		};
		std::vector<double> t(n);
		for (size_t ii = 0; ii < n; ++ii) {
			t[ii] = 500.0 + 4000.0 * (integral((ii + 1) * spacing - t0) - integral(ii * spacing - t0)) / spacing;
		}
		return t;
	}

	void Shifts() {
		// the gates follow the pulse, also by parts of a sample
		const auto gate = PSDWeights::Gate(-10.0, 15.0, 120.0);
		double lo = 1.0, hi = 0.0;
		for (double shift = 0.0; shift < 3.0; shift += 0.1) {
			TracePSD psd(gate, 40, 40, 80);
			Check(psd.Run(Smooth(50.0 + shift, 0.1, 250, 1.0)) == TracePSD::OK, "smooth pulse is accepted");
			lo = std::min(lo, psd.GetPSD());
			hi = std::max(hi, psd.GetPSD());
		}
		TracePSD other(gate, 40, 40, 80);
		other.Run(Smooth(50.0, 0.02, 250, 1.0));
		std::printf("shifted pulses : PSD %.5f to %.5f, pulse with less slow light %.5f\n", lo, hi, other.GetPSD());
		Check(hi - lo < 0.002, "PSD does not depend on where the pulse starts");
		Check(lo - other.GetPSD() > 0.1, "more slow light gives a larger PSD");
	}

	void DoubledSamples() {
		// every value written twice : with step 2 the same result as the trace without copies
		auto single = Smooth(50.0, 0.1, 124, 2.0);
		std::vector<double> doubled;
		for (double v : single) {
			doubled.push_back(v);
			doubled.push_back(v);
		}
		TracePSD two(PSDWeights::Gate(-10.0, 14.0, 120.0), 40, 40, 80, 2);
		TracePSD one(PSDWeights::Gate(-5.0, 7.0, 60.0), 20, 20, 40, 1);
		Check(two.Run(doubled) == TracePSD::OK and one.Run(single) == TracePSD::OK, "doubled trace is accepted");
		Check(Near(two.GetPSD(), one.GetPSD(), 1.0e-6), "step 2 gives the PSD of the trace without copies");
		Check(Near(two.GetTotal(), 2.0 * one.GetTotal(), 1.0), "step 2 total counts every trace sample");
	}

	void Weights() {
		auto trace = Box(800.0, 0.2, 1);
		// a gate written as weights on more slices, scaled and shifted
		PSDWeights w = PSDWeights::Gate(-5.0, 9.0, 49.0);
		w.edges = {-5.0, 0.0, 3.5, 9.0, 20.0, 49.0};
		w.weights = {{0.1, 0.1, 0.1, 2.1, 2.1}};
		TracePSD gate(PSDWeights::Gate(-5.0, 9.0, 49.0), 30, 30, 60);
		TracePSD weighted(w, 30, 30, 60);
		gate.Run(trace);
		weighted.Run(trace);
		Check(Near(weighted.GetPSD(), 2.0 * gate.GetPSD() + 0.1, 1.0e-5), "gate written as weights");

		// two sets : each one at its own total, the middle between them at the geometric mean, constant outside
		const double total = gate.GetTotal();
		auto with = [&](double t0, double t1) {
			PSDWeights two = PSDWeights::Gate(-5.0, 9.0, 49.0);
			two.integrals = {t0, t1};
			two.weights = {{0.0, 1.0}, {0.0, 3.0}};
			TracePSD psd(two, 30, 30, 60);
			psd.Run(trace);
			return psd.GetPSD() / gate.GetPSD();
		};
		Check(Near(with(total, 10.0 * total), 1.0, 1.0e-4), "weights of the first set");
		Check(Near(with(0.1 * total, total), 3.0, 1.0e-4), "weights of the second set");
		Check(Near(with(0.1 * total, 10.0 * total), 2.0, 1.0e-4), "weights between two sets");
		Check(Near(with(2.0 * total, 10.0 * total), 1.0, 1.0e-4), "weights below the first set");
		Check(Near(with(0.1 * total, 0.5 * total), 3.0, 1.0e-4), "weights above the last set");
	}

	void File(const std::string& filename) {
		PSDWeights w = PSDWeights::Gate(-5.0, 9.0, 49.0);
		w.integrals = {1234.5, 45678.0};
		w.weights = {{-0.123456, 1.5}, {0.25, 2.25}};
		PSDWeights::FileSettings out;
		out.step = 2;
		out.baseline = 38;
		out.min = 39;
		out.max = 62;
		w.Write(filename, out, "test");
		PSDWeights::FileSettings in;
		auto r = PSDWeights::Read(filename, in);
		Check(in.step == 2 and in.baseline == 38 and in.min == 39 and in.max == 62, "settings of the weight file");
		Check(r.begin == w.begin and r.end == w.end and r.edges == w.edges, "slices of the weight file");
		Check(r.integrals.size() == 2 and Near(r.integrals[1], 45678.0, 1.0e-3) and Near(r.weights[0][0], -0.123456, 1.0e-7), "weights of the weight file");
		std::remove(filename.c_str());
		Check(Throws([&]() { PSDWeights::Read(filename, in); }), "missing weight file is an error");
	}

	void Rejected() {
		const auto gate = PSDWeights::Gate(-5.0, 9.0, 49.0);
		TracePSD psd(gate, 30, 30, 60);
		Check(psd.Run(std::vector<uint16_t>()) == TracePSD::NO_TRACE, "empty trace");
		Check(psd.Run(std::vector<uint16_t>(120, 1000)) == TracePSD::NO_CROSSING, "flat trace");
		Check(psd.GetPSD() == -999.0, "no PSD for a rejected trace");
		TracePSD late(gate, 30, 60, 80);
		auto box = Box(800.0, 0.0, 1);
		Check(late.Run(box) != TracePSD::OK, "pulse outside of the peak window");
		TracePSD longgate(PSDWeights::Gate(-5.0, 9.0, 90.0), 30, 30, 60);
		Check(longgate.Run(Box(800.0, 0.2, 1)) == TracePSD::OUTSIDE, "gate longer than the trace");
		Check(psd.Run(Box(800.0, 0.2, 1)) == TracePSD::OK, "good trace after rejected ones");

		Check(Throws([]() { PSDWeights::Gate(-5.0, 50.0, 49.0); }), "tail after the end is an error");
		Check(Throws([&]() { TracePSD(gate, 0, 30, 60); }), "no baseline is an error");
		Check(Throws([&]() { TracePSD(gate, 30, 60, 60); }), "empty peak window is an error");
		PSDWeights bad = gate;
		bad.weights = {{1.0}};
		Check(Throws([&]() { TracePSD(bad, 30, 30, 60); }), "wrong number of weights is an error");
	}
} // namespace

int main() {
	Gates();
	Shifts();
	DoubledSamples();
	Weights();
	File("tracepsd_test_weights.txt");
	Rejected();
	std::printf("%s (%d failures)\n", failures == 0 ? "PASS" : "FAIL", failures);
	return failures == 0 ? 0 : 1;
}
