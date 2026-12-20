#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <functional>
#include <limits>
#include <map>
#include <memory>
#include <stdexcept>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

#include <spdlog/common.h>
#include <spdlog/spdlog.h>
#include <spdlog/cfg/env.h>
#include <spdlog/fmt/ostr.h>
#include <spdlog/sinks/basic_file_sink.h>
#include <spdlog/sinks/stdout_color_sinks.h>

#include <boost/program_options.hpp>

#include <Eigen/Dense>

#include "TClass.h"
#include "TF1.h"
#include "TFile.h"
#include "TGraph.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TSystem.h"
#include "TTree.h"
#include "TTreeReader.h"
#include "TTreeReaderValue.h"

#include "RootDevStruct.hpp"
#include "TracePSD.hpp"

// Finds the trace gate (and, if asked, the slice weights) that separate the two bands of a PSD plot best.
// Reads the RootDev tree of a scan, so it works for every data format GenScanor can read.
// The separation is given as the figure of merit FOM = distance of the bands / sum of their FWHM.

namespace {
	using RootDevVec = std::vector<ProcessorStruct::RootDev>;

	/// two Gaussian bands and a flat background
	struct Bands {
		bool valid = false;
		double mean[2] = {0.0, 0.0}; ///< lower and upper band
		double sigma[2] = {0.0, 0.0};
		double counts[2] = {0.0, 0.0};
		double background = 0.0; ///< counts per unit of PSD
		double fom = 0.0;
	};

	/// EM fit of the bands to the values, started from the split that separates them best (Otsu)
	/// With source the position and the width of the lower band are taken from there
	Bands FitBands(const std::vector<float>& values, const Bands* source = nullptr) {
		Bands result;
		constexpr int nbins = 1000;
		constexpr double mincounts = 100.0;
		if (values.size() < 4 * mincounts) {
			return result;
		}
		// limits without the outliers, pileup can give any value
		std::vector<float> sorted(values);
		auto quantile = [&sorted](double q) {
			auto it = sorted.begin() + static_cast<size_t>(q * (sorted.size() - 1));
			std::nth_element(sorted.begin(), it, sorted.end());
			return static_cast<double>(*it);
		};
		double lo = quantile(0.002);
		double hi = quantile(0.998);
		double margin = 0.15 * (hi - lo);
		lo -= margin;
		hi += margin;
		if (not(hi > lo)) {
			return result;
		}
		const double width = (hi - lo) / nbins;
		std::vector<double> his(nbins, 0.0);
		double n = 0.0;
		for (float v : values) {
			if (v >= lo and v < hi) {
				++his[std::min(nbins - 1, static_cast<int>((v - lo) / width))];
				++n;
			}
		}
		auto centre = [lo, width](int bin) { return lo + (bin + 0.5) * width; };

		double sum = 0.0;
		for (int ii = 0; ii < nbins; ++ii) {
			sum += his[ii] * centre(ii);
		}
		double n0 = 0.0, s0 = 0.0, best = -1.0;
		int split = nbins / 2;
		for (int ii = 0; ii < nbins - 1; ++ii) {
			n0 += his[ii];
			s0 += his[ii] * centre(ii);
			if (n0 > 0.0 and n0 < n) {
				double d = s0 / n0 - (sum - s0) / (n - n0);
				double between = n0 * (n - n0) * d * d;
				if (between > best) {
					best = between;
					split = ii;
				}
			}
		}
		double mean[2], sigma[2], frac[2];
		for (int side = 0; side < 2; ++side) {
			int from = side == 0 ? 0 : split + 1;
			int to = side == 0 ? split : nbins - 1;
			double c = 0.0;
			for (int ii = from; ii <= to; ++ii) {
				c += his[ii];
			}
			if (c < 1.0) {
				return result;
			}
			double run = 0.0, q16 = centre(from), q50 = q16, q84 = centre(to);
			for (int ii = from; ii <= to; ++ii) {
				double next = run + his[ii];
				if (run < 0.16 * c and next >= 0.16 * c) q16 = centre(ii);
				if (run < 0.50 * c and next >= 0.50 * c) q50 = centre(ii);
				if (run < 0.84 * c and next >= 0.84 * c) q84 = centre(ii);
				run = next;
			}
			mean[side] = q50;
			sigma[side] = std::max(0.5 * (q84 - q16), width);
			frac[side] = 0.98 * c / n;
		}
		if (source != nullptr) {
			mean[0] = source->mean[0];
			sigma[0] = source->sigma[0];
		}
		double bg = 0.02;
		const double flat = 1.0 / (hi - lo);
		for (int iter = 0; iter < 300; ++iter) {
			double c[2] = {0.0, 0.0}, s1[2] = {0.0, 0.0}, s2[2] = {0.0, 0.0}, cbg = 0.0;
			for (int ii = 0; ii < nbins; ++ii) {
				if (his[ii] <= 0.0) {
					continue;
				}
				double x = centre(ii);
				double g[2];
				for (int k = 0; k < 2; ++k) {
					double u = (x - mean[k]) / sigma[k];
					g[k] = frac[k] / (sigma[k] * std::sqrt(2.0 * M_PI)) * std::exp(-0.5 * u * u);
				}
				double b = bg * flat;
				double all = g[0] + g[1] + b;
				if (not(all > 0.0)) {
					continue;
				}
				for (int k = 0; k < 2; ++k) {
					double r = his[ii] * g[k] / all;
					c[k] += r;
					s1[k] += r * x;
					s2[k] += r * x * x;
				}
				cbg += his[ii] * b / all;
			}
			if (c[0] < mincounts or c[1] < mincounts) {
				return result;
			}
			double change = 0.0;
			for (int k = 0; k < 2; ++k) {
				frac[k] = c[k] / (c[0] + c[1] + cbg);
				if (k == 0 and source != nullptr) {
					continue;
				}
				double m = s1[k] / c[k];
				change = std::max(change, std::abs(m - mean[k]) / sigma[k]);
				mean[k] = m;
				sigma[k] = std::sqrt(std::max(s2[k] / c[k] - m * m, width * width / 12.0));
			}
			bg = cbg / (c[0] + c[1] + cbg);
			if (change < 1.0e-5) {
				break;
			}
		}
		int low = mean[0] <= mean[1] ? 0 : 1;
		for (int k = 0; k < 2; ++k) {
			int from = k == 0 ? low : 1 - low;
			result.mean[k] = mean[from];
			result.sigma[k] = sigma[from];
			result.counts[k] = frac[from] * n;
		}
		result.background = bg * n * flat;
		result.fom = (result.mean[1] - result.mean[0]) / (2.0 * std::sqrt(2.0 * std::log(2.0)) * (result.sigma[0] + result.sigma[1]));
		// below this the fit can put both Gaussians into one band
		result.valid = result.fom > 0.3;
		return result;
	}

	struct Event {
		PulseIntegral pulse;
		float digitizer; ///< 1 - QDC / energy, NaN without QDC sums
	};

	struct Range {
		double elow;
		double ehigh;
		std::vector<Event> events; ///< at most maxevents, spread evenly over the run
		unsigned long long seen = 0;
		unsigned long long stride = 1;

		void Add(Event&& e, size_t maxevents) {
			if (this->seen++ % this->stride != 0) {
				return;
			}
			this->events.push_back(std::move(e));
			if (this->events.size() >= 2 * maxevents) {
				// keep every second event, also of the ones still to come
				size_t out = 0;
				for (size_t ii = 0; ii < this->events.size(); ii += 2, ++out) {
					if (out != ii) {
						this->events[out] = std::move(this->events[ii]);
					}
				}
				this->events.resize(out);
				this->stride *= 2;
			}
		}
	};

	using Evaluator = std::function<bool(const Event&, double&)>;

	/// half 0 and 1 are every second event of the range, -1 is all of them
	std::vector<float> Values(const Range& range, const Evaluator& eval, int half) {
		std::vector<float> values;
		values.reserve(range.events.size());
		for (size_t ii = half < 0 ? 0 : half; ii < range.events.size(); ii += half < 0 ? 1 : 2) {
			double v;
			if (eval(range.events[ii], v) and std::isfinite(v)) {
				values.push_back(static_cast<float>(v));
			}
		}
		return values;
	}

	Evaluator WeightEvaluator(const PSDWeights& w) {
		return [w](const Event& e, double& v) {
			double total;
			return e.pulse.Evaluate(w, v, total);
		};
	}

	bool DigitizerEvaluator(const Event& e, double& v) {
		v = e.digitizer;
		return std::isfinite(v);
	}

	struct GateResult {
		double tail = 0.0;
		double end = 0.0;
		double score = 0.0; ///< geometric mean of the FOM over the ranges
		std::vector<double> fom;
	};

	/// every gate, best first. A range counts when the bands are found in it for at least half of the gates
	std::vector<GateResult> ScanGates(const std::vector<Range>& ranges, double begin, const std::vector<double>& tails, const std::vector<double>& ends, int half) {
		std::vector<GateResult> results;
		for (double end : ends) {
			for (double tail : tails) {
				if (tail >= end) {
					continue;
				}
				GateResult r;
				r.tail = tail;
				r.end = end;
				auto eval = WeightEvaluator(PSDWeights::Gate(begin, tail, end));
				for (const auto& range : ranges) {
					auto bands = FitBands(Values(range, eval, half));
					r.fom.push_back(bands.valid ? bands.fom : 0.0);
				}
				results.push_back(r);
			}
		}
		std::vector<bool> used(ranges.size(), false);
		for (size_t ii = 0; ii < ranges.size(); ++ii) {
			size_t found = std::count_if(results.begin(), results.end(), [ii](const GateResult& r) { return r.fom[ii] > 0.0; });
			used[ii] = 2 * found > results.size();
		}
		for (auto& r : results) {
			double s = 0.0;
			int n = 0;
			for (size_t ii = 0; ii < ranges.size(); ++ii) {
				if (used[ii]) {
					s += std::log(std::max(r.fom[ii], 0.1));
					++n;
				}
			}
			r.score = n > 0 ? std::exp(s / n) : 0.0;
		}
		std::stable_sort(results.begin(), results.end(), [](const GateResult& a, const GateResult& b) { return a.score > b.score; });
		return results;
	}

	/// slices one used sample wide at the start of the pulse and wider later on, tail and end are always an edge
	std::vector<double> SliceEdges(double begin, double tail, double end, double last, int step) {
		std::vector<double> edges;
		double width = step;
		for (double e = begin; e <= last; e += width) {
			edges.push_back(e);
			if (edges.size() > 18) {
				width = step * std::max(1.0, std::floor(1.0 + 0.18 * (e - edges[18]) / step));
			}
		}
		edges.push_back(tail);
		edges.push_back(end);
		std::sort(edges.begin(), edges.end());
		edges.erase(std::unique(edges.begin(), edges.end()), edges.end());
		return edges;
	}

	/// average slices (as a fraction of the total) and their covariance inside of a band, for one energy range
	struct RangeShape {
		double integral; ///< median total
		Eigen::VectorXd mean[2];
		Eigen::MatrixXd covariance; ///< average of both bands
	};

	/// Best linear weights for a pulse of any size.
	/// The weights that separate two bands best are covariance^-1 * (upper mean - lower mean). The covariance
	/// is described by electronic noise / total^2 (measured on the baseline) + P / total (photon statistics)
	/// + C (the rest), P and C come from the ranges where the bands are well apart. Small pulses, where an
	/// event can't be assigned to a band, then use the same description with their own total.
	struct WeightModel {
		std::vector<double> edges;
		double begin;
		double end;
		bool valid = false;
		int nclean = 0;
		Eigen::MatrixXd noise, photon, constant;
		Eigen::VectorXd slope[2], offset[2]; ///< mean of a band = offset + slope * log(total)
		double loglow = 0.0, loghigh = 0.0;

		Eigen::VectorXd Mean(int band, double total) const {
			// not extrapolated, the shape changes slowly
			double l = std::clamp(std::log(total), this->loglow, this->loghigh);
			return this->offset[band] + l * this->slope[band];
		}

		/// error of the fractions : the total has noise as well
		Eigen::MatrixXd Noise(const Eigen::VectorXd& f) const {
			const int n = static_cast<int>(f.size());
			Eigen::MatrixXd j = Eigen::MatrixXd::Identity(n, n);
			for (int col = 0; col < n; ++col) {
				if (this->InTotal(col)) {
					j.col(col) -= f;
				}
			}
			return j * this->noise * j.transpose();
		}

		bool InTotal(int slice) const {
			return this->edges[slice] >= this->begin and this->edges[slice + 1] <= this->end;
		}

		/// the lower band is placed at 0.25 and the upper one at 0.75
		std::vector<double> Weights(double total) const {
			const Eigen::VectorXd low = this->Mean(0, total);
			const Eigen::VectorXd high = this->Mean(1, total);
			const Eigen::VectorXd diff = high - low;
			Eigen::MatrixXd cov = this->Noise(0.5 * (low + high)) / (total * total) + this->photon / total + this->constant;
			cov.diagonal().array() += 1.0e-3 * cov.diagonal().mean();
			Eigen::VectorXd w = cov.ldlt().solve(diff);
			double sep = w.dot(diff);
			w *= 0.5 / sep;
			double shift = 0.25 - w.dot(low);
			std::vector<double> out(w.data(), w.data() + w.size());
			for (size_t ii = 0; ii < out.size(); ++ii) {
				if (this->InTotal(static_cast<int>(ii))) {
					out[ii] += shift;
				}
			}
			return out;
		}
	};

	Eigen::MatrixXd PositivePart(const Eigen::MatrixXd& m) {
		Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> solver(0.5 * (m + m.transpose()));
		return solver.eigenvectors() * solver.eigenvalues().cwiseMax(0.0).asDiagonal() * solver.eigenvectors().transpose();
	}

	WeightModel MakeModel(const std::vector<Range>& ranges, const GateResult& gate, double begin, double last, int step, int baseline, double noisesigma, int half) {
		WeightModel model;
		model.begin = begin;
		model.end = gate.end;
		model.edges = SliceEdges(begin, gate.tail, gate.end, last, step);
		const int n = static_cast<int>(model.edges.size()) - 1;
		auto eval = WeightEvaluator(PSDWeights::Gate(begin, gate.tail, gate.end));

		// electronic noise of a slice, and of the baseline that is subtracted from all of them
		Eigen::VectorXd widths(n);
		for (int ii = 0; ii < n; ++ii) {
			widths[ii] = model.edges[ii + 1] - model.edges[ii];
		}
		const double var = noisesigma * noisesigma;
		model.noise = Eigen::MatrixXd((var * step * widths).asDiagonal()) + var * step / baseline * widths * widths.transpose();

		std::vector<RangeShape> shapes;
		for (const auto& range : ranges) {
			auto bands = FitBands(Values(range, eval, half));
			// the bands have to be apart, otherwise the events are assigned to the wrong one
			if (not bands.valid or bands.fom < 1.5) {
				continue;
			}
			const double split = (bands.mean[0] * bands.sigma[1] + bands.mean[1] * bands.sigma[0]) / (bands.sigma[0] + bands.sigma[1]);
			RangeShape shape;
			std::vector<double> totals;
			Eigen::MatrixXd second[2];
			double count[2] = {0.0, 0.0};
			for (int k = 0; k < 2; ++k) {
				shape.mean[k] = Eigen::VectorXd::Zero(n);
				second[k] = Eigen::MatrixXd::Zero(n, n);
			}
			Eigen::VectorXd f(n);
			for (size_t ii = half < 0 ? 0 : half; ii < range.events.size(); ii += half < 0 ? 1 : 2) {
				const auto& e = range.events[ii];
				double v;
				if (not eval(e, v)) {
					continue;
				}
				int k = v < split ? 0 : 1;
				if (std::abs(v - bands.mean[k]) > 5.0 * bands.sigma[k]) {
					continue;
				}
				double total = e.pulse.Integral(begin, gate.end);
				for (int jj = 0; jj < n; ++jj) {
					f[jj] = e.pulse.Integral(model.edges[jj], model.edges[jj + 1]) / total;
				}
				// a second pulse in the part after the gate
				if (f.cwiseAbs().maxCoeff() > 1.0) {
					continue;
				}
				++count[k];
				shape.mean[k] += f;
				second[k].selfadjointView<Eigen::Lower>().rankUpdate(f);
				totals.push_back(total);
			}
			if (count[0] < 3 * n or count[1] < 3 * n) {
				continue;
			}
			shape.covariance = Eigen::MatrixXd::Zero(n, n);
			for (int k = 0; k < 2; ++k) {
				shape.mean[k] /= count[k];
				Eigen::MatrixXd full = second[k].selfadjointView<Eigen::Lower>();
				shape.covariance += 0.5 * (full / count[k] - shape.mean[k] * shape.mean[k].transpose());
			}
			std::nth_element(totals.begin(), totals.begin() + totals.size() / 2, totals.end());
			shape.integral = totals[totals.size() / 2];
			shapes.push_back(shape);
		}
		model.nclean = static_cast<int>(shapes.size());
		if (shapes.empty()) {
			return model;
		}

		// straight lines through the ranges : means against log(total), covariance against 1 / total
		double sw = 0.0, sl = 0.0, sll = 0.0, su = 0.0, suu = 0.0, swq = 0.0;
		model.loglow = std::numeric_limits<double>::infinity();
		model.loghigh = -model.loglow;
		for (int k = 0; k < 2; ++k) {
			model.slope[k] = Eigen::VectorXd::Zero(n);
			model.offset[k] = Eigen::VectorXd::Zero(n);
		}
		Eigen::VectorXd my[2] = {Eigen::VectorXd::Zero(n), Eigen::VectorXd::Zero(n)};
		Eigen::VectorXd mly[2] = {Eigen::VectorXd::Zero(n), Eigen::VectorXd::Zero(n)};
		Eigen::MatrixXd cy = Eigen::MatrixXd::Zero(n, n);
		Eigen::MatrixXd cuy = Eigen::MatrixXd::Zero(n, n);
		for (const auto& s : shapes) {
			double l = std::log(s.integral);
			double u = 1.0 / s.integral;
			model.loglow = std::min(model.loglow, l);
			model.loghigh = std::max(model.loghigh, l);
			sw += 1.0;
			sl += l;
			sll += l * l;
			for (int k = 0; k < 2; ++k) {
				my[k] += s.mean[k];
				mly[k] += l * s.mean[k];
			}
			// the covariance falls with the total, weight with the total squared to use all ranges alike
			double w = s.integral * s.integral;
			Eigen::MatrixXd y = s.covariance - model.Noise(0.5 * (s.mean[0] + s.mean[1])) / w;
			swq += w;
			su += w * u;
			suu += w * u * u;
			cy += w * y;
			cuy += w * u * y;
		}
		double det = sw * sll - sl * sl;
		double cdet = swq * suu - su * su;
		if (shapes.size() > 1 and det > 1.0e-9) {
			for (int k = 0; k < 2; ++k) {
				model.slope[k] = (sw * mly[k] - sl * my[k]) / det;
				model.offset[k] = (my[k] - sl * model.slope[k]) / sw;
			}
			model.photon = PositivePart((swq * cuy - su * cy) / cdet);
			model.constant = PositivePart((cy - su * model.photon) / swq);
		} else {
			for (int k = 0; k < 2; ++k) {
				model.offset[k] = my[k] / sw;
			}
			model.photon = PositivePart(cuy / suu);
			model.constant = Eigen::MatrixXd::Zero(n, n);
		}
		model.valid = true;
		return model;
	}

	/// the gate as weights on the same slices, with the bands at 0.25 and 0.75
	std::vector<double> GateAsWeights(const WeightModel& model, const GateResult& gate, const Bands& bands) {
		double scale = 0.5 / (bands.mean[1] - bands.mean[0]);
		double shift = 0.25 - scale * bands.mean[0];
		std::vector<double> w(model.edges.size() - 1, 0.0);
		for (size_t ii = 0; ii < w.size(); ++ii) {
			if (model.InTotal(static_cast<int>(ii))) {
				w[ii] = shift + (model.edges[ii] >= gate.tail ? scale : 0.0);
			}
		}
		return w;
	}

	double MedianTotal(const Range& range, double begin, double end) {
		std::vector<double> totals;
		for (const auto& e : range.events) {
			totals.push_back(e.pulse.Integral(begin, end));
		}
		std::nth_element(totals.begin(), totals.begin() + totals.size() / 2, totals.end());
		return totals[totals.size() / 2];
	}

	/// one set of weights per range, ranges with usegate keep the gate
	PSDWeights MakeWeights(const std::vector<Range>& ranges, const WeightModel& model, const GateResult& gate, const std::vector<bool>& usegate, int half) {
		PSDWeights w;
		w.begin = model.begin;
		w.end = model.end;
		w.edges = model.edges;
		auto eval = WeightEvaluator(PSDWeights::Gate(model.begin, gate.tail, gate.end));
		for (size_t ii = 0; ii < ranges.size(); ++ii) {
			if (ranges[ii].events.empty()) {
				continue;
			}
			double total = MedianTotal(ranges[ii], model.begin, model.end);
			if (not(total > 0.0) or (not w.integrals.empty() and total <= w.integrals.back())) {
				continue;
			}
			if (usegate[ii]) {
				auto bands = FitBands(Values(ranges[ii], eval, half));
				if (not bands.valid) {
					continue;
				}
				w.weights.push_back(GateAsWeights(model, gate, bands));
			} else {
				w.weights.push_back(model.Weights(total));
			}
			w.integrals.push_back(total);
		}
		w.Check();
		return w;
	}

	/// the band of a gamma source (EM with one Gaussian and a flat background), only the lower band is filled
	Bands FitSource(std::vector<float> values) {
		Bands result;
		if (values.size() < 100) {
			return result;
		}
		std::sort(values.begin(), values.end());
		auto at = [&values](double q) { return static_cast<double>(values[static_cast<size_t>(q * (values.size() - 1))]); };
		double mean = at(0.5);
		double sigma = 0.5 * (at(0.84) - at(0.16));
		const double flat = 1.0 / std::max(at(1.0) - at(0.0), 1.0e-6);
		double bg = 0.02;
		for (int iter = 0; iter < 200 and sigma > 0.0; ++iter) {
			double c = 0.0, s1 = 0.0, s2 = 0.0;
			for (float v : values) {
				double u = (v - mean) / sigma;
				double g = (1.0 - bg) / (sigma * std::sqrt(2.0 * M_PI)) * std::exp(-0.5 * u * u);
				double r = g / (g + bg * flat);
				c += r;
				s1 += r * v;
				s2 += r * v * v;
			}
			double m = s1 / c;
			double change = std::abs(m - mean) / sigma;
			mean = m;
			sigma = std::sqrt(std::max(s2 / c - m * m, 0.0));
			bg = std::max(1.0 - c / values.size(), 1.0e-6);
			if (change < 1.0e-5) {
				break;
			}
		}
		result.mean[0] = mean;
		result.sigma[0] = sigma;
		result.counts[0] = (1.0 - bg) * values.size();
		result.valid = sigma > 0.0;
		return result;
	}

	PSDBand MakeBand(const Bands& b, double integral, size_t nvalues) {
		PSDBand r;
		r.integral = integral;
		for (int k = 0; k < 2; ++k) {
			r.mean[k] = b.mean[k];
			r.sigma[k] = b.sigma[k];
		}
		r.background = std::max(b.background / std::max<size_t>(1, nvalues), 1.0e-4);
		return r;
	}

	/// part of the band (0 gamma, 1 neutron) with a llr above the cut
	double PartAbove(const PSDBand& b, int band, double cut) {
		double above = 0.0, all = 0.0;
		for (double u = -5.0; u <= 5.0; u += 0.005) {
			double llr = b.LLR(b.mean[band] + u * b.sigma[band]);
			double g = std::exp(-0.5 * u * u);
			all += g;
			above += llr > cut ? g : 0.0;
		}
		return above / all;
	}

	std::string FOMString(double fom) {
		return fom > 0.0 ? fmt::format("{:.3f}", fom) : "-";
	}

	std::string RangeName(const Range& r) {
		return fmt::format("{:.0f}-{:.0f}", r.elow, r.ehigh);
	}

	/// the bands of one energy range for the neutron likelihood
	struct LLRRange {
		double elow = 0.0;
		double ehigh = 0.0;
		std::vector<std::pair<float, float>> source; ///< PSD and total of the hits of the gamma source
		Bands fit;
		Bands halffit[2]; ///< gamma band from one half of the source
		std::string reason; ///< why the range has no llr, empty when it has one
		size_t tested = 0;
		double measured[2] = {0.0, 0.0}; ///< part of the source gammas with a llr above 0 and 2.2
		double expected[2] = {0.0, 0.0};
		double kept[2] = {0.0, 0.0}; ///< part of the neutrons above the same cuts
	};

	constexpr double llrcuts[2] = {0.0, 2.2};

	/// Fits the bands with the PSD of the weights and adds the good ranges to the weights.
	/// A range is good when the bands are found, are far enough apart, the gammas are where the weights should put them, and the gammas of the source are not called neutrons
	/// much more often than the bands say. Only ranges without a bad one between them and the best range are used.
	void MakeBands(const std::vector<Range>& ranges, std::vector<LLRRange>& llr, PSDWeights& weights) {
		constexpr size_t minsource = 200;
		constexpr double minfom = 0.6;
		constexpr double gammaplace = 0.25; // the weights put the gammas here at every energy
		constexpr double maxshift = 0.05; // a tenth of the distance between the bands
		const auto eval = WeightEvaluator(weights);
		std::vector<double> totals(ranges.size());
		std::vector<size_t> counts(ranges.size());
		size_t best = ranges.size();
		for (size_t ii = 0; ii < ranges.size(); ++ii) {
			auto& r = llr[ii];
			const auto values = Values(ranges[ii], eval, -1);
			totals[ii] = MedianTotal(ranges[ii], weights.begin, weights.end);
			counts[ii] = values.size();
			const bool hassource = r.source.size() >= minsource;
			Bands source[3]; // two halves and all of it
			for (int part = 0; part < 3 and hassource; ++part) {
				std::vector<float> v;
				for (size_t jj = 0; jj < r.source.size(); ++jj) {
					if (part == 2 or static_cast<int>(jj % 2) == part) {
						v.push_back(r.source[jj].first);
					}
				}
				source[part] = FitSource(v);
			}
			r.fit = FitBands(values, source[2].valid ? &source[2] : nullptr);
			for (int half = 0; half < 2; ++half) {
				r.halffit[half] = source[half].valid ? FitBands(values, &source[half]) : r.fit;
			}
			if (not(r.fit.valid and r.halffit[0].valid and r.halffit[1].valid)) {
				r.reason = "no, two bands not found";
				r.fit.valid = false;
			} else if (r.fit.fom < minfom) {
				r.reason = "no, bands too close";
			} else if (std::abs(r.fit.mean[0] - gammaplace) > maxshift) {
				r.reason = "no, the weights do not put the gammas at 0.25";
			} else if (best == ranges.size() or r.fit.fom > llr[best].fit.fom) {
				best = ii;
			}
		}
		if (best == ranges.size()) {
			return;
		}
		// first and last + 1 of the good ranges around the best one
		auto block = [&]() {
			size_t first = best;
			size_t last = best + 1;
			while (first > 0 and llr[first - 1].reason.empty()) {
				--first;
			}
			while (last < llr.size() and llr[last].reason.empty()) {
				++last;
			}
			return std::make_pair(first, last);
		};
		auto fill = [&](PSDWeights& w, int half) {
			w.bands.clear();
			const auto [first, last] = block();
			for (size_t ii = first; ii < last; ++ii) {
				if (w.bands.empty() or totals[ii] > w.bands.back().integral) {
					w.bands.push_back(MakeBand(half < 0 ? llr[ii].fit : llr[ii].halffit[half], totals[ii], counts[ii]));
				}
			}
		};
		// a bad range changes the bands of its neighbours, so start again after each one
		for (bool again = true; again;) {
			again = false;
			PSDWeights halves[2] = {weights, weights};
			fill(halves[0], 0);
			fill(halves[1], 1);
			const auto [first, last] = block();
			for (size_t ii = last; ii-- > first and not again;) {
				auto& r = llr[ii];
				r.tested = 0;
				double above[2] = {0.0, 0.0}, expected[2] = {0.0, 0.0}, nexpected = 0.0;
				if (r.source.size() >= minsource) {
					for (size_t jj = 0; jj < r.source.size(); ++jj) {
						const auto& w = halves[1 - jj % 2];
						const auto& [psd, total] = r.source[jj];
						const double value = w.LLR(psd, total);
						++r.tested;
						for (int cut = 0; cut < 2; ++cut) {
							above[cut] += value > llrcuts[cut];
							if (jj % 50 < 2) {
								expected[cut] += PartAbove(w.BandAt(total), 0, llrcuts[cut]);
							}
						}
						nexpected += jj % 50 < 2;
					}
				}
				for (int cut = 0; cut < 2 and r.tested > 0; ++cut) {
					r.measured[cut] = above[cut] / r.tested;
					r.expected[cut] = expected[cut] / nexpected;
					const double error = std::sqrt(std::max(1.0, above[cut])) / r.tested;
					if (ii != best and r.measured[cut] > 2.0 * r.expected[cut] + 0.005 + 2.0 * error) {
						r.reason = "no, too many gammas of the source look like neutrons";
						again = true;
					}
				}
			}
		}
		fill(weights, -1);
		const auto [first, last] = block();
		for (size_t ii = 0; ii < llr.size(); ++ii) {
			auto& r = llr[ii];
			if (not r.fit.valid) {
				continue;
			}
			const auto band = MakeBand(r.fit, totals[ii], counts[ii]);
			for (int cut = 0; cut < 2; ++cut) {
				r.kept[cut] = PartAbove(band, 1, llrcuts[cut]);
				if (r.tested == 0) {
					r.expected[cut] = PartAbove(band, 0, llrcuts[cut]);
				}
			}
			if (ii < first and r.reason.empty()) {
				r.reason = "no, a range above this one is bad";
			} else if (ii >= last) {
				r.reason = "bands of the range below";
			}
		}
		for (size_t ii = last; ii < llr.size(); ++ii) {
			llr[ii].reason = "bands of the range below";
		}
		// nearly all pulses of the first range
		std::vector<double> t;
		for (const auto& e : ranges[first].events) {
			t.push_back(e.pulse.Integral(weights.begin, weights.end));
		}
		std::nth_element(t.begin(), t.begin() + t.size() / 50, t.end());
		weights.llrmin = std::max(t[t.size() / 50], 1.0e-3);
		weights.Check();
	}

	/// PSD of one range with the fitted bands
	void WriteRange(const Range& range, size_t idx, const std::string& method, const Evaluator& eval) {
		auto values = Values(range, eval, -1);
		auto bands = FitBands(values);
		TH1D his(fmt::format("range{:02d}_{}", idx, method).c_str(), fmt::format("{} : {} keV, FOM {}; PSD (arb.); Counts", method, RangeName(range), FOMString(bands.valid ? bands.fom : 0.0)).c_str(), 1000, 0.0, 1.0);
		for (float v : values) {
			his.Fill(v);
		}
		if (bands.valid) {
			TF1 func("bands", "gausn(0)+gausn(3)+[6]", 0.0, 1.0);
			double bw = his.GetBinWidth(1);
			func.SetParameters(bw * bands.counts[0], bands.mean[0], bands.sigma[0], bw * bands.counts[1], bands.mean[1], bands.sigma[1], bw * bands.background);
			func.SetNpx(2000);
			his.GetListOfFunctions()->Add(func.Clone());
		}
		his.Write();
	}

	/// PSD of one range and of the gamma source, scaled to the gamma band, with the bands of the llr
	void WriteBands(const LLRRange& r, const Range& range, size_t idx, const Evaluator& eval) {
		const std::string title = fmt::format("{} keV, llr : {}", RangeName(range), r.reason.empty() ? "yes" : r.reason);
		TH1D run(fmt::format("range{:02d}_run", idx).c_str(), (title + "; PSD (arb.); Counts").c_str(), 400, -0.5, 1.5);
		for (float v : Values(range, eval, -1)) {
			run.Fill(v);
		}
		if (r.fit.valid) {
			for (int k = 0; k < 2; ++k) {
				TF1 func(k == 0 ? "gamma" : "neutron", "gausn", -0.5, 1.5);
				func.SetParameters(run.GetBinWidth(1) * r.fit.counts[k], r.fit.mean[k], r.fit.sigma[k]);
				func.SetNpx(2000);
				func.SetLineColor(k == 0 ? 4 : 2);
				run.GetListOfFunctions()->Add(func.Clone());
			}
		}
		run.Write();
		if (r.source.empty()) {
			return;
		}
		TH1D source(fmt::format("range{:02d}_source", idx).c_str(), (title + ", gamma source; PSD (arb.); Counts (scaled)").c_str(), 400, -0.5, 1.5);
		source.Sumw2();
		for (const auto& [psd, total] : r.source) {
			source.Fill(psd);
		}
		if (r.fit.valid) {
			source.Scale(r.fit.counts[0] / r.source.size());
		}
		source.SetLineColor(3);
		source.Write();
	}
} // namespace

int main(int argc, char* argv[]) {
	std::string inputfile;
	std::string outputfile;
	std::string weightfile;
	std::string testfile;
	std::string gammafile;
	std::string treename;
	int crate = 0;
	int module = 0;
	int channel = 0;
	size_t qdcidx = 0;
	double emin = 0.0;
	double emax = 0.0;
	int nranges = 0;
	size_t maxevents = 0;
	int step = 0;
	int baseline = 0;
	int cmahalfwidth = 0;
	float cmathreshold = 0.0f;
	int peakmin = -1;
	int peakmax = -1;
	double begin = 0.0;
	double threshold = 0.0;
	double tail = 0.0;
	double end = 0.0;

	// clang-format off
	boost::program_options::options_description cmdline_options("Generic Options");
	cmdline_options.add_options()
		("help,h", "produce help message")
		("inputfile,f", boost::program_options::value<std::string>(&inputfile), "root file of a scan with the RootDevProcessor (trees enabled, the detector type in its included_types)")
		("tree", boost::program_options::value<std::string>(&treename)->default_value("RootDev"), "name of the tree")
		("crate", boost::program_options::value<int>(&crate)->default_value(0), "crate of the channel")
		("module,m", boost::program_options::value<int>(&module), "module of the channel")
		("channel,c", boost::program_options::value<int>(&channel), "channel number in the module")
		("outputfile,o", boost::program_options::value<std::string>(&outputfile)->default_value("PSDOptimizer.root"), "root file for the plots")
		("weights,w", boost::program_options::value<std::string>(&weightfile), "also make weights for the slices of the pulse and write them to this file")
		("test-weights", boost::program_options::value<std::string>(&testfile), "use the weights of this file unchanged, to see if they hold for another run")
		("gamma", boost::program_options::value<std::string>(&gammafile), "root file of a scan with only a gamma source, same channel and settings. With --weights : the gamma band for the neutron likelihood (llr) is taken from it")
		("emin", boost::program_options::value<double>(&emin)->default_value(25.0), "lowest energy to optimize (calibrated, as in the tree)")
		("emax", boost::program_options::value<double>(&emax)->default_value(1800.0), "highest energy to optimize")
		("nranges", boost::program_options::value<int>(&nranges)->default_value(10), "number of energy ranges between emin and emax (logarithmic)")
		("max-events", boost::program_options::value<size_t>(&maxevents)->default_value(40000), "events per range for the optimization, evenly spread over the run")
		("step", boost::program_options::value<int>(&step)->default_value(0), "use every step-th sample (0 -> 2 when all samples come in equal pairs, otherwise 1)")
		("baseline", boost::program_options::value<int>(&baseline)->default_value(0), "samples at the start of the trace for the baseline (0 -> up to just before the pulse)")
		("cma", boost::program_options::value<int>(&cmahalfwidth)->default_value(0), "half width in samples of a moving baseline, as halfWidth of the CMA node (0 -> the mean of the --baseline samples)")
		("cma-threshold", boost::program_options::value<float>(&cmathreshold)->default_value(3.5f), "with --cma : samples further away from the moving baseline are not added to it, as rejectThreshold of the CMA node")
		("min", boost::program_options::value<int>(&peakmin)->default_value(-1), "the peak is searched from this sample on (-1 -> automatic)")
		("max", boost::program_options::value<int>(&peakmax)->default_value(-1), "the peak is searched before this sample (-1 -> automatic)")
		("threshold", boost::program_options::value<double>(&threshold)->default_value(0.0), "minimum peak height above the baseline")
		("begin", boost::program_options::value<double>(&begin)->default_value(-6.0), "start of the total integral, samples from the half height point")
		("tail", boost::program_options::value<double>(&tail)->default_value(0.0), "use this start of the tail instead of searching for the best one")
		("end", boost::program_options::value<double>(&end)->default_value(0.0), "use this end of the integrals instead of searching for the best one")
		("qdc", boost::program_options::value<size_t>(&qdcidx)->default_value(0), "QDC sum for the digitizer PSD 1 - QDC/Energy (psd_idx of the processor)");
	// clang-format on

	boost::program_options::variables_map vm;
	try {
		store(boost::program_options::command_line_parser(argc, argv).options(cmdline_options).run(), vm);
		notify(vm);
		if (vm.count("help") or argc <= 2) {
			spdlog::info(cmdline_options);
			exit(EXIT_SUCCESS);
		}
		if (not vm.count("inputfile") or not vm.count("module") or not vm.count("channel")) {
			throw std::runtime_error("need --inputfile, --module and --channel");
		}
		if (not(emin > 0.0 and emax > emin) or nranges < 1 or maxevents < 1000 or step < 0 or baseline < 0 or begin >= 0.0) {
			throw std::runtime_error("need 0 < emin < emax, nranges >= 1, max-events >= 1000, step >= 0, baseline >= 0 and begin < 0");
		}
		if (cmahalfwidth < 0 or not(cmathreshold > 0.0f)) {
			throw std::runtime_error("need cma >= 0 and cma-threshold > 0");
		}
		if (vm.count("test-weights") and not(vm["cma"].defaulted() and vm["cma-threshold"].defaulted())) {
			throw std::runtime_error("--test-weights uses the baseline the weights were made with, don't give --cma or --cma-threshold");
		}
		if (vm.count("weights") and vm.count("test-weights")) {
			throw std::runtime_error("--weights makes weights and --test-weights uses existing ones, give only one of them");
		}
		if (vm.count("gamma") and not vm.count("weights")) {
			throw std::runtime_error("--gamma needs --weights, the bands are written to the weight file");
		}
	} catch (std::exception& e) {
		spdlog::error(e.what());
		exit(EXIT_FAILURE);
	}

	try {
		if (TClass::GetClass("ProcessorStruct::RootDev") == nullptr or not TClass::GetClass("ProcessorStruct::RootDev")->HasDictionary()) {
			gSystem->Load("libRootDevStruct");
		}
		std::unique_ptr<TFile> rfile(TFile::Open(inputfile.c_str(), "READ"));
		if (rfile == nullptr or rfile->IsZombie()) {
			throw std::runtime_error("unable to open " + inputfile);
		}
		auto gettree = [&treename](TFile& file, const std::string& name) {
			auto t = file.Get<TTree>(treename.c_str());
			if (t == nullptr) {
				throw std::runtime_error("no tree " + treename + " in " + name + ", scan without '-t false' and with the RootDevProcessor in the xml");
			}
			return t;
		};
		auto tree = gettree(*rfile, inputfile);

		using Address = std::tuple<int, int, int>;
		const Address wanted(crate, module, channel);
		// calls func for every hit of the channel until it returns false, returns the hits of the other channels
		auto looptree = [&](TTree* t, const std::function<bool(const ProcessorStruct::RootDev&)>& func) {
			std::map<Address, unsigned long long> others;
			TTreeReader reader(t);
			TTreeReaderValue<RootDevVec> hits(reader, "data_vec");
			while (reader.Next()) {
				for (const auto& hit : *hits) {
					Address a(hit.crateNum, hit.modNum, hit.chanNum);
					if (a != wanted) {
						++others[a];
					} else if (not func(hit)) {
						return others;
					}
				}
			}
			if (reader.GetEntryStatus() != TTreeReader::kEntryBeyondEnd) {
				throw std::runtime_error("unable to read the branch data_vec of the tree " + treename);
			}
			return others;
		};
		auto loop = [&](const std::function<bool(const ProcessorStruct::RootDev&)>& func) { return looptree(tree, func); };

		// settings of the pulse from the first traces
		std::vector<std::vector<unsigned int>> sample;
		unsigned long long notrace = 0;
		auto others = loop([&](const ProcessorStruct::RootDev& hit) {
			if (hit.trace.empty()) {
				++notrace;
			} else if (not hit.pileup and not hit.saturation) {
				sample.push_back(hit.trace);
			}
			return sample.size() < 5000;
		});
		if (sample.empty()) {
			std::string found;
			for (const auto& [a, n] : others) {
				found += fmt::format(" {}:{}:{}", std::get<0>(a), std::get<1>(a), std::get<2>(a));
			}
			if (notrace > 0) {
				throw std::runtime_error(fmt::format("the {} hits of channel {}:{}:{} have no trace", notrace, crate, module, channel));
			}
			throw std::runtime_error(fmt::format("no hits of channel {}:{}:{} in the tree, it has (crate:module:channel){}", crate, module, channel, found.empty() ? " none" : found));
		}
		auto equalpairs = [](const std::vector<unsigned int>& t) {
			for (size_t ii = 0; ii + 1 < t.size(); ii += 2) {
				if (t[ii] != t[ii + 1]) {
					return false;
				}
			}
			return true;
		};
		const bool mainpairs = std::all_of(sample.begin(), sample.end(), equalpairs);
		if (step == 0) {
			bool pairs = mainpairs;
			step = pairs ? 2 : 1;
			if (pairs) {
				spdlog::info("samples 0 and 1, 2 and 3, ... are equal in all of the first {} traces, using every second sample", sample.size());
			}
		}
		PSDWeights::FileSettings settings;
		PSDWeights fileweights;
		if (not testfile.empty()) {
			fileweights = PSDWeights::Read(testfile, settings);
			if (settings.step != step) {
				throw std::runtime_error(fmt::format("the weights were made with step {}, this file needs step {}", settings.step, step));
			}
			baseline = settings.baseline;
			cmahalfwidth = static_cast<int>(settings.cmahalfwidth);
			cmathreshold = settings.cmathreshold;
			peakmin = static_cast<int>(settings.min);
			peakmax = static_cast<int>(settings.max);
			begin = fileweights.begin;
		}
		const size_t length = sample.front().size();
		if (2 * static_cast<size_t>(cmahalfwidth) > length) {
			throw std::runtime_error(fmt::format("--cma {} is too large for traces with {} samples", cmahalfwidth, length));
		}
		double lastuse = 0.0; // largest distance from the half height point that is inside of nearly every trace
		double firstuse = begin; // the same for the part before the pulse, only for the average pulse plots
		{
			const int first = std::max(2 * step, static_cast<int>(length / 20));
			const PSDWeights dummy = PSDWeights::Gate(-1.0, 0.0, 1.0);
			TracePSD finder(dummy, baseline > 0 ? baseline : first, 0, length, step, threshold);
			std::vector<double> crossings;
			std::vector<double> peaks;
			for (const auto& t : sample) {
				if (finder.Load(t) == TracePSD::OK) {
					crossings.push_back(finder.GetPulse().crossing * step);
					peaks.push_back(static_cast<double>(finder.GetCFD().peakidx * step));
				}
			}
			if (crossings.size() < 100) {
				throw std::runtime_error(fmt::format("found a pulse in only {} of {} traces", crossings.size(), sample.size()));
			}
			std::sort(crossings.begin(), crossings.end());
			std::sort(peaks.begin(), peaks.end());
			auto at = [](const std::vector<double>& v, double q) { return v[static_cast<size_t>(q * (v.size() - 1))]; };
			if (baseline == 0) {
				// the pulse starts a little before the half height point
				baseline = std::max(step, static_cast<int>(std::floor((at(crossings, 0.02) + begin) / step)) * step);
			}
			if (peakmin < 0) {
				peakmin = baseline;
			}
			if (peakmax < 0) {
				double spread = at(peaks, 0.98) - at(peaks, 0.5);
				peakmax = static_cast<int>(std::min(static_cast<double>(length), std::ceil(at(peaks, 0.98) + spread + 4 * step)));
			}
			firstuse = std::min(begin, -std::floor(at(crossings, 0.02) / step) * step);
			lastuse = std::floor((static_cast<double>(length) - at(crossings, 0.98)) / step - 2.0) * step;
			spdlog::info("{} samples per trace, half height point at {:.1f} (98% between {:.1f} and {:.1f}), baseline {} peak window [{}, {})", length, at(crossings, 0.5), at(crossings, 0.01), at(crossings, 0.99), baseline, peakmin, peakmax);
		}
		if (not testfile.empty()) {
			lastuse = std::max(fileweights.end, fileweights.edges.back());
		}

		// the events for the optimization
		std::vector<Range> ranges(nranges);
		for (int ii = 0; ii < nranges; ++ii) {
			ranges[ii].elow = emin * std::pow(emax / emin, static_cast<double>(ii) / nranges);
			ranges[ii].ehigh = emin * std::pow(emax / emin, static_cast<double>(ii + 1) / nranges);
		}
		// with the baseline settings from above
		auto makepsd = [&](const PSDWeights& w) {
			TracePSD calc(w, baseline, peakmin, peakmax, step, threshold);
			if (cmahalfwidth > 0) {
				calc.SetCMA(static_cast<size_t>(cmahalfwidth), cmathreshold);
			}
			return calc;
		};
		if (cmahalfwidth > 0) {
			spdlog::info("moving baseline (CMA) : halfWidth {} rejectThreshold {}", cmahalfwidth, cmathreshold);
		}
		// samples in the baseline below the pulse, the CMA stops there
		const int noisebaseline = cmahalfwidth > 0 ? 2 * cmahalfwidth + 1 : baseline;
		const PSDWeights loadgate = PSDWeights::Gate(begin, 0.0, lastuse);
		TracePSD psd = makepsd(loadgate);
		unsigned long long nhits = 0, npileup = 0, nsaturated = 0, nnotrace = 0, nnocrossing = 0, noutside = 0;
		double noisesum = 0.0;
		unsigned long long noisecount = 0;
		bool hasqdc = false;
		// reasons that make a hit unusable, the same for both passes over the tree
		auto usable = [&](const ProcessorStruct::RootDev& hit, TracePSD& calc) {
			if (hit.pileup) {
				++npileup;
				return false;
			}
			if (hit.saturation) {
				++nsaturated;
				return false;
			}
			switch (calc.Run(hit.trace)) {
				case TracePSD::NO_TRACE:
					++nnotrace;
					return false;
				case TracePSD::NO_CROSSING:
					++nnocrossing;
					return false;
				case TracePSD::OUTSIDE:
					++noutside;
					return false;
				default:
					return true;
			}
		};
		auto digitizer = [&](const ProcessorStruct::RootDev& hit) {
			if (hit.qdcSums.size() > qdcidx and hit.energy > 0.0) {
				return 1.0 - hit.qdcSums[qdcidx] / hit.energy;
			}
			return std::numeric_limits<double>::quiet_NaN();
		};
		loop([&](const ProcessorStruct::RootDev& hit) {
			++nhits;
			if (not usable(hit, psd)) {
				return true;
			}
			noisesum += psd.GetCFD().baselinesigma * psd.GetCFD().baselinesigma;
			++noisecount;
			double d = digitizer(hit);
			hasqdc = hasqdc or std::isfinite(d);
			if (hit.energy >= emin and hit.energy < emax) {
				int idx = std::clamp(static_cast<int>(nranges * std::log(hit.energy / emin) / std::log(emax / emin)), 0, nranges - 1);
				ranges[idx].Add(Event{psd.GetPulse(), static_cast<float>(d)}, maxevents);
			}
			return true;
		});
		spdlog::info("channel {}:{}:{} : {} hits, not used : {} pileup, {} saturated, {} without trace, {} without pulse in the peak window, {} with the gates outside of the trace", crate, module, channel, nhits, npileup, nsaturated, nnotrace, nnocrossing, noutside);
		const double usedbaseline = psd.GetCFD().blen;
		const double noise = std::sqrt(noisesum / std::max(1ULL, noisecount) * usedbaseline / std::max(1.0, usedbaseline - 1.0));
		ranges.erase(std::remove_if(ranges.begin(), ranges.end(), [](const Range& r) {
				     if (r.events.size() < 1000) {
					     spdlog::warn("{} keV : only {} events, range not used", RangeName(r), r.events.size());
					     return true;
				     }
				     return false;
			     }),
			     ranges.end());
		if (ranges.empty()) {
			throw std::runtime_error("no energy range has enough events, check --emin and --emax");
		}

		// the gate
		std::vector<double> tails;
		std::vector<double> ends;
		if (tail > 0.0) {
			tails.push_back(tail);
		} else {
			for (int ii = 2; ii <= 16; ++ii) {
				tails.push_back(ii * step);
			}
		}
		if (end > 0.0) {
			if (end > lastuse) {
				throw std::runtime_error(fmt::format("--end {} is outside of the trace, at most {} is possible", end, lastuse));
			}
			ends.push_back(end);
		} else {
			for (double e = 20.0 * step; e <= lastuse; e += std::max(5.0, std::floor(0.125 * e / step)) * step) {
				ends.push_back(e);
			}
		}
		if (tails.empty() or ends.empty()) {
			throw std::runtime_error("the trace is too short after the pulse");
		}
		auto scan = ScanGates(ranges, begin, tails, ends, -1);
		const GateResult gate = scan.front();
		if (not(gate.score > 0.0)) {
			throw std::runtime_error("did not find two bands in any energy range");
		}
		spdlog::info("best gates, samples from the half height point (score : geometric mean of the FOM)");
		spdlog::info("{:>8} {:>8} {:>8}", "tail", "end", "score");
		for (size_t ii = 0; ii < std::min<size_t>(5, scan.size()); ++ii) {
			spdlog::info("{:>8} {:>8} {:>8.3f}", scan[ii].tail, scan[ii].end, scan[ii].score);
		}

		// Separation on events that were not used to choose the settings : chosen on one half, tested on the other, both ways.
		struct Tested {
			double half[2] = {0.0, 0.0};
			double Mean() const { return this->half[0] > 0.0 and this->half[1] > 0.0 ? 0.5 * (this->half[0] + this->half[1]) : 0.0; }
		};
		auto fom = [&ranges](size_t idx, const Evaluator& eval, int half) {
			auto bands = FitBands(Values(ranges[idx], eval, half));
			return bands.valid ? bands.fom : 0.0;
		};
		std::vector<Tested> testdigitizer(ranges.size());
		std::vector<Tested> testgate(ranges.size());
		std::vector<Tested> testweights(ranges.size());
		std::vector<bool> usegate(ranges.size(), false);
		const bool makeweights = not weightfile.empty();
		bool haveweights = not testfile.empty();
		GateResult halfgate[2];
		for (int half = 0; half < 2; ++half) {
			const int other = 1 - half;
			halfgate[half] = tails.size() * ends.size() > 1 ? ScanGates(ranges, begin, tails, ends, half).front() : gate;
			auto evalgate = WeightEvaluator(PSDWeights::Gate(begin, halfgate[half].tail, halfgate[half].end));
			for (size_t ii = 0; ii < ranges.size(); ++ii) {
				testdigitizer[ii].half[other] = hasqdc ? fom(ii, DigitizerEvaluator, other) : 0.0;
				testgate[ii].half[other] = fom(ii, evalgate, other);
				if (not testfile.empty()) {
					testweights[ii].half[other] = fom(ii, WeightEvaluator(fileweights), other);
				}
			}
			if (makeweights) {
				auto model = MakeModel(ranges, gate, begin, lastuse, step, noisebaseline, noise, half);
				if (not model.valid) {
					throw std::runtime_error("the bands are not far enough apart in any range (FOM 1.5) to make weights, use the gate");
				}
				auto w = WeightEvaluator(MakeWeights(ranges, model, gate, std::vector<bool>(ranges.size(), false), half));
				for (size_t ii = 0; ii < ranges.size(); ++ii) {
					testweights[ii].half[other] = fom(ii, w, other);
				}
			}
		}
		if (tails.size() * ends.size() > 1 and (halfgate[0].tail != halfgate[1].tail or halfgate[0].end != halfgate[1].end)) {
			spdlog::info("the halves of the events prefer {}/{} and {}/{}, gates that close to each other are equally good", halfgate[0].tail, halfgate[0].end, halfgate[1].tail, halfgate[1].end);
		}

		// final weights from all events
		PSDWeights weights = fileweights;
		std::vector<LLRRange> llrranges(ranges.size());
		if (makeweights) {
			auto model = MakeModel(ranges, gate, begin, lastuse, step, noisebaseline, noise, -1);
			for (size_t ii = 0; ii < ranges.size(); ++ii) {
				usegate[ii] = testweights[ii].Mean() <= testgate[ii].Mean();
			}
			weights = MakeWeights(ranges, model, gate, usegate, -1);
			haveweights = true;
			settings.step = step;
			settings.baseline = baseline;
			settings.cmahalfwidth = static_cast<size_t>(cmahalfwidth);
			settings.cmathreshold = cmathreshold;
			settings.min = static_cast<size_t>(peakmin);
			settings.max = static_cast<size_t>(peakmax);

			// the bands for the neutron likelihood, with the PSD from the saved weights
			for (auto& r : llrranges) {
				r.elow = ranges[&r - llrranges.data()].elow;
				r.ehigh = ranges[&r - llrranges.data()].ehigh;
			}
			if (not gammafile.empty()) {
				std::unique_ptr<TFile> gfile(TFile::Open(gammafile.c_str(), "READ"));
				if (gfile == nullptr or gfile->IsZombie()) {
					throw std::runtime_error("unable to open " + gammafile);
				}
				TracePSD calc = makepsd(weights);
				bool pairs = true;
				size_t nsource = 0, badlength = 0;
				looptree(gettree(*gfile, gammafile), [&](const ProcessorStruct::RootDev& hit) {
					if (usable(hit, calc)) {
						++nsource;
						badlength += hit.trace.size() != length;
						pairs = pairs and equalpairs(hit.trace);
						for (auto& r : llrranges) {
							if (hit.energy >= r.elow and hit.energy < r.ehigh) {
								r.source.emplace_back(static_cast<float>(calc.GetPSD()), static_cast<float>(calc.GetTotal()));
							}
						}
					}
					return true;
				});
				if (nsource == 0) {
					throw std::runtime_error(fmt::format("no usable hits of channel {}:{}:{} in {}", crate, module, channel, gammafile));
				}
				if (pairs != mainpairs or badlength > 0) {
					throw std::runtime_error(gammafile + " was taken with other trace settings (length of the trace or second analog trace) than " + inputfile);
				}
				spdlog::info("gamma source : {} usable hits in {}", nsource, gammafile);
			}
			MakeBands(ranges, llrranges, weights);

			weights.Write(weightfile, settings, fmt::format("GenPSDOptimizer : channel {}:{}:{} of {}", crate, module, channel, inputfile));
			spdlog::info("weights for {} slices made from {} ranges with well separated bands, written to {}", model.edges.size() - 1, model.nclean, weightfile);
		}

		if (makeweights) {
			spdlog::info("bands for the neutron likelihood llr{}", gammafile.empty() ? ", both from the fit (--gamma can take the gamma band from a source)" : ", the gamma band is from the source. Gammas with llr above 0 and 2.2 in %, measured with the half of the source that was not used / expected from the bands");
			spdlog::info("{:>14} {:>16} {:>16} {:>6} {:>15} {:>15} {:>13}  {}", "energy", "gamma band", "neutron band", "FOM", "gammas > 0", "gammas > 2.2", "neutrons kept", "llr");
			for (const auto& r : llrranges) {
				auto part = [&r](int cut) {
					return r.tested > 0 ? fmt::format("{:.2f} / {:.2f}", 100.0 * r.measured[cut], 100.0 * r.expected[cut]) : fmt::format("- / {:.2f}", 100.0 * r.expected[cut]);
				};
				spdlog::info("{:>14} {:>16} {:>16} {:>6} {:>15} {:>15} {:>13}  {}", fmt::format("{:.0f}-{:.0f}", r.elow, r.ehigh),
					     r.fit.valid ? fmt::format("{:.3f} +- {:.3f}", r.fit.mean[0], r.fit.sigma[0]) : "-", r.fit.valid ? fmt::format("{:.3f} +- {:.3f}", r.fit.mean[1], r.fit.sigma[1]) : "-", FOMString(r.fit.valid ? r.fit.fom : 0.0),
					     r.fit.valid ? part(0) : "-", r.fit.valid ? part(1) : "-", r.fit.valid ? fmt::format("{:.1f} {:.1f}", 100.0 * r.kept[0], 100.0 * r.kept[1]) : "-", r.reason.empty() ? "yes" : r.reason);
			}
			if (weights.bands.empty()) {
				spdlog::warn("no energy range is good enough for a llr, the weight file has no bands");
			}
		}

		spdlog::info("FOM of each energy range, on events that were not used to choose the gate or the weights");
		spdlog::info("{:>14} {:>8} {:>10} {:>10} {:>10}  {}", "energy", "events", "digitizer", "gate", haveweights ? "weights" : "", makeweights ? "saved weights use" : "");
		bool unstable = false;
		for (size_t ii = 0; ii < ranges.size(); ++ii) {
			spdlog::info("{:>14} {:>8} {:>10} {:>10} {:>10}  {}", RangeName(ranges[ii]), ranges[ii].events.size(), FOMString(testdigitizer[ii].Mean()), FOMString(testgate[ii].Mean()),
				     haveweights ? FOMString(testweights[ii].Mean()) : "", makeweights ? (usegate[ii] ? "gate" : "weights") : "");
			for (const auto* t : {&testgate[ii], &testweights[ii]}) {
				if (t->Mean() > 0.0 and std::abs(t->half[0] - t->half[1]) > 0.1 * t->Mean()) {
					unstable = true;
					spdlog::warn("{} keV : the two halves give {:.3f} and {:.3f}, few events or the fit is not stable, check the plots of this range", RangeName(ranges[ii]), t->half[0], t->half[1]);
				}
			}
		}
		if (not unstable) {
			spdlog::info("both halves of the events agree within 10% in every range");
		}

		std::string weightattribute = makeweights ? weightfile : testfile;
		// one message, so that the node can be copied without the time stamps
		const std::string baselinenodes = cmahalfwidth > 0 ? fmt::format("\t<Baseline min=\"0\" max=\"{}\" polarity=\"auto\" />\n\t<CMA halfWidth=\"{}\" rejectThreshold=\"{}\" />\n", baseline, cmahalfwidth, cmathreshold) : "";
		const std::string baselineattribute = cmahalfwidth > 0 ? "" : fmt::format("baseline=\"{}\" ", baseline);
		spdlog::info("settings for the WaveformAnalyzer :\n<settings Crate=\"[{}]\" Module=\"[{}]\" Channel=\"[{}]\">\n{}\t<TracePSD {}min=\"{}\" max=\"{}\" begin=\"{}\" tail=\"{}\" end=\"{}\" step=\"{}\" weights=\"{}\" />\n</settings>", crate, module, channel, baselinenodes, baselineattribute, peakmin, peakmax, begin, gate.tail, gate.end, step, weightattribute);

		// plots
		std::unique_ptr<TFile> ofile(TFile::Open(outputfile.c_str(), "RECREATE"));
		if (ofile == nullptr or ofile->IsZombie()) {
			throw std::runtime_error("unable to open " + outputfile + " for writing");
		}
		auto make2d = [](const std::string& name, const std::string& title) {
			// same axes as DLS_3000_x
			auto h = std::make_unique<TH2D>(name.c_str(), (title + "; Energy (keV); PSD (arb.)").c_str(), 8192, 0.0, 8192.0, 1000, 0.0, 1.0);
			h->SetDirectory(nullptr);
			return h;
		};
		const PSDWeights gateweights = PSDWeights::Gate(begin, gate.tail, gate.end);
		{
			auto hgate = make2d("PSDvE_gate", fmt::format("Trace gate {} to {}", gate.tail, gate.end));
			auto hdigitizer = make2d("PSDvE_digitizer", "Digitizer 1 - QDC/Energy");
			auto hweights = make2d("PSDvE_weights", "Weighted trace");
			TracePSD calcgate = makepsd(gateweights);
			loop([&](const ProcessorStruct::RootDev& hit) {
				if (hasqdc) {
					hdigitizer->Fill(hit.energy, digitizer(hit));
				}
				if (usable(hit, calcgate)) {
					hgate->Fill(hit.energy, calcgate.GetPSD());
					double v, total;
					if (haveweights and calcgate.GetPulse().Contains(weights.edges.front(), weights.edges.back()) and calcgate.GetPulse().Evaluate(weights, v, total)) {
						hweights->Fill(hit.energy, v);
					}
				}
				return true;
			});
			ofile->cd();
			if (hasqdc) {
				hdigitizer->Write();
			}
			hgate->Write();
			if (haveweights) {
				hweights->Write();
			}
		}
		auto writefom = [&ranges](const std::string& name, const std::string& title, const std::vector<Tested>& tested) {
			TGraph g;
			for (size_t ii = 0; ii < ranges.size(); ++ii) {
				if (tested[ii].Mean() > 0.0) {
					g.SetPoint(g.GetN(), std::sqrt(ranges[ii].elow * ranges[ii].ehigh), tested[ii].Mean());
				}
			}
			g.SetName(name.c_str());
			g.SetTitle((title + "; Energy (keV); FOM").c_str());
			g.SetMarkerStyle(20);
			g.Write();
		};
		if (hasqdc) {
			writefom("FOM_digitizer", "Digitizer 1 - QDC/Energy", testdigitizer);
		}
		writefom("FOM_gate", "Trace gate", testgate);
		if (haveweights) {
			writefom("FOM_weights", "Weighted trace", testweights);
		}

		// average pulse of each band from the start of the trace on, from the range with the best separation
		{
			auto evalgate = WeightEvaluator(gateweights);
			size_t bestrange = std::max_element(gate.fom.begin(), gate.fom.end()) - gate.fom.begin();
			auto bands = FitBands(Values(ranges[bestrange], evalgate, -1));
			const int nbins = static_cast<int>((lastuse - firstuse) / step);
			const char* names[2] = {"pulse_lower", "pulse_upper"};
			const char* titles[2] = {"lower", "upper"};
			for (int k = 0; k < 2 and bands.valid; ++k) {
				TH1D h(names[k], fmt::format("Average pulse of the {} band, {} keV; Samples from the half height point; Fraction of the total per sample", titles[k], RangeName(ranges[bestrange])).c_str(), nbins, firstuse, firstuse + nbins * step);
				double n = 0.0;
				for (const auto& e : ranges[bestrange].events) {
					double v;
					// every bin is the average of the same pulses
					if (not e.pulse.Contains(firstuse, lastuse) or not evalgate(e, v) or std::abs(v - bands.mean[k]) > 2.0 * bands.sigma[k]) {
						continue;
					}
					double total = e.pulse.Integral(begin, gate.end);
					for (int ii = 1; ii <= nbins; ++ii) {
						h.AddBinContent(ii, e.pulse.Integral(h.GetBinLowEdge(ii), h.GetBinLowEdge(ii) + step) / (total * step));
					}
					++n;
				}
				if (n > 0.0) {
					h.Scale(1.0 / n);
				}
				h.Write();
			}
		}
		auto dir = ofile->mkdir("ranges");
		dir->cd();
		for (size_t ii = 0; ii < ranges.size(); ++ii) {
			if (hasqdc) {
				WriteRange(ranges[ii], ii, "digitizer", DigitizerEvaluator);
			}
			WriteRange(ranges[ii], ii, "gate", WeightEvaluator(gateweights));
			if (haveweights) {
				WriteRange(ranges[ii], ii, "weights", WeightEvaluator(weights));
			}
		}
		if (not weights.bands.empty()) {
			auto llrdir = ofile->mkdir("llr");
			llrdir->cd();
			for (size_t ii = 0; ii < llrranges.size(); ++ii) {
				WriteBands(llrranges[ii], ranges[ii], ii, WeightEvaluator(weights));
			}
			ofile->cd();
			auto writellr = [&](TTree* t, const std::string& name, const std::string& title) {
				TH2D h(name.c_str(), (title + "; Energy (keV); ln(neutron / gamma)").c_str(), 2048, 0.0, 8192.0, 400, -20.0, 20.0);
				h.SetDirectory(nullptr);
				TracePSD calc = makepsd(weights);
				looptree(t, [&](const ProcessorStruct::RootDev& hit) {
					if (usable(hit, calc)) {
						h.Fill(hit.energy, calc.GetLLR());
					}
					return true;
				});
				ofile->cd();
				h.Write();
			};
			writellr(tree, "LLRvE", "Neutron likelihood");
			if (not gammafile.empty()) {
				std::unique_ptr<TFile> gfile(TFile::Open(gammafile.c_str(), "READ"));
				writellr(gettree(*gfile, gammafile), "LLRvE_source", "Neutron likelihood, gamma source");
			}
			ofile->cd();
		}
		ofile->Close();
		spdlog::info("plots are in {}", outputfile);
	} catch (std::exception& e) {
		spdlog::error(e.what());
		exit(EXIT_FAILURE);
	}
	return EXIT_SUCCESS;
}
