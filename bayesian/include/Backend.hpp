#ifndef __BAYES_BACKEND_HPP__
#define __BAYES_BACKEND_HPP__

#include <cmath>
#include <map>
#include <memory>
#include <string>
#include <vector>

namespace Bayesian {
	class ResponseSet;
	class Row;

	/// where the iterations run (the config's Compute)
	struct ComputeOptions {
		ComputeOptions();

		/// "auto" (a GPU when there is one, else the CPU), "cpu" or "gpu"
		std::string device;
		/// the OpenCL platform, -1 : any
		int platform;
		/// the GPU of that platform (or of all of them), from 0
		int index;
		/// the layout of the response functions on the GPU : "auto" (sparse when at least SparseAbove of the values
		/// are not stored), "dense" or "sparse" (one run per row, as the host keeps them)
		std::string storage;
	};

	/// auto takes the sparse layout from this fraction of the values not stored on
	constexpr double SparseAbove = 0.25;

	/// the fraction of the values of the set's responses (states x bins) the runs leave out, and whether the GPU lays
	/// them out sparse
	double EmptyFraction(const ResponseSet& set);
	bool UseSparse(const ComputeOptions& o, const ResponseSet& set);

	/// the work of one Richardson-Lucy iteration on a ResponseSet : the host loop (RichardsonLucy) drives it and keeps
	/// the stop rules, the history and the log ; a backend only holds the data, the weights and the folded spectrum
	/// one bin's Poisson deviance, 2 (f - d + d ln(d / f)) (2 f for d = 0), as 2 f g(x) with x = (d - f) / f and
	/// g(x) = (1 + x) ln(1 + x) - x : its series for |x| < 0.05 (to x^8, 1e-11 of g), log1p beyond, so the two large
	/// parts that nearly cancel when d is near f are never subtracted (f > 0)
	inline double DevianceTerm(double d, double f) {
		if (not (d > 0.0)) {
			return 2.0 * f;
		}
		const double x = (d - f) / f;
		double g = 0.0;
		if (std::fabs(x) < 0.05) {
			g = x * x * (1.0 / 2.0 + x * (-1.0 / 6.0 + x * (1.0 / 12.0 + x * (-1.0 / 20.0 + x * (1.0 / 30.0 + x * (-1.0 / 42.0 + x * (1.0 / 56.0)))))));
		} else {
			g = (1.0 + x) * std::log1p(x) - x;
		}
		return 2.0 * f * g;
	}

	class RLBackend {
		public:
			virtual ~RLBackend() = default;
			/// the fit's statistic from now on : the Poisson deviance (true) or Pearson's chi2 (false, the default)
			virtual void SetDeviance(bool on) = 0;
			/// what it runs on, for the log
			virtual std::string Name() const = 0;
			/// the data of this fit (a replica changes them), the measured vector
			virtual void SetData(const std::vector<double>& data) = 0;
			/// new weights : folds them and returns chi2 of that fold
			virtual double SetWeights(const std::vector<double>& w) = 0;
			/// one iteration : w_j <- w_j / s_j sum_i R_ij d_i / f_i, then the fold ; returns its chi2
			virtual double Iterate() = 0;
			virtual void GetWeights(std::vector<double>& w) = 0;
			virtual void GetFolded(std::vector<double>& f) = 0;
			/// true for float arithmetic (a Tolerance below about 1e-6 is then noise)
			virtual bool SinglePrecision() const = 0;
			/// a new fixed background (a replica resamples it)
			virtual void SetBackground(const std::vector<double>& b) = 0;
			/// a new response for state j (a free background scale, resampled), over the whole vector, within the span
			/// of the set's ; sum its sum
			virtual void SetResponse(size_t j, const std::vector<double>& r, double sum) = 0;
	};

	/// K fits of the same response functions at once (the replicas), each read of the matrix used by all of them ;
	/// replica k has its own data, fixed background and free-scale rows (resampled), and stops on its own
	class RLBatch {
		public:
			virtual ~RLBatch() = default;
			/// the replicas' statistic : the Poisson deviance (true) or Pearson's chi2 (false)
			virtual void SetBatchDeviance(bool on) = 0;
			/// K
			virtual int BatchSize() const = 0;
			virtual void SetBatchData(int k, const std::vector<double>& d) = 0;
			virtual void SetBatchBackground(int k, const std::vector<double>& b) = 0;
			/// the rows of the free background scales of replica k (states Responses() on), over the whole vector
			virtual void SetBatchScaleRows(int k, const std::vector<std::vector<double>>& rows) = 0;
			/// the weights of each replica (w[k], all the states) : folds them, returns the chi2 of each
			virtual std::vector<double> SetBatchWeights(const std::vector<std::vector<double>>& w) = 0;
			/// one iteration of the replicas with active[k] != 0 (the others keep their weights) ; the chi2 of each
			virtual std::vector<double> IterateBatch(const std::vector<int>& active) = 0;
			virtual void GetBatchWeights(std::vector<std::vector<double>>& w) = 0;
	};

	/// the batch of a backend : the OpenCL one with K >= 2 (its matrix is shared), nullptr otherwise (the CPU, or the
	/// kernels would not build : then the replicas run one by one, and the log says why) ; owned by the backend
	RLBatch* MakeBatch(RLBackend& backend, int k);

	/// the update of one weight : w a / s (Richardson-Lucy), or with a gaussian prior (mean mu, 1 / sigma^2 iv) the
	/// maximum of the EM step's posterior, z ln w - w s - (w - mu)^2 iv / 2 with z = w a, the positive root of
	/// iv w^2 + (s - mu iv) w - z = 0
	inline double UpdateWeight(double w, double a, double s, double mu, double iv) {
		if (not (iv > 0.0)) {
			return s > 0.0 ? w * a / s : w;
		}
		const double z = w * a, c = s - mu * iv, disc = std::sqrt(c * c + 4.0 * z * iv);
		return c >= 0.0 ? (disc + c > 0.0 ? 2.0 * z / (c + disc) : 0.0) : (disc - c) / (2.0 * iv);
	}

	/// the reference : double, single threaded
	class CpuBackend : public RLBackend {
		public:
			explicit CpuBackend(const ResponseSet& set);
			void SetDeviance(bool on) override { this->Deviance = on; }
			std::string Name() const override { return "the CPU (double, one thread)"; }
			void SetData(const std::vector<double>& data) override;
			double SetWeights(const std::vector<double>& w) override;
			double Iterate() override;
			void GetWeights(std::vector<double>& w) override { w = this->W; }
			void GetFolded(std::vector<double>& f) override { f = this->F; }
			bool SinglePrecision() const override { return false; }
			void SetBackground(const std::vector<double>& b) override { this->B = b; }
			void SetResponse(size_t j, const std::vector<double>& r, double sum) override;

		private:
			void Fold();
			double Chi2() const;

			const ResponseSet& Set;
			std::vector<double> D, W, F, Q, B;
			/// each state's response (the set's, or one SetResponse gave), its sum, its prior
			std::vector<const Row*> R;
			std::map<size_t, Row> Owned;
			std::vector<double> S, Mu, Iv;
			/// the statistic : the Poisson deviance, or Pearson's chi2
			bool Deviance;
	};

	/// the OpenCL GPUs this build can use, "platform p device i : name (memory)" ; empty without OpenCL or without a GPU
	std::vector<std::string> GpuDevices();
	/// the backend the options ask for ; gpu without a usable GPU throws, auto falls back to the CPU (and logs it)
	std::unique_ptr<RLBackend> MakeBackend(const ResponseSet& set, const ComputeOptions& o);
}

#endif
