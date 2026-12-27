#ifndef __BAYES_BACKEND_HPP__
#define __BAYES_BACKEND_HPP__

#include <memory>
#include <string>
#include <vector>

namespace Bayesian {
	class ResponseSet;

	/// where the iterations run (the config's Compute)
	struct ComputeOptions {
		ComputeOptions();

		/// "auto" (a GPU when there is one, else the CPU), "cpu" or "gpu"
		std::string device;
		/// the OpenCL platform, -1 : any
		int platform;
		/// the GPU of that platform (or of all of them), from 0
		int index;
	};

	/// the work of one Richardson-Lucy iteration on a ResponseSet : the host loop (RichardsonLucy) drives it and keeps
	/// the stop rules, the history and the log ; a backend only holds the data, the weights and the folded spectrum
	class RLBackend {
		public:
			virtual ~RLBackend() = default;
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
	};

	/// the reference : double, single threaded
	class CpuBackend : public RLBackend {
		public:
			explicit CpuBackend(const ResponseSet& set);
			std::string Name() const override { return "the CPU (double, one thread)"; }
			void SetData(const std::vector<double>& data) override;
			double SetWeights(const std::vector<double>& w) override;
			double Iterate() override;
			void GetWeights(std::vector<double>& w) override { w = this->W; }
			void GetFolded(std::vector<double>& f) override { f = this->F; }
			bool SinglePrecision() const override { return false; }

		private:
			void Fold();
			double Chi2() const;

			const ResponseSet& Set;
			std::vector<double> D, W, F, Q;
	};

	/// the OpenCL GPUs this build can use, "platform p device i : name (memory)" ; empty without OpenCL or without a GPU
	std::vector<std::string> GpuDevices();
	/// the backend the options ask for ; gpu without a usable GPU throws, auto falls back to the CPU (and logs it)
	std::unique_ptr<RLBackend> MakeBackend(const ResponseSet& set, const ComputeOptions& o);
}

#endif
