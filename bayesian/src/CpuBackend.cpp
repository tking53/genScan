#include "Backend.hpp"

#include "ResponseSet.hpp"

namespace Bayesian {
	ComputeOptions::ComputeOptions() :
		device("auto"),
		platform(-1),
		index(0) {
	}

	CpuBackend::CpuBackend(const ResponseSet& set) :
		Set(set),
		D(set.GetData()),
		W(set.GetStates().size(), 0.0),
		F(set.Size(), 0.0),
		Q(set.Size(), 0.0) {
	}

	void CpuBackend::SetData(const std::vector<double>& data) {
		this->D = data;
	}

	void CpuBackend::Fold() {
		this->F = this->Set.GetBackground();
		const auto& states = this->Set.GetStates();
		for (size_t j = 0; j < states.size(); ++j) {
			const State& s = states[j];
			const double wj = this->W[j];
			for (size_t i = s.first; i < s.last; ++i) {
				this->F[i] += wj * s.r[i];
			}
		}
	}

	double CpuBackend::Chi2() const {
		double c = 0.0;
		for (size_t i = 0; i < this->D.size(); ++i) {
			if (this->F[i] > 0.0) {
				c += (this->D[i] - this->F[i]) * (this->D[i] - this->F[i]) / this->F[i];
			}
		}
		return c;
	}

	double CpuBackend::SetWeights(const std::vector<double>& w) {
		this->W = w;
		this->Fold();
		return this->Chi2();
	}

	double CpuBackend::Iterate() {
		const size_t n = this->D.size();
		for (size_t i = 0; i < n; ++i) {
			this->Q[i] = this->F[i] > 0.0 ? this->D[i] / this->F[i] : 0.0;
		}
		const auto& states = this->Set.GetStates();
		for (size_t j = 0; j < states.size(); ++j) {
			const State& s = states[j];
			if (not (s.sum > 0.0)) {
				continue;
			}
			double a = 0.0;
			for (size_t i = s.first; i < s.last; ++i) {
				a += s.r[i] * this->Q[i];
			}
			this->W[j] *= a / s.sum;
		}
		this->Fold();
		return this->Chi2();
	}
}
