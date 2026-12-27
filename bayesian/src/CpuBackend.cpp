#include "Backend.hpp"

#include "ResponseSet.hpp"

namespace Bayesian {
	ComputeOptions::ComputeOptions() :
		device("auto"),
		platform(-1),
		index(0),
		storage("auto") {
	}

	double EmptyFraction(const ResponseSet& set) {
		const double all = static_cast<double>(set.Size()) * static_cast<double>(set.GetStates().size());
		return all > 0.0 ? 1.0 - static_cast<double>(set.StoredValues()) / all : 0.0;
	}

	bool UseSparse(const ComputeOptions& o, const ResponseSet& set) {
		return o.storage == "sparse" or (o.storage == "auto" and EmptyFraction(set) >= SparseAbove);
	}

	CpuBackend::CpuBackend(const ResponseSet& set) :
		Set(set),
		D(set.GetData()),
		W(set.GetStates().size(), 0.0),
		F(set.Size(), 0.0),
		Q(set.Size(), 0.0),
		B(set.GetBackground()),
		Deviance(false) {
		for (const auto& s : set.GetStates()) {
			this->R.push_back(&s.r);
			this->S.push_back(s.sum);
			this->Mu.push_back(s.priormean);
			this->Iv.push_back(s.priorsigma > 0.0 ? 1.0 / (s.priorsigma * s.priorsigma) : 0.0);
		}
	}

	void CpuBackend::SetResponse(size_t j, const std::vector<double>& r, double sum) {
		this->Owned[j] = Row(r, this->Set.RowStarts());
		this->R[j] = &this->Owned[j];
		this->S[j] = sum;
	}

	void CpuBackend::SetData(const std::vector<double>& data) {
		this->D = data;
	}

	void CpuBackend::Fold() {
		this->F = this->B;
		const auto& states = this->Set.GetStates();
		for (size_t j = 0; j < states.size(); ++j) {
			const double wj = this->W[j];
			this->R[j]->Each([&](size_t i, double v) { this->F[i] += wj * v; });
		}
	}

	double CpuBackend::Chi2() const {
		double c = 0.0;
		for (size_t i = 0; i < this->D.size(); ++i) {
			// a NaN fit is not skipped : it makes chi2 NaN (the fit is refused) instead of hiding it
			if (not (this->F[i] <= 0.0)) {
				c += this->Deviance ? DevianceTerm(this->D[i], this->F[i]) : (this->D[i] - this->F[i]) * (this->D[i] - this->F[i]) / this->F[i];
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
			if (not (this->S[j] > 0.0)) {
				continue;
			}
			double a = 0.0;
			this->R[j]->Each([&](size_t i, double v) { a += v * this->Q[i]; });
			this->W[j] = UpdateWeight(this->W[j], a, this->S[j], this->Mu[j], this->Iv[j]);
		}
		this->Fold();
		return this->Chi2();
	}
}
