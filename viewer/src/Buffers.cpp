#include <algorithm>
#include <cmath>
#include <stdexcept>

#include "TH2Poly.h"

#include "Buffers.hpp"
#include "ViewerCommand.hpp"

namespace Viewer {
	Buffers::Buffers() :
		Crunch(1) {
	}

	TH1D* Buffers::Get(int which) const {
		if (which != 1 and which != 2) {
			throw std::runtime_error("there are only buffers 1 and 2");
		}
		return this->B[which - 1].get();
	}

	void Buffers::Set(int which, std::unique_ptr<TH1D> his) {
		if (which != 1 and which != 2) {
			throw std::runtime_error("there are only buffers 1 and 2");
		}
		if (his) {
			his->SetDirectory(nullptr);
			his->SetName(which == 1 ? "B1" : "B2");
		}
		this->B[which - 1] = std::move(his);
	}

	void Buffers::Zero(int which) {
		if (TH1D* h = this->Get(which); h != nullptr) {
			h->Reset("ICES");
		}
	}

	void Buffers::Swap() {
		std::swap(this->B[0], this->B[1]);
		if (this->B[0]) {
			this->B[0]->SetName("B1");
		}
		if (this->B[1]) {
			this->B[1]->SetName("B2");
		}
	}

	std::unique_ptr<TH1D> ToTH1D(const TH1& his, const std::string& name) {
		if (his.GetDimension() != 1) {
			throw std::runtime_error(std::string(his.GetName()) + " is not a 1D histogram");
		}
		const TAxis* ax = his.GetXaxis();
		std::unique_ptr<TH1D> out;
		if (ax->GetXbins()->GetSize() > 0) {
			out = std::make_unique<TH1D>(name.c_str(), his.GetTitle(), ax->GetNbins(), ax->GetXbins()->GetArray());
		} else {
			out = std::make_unique<TH1D>(name.c_str(), his.GetTitle(), ax->GetNbins(), ax->GetXmin(), ax->GetXmax());
		}
		out->SetDirectory(nullptr);
		out->GetXaxis()->SetTitle(ax->GetTitle());
		out->GetYaxis()->SetTitle(his.GetYaxis()->GetTitle());
		for (int ii = 0; ii <= ax->GetNbins() + 1; ++ii) {
			out->SetBinContent(ii, his.GetBinContent(ii));
		}
		out->SetEntries(his.GetEntries());
		return out;
	}

	std::string FlowText(const TH1& his, double coef) {
		if (his.InheritsFrom(TH2Poly::Class())) {
			// the overflow bins of a TH2Poly are -1 to -9, the regions around the polygons
			double outside = 0.0;
			for (int ii = 1; ii <= 9; ++ii) {
				outside += his.GetBinContent(-ii);
			}
			return "outside the polygons " + FormatValue(outside * coef, 12);
		}
		const int nx = his.GetNbinsX();
		if (his.GetDimension() == 1) {
			return "underflow " + FormatValue(his.GetBinContent(0) * coef, 12) + ", overflow " + FormatValue(his.GetBinContent(nx + 1) * coef, 12);
		}
		const int ny = his.GetNbinsY();
		double xunder = 0.0, xover = 0.0, yunder = 0.0, yover = 0.0;
		for (int jj = 0; jj <= ny + 1; ++jj) {
			xunder += his.GetBinContent(0, jj);
			xover += his.GetBinContent(nx + 1, jj);
		}
		for (int ii = 0; ii <= nx + 1; ++ii) {
			yunder += his.GetBinContent(ii, 0);
			yover += his.GetBinContent(ii, ny + 1);
		}
		return "x underflow " + FormatValue(xunder * coef, 12) + ", x overflow " + FormatValue(xover * coef, 12) + ", y underflow " + FormatValue(yunder * coef, 12) + ", y overflow " + FormatValue(yover * coef, 12);
	}

	std::unique_ptr<TH1D> ShiftGain(const TH1D& his, const GainShift& shift) {
		if (shift.xi2 == shift.xi1) {
			throw std::runtime_error("the gain shift needs XI1 != XI2");
		}
		const double b = (shift.xf2 - shift.xf1) / (shift.xi2 - shift.xi1);
		const double a = shift.xf1 - b * shift.xi1;
		if (b <= 0.0) {
			throw std::runtime_error("the gain shift has to keep the channel order (B > 0)");
		}
		const int nci = his.GetNbinsX();
		int ncf = shift.ncf;
		if (ncf == 0) {
			ncf = static_cast<int>(std::ceil(a + b * nci));
		} else if (ncf < 0) {
			ncf = nci;
		}
		if (ncf < 1) {
			throw std::runtime_error("the gain shift leaves no channels");
		}
		const double width = his.GetXaxis()->GetBinWidth(1);
		const double origin = his.GetXaxis()->GetXmin();
		auto out = std::make_unique<TH1D>(his.GetName(), his.GetTitle(), ncf, origin, origin + ncf * width);
		out->SetDirectory(nullptr);
		out->GetXaxis()->SetTitle(his.GetXaxis()->GetTitle());
		for (int ci = 0; ci < nci; ++ci) {
			const double counts = his.GetBinContent(ci + 1);
			if (counts == 0.0) {
				continue;
			}
			// channel ci covers [ci, ci + 1) and goes to [lo, hi)
			const double lo = a + b * ci;
			const double hi = a + b * (ci + 1);
			int first = static_cast<int>(std::floor(lo));
			int last = static_cast<int>(std::floor(hi));
			for (int cf = std::max(first, 0); cf <= std::min(last, ncf - 1); ++cf) {
				const double overlap = std::min(hi, cf + 1.0) - std::max(lo, static_cast<double>(cf));
				if (overlap > 0.0) {
					out->AddBinContent(cf + 1, counts * overlap / (hi - lo));
				}
			}
		}
		out->SetEntries(his.GetEntries());
		return out;
	}

	std::unique_ptr<TH1D> CrunchHist(const TH1D& his, int n) {
		if (n < 1) {
			throw std::runtime_error("the crunch has to be 1 or more");
		}
		if (n == 1) {
			return std::unique_ptr<TH1D>(static_cast<TH1D*>(his.Clone()));
		}
		const int nci = his.GetNbinsX();
		const int ncf = nci / n;
		if (ncf < 1) {
			throw std::runtime_error("the crunch is larger than the histogram");
		}
		const double width = his.GetXaxis()->GetBinWidth(1);
		const double origin = his.GetXaxis()->GetXmin();
		auto out = std::make_unique<TH1D>(his.GetName(), his.GetTitle(), ncf, origin, origin + ncf * n * width);
		out->SetDirectory(nullptr);
		out->GetXaxis()->SetTitle(his.GetXaxis()->GetTitle());
		for (int cf = 0; cf < ncf; ++cf) {
			double sum = 0.0;
			for (int jj = 0; jj < n; ++jj) {
				sum += his.GetBinContent(cf * n + jj + 1);
			}
			out->SetBinContent(cf + 1, sum);
		}
		out->SetEntries(his.GetEntries());
		return out;
	}

	void AddScaled(std::unique_ptr<TH1D>& target, const TH1D& source, double fac) {
		if (not target) {
			target.reset(static_cast<TH1D*>(source.Clone()));
			target->SetDirectory(nullptr);
			target->Reset("ICES");
		}
		const int n = std::min(target->GetNbinsX(), source.GetNbinsX());
		for (int ii = 1; ii <= n; ++ii) {
			target->SetBinContent(ii, target->GetBinContent(ii) + fac * source.GetBinContent(ii));
		}
	}

	void CombineInto(TH1D& target, const TH1D& other, Combine how, double fac) {
		const int n = std::min(target.GetNbinsX(), other.GetNbinsX());
		for (int ii = 1; ii <= n; ++ii) {
			const double t = target.GetBinContent(ii);
			const double o = other.GetBinContent(ii);
			double v = t;
			switch (how) {
			case Combine::DIVIDE:
				v = (o != 0.0) ? fac * t / o : 0.0;
				break;
			case Combine::MAX:
				v = std::max(t, o);
				break;
			case Combine::MIN:
				v = std::min(t, o);
				break;
			}
			target.SetBinContent(ii, v);
		}
	}
} // namespace Viewer
