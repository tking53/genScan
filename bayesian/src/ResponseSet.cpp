#include "ResponseSet.hpp"

#include <cmath>
#include <memory>
#include <sstream>
#include <stdexcept>

#include <spdlog/spdlog.h>

#include <TAxis.h>
#include <TFile.h>
#include <TH1.h>
#include <TH2.h>

#include "BayesConfig.hpp"

namespace Bayesian {
	ResponseSet::ResponseSet() :
		HaveBackground(false) {
	}

	size_t ResponseSet::AddSegment(const Segment& s, const std::vector<double>& data, const std::vector<double>& background) {
		Segment seg = s;
		seg.offset = this->Data.size();
		this->Data.insert(this->Data.end(), data.begin(), data.end());
		if (not background.empty()) {
			if (background.size() != data.size()) {
				throw std::runtime_error("the background of " + s.name + " has " + std::to_string(background.size()) + " bins, the data " + std::to_string(data.size()));
			}
			this->HaveBackground = true;
		}
		this->Background.resize(seg.offset);
		if (background.empty()) {
			this->Background.insert(this->Background.end(), data.size(), 0.0);
		} else {
			this->Background.insert(this->Background.end(), background.begin(), background.end());
		}
		this->Segments.push_back(seg);
		return seg.offset;
	}

	void ResponseSet::AddState(State s) {
		if (s.r.size() != this->Data.size()) {
			throw std::runtime_error("state " + std::to_string(s.index) + " has " + std::to_string(s.r.size()) + " bins, the measured spectra " + std::to_string(this->Data.size()));
		}
		s.first = s.r.size();
		s.last = 0;
		s.sum = 0.0;
		for (size_t ii = 0; ii < s.r.size(); ++ii) {
			if (s.r[ii] != 0.0) {
				s.first = std::min(s.first, ii);
				s.last = ii + 1;
				s.sum += s.r[ii];
			}
		}
		if (s.last == 0) {
			s.first = 0;
		}
		this->States.push_back(std::move(s));
	}

	namespace {
		std::unique_ptr<TFile> Open(const std::string& path) {
			std::unique_ptr<TFile> f(TFile::Open(path.c_str(), "READ"));
			if (not f or f->IsZombie()) {
				throw std::runtime_error("cannot open the ROOT file " + path);
			}
			return f;
		}

		/// a histogram of a file, taken out of it (it stays when the file closes)
		template <typename T>
		std::unique_ptr<T> Get(TFile& f, const HistRef& ref, const std::string& what) {
			TObject* o = f.Get(ref.hist.c_str());
			if (o == nullptr) {
				throw std::runtime_error(what + " : there is no " + ref.hist + " in " + ref.file);
			}
			T* h = dynamic_cast<T*>(o);
			if (h == nullptr) {
				throw std::runtime_error(what + " : " + ref.hist + " in " + ref.file + " is a " + o->ClassName() + ", not a " + T::Class_Name());
			}
			// taken out of the file (not copied : a large matrix once in memory)
			h->SetDirectory(nullptr);
			return std::unique_ptr<T>(h);
		}

		std::string Describe(const TAxis& a) {
			std::ostringstream t;
			t << a.GetNbins() << " bins from " << a.GetXmin() << " to " << a.GetXmax() << (a.GetXbins()->GetSize() > 0 ? " (variable)" : "");
			return t.str();
		}

		/// the same bin edges, or a message naming both binnings and the first edge that differs
		void SameBinning(const TAxis& a, const std::string& an, const TAxis& b, const std::string& bn) {
			const double tol = 1e-9 * std::max(1.0, std::fabs(a.GetXmax() - a.GetXmin()));
			if (a.GetNbins() != b.GetNbins()) {
				throw std::runtime_error("the binning of " + bn + " (" + Describe(b) + ") is not that of " + an + " (" + Describe(a) + ") : rebin one of them, GenBayesUnfold does not");
			}
			for (int ii = 1; ii <= a.GetNbins() + 1; ++ii) {
				if (std::fabs(a.GetBinLowEdge(ii) - b.GetBinLowEdge(ii)) > tol) {
					std::ostringstream t;
					t << "the binning of " << bn << " (" << Describe(b) << ") is not that of " << an << " (" << Describe(a) << ") : edge " << ii - 1 << " is " << b.GetBinLowEdge(ii) << " against " << a.GetBinLowEdge(ii) << " ; rebin one of them, GenBayesUnfold does not";
					throw std::runtime_error(t.str());
				}
			}
		}

		/// the bins (ROOT numbering) whose centre is in the range, all without
		std::pair<int, int> CutBins(const TAxis& a, const std::optional<std::pair<double, double>>& range) {
			int lo = 1, hi = a.GetNbins();
			if (range) {
				lo = a.GetNbins() + 1;
				hi = 0;
				for (int ii = 1; ii <= a.GetNbins(); ++ii) {
					const double c = a.GetBinCenter(ii);
					if (c >= range->first and c <= range->second) {
						lo = std::min(lo, ii);
						hi = std::max(hi, ii);
					}
				}
			}
			if (hi < lo) {
				throw std::runtime_error("no bin of the data has its centre in Range [" + std::to_string(range->first) + ", " + std::to_string(range->second) + "]");
			}
			return {lo, hi};
		}

		/// a response of whole sum whole, its cut bins in cut ; dropped (false) when empty or nothing in Range
		bool MakeState(State& s, std::vector<double> cut, double whole, bool normalize, std::vector<std::string>& dropped, const std::string& name) {
			double insum = 0.0;
			for (double v : cut) {
				if (v < 0.0) {
					throw std::runtime_error(name + " has negative contents : a response function must not");
				}
				insum += v;
			}
			if (not (whole > 0.0)) {
				dropped.push_back(name + " : empty");
				return false;
			}
			if (not (insum > 0.0)) {
				dropped.push_back(name + " : no counts in Range");
				return false;
			}
			s.norm = normalize ? 1.0 / whole : 1.0;
			for (double& v : cut) {
				v *= s.norm;
			}
			s.r = std::move(cut);
			return true;
		}
	}

	ResponseSet LoadResponses(const Config& c) {
		ResponseSet set;
		auto df = Open(c.data.file);
		auto data = Get<TH1>(*df, c.data, "Data");
		if (data->GetDimension() != 1) {
			throw std::runtime_error("Data : " + c.data.hist + " is " + std::to_string(data->GetDimension()) + "D, this version unfolds a 1D spectrum");
		}
		const TAxis& dx = *data->GetXaxis();
		const auto [b1, b2] = CutBins(dx, c.range);
		Segment seg;
		seg.name = c.data.hist;
		seg.firstbin = b1;
		std::vector<double> d, bg;
		for (int ii = b1; ii <= b2; ++ii) {
			seg.edges.push_back(dx.GetBinLowEdge(ii));
			d.push_back(data->GetBinContent(ii));
			if (d.back() < 0.0) {
				throw std::runtime_error("Data : " + c.data.hist + " has negative counts (bin " + std::to_string(ii) + ") : Richardson-Lucy needs counts ; give the background as Background instead of subtracting it");
			}
		}
		seg.edges.push_back(dx.GetBinUpEdge(b2));
		if (c.background) {
			auto bf = Open(c.background->file);
			auto b = Get<TH1>(*bf, *c.background, "Background");
			SameBinning(dx, "the data " + c.data.hist, *b->GetXaxis(), "the background " + c.background->hist);
			for (int ii = b1; ii <= b2; ++ii) {
				bg.push_back(std::max(0.0, b->GetBinContent(ii)));
			}
		}
		set.AddSegment(seg, d, bg);
		auto inrange = [&](double tag) { return not c.responserange or (tag >= c.responserange->first and tag <= c.responserange->second); };
		int outside = 0;
		if (c.mode == ResponseMode::Matrix2D) {
			auto mf = Open(c.matrix.file);
			auto m = Get<TH2>(*mf, c.matrix, "Response");
			SameBinning(dx, "the data " + c.data.hist, *m->GetXaxis(), "the response " + c.matrix.hist + " (its x axis)");
			const TAxis& ay = *m->GetYaxis();
			for (int jj = 1; jj <= ay.GetNbins(); ++jj) {
				State s;
				s.index = jj;
				s.tag = ay.GetBinCenter(jj);
				s.lo = ay.GetBinLowEdge(jj);
				s.hi = ay.GetBinUpEdge(jj);
				s.hasedges = true;
				if (not inrange(s.tag)) {
					++outside;
					continue;
				}
				double whole = 0.0;
				for (int ii = 1; ii <= m->GetNbinsX(); ++ii) {
					whole += m->GetBinContent(ii, jj);
				}
				std::vector<double> cut;
				for (int ii = b1; ii <= b2; ++ii) {
					cut.push_back(m->GetBinContent(ii, jj));
				}
				std::ostringstream name;
				name << "y bin " << jj << " (" << s.tag << ")";
				if (MakeState(s, cut, whole, c.normalize, set.dropped, name.str())) {
					set.AddState(std::move(s));
				}
			}
		} else {
			for (size_t kk = 0; kk < c.list.size(); ++kk) {
				const ListEntry& e = c.list[kk];
				auto lf = Open(e.ref.file);
				auto h = Get<TH1>(*lf, e.ref, "Response.Hists[" + std::to_string(kk) + "]");
				if (h->GetDimension() != 1) {
					throw std::runtime_error("Response.Hists[" + std::to_string(kk) + "] : " + e.ref.hist + " is not 1D");
				}
				SameBinning(dx, "the data " + c.data.hist, *h->GetXaxis(), "the response " + e.ref.hist);
				State s;
				s.index = static_cast<int>(kk) + 1;
				s.tag = e.tag ? *e.tag : static_cast<double>(kk + 1);
				s.lo = s.hi = s.tag;
				if (not inrange(s.tag)) {
					++outside;
					continue;
				}
				double whole = 0.0;
				for (int ii = 1; ii <= h->GetNbinsX(); ++ii) {
					whole += h->GetBinContent(ii);
				}
				std::vector<double> cut;
				for (int ii = b1; ii <= b2; ++ii) {
					cut.push_back(h->GetBinContent(ii));
				}
				if (MakeState(s, cut, whole, c.normalize, set.dropped, e.ref.hist)) {
					set.AddState(std::move(s));
				}
			}
		}
		if (outside > 0) {
			spdlog::info("{} response functions outside ResponseRange [{}, {}] left out", outside, c.responserange->first, c.responserange->second);
		}
		for (const auto& d : set.dropped) {
			spdlog::warn("left out {}", d);
		}
		if (set.GetStates().empty()) {
			throw std::runtime_error("no response function is left to unfold with (see the ones left out above)");
		}
		return set;
	}
}
