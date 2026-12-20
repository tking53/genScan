#ifndef __REPEATED_FILLS_HPP__
#define __REPEATED_FILLS_HPP__

#include <cstddef>
#include <stdexcept>
#include <string>
#include <vector>

#include "TH1.h"
#include "TAxis.h"
#include "TArrayD.h"

#include "LazyPlot.hpp"

namespace PLOTS {
	/// Unit weight fills of one histogram that repeat the same point over and over, e.g. a crystal energy of 0 for
	/// every event in which the crystal did not fire. Instead of one ROOT fill per event, consecutive fills of the same
	/// point are counted and applied in one go when the point changes or at the end of the scan (Apply(), called by
	/// PlotRegistry::WriteAllPlots). The bin contents, entries and statistics come out as if every fill had been done.
	///
	/// The caller passes an index for each different point it fills per event (e.g. the crystal number), so that
	/// points that stay the same from event to event keep their own counter.
	///
	/// NOTE for the live view (GenScanor -p): until Apply() runs the histogram is missing the fills that are still
	/// being counted, i.e. the current run of a repeated point. For a point that repeats for the whole scan (a
	/// detector that never fires) that is every fill, so the live plot can show an empty or low zero bin while the
	/// written file has the full count. The entries and statistics (mean, RMS) of the counted fills are also only
	/// added at the end. Only the plots written at the end of the scan are complete.
	class RepeatedFills {
	public:
		RepeatedFills(TH1* h, size_t npoints)
			: is2d(h->GetDimension() == 2)
			, points(npoints) {
			this->SetHistogram(h);
		}

		/// for a 2D plot that may not be made yet, that happens when the first counted fills are applied
		RepeatedFills(LazyPlot2D* p, size_t npoints)
			: lazy(p)
			, is2d(true)
			, points(npoints) {}

		/// make room for at least npoints different points
		void Resize(size_t npoints) {
			if (npoints > this->points.size()) {
				this->points.resize(npoints);
			}
		}

		/// 1D histogram : same as his->Fill(x)
		void Fill(size_t idx, double x) {
			this->Fill(idx, x, 0.0);
		}

		/// 2D histogram : same as his->Fill(x, y)
		void Fill(size_t idx, double x, double y) {
			if (idx >= this->points.size()) [[unlikely]] {
				this->BadIndex();
			}
			auto& p = this->points[idx];
			if (p.count > 0 and p.x == x and p.y == y) [[likely]] {
				++(p.count);
				return;
			}
			this->Flush(p);
			p.x = x;
			p.y = y;
			p.count = 1;
		}

		/// apply all the fills that are still counted, and the statistics and entries of the bulk fills
		void Apply() {
			for (auto& p : this->points) {
				this->Flush(p);
			}
			if (this->pendingentries == 0.0) {
				return;
			}
			// with the entries at 0 GetStats returns the sums ROOT keeps instead of recomputing them from the bins
			double entries = this->his->GetEntries();
			double stats[TH1::kNstat] = {0.0};
			this->his->SetEntries(0.0);
			this->his->GetStats(stats);
			for (int ii = 0; ii < NSTAT; ++ii) {
				stats[ii] += this->pendingstats[ii];
				this->pendingstats[ii] = 0.0;
			}
			this->his->PutStats(stats);
			this->his->SetEntries(entries + this->pendingentries);
			this->pendingentries = 0.0;
		}

	private:
		static constexpr int NSTAT = 7;

		struct Point {
			double x = 0.0;
			double y = 0.0;
			unsigned long long count = 0;
		};

		[[noreturn, gnu::noinline, gnu::cold]] void BadIndex() const {
			throw std::runtime_error("RepeatedFills index out of range for " + (this->lazy != nullptr ? this->lazy->GetName() : std::string(this->his->GetName())));
		}

		void SetHistogram(TH1* h) {
			this->his = h;
			// a histogram with a fill buffer or axes that grow is always filled one by one
			this->bulk = (h->GetBuffer() == nullptr) and not h->GetXaxis()->CanExtend()
			             and not(this->is2d and h->GetYaxis()->CanExtend());
		}

		/// apply the counted fills of one point
		void Flush(Point& p) {
			if (p.count == 0) {
				return;
			}
			if (this->his == nullptr) [[unlikely]] {
				this->SetHistogram(this->lazy->Get());
			}
			if (p.count == 1 or not this->bulk or not this->FillN(p.x, p.y, static_cast<double>(p.count))) {
				for (unsigned long long ii = 0; ii < p.count; ++ii) {
					if (this->is2d) {
						this->his->Fill(p.x, p.y);
					} else {
						this->his->Fill(p.x);
					}
				}
			}
			p.count = 0;
		}

		/// the same as n calls of TH1::Fill(x) or TH2::Fill(x, y) with unit weight, the bin content now and the
		/// entries and statistics in Apply(). Returns false, doing nothing, for under/overflow points (whether those
		/// enter the statistics is up to ROOT's settings, so they are filled one by one).
		bool FillN(double x, double y, double n) {
			int binx = this->his->GetXaxis()->FindBin(x);
			if (binx < 1 or binx > this->his->GetNbinsX()) {
				return false;
			}
			int bin = binx;
			if (this->is2d) {
				int biny = this->his->GetYaxis()->FindBin(y);
				if (biny < 1 or biny > this->his->GetNbinsY()) {
					return false;
				}
				bin = this->his->GetBin(binx, biny);
			}
			this->his->AddBinContent(bin, n);
			if (this->his->GetSumw2N() > 0) {
				this->his->GetSumw2()->fArray[bin] += n;
			}
			this->pendingentries += n;
			this->pendingstats[0] += n;         // sum of weights
			this->pendingstats[1] += n;         // sum of weights squared
			this->pendingstats[2] += n * x;     // sum of w*x
			this->pendingstats[3] += n * x * x; // sum of w*x*x
			if (this->is2d) {
				this->pendingstats[4] += n * y;     // sum of w*y
				this->pendingstats[5] += n * y * y; // sum of w*y*y
				this->pendingstats[6] += n * x * y; // sum of w*x*y
			}
			return true;
		}

		TH1* his = nullptr;         ///< nullptr until the first fills of a LazyPlot2D are applied
		LazyPlot2D* lazy = nullptr; ///< only set for 2D plots
		bool is2d;
		bool bulk = false;
		std::vector<Point> points;
		double pendingentries = 0.0;
		double pendingstats[NSTAT] = {0.0};
	};
}

#endif
