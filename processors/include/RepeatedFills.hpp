#ifndef __REPEATED_FILLS_HPP__
#define __REPEATED_FILLS_HPP__

#include <cstddef>
#include <stdexcept>
#include <string>
#include <vector>

#include "TH1.h"
#include "TAxis.h"
#include "TArrayD.h"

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
	/// written file has the full count. Only the plots written at the end of the scan are complete.
	class RepeatedFills {
	public:
		RepeatedFills(TH1* h, size_t npoints)
			: his(h)
			, is2d(h->GetDimension() == 2)
			, points(npoints) {
		}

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
			if (idx >= this->points.size()) {
				throw std::runtime_error(std::string("RepeatedFills index out of range for ") + this->his->GetName());
			}
			auto& p = this->points[idx];
			if (p.count > 0 and p.x == x and p.y == y) {
				++(p.count);
				return;
			}
			this->Flush(p);
			p.x = x;
			p.y = y;
			p.count = 1;
		}

		/// apply all the fills that are still counted
		void Apply() {
			for (auto& p : this->points) {
				this->Flush(p);
			}
		}

		TH1* GetHistogram() const {
			return this->his;
		}

	private:
		struct Point {
			double x = 0.0;
			double y = 0.0;
			unsigned long long count = 0;
		};

		void Flush(Point& p) {
			if (p.count == 0) {
				return;
			}
			bool extendable = this->his->GetXaxis()->CanExtend() or (this->is2d and this->his->GetYaxis()->CanExtend());
			if (p.count == 1 or extendable or this->his->GetBuffer() != nullptr) {
				// plain fills, ROOT does the bookkeeping
				for (unsigned long long ii = 0; ii < p.count; ++ii) {
					if (this->is2d) {
						this->his->Fill(p.x, p.y);
					} else {
						this->his->Fill(p.x);
					}
				}
			} else {
				this->FillN(p.x, p.y, static_cast<double>(p.count));
			}
			p.count = 0;
		}

		/// the same as n calls of TH1::Fill(x) or TH2::Fill(x, y) with unit weight
		void FillN(double x, double y, double n) {
			// let ROOT do the first fill, comparing the statistics before and after tells whether this point
			// enters them (under/overflow points do not, unless the histogram is set to count them)
			double before[TH1::kNstat] = {0.0};
			double stats[TH1::kNstat] = {0.0};
			this->his->GetStats(before);
			if (this->is2d) {
				this->his->Fill(x, y);
			} else {
				this->his->Fill(x);
			}
			this->his->GetStats(stats);
			bool instats = (stats[0] != before[0]);
			double rest = n - 1.0;

			this->his->SetEntries(this->his->GetEntries() + rest);
			int binx = this->his->GetXaxis()->FindBin(x);
			int biny = this->is2d ? this->his->GetYaxis()->FindBin(y) : 0;
			if (binx < 0 or biny < 0) {
				return;
			}
			int bin = this->is2d ? this->his->GetBin(binx, biny) : binx;
			this->his->AddBinContent(bin, rest);
			if (this->his->GetSumw2N() > 0) {
				this->his->GetSumw2()->fArray[bin] += rest;
			}
			if (not instats) {
				return;
			}
			stats[0] += rest;         // sum of weights
			stats[1] += rest;         // sum of weights squared
			stats[2] += rest * x;     // sum of w*x
			stats[3] += rest * x * x; // sum of w*x*x
			if (this->is2d) {
				stats[4] += rest * y;     // sum of w*y
				stats[5] += rest * y * y; // sum of w*y*y
				stats[6] += rest * x * y; // sum of w*x*y
			}
			this->his->PutStats(stats);
		}

		TH1* his;
		bool is2d;
		std::vector<Point> points;
	};
}

#endif
