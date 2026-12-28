#ifndef __RESPONSE_SET_HPP__
#define __RESPONSE_SET_HPP__

#include <algorithm>
#include <memory>
#include <string>
#include <utility>
#include <vector>

class TH1;

namespace Bayesian {
	struct Config;

	/// the measured vector in rows : each y row of a TH2 segment's cells, each TH1 segment in rows of RowBins bins
	constexpr size_t RowBins = 256;

	/// a response over the measured vector, kept as one run per row : the bins from the first to the last value not 0 of
	/// each row (zeros inside a run too, so nothing is lost) ; At and Each give the values
	class Row {
		public:
			/// bins [lo, hi) of a row, their values at offset in Values()
			struct Run {
				size_t row, lo, hi, offset;
			};
			Row();
			/// starts : where each row starts, then the size of the vector
			Row(const std::vector<double>& dense, const std::vector<size_t>& starts);
			size_t Size() const { return this->N; }
			/// the values stored
			size_t Stored() const { return this->Vals.size(); }
			const std::vector<Run>& Runs() const { return this->RunList; }
			const double* Values() const { return this->Vals.data(); }
			double At(size_t i) const;
			std::vector<double> Dense() const;
			/// f(i, value) for every bin of the runs, in order (zeros inside a run too)
			template <typename F>
			void Each(F&& f) const {
				for (const Run& r : this->RunList) {
					for (size_t i = r.lo; i < r.hi; ++i) {
						f(i, this->Vals[r.offset + i - r.lo]);
					}
				}
			}

		private:
			size_t N;
			std::vector<Run> RunList;
			std::vector<double> Vals;
	};

	/// one response function (a state, a cascade) : its response in every measured bin, one weight is fitted for it
	struct State {
		/// the y bin (Matrix2D) or the place in the list or the files (from 1)
		int index = 0;
		/// the cascade (Files : the file name, Mo105_3200L_76L_0L), the hist or the tag
		std::string name;
		/// the y bin centre (Matrix2D), the Tag (List), the feeding level in keV (Files)
		double tag = 0.0;
		/// the levels of the cascade as text (Files : 3200 76 0), empty otherwise
		std::string cascade;
		/// the y bin edges (Matrix2D), lo = hi = tag otherwise
		double lo = 0.0, hi = 0.0;
		bool hasedges = false;
		/// the factor the response was scaled by (1 / the whole sum of its NormalizeOn histogram with Normalize, else 1)
		double norm = 1.0;
		/// the events simulated for it (Simulated, 1 without)
		double simulated = 1.0;
		/// the response over the measured vector (the cut cells of every segment), one run per row
		Row r;
		/// the bins where r is not 0 : [first, last)
		size_t first = 0, last = 0;
		/// the sum of r, and in each segment
		double sum = 0.0;
		std::vector<double> sums;
		/// a free background scale (its r : its components), not a response function ; after them in the set
		bool scale = false;
		/// a scale : where it starts, its gaussian prior (sigma 0 : none)
		double start = 1.0;
		double priormean = 0.0, priorsigma = 0.0;
		/// a pseudo-level (Levels.Continuum) : its levels (energy, their share of its incident counts), empty otherwise
		std::vector<std::pair<double, double>> members;
	};

	/// what Levels did with each state as loaded
	struct LevelUse {
		std::string name;
		double tag = 0.0, lo = 0.0, hi = 0.0;
		/// 0 : a discrete level, 1 : dropped (below Continuum.From, not listed), 2 : in a pseudo-level
		int what = 0;
		/// the state it is (discrete) or is in (pseudo-level), -1 dropped
		int state = -1;
		/// its share of the pseudo-level's incident counts (1 discrete, 0 dropped)
		double share = 0.0;
	};

	/// one background component of a spectrum, as read (its cut cells, not scaled)
	struct BackgroundComponent {
		size_t segment = 0;
		std::string file, hist;
		std::vector<double> raw;
		bool free = false;
		double factor = 1.0;
		/// the state of its free scale, -1 when fixed
		int state = -1;
		bool resample = true;
		/// its histogram is a TH1F / TH2F : its counts were stored as float in the file
		bool storedfloat = false;
		/// the histogram as read, whole (with Output.Originals)
		std::shared_ptr<const TH1> original;
	};

	/// one measured spectrum : its cut cells are entries offset .. offset + cells.size() - 1 of the measured vector
	struct Segment {
		std::string name;
		/// 1 : a TH1, 2 : a TH2
		int dim = 1;
		/// the edges of the cut bins (yedges for a TH2)
		std::vector<double> xedges, yedges;
		/// the cells used, in the order of the vector : (ix, iy) from 0 in the cut (iy 0 for a TH1), x fastest
		std::vector<std::pair<int, int>> cells;
		/// the first cut bins in the histogram (ROOT numbering)
		int firstx = 1, firsty = 1;
		/// only the cells with y <= x (Triangle: lower)
		bool triangle = false;
		size_t offset = 0;
		/// the data histogram is a TH1F / TH2F : its counts were stored as float in the file
		bool storedfloat = false;

		size_t Size() const { return this->cells.size(); }
	};

	/// a 2D segment of these edges : the cells x fastest, only y <= x (bin centres) with triangle ; the order the data's
	/// TH2 is flattened in
	Segment MakeSegment2D(const std::string& name, const std::vector<double>& xedges, const std::vector<double>& yedges, bool triangle);

	/// a 1D segment of these edges, every bin used
	Segment MakeSegment1D(const std::string& name, const std::vector<double>& edges);

	/// the data, the fixed background and the response functions on one measured vector ; one segment per data spectrum,
	/// so several spectra (TH1, TH2 flattened) are unfolded with shared weights
	class ResponseSet {
		public:
			ResponseSet();

			/// a segment of data (and background, empty for none) ; returns its offset
			size_t AddSegment(const Segment& s, const std::vector<double>& data, const std::vector<double>& background);
			/// a state, r its response over the whole measured vector (kept by runs) ; its span and sums are found here
			/// (the scales after the response functions)
			void AddState(State s, const std::vector<double>& r);
			/// the response functions replaced by these (each with its response over the measured vector), the free
			/// background scales kept after them
			void ReplaceResponses(std::vector<State> states, const std::vector<std::vector<double>>& rs);
			/// Levels : each state as loaded and what became of it, empty without Levels
			std::vector<LevelUse> levelsused;
			/// where each row starts, then the size of the vector ; the rows
			const std::vector<size_t>& RowStarts() const { return this->Starts; }
			size_t Rows() const { return this->Starts.size() - 1; }
			/// the values the states store
			size_t StoredValues() const;
			/// the response functions : states 0 .. Responses() - 1 ; the free background scales follow them
			size_t Responses() const { return this->NumResponses; }
			/// the background components ; their histograms (resampled for a replica) give the fixed background and the
			/// response of each free scale (rows[j - Responses()])
			std::vector<BackgroundComponent> components;
			void Backgrounds(const std::vector<std::vector<double>>& raws, std::vector<double>& fixed, std::vector<std::vector<double>>& rows) const;

			size_t Size() const { return this->Data.size(); }
			const std::vector<double>& GetData() const { return this->Data; }
			const std::vector<double>& GetBackground() const { return this->Background; }
			bool HasBackground() const { return this->HaveBackground; }
			const std::vector<Segment>& GetSegments() const { return this->Segments; }
			const std::vector<State>& GetStates() const { return this->States; }
			/// the states left out and why
			std::vector<std::string> dropped;
			/// per segment : the data counts above the diagonal left out (Triangle), the response counts there
			std::vector<double> excludeddata, excludedresponse;
			/// per segment : whether it has a background
			std::vector<bool> backgrounds;
			/// per segment : the data histogram as read, whole (with Output.Originals, else empty)
			std::vector<std::shared_ptr<const TH1>> originals;

		private:
			std::vector<double> Data;
			std::vector<double> Background;
			bool HaveBackground;
			size_t NumResponses;
			std::vector<size_t> Starts;
			std::vector<Segment> Segments;
			std::vector<State> States;
	};

	/// Levels (Config::LevelsConfig) : the discrete levels kept, the other states below Continuum.From dropped, those
	/// from it summed into pseudo-levels ; refused when a listed level has no state or two levels share one
	void ApplyLevels(const Config& c, ResponseSet& set);

	/// the largest count a float holds exactly, 2^24 : the GPU (float) rounds counts above it
	constexpr double FloatExact = 16777216.0;

	/// the bins of one set of counts (a spectrum's data, its fixed background, a background component) above
	/// FloatExact : how many, the largest, up to five named, the largest rounding in counts and as a fraction of that
	/// bin's statistical error (the root of its counts)
	struct FloatBins {
		std::string what;
		size_t bins = 0;
		double largest = 0.0, worstround = 0.0, worstfraction = 0.0;
		std::vector<std::string> named;
		/// the histogram was a TH1F / TH2F in its file : rounded there already
		bool storedfloat = false;
	};

	/// the counts of the set (data, fixed background, background components) that a float cannot hold exactly ; only
	/// those with bins above FloatExact are returned
	std::vector<FloatBins> FindFloatBins(const ResponseSet& set);

	/// a cascade's file name (without .root) as its nucleus and levels : Mo105_3200L_76L_0L is Mo105, 3200 76 0 ; false
	/// when it is not one
	bool ParseCascade(const std::string& name, std::string& nucleus, std::vector<int>& levels);

	/// the data, backgrounds and response functions the config names, cut to their ranges and ResponseRange ; a binning
	/// unlike the data's, negative counts, a missing histogram or nothing left to unfold throws
	ResponseSet LoadResponses(const Config& c);
}

#endif
