#ifndef __RESPONSE_SET_HPP__
#define __RESPONSE_SET_HPP__

#include <string>
#include <vector>

namespace Bayesian {
	struct Config;

	/// one response function (a state) : its response in every measured bin, one weight is fitted for it
	struct State {
		/// the y bin (Matrix2D) or the place in the list (List, from 1)
		int index = 0;
		/// the y bin centre (Matrix2D) or the Tag (List)
		double tag = 0.0;
		/// the y bin edges (Matrix2D), lo = hi = tag for a List
		double lo = 0.0, hi = 0.0;
		bool hasedges = false;
		/// the factor the response was scaled by (1 / its whole sum with Normalize, else 1)
		double norm = 1.0;
		/// the response over the measured vector (the cut bins of every segment)
		std::vector<double> r;
		/// the bins where r is not 0 : [first, last)
		size_t first = 0, last = 0;
		/// the sum of r
		double sum = 0.0;
	};

	/// one measured spectrum : its cut bins are entries offset .. offset + edges.size() - 2 of the measured vector
	struct Segment {
		std::string name;
		/// the edges of the cut bins
		std::vector<double> edges;
		size_t offset = 0;
		/// the first cut bin in the histogram (ROOT numbering)
		int firstbin = 1;
	};

	/// the data, the fixed background and the response functions on one measured vector ; one segment per data spectrum,
	/// so several spectra (TH1, TH2 flattened) can be unfolded with shared weights
	class ResponseSet {
		public:
			ResponseSet();

			/// a segment of data (and background, empty for none) ; returns its offset
			size_t AddSegment(const Segment& s, const std::vector<double>& data, const std::vector<double>& background);
			/// a state, r over the whole measured vector ; its span and sum are found here
			void AddState(State s);

			size_t Size() const { return this->Data.size(); }
			const std::vector<double>& GetData() const { return this->Data; }
			const std::vector<double>& GetBackground() const { return this->Background; }
			bool HasBackground() const { return this->HaveBackground; }
			const std::vector<Segment>& GetSegments() const { return this->Segments; }
			const std::vector<State>& GetStates() const { return this->States; }
			/// the states left out and why
			std::vector<std::string> dropped;

		private:
			std::vector<double> Data;
			std::vector<double> Background;
			bool HaveBackground;
			std::vector<Segment> Segments;
			std::vector<State> States;
	};

	/// the data, background and response functions the config names, cut to Range and ResponseRange ; a binning that
	/// differs from the data's, negative counts or nothing left to unfold throws
	ResponseSet LoadResponses(const Config& c);
}

#endif
