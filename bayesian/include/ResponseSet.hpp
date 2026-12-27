#ifndef __RESPONSE_SET_HPP__
#define __RESPONSE_SET_HPP__

#include <algorithm>
#include <string>
#include <utility>
#include <vector>

namespace Bayesian {
	struct Config;

	/// a response over the measured vector, kept by pieces of P bins : only the pieces with a value not 0 are stored
	/// (dense inside, zeros and all), so nothing is lost ; At and Each give the values
	class Row {
		public:
			Row();
			Row(const std::vector<double>& dense, size_t piece);
			size_t Size() const { return this->N; }
			size_t Piece() const { return this->P; }
			/// the pieces, stored or not, and those stored
			size_t Pieces() const { return this->Table.size(); }
			size_t Stored() const { return this->NStored; }
			/// where piece p starts in Values(), -1 when it is not stored
			long Offset(size_t p) const { return this->Table[p]; }
			const double* Values() const { return this->Vals.data(); }
			double At(size_t i) const {
				const long o = this->Table[i / this->P];
				return o < 0 ? 0.0 : this->Vals[static_cast<size_t>(o) + i % this->P];
			}
			std::vector<double> Dense() const;
			/// f(i, value) for every bin of the stored pieces, in order (zeros inside a piece too)
			template <typename F>
			void Each(F&& f) const {
				for (size_t p = 0; p < this->Table.size(); ++p) {
					const long o = this->Table[p];
					if (o < 0) {
						continue;
					}
					const size_t i0 = p * this->P, len = std::min(this->P, this->N - i0);
					for (size_t b = 0; b < len; ++b) {
						f(i0 + b, this->Vals[static_cast<size_t>(o) + b]);
					}
				}
			}

		private:
			size_t N, P, NStored;
			std::vector<long> Table;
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
		/// the response over the measured vector (the cut cells of every segment), by pieces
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

		size_t Size() const { return this->cells.size(); }
	};

	/// the pieces of P bins : 64 by default (Compute.Piece)
	constexpr size_t DefaultPiece = 64;

	/// a 1D segment of these edges, every bin used
	Segment MakeSegment1D(const std::string& name, const std::vector<double>& edges);

	/// the data, the fixed background and the response functions on one measured vector ; one segment per data spectrum,
	/// so several spectra (TH1, TH2 flattened) are unfolded with shared weights
	class ResponseSet {
		public:
			explicit ResponseSet(size_t piece = DefaultPiece);

			/// a segment of data (and background, empty for none) ; returns its offset
			size_t AddSegment(const Segment& s, const std::vector<double>& data, const std::vector<double>& background);
			/// a state, r its response over the whole measured vector (kept by pieces) ; its span and sums are found here
			/// (the scales after the response functions)
			void AddState(State s, const std::vector<double>& r);
			size_t Piece() const { return this->PieceSize; }
			/// the pieces of the states stored, and in all (m x pieces per row)
			size_t StoredPieces() const;
			size_t AllPieces() const { return this->States.size() * ((this->Data.size() + this->PieceSize - 1) / this->PieceSize); }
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

		private:
			std::vector<double> Data;
			std::vector<double> Background;
			bool HaveBackground;
			size_t NumResponses, PieceSize;
			std::vector<Segment> Segments;
			std::vector<State> States;
	};

	/// a cascade's file name (without .root) as its nucleus and levels : Mo105_3200L_76L_0L is Mo105, 3200 76 0 ; false
	/// when it is not one
	bool ParseCascade(const std::string& name, std::string& nucleus, std::vector<int>& levels);

	/// the data, backgrounds and response functions the config names, cut to their ranges and ResponseRange ; a binning
	/// unlike the data's, negative counts, a missing histogram or nothing left to unfold throws
	ResponseSet LoadResponses(const Config& c);
}

#endif
