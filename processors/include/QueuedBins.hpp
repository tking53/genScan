#ifndef __QUEUED_BINS_HPP__
#define __QUEUED_BINS_HPP__

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <map>
#include <memory>
#include <stdexcept>
#include <string>
#include <thread>
#include <type_traits>
#include <utility>

#include <sys/mman.h>
#include <unistd.h>

#include "TH2.h"

namespace PLOTS {
	/// The 2D plots are so large that most fills have to wait for their bin to be loaded from memory. The queue asks
	/// the CPU to load the bin right away, but only adds to it LENGTH fills later when it is there, so that the
	/// waits overlap. One queue is shared by all 2D plots of a PlotRegistry and is used by the scanning thread only.
	class BinQueue {
	public:
		static constexpr size_t LENGTH = 32;

		BinQueue()
			: owner(std::this_thread::get_id()) {}

		/// same as *bin += weight, done LENGTH calls later or in Flush()
		void Add(float* bin, float weight) {
			this->floats.Add(bin, weight);
		}

		void Add(double* bin, double weight) {
			this->doubles.Add(bin, weight);
		}

		void Add(int* bin, long long weight) {
			this->ints.Add(bin, weight, this->carries);
		}

		/// what a bin holds on top of its int, see Carries. Like Flush() only for the thread that made the queue
		long long GetCarry(const int* bin) const {
			if (this->carries.empty() or std::this_thread::get_id() != this->owner) [[likely]] {
				return 0;
			}
			auto it = this->carries.find(bin);
			return (it == this->carries.end()) ? 0 : it->second;
		}

		/// whether any of the n bins that start at first has a carry
		bool HasCarries(const int* first, int n) const {
			auto it = this->carries.lower_bound(first);
			return it != this->carries.end() and it->first < first + n;
		}

		/// forget the carries of the n bins that start at first, because they are set again or deleted
		void ClearCarries(const int* first, int n) {
			if (this->carries.empty() or std::this_thread::get_id() != this->owner) [[likely]] {
				return;
			}
			this->carries.erase(this->carries.lower_bound(first), this->carries.lower_bound(first + n));
		}

		/// same as *bin = content for a content of any size
		void Set(int* bin, long long content) {
			this->ClearCarries(bin, 1);
			*bin = 0;
			AddTo(bin, content, this->carries);
		}

		/// Apply everything that is still waiting. Only the thread that made the queue may do this, for any other one
		/// (the live view) nothing happens and it sees the plots without the last few fills.
		void Flush() {
			if (std::this_thread::get_id() == this->owner) {
				this->floats.Flush();
				this->doubles.Flush();
				this->ints.Flush(this->carries);
			}
		}

	private:
		/// An int bin ends at 2^31. What does not fit is kept here by bin address, so that no count is lost however
		/// long the scan is: the content of a bin is its int plus its carry. Nearly always empty.
		using Carries = std::map<const int*, long long>;

		static void AddTo(int* bin, long long weight, Carries& carries) {
			const long long sum = *bin + weight;
			if (static_cast<int>(sum) != sum) [[unlikely]] {
				AddWithCarry(bin, sum, carries);
				return;
			}
			*bin = static_cast<int>(sum);
		}

		/// kept out of AddTo, which is called for every fill and stays small that way
		[[gnu::noinline, gnu::cold]] static void AddWithCarry(int* bin, long long sum, Carries& carries) {
			*bin = static_cast<int>(sum);
			carries[bin] += sum - *bin;
		}

		template<typename B>
		static void AddTo(B* bin, B weight) {
			*bin += weight;
		}

		/// B is the type of the bins, W the one of the weights, Extra is passed on to AddTo
		template<typename B, typename W = B>
		class Ring {
		public:
			template<typename... Extra>
			void Add(B* bin, W weight, Extra&... extra) {
				__builtin_prefetch(bin, 1);
				auto& entry = this->entries[this->next];
				const Entry oldest = entry;
				entry.bin = bin;
				entry.weight = weight;
				this->next = (this->next + 1) % LENGTH;
				this->empty = false;
				// last, so that the compiler needs to keep nothing across a call for the rare carry
				if (oldest.bin != nullptr) [[likely]] {
					AddTo(oldest.bin, oldest.weight, extra...);
				}
			}

			template<typename... Extra>
			void Flush(Extra&... extra) {
				if (this->empty) {
					return;
				}
				// oldest first, the same order as without the queue
				for (size_t ii = 0; ii < LENGTH; ++ii) {
					auto& entry = this->entries[(this->next + ii) % LENGTH];
					if (entry.bin != nullptr) {
						AddTo(entry.bin, entry.weight, extra...);
						entry.bin = nullptr;
					}
				}
				this->empty = true;
			}

		private:
			struct Entry {
				B* bin = nullptr;
				W weight = 0;
			};

			std::array<Entry, LENGTH> entries;
			size_t next = 0;
			bool empty = true;
		};

		std::thread::id owner;
		Ring<float> floats;
		Ring<double> doubles;
		Ring<int, long long> ints;
		Carries carries;
	};

	/// what QueuedPlot::ConvertTo found out about the bins
	struct BinUse {
		size_t rounded = 0;   ///< bins that the new type cannot hold exactly
		size_t usedbytes = 0; ///< memory that the bins really took
	};

	/// A TH2F, TH2D or TH2I that adds to its bins through a BinQueue. Everything in ROOT that reads, sets or moves the bins
	/// one way or another goes through the functions below, they apply the waiting fills first. So the plot is used
	/// like any other one, with one exception: GetArray() gives the bins without the waiting fills, use GetBinContent.
	/// There is no ClassDef on purpose: for ROOT this still is a T, that is what gets written to the file.
	///
	/// The TH2I holds the plots that only get whole number weights, a TH2F/TH2D is made from it for writing (see
	/// LazyPlot.hpp). Unlike ROOT's it counts past 2^31 and throws for a weight that is not a whole number.
	///
	/// The bins of a large TH2I come straight from the operating system (mmap) instead of from ROOT. They read as 0
	/// without taking memory, only the pages (4 to 64 kB) in which something is filled do. ROOT would write zeros to
	/// all of them first. Nothing else changes: the bins are one normal array that never moves.
	template<typename T>
	class QueuedPlot : public T {
		static constexpr bool ISINT = std::is_same_v<T, TH2I>;
		static constexpr size_t MINMAPBYTES = 1024 * 1024; ///< smaller plots have little to gain

	public:
		QueuedPlot(std::shared_ptr<BinQueue> q, const char* name, const char* title, int nbinsx, double xmin, double xmax, int nbinsy, double ymin, double ymax)
			// made with a single bin if the real ones are mapped below
			: T(name, title, UseMap(nbinsx, xmin, xmax, nbinsy, ymin, ymax) ? 1 : nbinsx, xmin, xmax, UseMap(nbinsx, xmin, xmax, nbinsy, ymin, ymax) ? 1 : nbinsy, ymin, ymax)
			, queue(std::move(q)) {
			if (UseMap(nbinsx, xmin, xmax, nbinsy, ymin, ymax)) {
				this->fXaxis.Set(nbinsx, xmin, xmax);
				this->fYaxis.Set(nbinsy, ymin, ymax);
				this->MapBins();
			}
		}

		~QueuedPlot() override {
			this->queue->Flush();
			this->ClearCarries();
			if (this->mapped) {
				munmap(this->fArray, this->MapBytes());
				this->fArray = nullptr; // ROOT deletes what is left here
				this->fN = 0;
			}
		}

		QueuedPlot(const QueuedPlot&) = delete;
		QueuedPlot& operator=(const QueuedPlot&) = delete;

		using T::AddBinContent;

		void AddBinContent(Int_t bin) override {
			this->queue->Add(this->fArray + bin, 1);
		}

		void AddBinContent(Int_t bin, Double_t weight) override {
			if constexpr (ISINT) {
				this->queue->Add(this->fArray + bin, this->WholeNumber(weight));
			} else {
				this->queue->Add(this->fArray + bin, static_cast<std::remove_pointer_t<decltype(this->fArray)>>(weight));
			}
		}

		void Copy(TObject& other) const override {
			this->queue->Flush();
			T::Copy(other);
		}

		void Reset(Option_t* option = "") override {
			this->queue->Flush();
			this->ClearCarries();
			T::Reset(option);
		}

		void SetBinsLength(Int_t n = -1) override {
			this->queue->Flush();
			this->ClearCarries();
			this->GiveBinsToROOT();
			T::SetBinsLength(n);
		}

		using T::Set;

		/// called by ROOT when another histogram is copied into this one
		void Set(Int_t n) override {
			this->queue->Flush();
			this->ClearCarries();
			this->GiveBinsToROOT();
			T::Set(n);
		}

		/// a new TH2F/TH2D (D) with everything this plot has, only the bins are of another type. It takes the place of
		/// this one in the current directory.
		template<typename D>
		D* ConvertTo(BinUse& use) requires(ISINT) {
			using Bin = std::remove_pointer_t<decltype(D::fArray)>;
			if (this->fBuffer != nullptr) {
				this->BufferEmpty(1);
			}
			this->queue->Flush();
			this->SetDirectory(nullptr);
			D* his = new D();
			// ROOT copies the bins one by one through virtual functions, with no bins it copies just all the rest
			const int ncells = this->fNcells;
			this->fNcells = 0;
			T::Copy(*his);
			this->fNcells = ncells;
			his->SetBinsLength(ncells);
			const bool carried = this->queue->HasCarries(this->fArray, ncells);
			const int* from = this->fArray;
			Bin* to = his->fArray;
			use = BinUse();
			// page by page, an empty one has nothing to convert
			const int pagebins = static_cast<int>(sysconf(_SC_PAGESIZE) / sizeof(Int_t));
			for (int first = 0; first < ncells; first += pagebins) {
				const int last = std::min(first + pagebins, ncells);
				int any = 0;
				for (int bin = first; bin < last; ++bin) {
					any |= from[bin];
				}
				if (any != 0) {
					use.usedbytes += (last - first) * sizeof(Int_t);
				} else if (not carried) {
					continue;
				}
				size_t inexact = 0;
				if (not carried) [[likely]] {
					// a simple loop that the compiler turns into vector instructions, there are billions of bins
					for (int bin = first; bin < last; ++bin) {
						to[bin] = static_cast<Bin>(from[bin]);
						inexact += (static_cast<double>(to[bin]) != static_cast<double>(from[bin]));
					}
				} else {
					for (int bin = first; bin < last; ++bin) {
						const long long content = from[bin] + this->queue->GetCarry(from + bin);
						to[bin] = static_cast<Bin>(content);
						inexact += (static_cast<long long>(to[bin]) != content);
					}
				}
				use.rounded += inexact;
			}
			if (not this->mapped) {
				use.usedbytes = static_cast<size_t>(ncells) * sizeof(Int_t);
			}
			return his;
		}

	protected:
		Double_t RetrieveBinContent(Int_t bin) const override {
			this->queue->Flush();
			if constexpr (ISINT) {
				return static_cast<Double_t>(this->fArray[bin] + this->queue->GetCarry(this->fArray + bin));
			} else {
				return T::RetrieveBinContent(bin);
			}
		}

		void UpdateBinContent(Int_t bin, Double_t content) override {
			this->queue->Flush();
			if constexpr (ISINT) {
				this->queue->Set(this->fArray + bin, this->WholeNumber(content));
			} else {
				T::UpdateBinContent(bin, content);
			}
		}

	private:
		long long WholeNumber(double value) const {
			const long long whole = (std::fabs(value) < 9.0e15) ? static_cast<long long>(value) : 0;
			if (static_cast<double>(whole) != value) [[unlikely]] {
				this->NotWhole(value);
			}
			return whole;
		}

		[[noreturn, gnu::noinline, gnu::cold]] void NotWhole(double value) const {
			throw std::runtime_error("Plot " + std::string(this->GetName()) + " keeps whole numbers but was given " + std::to_string(value) + ", add PLOTS::FractionalWeights to its RegisterPlot call");
		}

		/// whether a plot with these bins gets them from the operating system
		static bool UseMap(int nbinsx, double xmin, double xmax, int nbinsy, double ymin, double ymax) {
			if constexpr (ISINT) {
				// without a range ROOT finds one from the first fills and resizes the plot
				return nbinsx > 0 and nbinsy > 0 and xmin < xmax and ymin < ymax and not TH1::GetDefaultSumw2()
				       and (nbinsx + 2.0) * (nbinsy + 2.0) * sizeof(Int_t) >= MINMAPBYTES;
			}
			return false;
		}

		size_t MapBytes() const {
			return static_cast<size_t>(this->fN) * sizeof(*(this->fArray));
		}

		/// replaces the array that ROOT made for the single bin by one for the bins of the axes
		void MapBins() {
			const int ncells = (this->fXaxis.GetNbins() + 2) * (this->fYaxis.GetNbins() + 2);
			const size_t bytes = static_cast<size_t>(ncells) * sizeof(*(this->fArray));
			void* bins = mmap(nullptr, bytes, PROT_READ | PROT_WRITE, MAP_PRIVATE | MAP_ANONYMOUS, -1, 0);
			if (bins == MAP_FAILED) {
				T::SetBinsLength(ncells); // ROOT's normal array
				return;
			}
#ifdef MADV_NOHUGEPAGE
			// Linux may use pages of 2 MB, then a single count takes that much
			madvise(bins, bytes, MADV_NOHUGEPAGE);
#endif
			delete[] this->fArray;
			this->fArray = static_cast<decltype(this->fArray)>(bins);
			this->fN = ncells;
			this->fNcells = ncells;
			this->mapped = true;
		}

		/// ROOT is about to resize or delete the array, for that it has to be one that ROOT could have made
		void GiveBinsToROOT() {
			if (not this->mapped) {
				return;
			}
			auto* bins = new std::remove_pointer_t<decltype(this->fArray)>[this->fN];
			std::copy(this->fArray, this->fArray + this->fN, bins);
			munmap(this->fArray, this->MapBytes());
			this->fArray = bins;
			this->mapped = false;
		}

		void ClearCarries() {
			if constexpr (ISINT) {
				this->queue->ClearCarries(this->fArray, this->fN);
			}
		}

		std::shared_ptr<BinQueue> queue;
		bool mapped = false; ///< the bins are from mmap
	};
}

#endif
