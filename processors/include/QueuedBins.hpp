#ifndef __QUEUED_BINS_HPP__
#define __QUEUED_BINS_HPP__

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <map>
#include <memory>
#include <mutex>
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

		void Add(short* bin, long long weight) {
			this->shorts.Add(bin, weight, this->carries);
		}

		/// what a bin holds on top of its int or short, see Carries
		long long GetCarry(const void* bin) const {
			const auto lock = this->LockCarries(std::this_thread::get_id() != this->owner);
			auto it = this->carries.bins.find(bin);
			return (it == this->carries.bins.end()) ? 0 : it->second;
		}

		/// calls function(index, carry) for those of the n bins starting at first that have a carry
		template<typename B, typename F>
		void ForEachCarry(const B* first, int n, F&& function) const {
			const auto end = this->carries.bins.lower_bound(first + n);
			for (auto it = this->carries.bins.lower_bound(first); it != end; ++it) {
				function(static_cast<int>(static_cast<const B*>(it->first) - first), it->second);
			}
		}

		/// Any thread but the one that made the queue needs this to look at the carries. While it is held no bin can go
		/// past the end of its int or short, so a bin and its carry that are read now belong together. Hold it only briefly,
		/// the scan may have to wait for it.
		std::unique_lock<std::mutex> LockCarries(bool needed = true) const {
			return needed ? std::unique_lock<std::mutex>(this->carries.mutex) : std::unique_lock<std::mutex>();
		}

		/// forget the carries of the n bins that start at first, because they are set again or deleted
		template<typename B>
		void ClearCarries(const B* first, int n) {
			if (std::this_thread::get_id() != this->owner or this->carries.bins.empty()) [[likely]] {
				return;
			}
			const auto lock = this->LockCarries();
			this->carries.bins.erase(this->carries.bins.lower_bound(first), this->carries.bins.lower_bound(first + n));
		}

		/// same as *bin = content for a content of any size
		template<typename B>
		void Set(B* bin, long long content) {
			const auto lock = this->LockCarries();
			this->carries.bins.erase(bin);
			*bin = static_cast<B>(content);
			if (*bin != content) {
				this->carries.bins[bin] = content - *bin;
			}
		}

		/// Apply everything that is still waiting. Only the thread that made the queue may do this, for any other one
		/// (the live view) nothing happens and it sees the plots without the last few fills.
		void Flush() {
			if (std::this_thread::get_id() == this->owner) {
				this->floats.Flush();
				this->doubles.Flush();
				this->ints.Flush(this->carries);
				this->shorts.Flush(this->carries);
			}
		}

	private:
		/// A short bin ends at 2^15, an int bin at 2^31. What does not fit is kept here by bin address, so that no count
		/// is lost however long the scan is: the content of a bin is its short or int plus its carry. Few bins ever need
		/// one, and those only touch it once per 65536 counts.
		/// Only the thread that made the queue changes the carries, with the mutex locked because the live view reads them.
		struct Carries {
			std::map<const void*, long long> bins;
			mutable std::mutex mutex;
		};

		template<typename B>
		static void AddTo(B* bin, long long weight, Carries& carries) {
			const long long sum = *bin + weight;
			if (static_cast<B>(sum) != sum) [[unlikely]] {
				AddWithCarry(bin, sum, carries);
				return;
			}
			*bin = static_cast<B>(sum);
		}

		/// kept out of AddTo, which is called for every fill and stays small that way
		template<typename B>
		[[gnu::noinline, gnu::cold]] static void AddWithCarry(B* bin, long long sum, Carries& carries) {
			const std::lock_guard<std::mutex> lock(carries.mutex);
			*bin = static_cast<B>(sum);
			carries.bins[bin] += sum - *bin;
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
		Ring<short, long long> shorts;
		Carries carries;
	};

	/// what QueuedPlot::ConvertTo found out about the bins
	struct BinUse {
		size_t rounded = 0;   ///< bins that the new type cannot hold exactly
		size_t usedbytes = 0; ///< memory that the bins really took
	};

	/// A TH2F, TH2D, TH2I or TH2S that adds to its bins through a BinQueue. Everything in ROOT that reads, sets or moves the bins
	/// one way or another goes through the functions below, they apply the waiting fills first. So the plot is used
	/// like any other one, with one exception: GetArray() gives the bins without the waiting fills and without what
	/// went past the end of a TH2I or TH2S bin, use GetBinContent.
	/// There is no ClassDef on purpose: for ROOT this still is a T, that is what gets written to the file.
	///
	/// The TH2I (small plots) and TH2S (large ones) hold the plots that only get whole number weights, a TH2F/TH2D is
	/// made from them for writing (see LazyPlot.hpp). Unlike ROOT's they count past 2^31 and 2^15, see
	/// BinQueue::Carries, and throw for a weight that is not a whole number.
	///
	/// The bins of a large plot come straight from the operating system (mmap) instead of from ROOT. They read as 0
	/// without taking memory, only the pages (4 to 64 kB) in which something is filled do. ROOT would write zeros to
	/// all of them first. Nothing else changes: the bins are one normal array that never moves.
	template<typename T>
	class QueuedPlot : public T {
		static constexpr bool ISINT = std::is_same_v<T, TH2I> or std::is_same_v<T, TH2S>;
		static constexpr size_t MINMAPBYTES = 1024 * 1024; ///< with 4 bytes per bin, smaller plots have little to gain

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

		/// whether a plot with these bins is large: it gets them from the operating system, and LazyPlot2D makes it a TH2S
		static bool UseMap(int nbinsx, double xmin, double xmax, int nbinsy, double ymin, double ymax) {
			if constexpr (ISINT) {
				// without a range ROOT finds one from the first fills and resizes the plot
				return nbinsx > 0 and nbinsy > 0 and xmin < xmax and ymin < ymax and not TH1::GetDefaultSumw2()
				       and (nbinsx + 2.0) * (nbinsy + 2.0) * sizeof(Int_t) >= MINMAPBYTES;
			}
			return false;
		}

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

		/// ROOT would copy only the array, without what went past the end of the bins
		TObject* Clone(const char* newname = "") const override {
			if constexpr (std::is_same_v<T, TH2S>) {
				this->queue->Flush();
				const char* name = (newname != nullptr and newname[0] != '\0') ? newname : this->GetName();
				TH2D* his = new TH2D(name, this->GetTitle(), this->GetNbinsX(), this->fXaxis.GetXmin(), this->fXaxis.GetXmax(), this->GetNbinsY(), this->fYaxis.GetXmin(), this->fYaxis.GetXmax());
				this->CopyTo(*his);
				return his;
			} else {
				return T::Clone(newname);
			}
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
			use = this->ConvertBins(his->fArray, false);
			return his;
		}

		/// Fills the empty plot his, with the same bins as this one, with what this plot has right now except for the
		/// last few fills that still wait. For the live view: it may run in another thread than the scan, which goes on.
		template<typename D>
		void CopyTo(D& his) const requires(ISINT) {
			// with the labels, that is not part of the registration
			this->fXaxis.Copy(*(his.GetXaxis()));
			his.GetXaxis()->SetParent(&his);
			this->fYaxis.Copy(*(his.GetYaxis()));
			his.GetYaxis()->SetParent(&his);
			if (his.GetNcells() != this->fNcells) {
				his.SetBinsLength(this->fNcells); // this plot got other bins during the scan
			}
			if (this->fSumw2.fN == his.GetNcells()) {
				this->fSumw2.Copy(*(his.GetSumw2()));
			}
			this->ConvertBins(his.fArray, true);
			double stats[] = {this->fTsumw, this->fTsumw2, this->fTsumwx, this->fTsumwx2, this->fTsumwy, this->fTsumwy2, this->fTsumwxy};
			his.PutStats(stats);
			his.SetEntries(this->fEntries);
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
		/// writes the contents of all bins to the array to, which has only zeros so far. With scanning set the scan may
		/// go on meanwhile in another thread.
		template<typename B>
		BinUse ConvertBins(B* to, bool scanning) const {
			using Bin = std::remove_pointer_t<decltype(this->fArray)>;
			const Bin* from = this->fArray;
			const int ncells = this->fNcells;
			BinUse use;
			// page by page, an empty one has nothing to convert
			const int pagebins = static_cast<int>(sysconf(_SC_PAGESIZE) / sizeof(Bin));
			for (int first = 0; first < ncells; first += pagebins) {
				const int last = std::min(first + pagebins, ncells);
				const auto lock = this->queue->LockCarries(scanning);
				Bin any = 0;
				for (int bin = first; bin < last; ++bin) {
					any |= from[bin];
				}
				size_t inexact = 0;
				if (any != 0) {
					// a simple loop that the compiler turns into vector instructions, there are billions of bins
					for (int bin = first; bin < last; ++bin) {
						to[bin] = static_cast<B>(from[bin]);
						inexact += (static_cast<double>(to[bin]) != static_cast<double>(from[bin]));
					}
				}
				this->queue->ForEachCarry(from + first, last - first, [&](int index, long long carry) {
					const int bin = first + index;
					const long long content = from[bin] + carry;
					inexact -= (static_cast<double>(to[bin]) != static_cast<double>(from[bin]));
					to[bin] = static_cast<B>(content);
					inexact += (static_cast<long long>(to[bin]) != content);
					any = 1;
				});
				if (any != 0) {
					use.usedbytes += (last - first) * sizeof(Bin);
				}
				use.rounded += inexact;
			}
			if (not this->mapped) {
				use.usedbytes = static_cast<size_t>(ncells) * sizeof(Bin);
			}
			return use;
		}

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
