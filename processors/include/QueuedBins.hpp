#ifndef __QUEUED_BINS_HPP__
#define __QUEUED_BINS_HPP__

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

	/// A TH2F, TH2D or TH2I that adds to its bins through a BinQueue. Everything in ROOT that reads, sets or moves the bins
	/// one way or another goes through the functions below, they apply the waiting fills first. So the plot is used
	/// like any other one, with one exception: GetArray() gives the bins without the waiting fills, use GetBinContent.
	/// There is no ClassDef on purpose: for ROOT this still is a T, that is what gets written to the file.
	///
	/// The TH2I holds the plots that only get whole number weights, a TH2F/TH2D is made from it for writing (see
	/// LazyPlot.hpp). Unlike ROOT's it counts past 2^31 and throws for a weight that is not a whole number.
	template<typename T>
	class QueuedPlot : public T {
		static constexpr bool ISINT = std::is_same_v<T, TH2I>;

	public:
		template<typename... Args>
		explicit QueuedPlot(std::shared_ptr<BinQueue> q, Args&&... args)
			: T(std::forward<Args>(args)...)
			, queue(std::move(q)) {}

		~QueuedPlot() override {
			this->queue->Flush();
			this->ClearCarries();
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
			T::SetBinsLength(n);
		}

		/// a new TH2F/TH2D (D) with everything this plot has, only the bins are of another type. It takes the place of
		/// this one in the current directory. rounded is the number of bins that D cannot hold exactly.
		template<typename D>
		D* ConvertTo(size_t& rounded) requires(ISINT) {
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
			size_t inexact = 0;
			if (not carried) [[likely]] {
				// a simple loop that the compiler turns into vector instructions, there are billions of bins
				for (int bin = 0; bin < ncells; ++bin) {
					to[bin] = static_cast<Bin>(from[bin]);
					inexact += (static_cast<double>(to[bin]) != static_cast<double>(from[bin]));
				}
			} else {
				for (int bin = 0; bin < ncells; ++bin) {
					const long long content = from[bin] + this->queue->GetCarry(from + bin);
					to[bin] = static_cast<Bin>(content);
					inexact += (static_cast<long long>(to[bin]) != content);
				}
			}
			rounded = inexact;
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

		[[noreturn]] void NotWhole(double value) const {
			throw std::runtime_error("Plot " + std::string(this->GetName()) + " keeps whole numbers but was given " + std::to_string(value) + ", add PLOTS::FractionalWeights to its RegisterPlot call");
		}

		void ClearCarries() {
			if constexpr (ISINT) {
				this->queue->ClearCarries(this->fArray, this->fN);
			}
		}

		std::shared_ptr<BinQueue> queue;
	};
}

#endif
