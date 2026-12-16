#ifndef __QUEUED_BINS_HPP__
#define __QUEUED_BINS_HPP__

#include <array>
#include <cstddef>
#include <memory>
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

		/// Apply everything that is still waiting. Only the thread that made the queue may do this, for any other one
		/// (the live view) nothing happens and it sees the plots without the last few fills.
		void Flush() {
			if (std::this_thread::get_id() == this->owner) {
				this->floats.Flush();
				this->doubles.Flush();
			}
		}

	private:
		template<typename B>
		class Ring {
		public:
			void Add(B* bin, B weight) {
				__builtin_prefetch(bin, 1);
				auto& oldest = this->entries[this->next];
				this->next = (this->next + 1) % LENGTH;
				if (oldest.bin != nullptr) [[likely]] {
					*(oldest.bin) += oldest.weight;
				}
				oldest.bin = bin;
				oldest.weight = weight;
				this->empty = false;
			}

			void Flush() {
				if (this->empty) {
					return;
				}
				// oldest first, the same order as without the queue
				for (size_t ii = 0; ii < LENGTH; ++ii) {
					auto& entry = this->entries[(this->next + ii) % LENGTH];
					if (entry.bin != nullptr) {
						*(entry.bin) += entry.weight;
						entry.bin = nullptr;
					}
				}
				this->empty = true;
			}

		private:
			struct Entry {
				B* bin = nullptr;
				B weight = 0;
			};

			std::array<Entry, LENGTH> entries;
			size_t next = 0;
			bool empty = true;
		};

		std::thread::id owner;
		Ring<float> floats;
		Ring<double> doubles;
	};

	/// A TH2F or TH2D that adds to its bins through a BinQueue. Everything in ROOT that reads, sets or moves the bins
	/// one way or another goes through the functions below, they apply the waiting fills first. So the plot is used
	/// like any other one, with one exception: GetArray() gives the bins without the waiting fills, use GetBinContent.
	/// There is no ClassDef on purpose: for ROOT this still is a T, that is what gets written to the file.
	template<typename T>
	class QueuedPlot : public T {
	public:
		template<typename... Args>
		explicit QueuedPlot(std::shared_ptr<BinQueue> q, Args&&... args)
			: T(std::forward<Args>(args)...)
			, queue(std::move(q)) {}

		~QueuedPlot() override {
			this->queue->Flush();
		}

		QueuedPlot(const QueuedPlot&) = delete;
		QueuedPlot& operator=(const QueuedPlot&) = delete;

		using T::AddBinContent;

		void AddBinContent(Int_t bin) override {
			this->queue->Add(this->fArray + bin, 1);
		}

		void AddBinContent(Int_t bin, Double_t weight) override {
			this->queue->Add(this->fArray + bin, static_cast<std::remove_pointer_t<decltype(this->fArray)>>(weight));
		}

		void Copy(TObject& other) const override {
			this->queue->Flush();
			T::Copy(other);
		}

		void Reset(Option_t* option = "") override {
			this->queue->Flush();
			T::Reset(option);
		}

		void SetBinsLength(Int_t n = -1) override {
			this->queue->Flush();
			T::SetBinsLength(n);
		}

	protected:
		Double_t RetrieveBinContent(Int_t bin) const override {
			this->queue->Flush();
			return T::RetrieveBinContent(bin);
		}

		void UpdateBinContent(Int_t bin, Double_t content) override {
			this->queue->Flush();
			T::UpdateBinContent(bin, content);
		}

	private:
		std::shared_ptr<BinQueue> queue;
	};
}

#endif
