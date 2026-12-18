#ifndef __LAZY_PLOT_HPP__
#define __LAZY_PLOT_HPP__

#include <algorithm>
#include <atomic>
#include <cstddef>
#include <memory>
#include <string>
#include <type_traits>

#include "TAxis.h"
#include "TDirectory.h"
#include "TH2.h"

#include "QueuedBins.hpp"

namespace PLOTS {
	/// Weights a 2D plot is filled with. With whole numbers (every plain Fill, or weights like 2 or -1) a TH2F/TH2D is
	/// kept as integers during the scan: exact for any number of counts and half the memory of a TH2D. It becomes the
	/// TH2F/TH2D it was registered as when it is written. A plot that is filled with weights like 0.5, or that is
	/// scaled during the scan, has to be registered with FractionalWeights as last argument.
	enum PlotWeights {
		WholeWeights,
		FractionalWeights
	};

	/// A registered 2D plot whose bins only take memory once something is filled into it. Registering keeps what was
	/// asked for (name, title, bins), the ROOT histogram is made the first time Get() is called. A plot that is never
	/// filled is still written to the file, empty (see PlotRegistry::WriteAllPlots).
	///
	/// Only the scanning thread may call Get(). Any other thread (the live view) uses Peek() and MakeDetached().
	class LazyPlot2D {
	public:
		LazyPlot2D() = default;
		LazyPlot2D(const LazyPlot2D&) = delete;
		LazyPlot2D& operator=(const LazyPlot2D&) = delete;

		template<typename T>
		void Declare(std::shared_ptr<BinQueue> q, const std::string& n, const std::string& t, int nx, double xlow, double xhigh, int ny, double ylow, double yhigh, PlotWeights weights) {
			this->queue = std::move(q);
			this->name = n;
			this->title = t;
			this->nbinsx = nx;
			this->xmin = xlow;
			this->xmax = xhigh;
			this->nbinsy = ny;
			this->ymin = ylow;
			this->ymax = yhigh;
			this->classname = T::Class_Name();
			this->perbin = sizeof(std::remove_pointer_t<decltype(T::fArray)>);
			this->make = &LazyPlot2D::Make<T, T>;
			this->makedeclared = &LazyPlot2D::Make<T, T>;
			if constexpr (std::is_same_v<T, TH2F> or std::is_same_v<T, TH2D>) {
				if (weights == WholeWeights) {
					this->perbin = sizeof(Int_t);
					this->make = &LazyPlot2D::Make<T, TH2I>;
					this->convert = &LazyPlot2D::Convert<T>;
				}
			}
		}

		/// the plot, made now if this is the first time it is needed
		TH2* Get() {
			TH2* his = this->plot.load(std::memory_order_relaxed);
			if (his == nullptr) [[unlikely]] {
				// it belongs to the output file that is open now, like the plots that are made when registered. Not
				// remembered from the registration: the trees move on to a new file every 2 GB and take the plots along
				his = this->make(*this);
				this->plot.store(his, std::memory_order_release);
			}
			return his;
		}

		/// the plot, or nullptr if nothing needed it so far
		TH2* Peek() const {
			return this->plot.load(std::memory_order_acquire);
		}

		/// an empty copy that belongs to no file and is independent of the plot itself
		std::unique_ptr<TH2> MakeDetached() const {
			TDirectory::TContext nodirectory(nullptr);
			return std::unique_ptr<TH2>(this->makedeclared(*this));
		}

		/// Hands over the finished plot as the type it was registered as, empty if nothing was ever filled, and frees
		/// the one used for the scan. rounded is the number of bins whose count does not fit that type exactly.
		std::unique_ptr<TH2> TakeForWriting(size_t& rounded) {
			rounded = 0;
			std::unique_ptr<TH2> his(this->plot.exchange(nullptr));
			if (his == nullptr) {
				return std::unique_ptr<TH2>(this->makedeclared(*this));
			}
			if (this->convert != nullptr) {
				return std::unique_ptr<TH2>(this->convert(his.get(), rounded));
			}
			return his;
		}

		/// bytes of the bin contents (under/overflow included) during the scan, once the plot is made
		size_t BinBytes() const {
			const size_t ncells = (static_cast<size_t>(std::max(this->nbinsx, 1)) + 2) * (static_cast<size_t>(std::max(this->nbinsy, 1)) + 2);
			return ncells * (this->perbin + (TH1::GetDefaultSumw2() ? sizeof(Double_t) : 0));
		}

		const std::string& GetName() const { return this->name; }
		const std::string& GetTitle() const { return this->title; } ///< as registered, with the axis titles
		const char* ClassName() const { return this->classname; }
		int GetNbinsX() const { return this->nbinsx; }
		double GetXmin() const { return this->xmin; }
		double GetXmax() const { return this->xmax; }
		int GetNbinsY() const { return this->nbinsy; }
		double GetYmin() const { return this->ymin; }
		double GetYmax() const { return this->ymax; }

	private:
		/// T is the type the plot was registered as, S the one it has during the scan
		template<typename T, typename S>
		static TH2* Make(const LazyPlot2D& p) {
			TH2* his = nullptr;
			if constexpr (std::is_same_v<T, TH2F> or std::is_same_v<T, TH2D>) {
				// for everyone else still a normal ROOT histogram, see QueuedBins.hpp
				his = new QueuedPlot<S>(p.queue, p.name.c_str(), p.title.c_str(), p.nbinsx, p.xmin, p.xmax, p.nbinsy, p.ymin, p.ymax);
			} else {
				his = new T(p.name.c_str(), p.title.c_str(), p.nbinsx, p.xmin, p.xmax, p.nbinsy, p.ymin, p.ymax);
			}
			his->GetXaxis()->SetTitleSize(0.04);
			his->GetXaxis()->SetLabelSize(0.04);
			his->GetXaxis()->CenterTitle(true);
			his->GetYaxis()->SetTitleSize(0.04);
			his->GetYaxis()->SetTitleOffset(1.375);
			his->GetYaxis()->SetLabelSize(0.04);
			his->GetYaxis()->CenterTitle(true);
			return his;
		}

		template<typename T>
		static TH2* Convert(TH2* his, size_t& rounded) {
			return static_cast<QueuedPlot<TH2I>*>(his)->template ConvertTo<T>(rounded);
		}

		std::string name;
		std::string title;
		int nbinsx = 0;
		double xmin = 0.0;
		double xmax = 0.0;
		int nbinsy = 0;
		double ymin = 0.0;
		double ymax = 0.0;
		const char* classname = "";
		size_t perbin = 0;
		TH2* (*make)(const LazyPlot2D&) = nullptr;         ///< the plot used during the scan
		TH2* (*makedeclared)(const LazyPlot2D&) = nullptr; ///< an empty one of the registered type
		TH2* (*convert)(TH2*, size_t&) = nullptr;          ///< from the first to the second, nullptr if they are the same
		std::shared_ptr<BinQueue> queue;
		std::atomic<TH2*> plot{nullptr};
	};
}

#endif
