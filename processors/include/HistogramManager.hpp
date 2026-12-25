#ifndef __HISTOGRAM_MANAGER_HPP__
#define __HISTOGRAM_MANAGER_HPP__

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <filesystem>
#include <fstream>
#include <thread>
#include <type_traits>
#include <utility>
#include <vector>

#include <unistd.h>

#include <spdlog/common.h>
#include <spdlog/spdlog.h>
#include <spdlog/cfg/env.h>
#include <spdlog/fmt/fmt.h>
#include <spdlog/fmt/ostr.h>
#include <spdlog/sinks/basic_file_sink.h>
#include <spdlog/sinks/stdout_color_sinks.h>

#include <boost/sort/spreadsort/string_sort.hpp>
// #include <boost/container/map.hpp>
// #include <boost/unordered_map.hpp>
#include <boost/unordered/unordered_node_map.hpp>

#include "TArrayC.h"
#include "TArrayD.h"
#include "TArrayF.h"
#include "TArrayI.h"
#include "TArrayS.h"
#include "TH1.h"
#include "TH2.h"
#include "TH2Poly.h"
#include "TList.h"
#include "TCanvas.h"
#include "TFrame.h"
#include "TSocket.h"
#include "TServerSocket.h"
#include "TMonitor.h"
#include "TMessage.h"
#include "TNamed.h"
#include "TObjArray.h"
#include "TList.h"
#include "TError.h"
#include "TROOT.h"
#include "TColor.h"

#include "LazyPlot.hpp"
#include "QueuedBins.hpp"
#include "RepeatedFills.hpp"

namespace PLOTS {
	const int S0 = 1;
	const int S1 = 2;
	const int S2 = 4;
	const int S3 = 8;
	const int S4 = 16;
	const int S5 = 32;
	const int S6 = 64;
	const int S7 = 128;
	const int S8 = 256;
	const int S9 = 512;
	const int SA = 1024;
	const int SB = 2048;
	const int SC = 4096;
	const int SD = 8192;
	const int SE = 16384;
	const int SF = 32768;
	const int SG = 65536;

	struct HisHelper1D {
		int nbinsx;
		double xlow;
		double xhigh;
	};

	struct HisHelper2D {
		int nbinsx;
		double xlow;
		double xhigh;
		int nbinsy;
		double ylow;
		double yhigh;
	};

		/// FNV-1a hash of a plot name; the plot maps and PlotName must use the same one
	constexpr size_t PlotNameHash(std::string_view name) noexcept {
		uint64_t hash = 14695981039346656037ULL;
		for (char c : name) {
			hash ^= static_cast<unsigned char>(c);
			hash *= 1099511628211ULL;
		}
		return static_cast<size_t>(hash);
	}

	/// a plot name with its hash; for a string literal the hash is worked out when compiling (consteval)
	struct PlotName {
		std::string_view name;
		size_t hash;
		template<size_t N>
		consteval PlotName(const char (&literal)[N]) : name(literal, N - 1), hash(PlotNameHash(name)) {}
		PlotName(const std::string& s) : name(s), hash(PlotNameHash(name)) {}
		PlotName(std::string_view s) : name(s), hash(PlotNameHash(name)) {}
		operator std::string_view() const noexcept { return this->name; }
	};

class PlotRegistry {
	public:
		PlotRegistry(const std::string& log, const std::string oup, int PORT = 9090) {
			this->LogName = log;
			this->outputprefix = oup;
			this->console = spdlog::get(this->LogName)->clone("HistogramManager");
			this->FillCounter1D = 0;
			this->FillCounter2D = 0;
			this->CheckThreads = std::max(1u, std::thread::hardware_concurrency() / 2);

			ColorList = {
				{"kBlue", kBlue},
				{"kAzure", kAzure},
				{"kCyan", kCyan},
				{"kTeal", kTeal},
				{"kGreen", kGreen},
				{"kSpring", kSpring},
				{"kYellow", kYellow},
				{"kOrange", kOrange},
				{"kRed", kRed},
				{"kPink", kPink},
				{"kMagenta", kMagenta},
				{"kViolet", kViolet}};

			WedgeRange = {-10, 4};
			WedgeDiff = (WedgeRange.second - WedgeRange.first) + 1;
			LineRange = {-9, 0};
			LineDiff = (LineRange.second - LineRange.first) + 1;
			WedgeNames = {"kCyan", "kRed", "kGreen", "kMagenta", "kYellow", "kBlue"};
			LineNames = {"kAzure", "kOrange", "kTeal", "kPink", "kSpring", "kViolet"};

			currlineidx = 0;
			currwedgeidx = 0;
			currcoloridx = 0;

			if (PORT > 0) {
				fServ = std::make_shared<TServerSocket>(PORT, true);
				if (not fServ->IsValid()) {
					std::string mess = "Unable to open Port : " + std::to_string(PORT) + " Bailing out";
					throw std::runtime_error(mess);
				}
				KeepListen = true;

				fMon = std::make_shared<TMonitor>();
				fMon->Add(fServ.get());

				fSockets = std::make_shared<TList>();

				fCanvas = std::make_shared<TCanvas>(log.c_str(), log.c_str(), 600, 600);
				fCanvas->SetFillColor(42);
				fCanvas->GetFrame()->SetFillColor(21);
				fCanvas->GetFrame()->SetBorderSize(6);
				fCanvas->GetFrame()->SetBorderMode(-1);
			} else {
				KeepListen = false;
			}
		}

		~PlotRegistry() {
			this->console->info("1D bucket count : {}, load factor {}/{}", this->Plots_1D.bucket_count(), this->Plots_1D.load_factor(), this->Plots_1D.max_load_factor());
			this->console->info("2D bucket count : {}, load factor {}/{}", this->Plots_2D.bucket_count(), this->Plots_2D.load_factor(), this->Plots_2D.max_load_factor());
			this->console->info("Num 1D Fills : {} | Num 2D Fills : {}", this->FillCounter1D, this->FillCounter2D);
		}

		int GetCurrLineColor() {
			return this->ColorList[this->LineNames[this->currlineidx]] + ((this->currlinemult % 20) + this->LineRange.first);
		}

		void ShiftLineColor() {
			++this->currlineidx;
			if (this->currlineidx == this->LineNames.size()) {
				this->currlineidx = 0;
				auto temp = (++this->currlinemult) % this->LineDiff;
				this->currlinemult = temp;
			}
			// if( ++this->currlinemult > this->LineRange.second ){
			//	this->currlineidx = (++this->currlineidx)%this->LineNames.size();
			//	this->currlinemult = this->LineRange.first;
			// }
		}

		void HandleSocket(TSocket* s) {
			if (s->IsA() == TServerSocket::Class()) {
				// accept new connection from spy
				TSocket* sock = ((TServerSocket*)s)->Accept();
				fMon->Add(sock);
				fSockets->Add(sock);
				spdlog::get(this->LogName)->info("Accepted Connection from {}", sock->GetInetAddress().GetHostName());
			} else {
				// we only get string based requests from the spy and GenViewer
				char request[256];
				if (s->Recv(request, sizeof(request)) <= 0) {
					fMon->Remove(s);
					fSockets->Remove(s);
					spdlog::get(this->LogName)->info("Closed Connection from {}", s->GetInetAddress().GetHostName());
					delete s;
					return;
				}

				// send requested object back
				TMessage answer(kMESS_OBJECT);
				std::string hisname(request);
				if (hisname == "__GENVIEWER_LIST__") {
					TObjArray list = this->ListForViewer();
					answer.WriteObject(&list);
				} else if (hisname == "__GENVIEWER_INFO__") {
					TNamed info = this->InfoForViewer();
					answer.WriteObject(&info);
				} else if (Plot1DExist(hisname)) {
					answer.WriteObject(this->Plots_1D[hisname]);
				} else if (auto it = this->Plots_2D.find(hisname); it != this->Plots_2D.end()) {
					answer.WriteObject(it->second.MakeLiveCopy().get());
				} else if (auto pit = this->Plots_2DPoly.find(hisname); pit != this->Plots_2DPoly.end()) {
					answer.WriteObject(pit->second);
				} else {
					// GenViewer reads this as "no such plot", the spy ignores it as it is not a TH1
					TNamed unknown("__GENVIEWER_UNKNOWN__", hisname.c_str());
					answer.WriteObject(&unknown);
				}
				s->Send(answer);
			}
		}

		/// every plot for GenViewer : the name, and the title "class\nnbinsx\nnbinsy\n@axes xmin xmax ymin ymax\ntitle"
		/// (the axis ranges for DDIR without sending every plot ; an older GenViewer shows that line in the title)
		TObjArray ListForViewer() {
			TObjArray list;
			list.SetOwner(true);
			auto add = [&list](const std::string& name, const char* classname, int nx, int ny, double x1, double x2, double y1, double y2, const std::string& title) {
				std::ostringstream desc;
				desc.precision(17);
				desc << classname << "\n" << nx << "\n" << ny << "\n@axes " << x1 << " " << x2 << " " << y1 << " " << y2 << "\n" << title;
				list.Add(new TNamed(name.c_str(), desc.str().c_str()));
			};
			for (const auto& [name, his] : this->Plots_1D) {
				add(name, his->ClassName(), his->GetNbinsX(), 0, his->GetXaxis()->GetXmin(), his->GetXaxis()->GetXmax(), 0.0, 0.0, his->GetTitle());
			}
			for (const auto& [name, plot] : this->Plots_2D) {
				add(name, plot.ClassName(), plot.GetNbinsX(), plot.GetNbinsY(), plot.GetXmin(), plot.GetXmax(), plot.GetYmin(), plot.GetYmax(), plot.GetTitle());
			}
			for (const auto& [name, his] : this->Plots_2DPoly) {
				add(name, his->ClassName(), his->GetNumberOfBins(), 0, his->GetXaxis()->GetXmin(), his->GetXaxis()->GetXmax(), his->GetYaxis()->GetXmin(), his->GetYaxis()->GetXmax(), his->GetTitle());
			}
			return list;
		}

		/// what GenViewer needs to open the output when the scan ends : "absolute output prefix\npid\nhost"
		/// the pid is this process, the one that owns the port GenViewer is connected to
		TNamed InfoForViewer() const {
			std::string prefix = std::filesystem::absolute(this->outputprefix).string();
			char host[256] = {0};
			gethostname(host, sizeof(host) - 1);
			std::string desc = prefix + "\n" + std::to_string(getpid()) + "\n" + host;
			return TNamed("__GENVIEWER_INFO__", desc.c_str());
		}

		void KillListen() {
			KeepListen = false;
		}

		void HandleSocketHelper() {
			while (KeepListen) {
				std::this_thread::sleep_for(std::chrono::microseconds(30));
				// spdlog::info("Update");
				fCanvas->Modified();
				fCanvas->Update();

				TSocket* s;
				if ((s = fMon->Select(20)) != (TSocket*)-1)
					HandleSocket(s);
				if (ROOT::Detail::HasBeenDeleted(fCanvas.get()))
					break;
				if (gROOT->IsInterrupted())
					break;
			}
		}

		void Initialize(const int& numchannels, const int& ergsize, const int& scalarsize, const int& width_size, const int& event_size, const int& roll_size) {
			this->channel_bins = numchannels;
			this->erg_bins = ergsize;
			this->scalar_bins = scalarsize;
			this->width_bins = width_size;
			this->event_bins = event_size;
			this->roll_bins = roll_size;
			// Event_size == size of RawEvent
			// Width_size == width of the events  in rolling window
			RegisterPlot<TH2D>("Raw", "Raw Energy; Energy (channel); Channel (arb.);", ergsize, 0.0, ergsize, numchannels, 0, numchannels);
			RegisterPlot<TH2D>("InternalRaw", "Internal Trapezoid Filter Raw Energy; Energy (channel); Channel (arb.);", ergsize, -0.5 * ergsize, 0.5 * ergsize, numchannels, 0, numchannels);
			RegisterPlot<TH2D>("IntegralRaw", "Internal Integral Filter Raw Energy; Energy (channel); Channel (arb.);", ergsize, -0.5 * ergsize, 0.5 * ergsize, numchannels, 0, numchannels);
			RegisterPlot<TH2D>("Scalar", "Scalar Rate; Time (s); Channel (arb.);", scalarsize, 0.0, scalarsize, numchannels, 0, numchannels);
			RegisterPlot<TH2D>("Scalar_M", "Scalar Rate; Time (min); Channel (arb.);", scalarsize, 0.0, scalarsize, numchannels, 0, numchannels);
			RegisterPlot<TH2D>("Scalar_5M", "Scalar Rate; Time (5 min); Channel (arb.);", scalarsize, 0.0, scalarsize, numchannels, 0, numchannels);
			RegisterPlot<TH2D>("Cal", "Cal. Energy; Energy (keV); Channel (arb.);", ergsize, 0.0, ergsize, numchannels, 0, numchannels);
			RegisterPlot<TH2D>("InternalCal", "Internal Trapezoid Cal. Energy; Energy (keV); Channel (arb.);", ergsize, -0.5 * ergsize, 0.5 * ergsize, numchannels, 0, numchannels);
			RegisterPlot<TH2D>("IntegralCal", "Internal Integral Cal. Energy; Energy (keV); Channel (arb.);", ergsize, -0.5 * ergsize, 0.5 * ergsize, numchannels, 0, numchannels);
			RegisterPlot<TH1D>("Event_Width", "Event Width; Time (ns);", width_size, 0.0, width_size);
			RegisterPlot<TH1D>("Event_Size", "Num Hits Event; Event Size (arb.);", event_size, 0, event_size);
			RegisterPlot<TH2D>("Event_Mult", "Event Size vs Channel; Channel (arb.); Event Size (arb.);", numchannels, 0, numchannels, event_size, 0, event_size);
			RegisterPlot<TH2D>("Channel_Hits", "Total Hits per Channel; Channel (arb.); Hits (arb.);", numchannels, 0, numchannels, 10, 0, 10);
			RegisterPlot<TH2D>("Event_TDiff", "Event TDiff vs Channel; Channel (arb.); TDiff (ns);", numchannels, 0, numchannels, width_size, 0, width_size);
			RegisterPlot<TH2D>("Event_Scale", "Event Size vs Event Width; Time (ns); Event Size (arb.);", width_size, 0, width_size, event_size, 0, event_size);
			RegisterPlot<TH2D>("Total_Rate", "Total Rate of All Channels; Time (s); Rollover (arb.)", scalarsize, 0, scalarsize, roll_size, 0, roll_size);
			RegisterPlot<TH2D>("Total_Rate_M", "Total Rate of All Channels; Time (min); Rollover (arb.)", scalarsize, 0, scalarsize, roll_size, 0, roll_size);
			RegisterPlot<TH2D>("Total_Rate_5M", "Total Rate of All Channels; Time (5 min); Rollover (arb.)", scalarsize, 0, scalarsize, roll_size, 0, roll_size);
			RegisterPlot<TH2D>("Total_Pileup", "Map of Channels that Underwent Pileup; Linearized Mod Num (arb.); Channel Num (arb.)", PLOTS::SA, 0, PLOTS::SA, PLOTS::S6, 0, PLOTS::S6);
			RegisterPlot<TH2D>("Total_Saturate", "Map of Channels that Saturated; Linearized Mod Num (arb.); Channel Num (arb.)", PLOTS::SA, 0, PLOTS::SA, PLOTS::S6, 0, PLOTS::S6);
			RegisterPlot<TH2D>("Total_Hits", "Map of Channels that Fired; Linearized Mod Num (arb.); Channel Num (arb.)", PLOTS::SA, 0, PLOTS::SA, PLOTS::S6, 0, PLOTS::S6);
			RegisterPlot<TH1D>("History_Width", "History Width; Time (us);", 100000, 0, 100000);
			RegisterPlot<TH1D>("Event_Delta", "Time Between Beginning of Consecutive Events; Time (ns);", 100000, 0, 100000);
			RegisterPlot<TH1D>("Event_Spacing", "Time Between End and Beginning of Consecutive Events; Time (ns);", 100000, 0, 100000);
			RegisterPlot<TH2D>("Trace_Size", "Trace Size vs Channel; Channel (arb.); EventTrace Size (arb.);", numchannels, 0, numchannels, 500, 0, 500);
			RegisterPlot<TH2D>("QDC_0", "Channel vs QDC 0; QDC (arb.); Channel (arb.);", ergsize, 0, 32 * ergsize, numchannels, 0, numchannels);
			RegisterPlot<TH2D>("QDC_1", "Channel vs QDC 1; QDC (arb.); Channel (arb.);", ergsize, 0, 32 * ergsize, numchannels, 0, numchannels);
			RegisterPlot<TH2D>("QDC_2", "Channel vs QDC 2; QDC (arb.); Channel (arb.);", ergsize, 0, 32 * ergsize, numchannels, 0, numchannels);
			RegisterPlot<TH2D>("QDC_3", "Channel vs QDC 3; QDC (arb.); Channel (arb.);", ergsize, 0, 32 * ergsize, numchannels, 0, numchannels);
			RegisterPlot<TH2D>("QDC_4", "Channel vs QDC 4; QDC (arb.); Channel (arb.);", ergsize, 0, 32 * ergsize, numchannels, 0, numchannels);
			RegisterPlot<TH2D>("QDC_5", "Channel vs QDC 5; QDC (arb.); Channel (arb.);", ergsize, 0, 32 * ergsize, numchannels, 0, numchannels);
			RegisterPlot<TH2D>("QDC_6", "Channel vs QDC 6; QDC (arb.); Channel (arb.);", ergsize, 0, 32 * ergsize, numchannels, 0, numchannels);
			RegisterPlot<TH2D>("QDC_7", "Channel vs QDC 7; QDC (arb.); Channel (arb.);", ergsize, 0, 32 * ergsize, numchannels, 0, numchannels);
		}

		template<typename T>
		void RegisterPlot(std::string name, std::string title, const HisHelper1D& h) {
			this->RegisterPlot<T>(name, title, h.nbinsx, h.xlow, h.xhigh);
		}

		template<typename T>
		void RegisterPlot(std::string name, std::string title, const HisHelper2D& h, PlotWeights weights = WholeWeights) {
			this->RegisterPlot<T>(name, title, h.nbinsx, h.xlow, h.xhigh, h.nbinsy, h.ylow, h.yhigh, weights);
		}

		[[nodiscard]] TH2Poly* RegisterPlot(std::string name, std::string title) {
			if (not PlotExist(name)) {
				this->Plots_2DPoly[name] = new TH2Poly();
				this->Plots_2DPoly[name]->SetNameTitle(name.c_str(), title.c_str());
				this->Plots_2DPoly[name]->GetXaxis()->SetTitleSize(0.04);
				this->Plots_2DPoly[name]->GetXaxis()->SetLabelSize(0.04);
				this->Plots_2DPoly[name]->GetXaxis()->CenterTitle(true);
				this->Plots_2DPoly[name]->GetYaxis()->SetTitleSize(0.04);
				this->Plots_2DPoly[name]->GetYaxis()->SetTitleOffset(1.375);
				this->Plots_2DPoly[name]->GetYaxis()->SetLabelSize(0.04);
				this->Plots_2DPoly[name]->GetYaxis()->CenterTitle(true);
				// this->console->debug("2D plots load factor : {}, bucket counts : {} after adding {}",this->Plots_2D.load_factor(),this->Plots_2D.bucket_count(),name);
				this->PlotIDs.push_back(name);
				return this->Plots_2DPoly[name];
			} else {
				this->PlotError("Unable to register plot ", name, " as it already exists");
			}
		}

		template<typename T>
		void RegisterPlot(std::string name, std::string title, int nbinsx, double xmin, double xmax) {
			static_assert(std::is_base_of<TH1, T>::value, "T must inherit from TH1");
			if (not PlotExist(name)) {
				this->Plots_1D[name] = new T(name.c_str(), title.c_str(), nbinsx, xmin, xmax);
				this->Plots_1D[name]->GetXaxis()->SetTitleSize(0.04);
				this->Plots_1D[name]->GetXaxis()->SetLabelSize(0.04);
				this->Plots_1D[name]->GetXaxis()->CenterTitle(true);
				this->Plots_1D[name]->GetYaxis()->SetTitleSize(0.04);
				this->Plots_1D[name]->GetYaxis()->SetTitleOffset(1.375);
				this->Plots_1D[name]->GetYaxis()->SetLabelSize(0.04);
				this->Plots_1D[name]->GetYaxis()->CenterTitle(true);
				this->Plots_1D[name]->SetLineColor(this->GetCurrLineColor());
				// this->console->debug("1D plots load factor : {}, bucket counts : {} after adding {}",this->Plots_1D.load_factor(),this->Plots_1D.bucket_count(),name);
				this->ShiftLineColor();
				this->PlotIDs.push_back(name);
			} else {
				this->PlotError("Unable to register plot ", name, " as it already exists");
			}
		}

		/// weights : add FractionalWeights if the plot gets weights that are not whole numbers, see LazyPlot.hpp
		template<typename T>
		void RegisterPlot(std::string name, std::string title, int nbinsx, double xmin, double xmax, int nbinsy, double ymin, double ymax, PlotWeights weights = WholeWeights) {
			static_assert(std::is_base_of<TH2, T>::value, "T must inherit from TH2");
			if (not PlotExist(name)) {
				// the histogram itself is made when it is first filled, see LazyPlot.hpp
				this->Plots_2D[name].template Declare<T>(this->Queue, name, title, nbinsx, xmin, xmax, nbinsy, ymin, ymax, weights);
				// this->console->debug("2D plots load factor : {}, bucket counts : {} after adding {}",this->Plots_2D.load_factor(),this->Plots_2D.bucket_count(),name);
				this->PlotIDs.push_back(name);
			} else {
				this->PlotError("Unable to register plot ", name, " as it already exists");
			}
		}

		template<class T>
		T GetPlot(PlotName name) {
			if constexpr (std::is_same_v<T, TH1*>) {
				auto it = Plots_1D.find(name);
				if (it == Plots_1D.end()) {
					this->PlotError("1D Plot : ", name, " does not exist");
				}
				return it->second;
			} else if constexpr (std::is_same_v<T, TH2*>) {
				auto it = Plots_2D.find(name);
				if (it == Plots_2D.end()) {
					this->PlotError("2D Plot : ", name, " does not exist");
				}
				return it->second.Get();
			} else {
				static_assert(sizeof(T) == 0, "Unsupported type");
			}
		}

		/// a 2D plot by name without making it yet, for code that keeps the pointer but may never fill the plot.
		/// Fill it with p->Get()->Fill(x, y)
		LazyPlot2D* GetLazyPlot(PlotName name) {
			auto it = Plots_2D.find(name);
			if (it == Plots_2D.end()) {
				this->PlotError("2D Plot : ", name, " does not exist");
			}
			return &(it->second);
		}

		bool PlotExist(PlotName name) {
			return Plot1DExist(name) or Plot2DExist(name) or Plot2DPolyExist(name);
		}

		void Fill(PlotName name, double xval) {
			auto test = this->Plots_1D.find(name);
			if (test != this->Plots_1D.end()) {
				++(this->FillCounter1D);
				test->second->Fill(xval);
			} else {
				this->PlotError("Plot : ", name, " does not exist as a 1D plot");
			}
		}

		void Fill(TH1* his, double xval) {
			if (his != nullptr) {
				++(this->FillCounter1D);
				his->Fill(xval);
			} else {
				this->PlotError("Passed nullptr histogram to 1D Fill()");
			}
		}

		void WeightedFill(PlotName name, double xval, double weight) {
			auto test = this->Plots_1D.find(name);
			if (test != this->Plots_1D.end()) {
				++(this->FillCounter1D);
				test->second->Fill(xval, weight);
			} else {
				this->PlotError("Plot : ", name, " does not exist as a 1D plot");
			}
		}

		void WeightedFill(TH1* his, double xval, double weight) {
			if (his != nullptr) {
				++(this->FillCounter1D);
				his->Fill(xval, weight);
			} else {
				this->PlotError("Passed nullptr histogram to 1D WeightedFill()");
			}
		}

		void FillN(PlotName name, int n, double* xval, double* weight, int stride = 1) {
			auto test = this->Plots_1D.find(name);
			if (test != this->Plots_1D.end()) {
				++(this->FillCounter1D);
				test->second->FillN(n, xval, weight, stride);
			} else {
				this->PlotError("Plot : ", name, " does not exist as a 1D plot");
			}
		}

		void FillN(TH1* his, int n, double* xval, double* weight, int stride = 1) {
			if (his != nullptr) {
				++(this->FillCounter1D);
				his->FillN(n, xval, weight, stride);
			} else {
				this->PlotError("Passed nullptr histogram to 1D FillN");
			}
		}

		void IncrementBin(PlotName name, int binx, int count, bool calcerr) {
			auto test = this->Plots_1D.find(name);
			if (test != this->Plots_1D.end()) {
				auto currcount = test->second->GetBinContent(binx) + count;
				test->second->SetBinContent(binx, currcount);
				if (not calcerr) {
					test->second->SetBinError(binx, 0.0);
				} else {
					test->second->SetBinError(binx, std::sqrt(currcount));
				}
			} else {
				this->PlotError("Plot : ", name, " does not exist as a 1D plot");
			}
		}

		void IncrementBin(TH1* his, int binx, int count, bool calcerr) {
			if (his != nullptr) {
				auto currcount = his->GetBinContent(binx) + count;
				his->SetBinContent(binx, currcount);
				if (not calcerr) {
					his->SetBinError(binx, 0.0);
				} else {
					his->SetBinError(binx, std::sqrt(currcount));
				}
			} else {
				this->PlotError("Passed nullptr histogram to 1D IncrementBin");
			}
		}

		void SetBin(PlotName name, int binx, int count, bool calcerr) {
			auto test = this->Plots_1D.find(name);
			if (test != this->Plots_1D.end()) {
				test->second->SetBinContent(binx, count);
				if (not calcerr) {
					test->second->SetBinError(binx, 0.0);
				} else {
					test->second->SetBinError(binx, std::sqrt(count));
				}
			} else {
				this->PlotError("Plot : ", name, " does not exist as a 1D plot");
			}
		}

		void SetBin(TH1* his, int binx, int count, bool calcerr) {
			if (his != nullptr) {
				his->SetBinContent(binx, count);
				if (not calcerr) {
					his->SetBinError(binx, 0.0);
				} else {
					his->SetBinError(binx, std::sqrt(count));
				}
			} else {
				this->PlotError("Passed nullptr histogram to 1D SetBin");
			}
		}

		void Fill(PlotName name, double xval, double yval) {
			auto test = this->Plots_2D.find(name);
			if (test != this->Plots_2D.end()) {
				++(this->FillCounter2D);
				test->second.Get()->Fill(xval, yval);
			} else {
				this->PlotError("Plot : ", name, " does not exist as a 2D plot");
			}
		}

		void Fill(TH2* his, double xval, double yval) {
			if (his != nullptr) {
				++(this->FillCounter2D);
				his->Fill(xval, yval);
			} else {
				this->PlotError("Passed nullptr histogram to 2D Fill()");
			}
		}

		void WeightedFill(PlotName name, double xval, double yval, double weight) {
			auto test = this->Plots_2D.find(name);
			if (test != this->Plots_2D.end()) {
				++(this->FillCounter2D);
				test->second.Get()->Fill(xval, yval, weight);
			} else {
				this->PlotError("Plot : ", name, " does not exist as a 2D plot");
			}
		}

		void WeightedFill(TH2* his, double xval, double yval, double weight) {
			if (his != nullptr) {
				++(this->FillCounter2D);
				his->Fill(xval, yval, weight);
			} else {
				this->PlotError("Passed nullptr histogram to 2D WeightedFill()");
			}
		}

		void FillN(PlotName name, int n, double* xval, double* yval, double* weight, int stride = 1) {
			auto test = this->Plots_2D.find(name);
			if (test != this->Plots_2D.end()) {
				++(this->FillCounter2D);
				test->second.Get()->FillN(n, xval, yval, weight, stride);
			} else {
				this->PlotError("Plot : ", name, " does not exist as a 2D plot");
			}
		}

		void FillN(TH2* his, int n, double* xval, double* yval, double* weight, int stride = 1) {
			if (his != nullptr) {
				++(this->FillCounter2D);
				his->FillN(n, xval, yval, weight, stride);
			} else {
				this->PlotError("Passed nullptr histogram to 2D FillN");
			}
		}

		void IncrementBin(PlotName name, int binx, int biny, int count, bool calcerr) {
			auto test = this->Plots_2D.find(name);
			if (test != this->Plots_2D.end()) {
				auto currcount = test->second.Get()->GetBinContent(binx, biny) + count;
				test->second.Get()->SetBinContent(binx, biny, currcount);
				if (not calcerr) {
					test->second.Get()->SetBinError(binx, biny, 0.0);
				} else {
					test->second.Get()->SetBinError(binx, biny, std::sqrt(currcount));
				}
			} else {
				this->PlotError("Plot : ", name, " does not exist as a 2D plot");
			}
		}

		void IncrementBin(TH2* his, int binx, int biny, int count, bool calcerr) {
			if (his != nullptr) {
				auto currcount = his->GetBinContent(binx, biny) + count;
				his->SetBinContent(binx, biny, currcount);
				if (not calcerr) {
					his->SetBinError(binx, biny, 0.0);
				} else {
					his->SetBinError(binx, biny, std::sqrt(currcount));
				}
			} else {
				this->PlotError("Passed nullptr histogram to 2D IncrementBin()");
			}
		}

		void SetBin(PlotName name, int binx, int biny, int count, bool calcerr) {
			auto test = this->Plots_2D.find(name);
			if (test != this->Plots_2D.end()) {
				test->second.Get()->SetBinContent(binx, biny, count);
				if (not calcerr) {
					test->second.Get()->SetBinError(binx, biny, 0.0);
				} else {
					test->second.Get()->SetBinError(binx, biny, std::sqrt(count));
				}
			} else {
				this->PlotError("Plot : ", name, " does not exist as a 2D plot");
			}
		}

		void SetBin(TH2* his, int binx, int biny, int count, bool calcerr) {
			if (his != nullptr) {
				his->SetBinContent(binx, biny, count);
				if (not calcerr) {
					his->SetBinError(binx, biny, 0.0);
				} else {
					his->SetBinError(binx, biny, std::sqrt(count));
				}
			} else {
				this->PlotError("Passed nullptr histogram to 2D SetBin()");
			}
		}

		/// fills that repeat the same point event after event (e.g. 0 for a detector that did not fire) are counted
		/// and applied in one go, see RepeatedFills.hpp. npoints is the number of different points filled per event,
		/// the caller passes an index in [0, npoints) with each fill. The plot must already be registered.
		/// These fills lag in the live view: they only show up in full after ApplyRepeatedFills, see RepeatedFills.hpp.
		RepeatedFills* GetRepeated(PlotName name, size_t npoints = 1) {
			auto it = this->Repeated.find(name);
			if (it == this->Repeated.end()) {
				if (auto it1 = this->Plots_1D.find(name); it1 != this->Plots_1D.end()) {
					it = this->Repeated.emplace(std::string(name), RepeatedFills(it1->second, npoints)).first;
				} else if (auto it2 = this->Plots_2D.find(name); it2 != this->Plots_2D.end()) {
					it = this->Repeated.emplace(std::string(name), RepeatedFills(&(it2->second), npoints)).first;
				} else {
					this->PlotError("Plot : ", name, " does not exist as a 1D or 2D plot");
				}
			} else {
				it->second.Resize(npoints);
			}
			return &(it->second);
		}

		/// same as Fill(name, x), counted when the same x repeats
		void RepeatedFill(PlotName name, double xval) {
			++(this->FillCounter1D);
			this->GetRepeated(name)->Fill(0, xval);
		}

		/// same as Fill(name, x, y), counted when the same (x, y) repeats
		void RepeatedFill(PlotName name, double xval, double yval) {
			++(this->FillCounter2D);
			this->GetRepeated(name)->Fill(0, xval, yval);
		}

		/// the same as his->Fill(x, y, w) for a TH2Poly when the polygon bin of (x, y) is already known
		/// (bin = his->FindBin(x, y), looked up once, e.g. for a fixed detector position). Skips ROOT's search through
		/// the polygons; contents, errors, entries and statistics are updated exactly as TH2Poly::Fill does.
		/// Finding the bin by number walks ROOT's list of bins, so for plots with many bins keep the
		/// TH2PolyBin* pointers instead and use the overload below.
		void FillPolyBin(TH2Poly* his, int bin, double xval, double yval, double weight = 1.0) {
			if (bin < 1 or bin > his->GetNumberOfBins()) {
				his->Fill(xval, yval, weight);
				return;
			}
			this->FillPolyBin(his, static_cast<TH2PolyBin*>(his->GetBins()->At(bin - 1)), xval, yval, weight);
		}

		/// the same as his->Fill(x, y, w) when the polygon bin of (x, y) is already known as a pointer
		/// (his->GetBins()->At(his->FindBin(x, y) - 1), looked up once), nullptr falls back to his->Fill
		void FillPolyBin(TH2Poly* his, TH2PolyBin* polybin, double xval, double yval, double weight = 1.0) {
			if (polybin == nullptr) {
				his->Fill(xval, yval, weight);
				return;
			}
			const int bin = polybin->GetBinNumber();
			++(this->FillCounter2D);
			// TH2Poly::Fill starts storing the squared weights the first time a weight is not 1
			if (his->GetSumw2N() == 0 and weight != 1.0 and not his->TestBit(TH1::kIsNotW)) {
				his->Sumw2();
			}
			polybin->Fill(weight);
			his->SetBinContentChanged(true);
			if (his->GetSumw2N() > 0) {
				// the squared weights of the polygon bins come after the overflow bins
				his->GetSumw2()->fArray[bin - 1 + (his->GetSumw2N() - his->GetNumberOfBins())] += weight * weight;
			}
			// with the entries at 0 GetStats returns the sums ROOT keeps instead of recomputing them from the bins
			double entries = his->GetEntries();
			double stats[TH1::kNstat] = {0.0};
			his->SetEntries(0.0);
			his->GetStats(stats);
			stats[0] += weight;
			stats[1] += weight * weight;
			stats[2] += weight * xval;
			stats[3] += weight * xval * xval;
			stats[4] += weight * yval;
			stats[5] += weight * yval * yval;
			his->PutStats(stats);
			his->SetEntries(entries + 1.0);
		}

		/// apply the counted repeated fills, done before writing
		void ApplyRepeatedFills() {
			for (auto& kv : this->Repeated) {
				kv.second.Apply();
			}
		}

		/// threads used by CheckFloatSaturation, n < 1 keeps the default of half the hardware threads
		void SetCheckThreads(int n) {
			if (n > 0) {
				this->CheckThreads = static_cast<size_t>(n);
			}
		}

		/// A TH1F/TH2F bin is a 32 bit float: once it reaches 2^24 (16777216), adding 1 rounds back to the
		/// same value, so every later unit fill of that bin is lost without any warning. This goes over all
		/// float plots (in parallel, CheckThreads threads) and reports each bin that reached that point.
		/// Plots that get there should be registered as TH1D/TH2D instead. 2D plots kept as integers during the scan do
		/// not lose counts, WriteAllPlots warns if a TH2F has to round them.
		void CheckFloatSaturation() {
			constexpr float limit = 16777216.0f;
			constexpr size_t maxlisted = 20;
			auto start = std::chrono::steady_clock::now();

			std::vector<TH1*> plots;
			for (const auto& name : this->PlotIDs) {
				TH1* his = nullptr;
				if (auto it = this->Plots_1D.find(name); it != this->Plots_1D.end()) {
					his = it->second;
				} else if (auto it2 = this->Plots_2D.find(name); it2 != this->Plots_2D.end()) {
					his = it2->second.Peek(); // nullptr if it was never filled
				}
				if (his != nullptr and dynamic_cast<const TArrayF*>(his) != nullptr) {
					plots.push_back(his);
				}
			}

			// the workers only read the bin arrays, and each one writes only the result slot of the plot it took
			std::vector<std::vector<int>> saturated(plots.size());
			std::atomic<size_t> next{0};
			auto worker = [&plots, &saturated, &next]() {
				for (size_t ii = next++; ii < plots.size(); ii = next++) {
					const auto* arr = dynamic_cast<const TArrayF*>(plots[ii]);
					const float* bins = arr->GetArray();
					const int nbins = arr->GetSize();
					for (int bin = 0; bin < nbins; ++bin) {
						if (std::fabs(bins[bin]) >= limit) [[unlikely]] {
							saturated[ii].push_back(bin);
						}
					}
				}
			};

			const size_t nthreads = std::min(this->CheckThreads, plots.size());
			if (nthreads <= 1) {
				worker();
			} else {
				std::vector<std::thread> workers;
				workers.reserve(nthreads);
				for (size_t ii = 0; ii < nthreads; ++ii) {
					workers.emplace_back(worker);
				}
				for (auto& thr : workers) {
					thr.join();
				}
			}

			// report on this thread, in name order, so the log is the same for any thread count
			auto bindesc = [](const TAxis* axis, int bin) -> std::string {
				if (bin == 0) {
					return "underflow";
				}
				if (bin == axis->GetNbins() + 1) {
					return "overflow";
				}
				return fmt::format("{:g}", axis->GetBinCenter(bin));
			};
			size_t nbad = 0;
			for (size_t ii = 0; ii < plots.size(); ++ii) {
				const auto& bins = saturated[ii];
				if (bins.empty()) {
					continue;
				}
				++nbad;
				TH1* his = plots[ii];
				const float* contents = dynamic_cast<const TArrayF*>(his)->GetArray();
				float maxval = 0.0f;
				for (auto bin : bins) {
					maxval = std::max(maxval, std::fabs(contents[bin]));
				}
				std::string list;
				for (size_t jj = 0; jj < std::min(bins.size(), maxlisted); ++jj) {
					int bx, by, bz;
					his->GetBinXYZ(bins[jj], bx, by, bz);
					if (his->GetDimension() == 1) {
						list += fmt::format(" [x={} ({})]={:.8g}", bx, bindesc(his->GetXaxis(), bx), contents[bins[jj]]);
					} else if (his->GetDimension() == 2) {
						list += fmt::format(" [x={},y={} ({},{})]={:.8g}", bx, by, bindesc(his->GetXaxis(), bx), bindesc(his->GetYaxis(), by), contents[bins[jj]]);
					} else {
						list += fmt::format(" [x={},y={},z={} ({},{},{})]={:.8g}", bx, by, bz, bindesc(his->GetXaxis(), bx), bindesc(his->GetYaxis(), by), bindesc(his->GetZaxis(), bz), contents[bins[jj]]);
					}
				}
				if (bins.size() > maxlisted) {
					list += fmt::format(" ... and {} more", bins.size() - maxlisted);
				}
				this->console->critical("{} ({}) has {} bin(s) at or above 2^24 where fills were lost, largest {:.8g}:{}", his->GetName(), his->ClassName(), bins.size(), maxval, list);
			}

			auto ms = std::chrono::duration_cast<std::chrono::milliseconds>(std::chrono::steady_clock::now() - start).count();
			if (nbad > 0) {
				this->console->critical("{} of {} float histograms have bins that stopped counting at 2^24, register them as TH1D/TH2D to keep exact counts", nbad, plots.size());
			} else {
				this->console->debug("Checked {} float histograms for bins that stopped counting at 2^24, none found", plots.size());
			}
			this->console->debug("Float saturation check took {} ms with {} thread(s)", ms, std::max<size_t>(nthreads, 1));
		}

		void WriteAllPlots() {
			this->ApplyRepeatedFills();
			// the check and ROOT's writing use the bin arrays directly
			this->Queue->Flush();
			this->CheckFloatSaturation();
			boost::sort::spreadsort::string_sort(this->PlotIDs.begin(), this->PlotIDs.end());
			// std::sort(this->PlotIDs.begin(),this->PlotIDs.end());
			size_t made = 0;
			size_t madebytes = 0;
			size_t usedbytes = 0;
			std::vector<std::string_view> empty;
			for (auto& name : this->PlotIDs) {
				auto it = this->Plots_2D.find(name);
				if (it == this->Plots_2D.end()) {
					Write(name);
					continue;
				}
				// one at a time, so that only one plot needs the memory of the type it is written as
				auto& plot = it->second;
				if (plot.Peek() != nullptr) {
					++made;
					madebytes += plot.BinBytes();
				}
				BinUse use;
				auto his = plot.TakeForWriting(use);
				usedbytes += use.usedbytes;
				if (his->GetEntries() == 0.0) {
					empty.push_back(name);
				}
				if (use.rounded > 0) {
					this->console->warn("{} has {} bin(s) above 2^24 that a {} only holds rounded, register it as TH2D to keep exact counts", name, use.rounded, plot.ClassName());
				}
				his->Write(0, 2, 0);
			}
			this->console->info("{} of {} 2D plots were allocated ({:.1f} GB, {:.1f} GB of it really used), {} were never filled and are written empty (names in the debug log)", made, this->Plots_2D.size(), madebytes / (1024.0 * 1024.0 * 1024.0), usedbytes / (1024.0 * 1024.0 * 1024.0), empty.size());
			for (const auto& name : empty) {
				this->console->debug("Never filled, written empty : {}", name);
			}
		}

		/// Logs how much memory the bins of every registered 1D and 2D plot take once they all exist (TH2Poly not
		/// counted, those are small), compared with the memory of the machine. Call it once all processors have
		/// declared their plots. The debug log lists all of them, largest first, so their owners know what to rebin.
		void ReportPlotMemory() {
			constexpr double GB = 1024.0 * 1024.0 * 1024.0;
			constexpr double MB = 1024.0 * 1024.0;

			struct PlotSize {
				size_t bytes;
				std::string_view name;
				const char* classname;
				int nbinsx;
				int nbinsy; // 0 for a 1D plot
			};
			std::vector<PlotSize> sizes;
			size_t total = 0;
			for (const auto& name : this->PlotIDs) {
				if (auto it = this->Plots_1D.find(name); it != this->Plots_1D.end()) {
					const TH1* his = it->second;
					sizes.push_back({PlotBinBytes(his), name, his->ClassName(), his->GetNbinsX(), 0});
				} else if (auto it2 = this->Plots_2D.find(name); it2 != this->Plots_2D.end()) {
					const auto& plot = it2->second;
					sizes.push_back({plot.BinBytes(), name, plot.ClassName(), plot.GetNbinsX(), plot.GetNbinsY()});
				} else {
					continue;
				}
				total += sizes.back().bytes;
			}

			const long pages = sysconf(_SC_PHYS_PAGES);
			const long pagesize = sysconf(_SC_PAGESIZE);
			const double machine = (pages > 0 and pagesize > 0) ? static_cast<double>(pages) * static_cast<double>(pagesize) : 0.0;

			this->console->info("Plot memory once every registered plot is filled : {:.1f} GB in {} plots (TH2Poly not counted), machine memory {:.1f} GB", total / GB, sizes.size(), machine / GB);
			this->console->info("That is the plot bins only, the rest of the scan (event buffers, ROOT, ...) comes on top");
			if (machine > 0.0 and total > 0.75 * machine) {
				this->console->warn("The plots alone need {:.0f}% of the machine memory, the scan may swap and run slowly. The debug log lists every plot, largest first", 100.0 * total / machine);
			}

			// largest first, plots of the same size in name order so the list is the same every run
			std::sort(sizes.begin(), sizes.end(), [](const auto& a, const auto& b) {
				return (a.bytes != b.bytes) ? (a.bytes > b.bytes) : (a.name < b.name);
			});
			for (const auto& p : sizes) {
				if (p.nbinsy > 0) {
					this->console->debug("Plot memory {:8.1f} MB : {} ({}, {} x {} bins)", p.bytes / MB, p.name, p.classname, p.nbinsx, p.nbinsy);
				} else {
					this->console->debug("Plot memory {:8.1f} MB : {} ({}, {} bins)", p.bytes / MB, p.name, p.classname, p.nbinsx);
				}
			}
		}

		void WriteInfo() {
			std::ofstream output(this->outputprefix + ".list");
			output << "name \t title \t nbinsx \t xmin \t xmax \t nbinsy \t ymin \t ymax" << std::endl;
			TH1C titles;
			for (auto& name : PlotIDs) {
				output << name << '\t';
				if (Plot1DExist(name)) {
					output << this->Plots_1D[name]->GetTitle() << '\t'
					       << this->Plots_1D[name]->GetNbinsX() << '\t'
					       << this->Plots_1D[name]->GetXaxis()->GetXmin() << '\t'
					       << this->Plots_1D[name]->GetXaxis()->GetXmax() << std::endl;
				} else if (auto it = this->Plots_2D.find(name); it != this->Plots_2D.end()) {
					const auto& plot = it->second;
					// ROOT splits the axis titles off the title
					titles.SetTitle(plot.GetTitle().c_str());
					output << titles.GetTitle() << '\t'
					       << plot.GetNbinsX() << '\t'
					       << plot.GetXmin() << '\t'
					       << plot.GetXmax() << '\t'
					       << plot.GetNbinsY() << '\t'
					       << plot.GetYmin() << '\t'
					       << plot.GetYmax() << std::endl;
				} else {
					output << this->Plots_2DPoly[name]->GetTitle() << std::endl;
				}
			}
			output.close();
		}

		int GetChannelBins() const {
			return this->channel_bins;
		}

		int GetEnergyBins() const {
			return this->erg_bins;
		}

		int GetScalarBins() const {
			return this->scalar_bins;
		}

		int GetEventWidthBins() const {
			return this->width_bins;
		}

		int GetEventSizeBins() const {
			return this->event_bins;
		}

		int GetScalarRolloverBins() const {
			return this->roll_bins;
		}

	private:
		/// every error of this class ends here : logs the message and throws it. Kept out of the functions that call it,
		/// the fills are compiled into every processor and stay small that way
		[[noreturn, gnu::noinline, gnu::cold]] void PlotError(std::string_view before, std::string_view name = "", std::string_view after = "") const {
			std::string mess = std::string(before) + std::string(name) + std::string(after);
			this->console->error("{}", mess);
			throw mess;
		}

		// template<class T>
		// struct InternalHisInfo{
		//	std::string name;
		//	std::string title;
		//	T HisInfo;
		// };
		// struct InternalPolyHisInfo{
		//	std::string name;
		//	std::string title;
		//	std::vector<double> binxcoords;
		//	std::vector<double> binycoords;
		// };

		/// bytes of the bin contents (under/overflow included) and of the squared weights, if kept, of a plot
		static size_t PlotBinBytes(const TH1* his) {
			size_t perbin = sizeof(Double_t);
			if (dynamic_cast<const TArrayF*>(his) != nullptr) {
				perbin = sizeof(Float_t);
			} else if (dynamic_cast<const TArrayI*>(his) != nullptr) {
				perbin = sizeof(Int_t);
			} else if (dynamic_cast<const TArrayS*>(his) != nullptr) {
				perbin = sizeof(Short_t);
			} else if (dynamic_cast<const TArrayC*>(his) != nullptr) {
				perbin = sizeof(Char_t);
			}
			const size_t ncells = static_cast<size_t>(his->GetNcells());
			return ncells * perbin + static_cast<size_t>(his->GetSumw2N()) * sizeof(Double_t);
		}

		bool Plot1DExist(PlotName name) {
			return this->Plots_1D.find(name) != this->Plots_1D.end();
		}

		bool Plot2DExist(PlotName name) {
			return this->Plots_2D.find(name) != this->Plots_2D.end();
		}

		bool Plot2DPolyExist(PlotName name) {
			return this->Plots_2DPoly.find(name) != this->Plots_2DPoly.end();
		}

		void Write(std::string name) {
			if (Plot1DExist(name)) {
				// this->Plots_1D[name]->SetLineColor(GetCurrColor());
				this->Plots_1D[name]->Write(0, 2, 0);
			} else if (Plot2DPolyExist(name)) {
				this->Plots_2DPoly[name]->Write(0, 2, 0);
			} else {
				this->PlotError("Unable to write plot ", name, " as it doesn't exist");
			}
		}

		/// hash for the plot maps, the same FNV-1a as PlotName so a PlotName lookup uses its stored hash
		struct NameHash {
			using is_transparent = void;
			size_t operator()(std::string_view name) const noexcept { return PlotNameHash(name); }
			size_t operator()(const std::string& name) const noexcept { return PlotNameHash(name); }
			size_t operator()(const PlotName& name) const noexcept { return name.hash; }
		};
		struct NameEqual {
			using is_transparent = void;
			bool operator()(const std::string& a, const std::string& b) const noexcept { return a == b; }
			bool operator()(const PlotName& a, const std::string& b) const noexcept { return a.name == b; }
			bool operator()(const std::string& a, const PlotName& b) const noexcept { return a == b.name; }
			bool operator()(std::string_view a, const std::string& b) const noexcept { return a == b; }
			bool operator()(const std::string& a, std::string_view b) const noexcept { return a == b; }
		};
		template<class V>
		using NameMap = boost::unordered_node_map<std::string, V, NameHash, NameEqual>;

		std::vector<std::string> PlotIDs;
		NameMap<TH1*> Plots_1D;
		NameMap<LazyPlot2D> Plots_2D;
		NameMap<TH2Poly*> Plots_2DPoly;
		NameMap<RepeatedFills> Repeated;
		/// fills of the 2D plots that wait for their bin to be loaded, see QueuedBins.hpp
		std::shared_ptr<BinQueue> Queue = std::make_shared<BinQueue>();
		std::string LogName;
		std::string outputprefix;

		bool KeepListen;

		int channel_bins;
		int erg_bins;
		int scalar_bins;
		int width_bins;
		int event_bins;
		int roll_bins;
		unsigned long long FillCounter1D;
		unsigned long long FillCounter2D;
		size_t CheckThreads;
		// info needed for live histogramming
		std::shared_ptr<TCanvas> fCanvas;
		std::shared_ptr<TServerSocket> fServ;
		std::shared_ptr<TMonitor> fMon;
		std::shared_ptr<TList> fSockets;

		std::shared_ptr<spdlog::logger> console;

		std::map<std::string, EColor> ColorList;
		std::pair<int, int> WedgeRange;
		int WedgeDiff;
		std::pair<int, int> LineRange;
		int LineDiff;
		std::vector<std::string> WedgeNames;
		std::vector<std::string> LineNames;
		size_t currlineidx;
		int currlinemult;
		size_t currwedgeidx;
		int currwedgemult;
		size_t currcoloridx;
	};

} // namespace PLOTS

#endif
