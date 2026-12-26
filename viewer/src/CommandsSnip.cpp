#include <algorithm>
#include <cmath>
#include <sstream>
#include <stdexcept>

#include "PeakLocator.hpp"
#include "Session.hpp"

namespace Viewer {
	std::vector<double> SnipBackground(const std::vector<double>& y, int iter, bool decreasing, int smooth) {
		std::vector<double> in(y);
		if (smooth > 1) {
			// a moving average over smooth bins (shorter at the edges) before the clipping
			const int h = smooth / 2;
			const int n = static_cast<int>(y.size());
			std::vector<double> cs(y.size() + 1, 0.0);
			for (int ii = 0; ii < n; ++ii) {
				cs[ii + 1] = cs[ii] + y[ii];
			}
			for (int ii = 0; ii < n; ++ii) {
				const int a = std::max(0, ii - h), b = std::min(n - 1, ii + h);
				in[ii] = (cs[b + 1] - cs[a]) / static_cast<double>(b - a + 1);
			}
		}
		return PeakFinding::SNIPBackground(in, iter, decreasing);
	}

	void Session::SnipCommand(const CommandLine& cmd) {
		if (not cmd.args.empty() and cmd.Upper(0) == "DRAW") {
			if (not this->SnipPlot) {
				throw std::runtime_error("no SNIP yet, SNIP ID [ITER N] puts the background of a plot in B2 and the plot less it in B1");
			}
			if (this->Buf.Get(2) == nullptr) {
				throw std::runtime_error("B2 no longer holds the SNIP background");
			}
			this->SyncMemory();
			this->Display({*this->SnipPlot, Ref{'M', "B2", 1.0}}, false, false, false);
			return;
		}
		int iter = 0;
		bool decreasing = false;
		int smooth = 0;
		size_t k = 0;
		std::vector<std::string> pre;
		for (; k < cmd.args.size(); ++k) {
			const std::string up = cmd.Upper(k);
			if (up == "ITER" or up == "DEC" or up == "SMOOTH") {
				break;
			}
			pre.push_back(cmd.args[k]);
		}
		auto integer = [&](size_t ii, const std::string& usage) {
			double v = 0.0;
			if (ii >= cmd.args.size() or not this->Syms.Number(cmd.args[ii], v) or v < 1.0 or v != std::floor(v)) {
				throw std::runtime_error(usage);
			}
			return static_cast<int>(v);
		};
		for (; k < cmd.args.size(); ++k) {
			const std::string up = cmd.Upper(k);
			if (up == "ITER") {
				iter = integer(++k, "ITER N : the largest clipping window in bins, 1 or more");
			} else if (up == "DEC") {
				decreasing = true;
			} else if (up == "SMOOTH") {
				smooth = integer(++k, "SMOOTH M : the bins averaged before clipping, 1 or more");
			} else {
				throw std::runtime_error("SNIP [code] ID [LO,HI] [ITER N] [DEC] [SMOOTH M] : " + cmd.args[k] + " is not an option");
			}
		}
		// the report region : the last two numbers when there is an ID before them
		std::optional<std::pair<double, double>> region;
		double a = 0.0, b = 0.0;
		if (pre.size() >= 3 and this->Syms.Number(pre[pre.size() - 2], a) and this->Syms.Number(pre.back(), b)) {
			region = std::make_pair(std::min(a, b), std::max(a, b));
			pre.resize(pre.size() - 2);
		}
		if (pre.empty()) {
			throw std::runtime_error("SNIP [code] ID [LO,HI] [ITER N] [DEC] [SMOOTH M]");
		}
		CommandLine idpart;
		idpart.args = pre;
		const auto refs = this->ResolveIDs(idpart, 0, 'N', false);
		if (refs.size() != 1) {
			throw std::runtime_error("SNIP takes one 1D plot" + std::string(refs.empty() ? "" : ", that is " + std::to_string(refs.size())));
		}
		auto his = this->Input1D(refs.front());
		const int n = his->GetNbinsX();
		const double width = his->GetXaxis()->GetBinWidth(1);
		const double mid = 0.5 * (his->GetXaxis()->GetXmin() + his->GetXaxis()->GetXmax());
		const double fwhm = this->Fit.StdWidth(region ? 0.5 * (region->first + region->second) : mid);
		const bool fromfw = iter == 0;
		if (fromfw) {
			iter = std::max(1, static_cast<int>(std::lround(2.0 * fwhm / width)));
		}
		// SNIP alone sits low on noisy counts (6 to 30 % at 50 to 2000 counts per bin in the tests) : averaging over
		// about 3/4 of ITER first brings it to a few %, SMOOTH 1 is SNIP as FIND uses it
		const bool smoothdefault = smooth == 0;
		if (smoothdefault) {
			smooth = std::max(1, static_cast<int>(std::lround(0.75 * iter)) | 1);
		}
		if (3 * iter > n) {
			throw std::runtime_error("ITER " + std::to_string(iter) + " is too wide for " + std::to_string(n) + " bins (a third of them at most)");
		}
		std::vector<double> y(static_cast<size_t>(n));
		for (int bb = 1; bb <= n; ++bb) {
			y[static_cast<size_t>(bb - 1)] = his->GetBinContent(bb);
		}
		const auto bkg = SnipBackground(y, iter, decreasing, smooth);
		auto back = std::make_unique<TH1D>(*his);
		back->SetName("B2");
		back->SetTitle(("SNIP background of " + refs.front().name).c_str());
		auto net = std::make_unique<TH1D>(*his);
		net->SetName("B1");
		net->SetTitle((refs.front().name + " less its SNIP background").c_str());
		back->Sumw2(false);
		for (int bb = 1; bb <= n; ++bb) {
			const double bg = bkg[static_cast<size_t>(bb - 1)];
			back->SetBinContent(bb, bg);
			net->SetBinContent(bb, y[static_cast<size_t>(bb - 1)] - bg);
			// the error of the net is that of the counts, the background has none
			net->SetBinError(bb, std::sqrt(std::max(0.0, y[static_cast<size_t>(bb - 1)])));
		}
		back->SetBinContent(0, 0.0);
		back->SetBinContent(n + 1, 0.0);
		net->SetBinContent(0, 0.0);
		net->SetBinContent(n + 1, 0.0);
		this->Buf.Set(1, std::move(net));
		this->Buf.Set(2, std::move(back));
		this->SnipPlot = refs.front();
		// the counts : the whole plot or LO,HI
		int b1 = 1, b2 = n;
		if (region) {
			b1 = std::max(1, his->FindFixBin(region->first));
			b2 = std::min(n, his->FindFixBin(region->second));
		}
		double gross = 0.0, bg = 0.0;
		for (int bb = b1; bb <= b2; ++bb) {
			gross += y[static_cast<size_t>(bb - 1)];
			bg += bkg[static_cast<size_t>(bb - 1)];
		}
		std::ostringstream out;
		out << "SNIP " << refs.front().code << " " << refs.front().name << " : ITER " << iter << (fromfw ? " (2 FWHM from FW, " + FormatValue(fwhm, 4) + ")" : std::string()) << (decreasing ? ", DEC" : "") << (smooth > 1 ? ", SMOOTH " + std::to_string(smooth) + (smoothdefault ? " (3/4 ITER)" : "") : std::string(", no SMOOTH")) << " ; B2 the background, B1 the plot less it";
		out << "\n  " << (region ? FormatValue(his->GetXaxis()->GetBinLowEdge(b1), 7) + " to " + FormatValue(his->GetXaxis()->GetBinUpEdge(b2), 7) : std::string("the whole plot")) << " : gross " << FormatValue(gross, 9) << ", background " << FormatValue(bg, 9) << ", net " << FormatValue(gross - bg, 9) << " +- " << FormatValue(std::sqrt(std::max(gross, 0.0)), 4) << " (the background taken as exact)";
		// few counts per bin : the clipping keeps the low side of the noise, averaging over SMOOTH bins helps
		{
			std::vector<double> part(y.begin() + (b1 - 1), y.begin() + b2);
			std::nth_element(part.begin(), part.begin() + static_cast<long>(part.size() / 2), part.end());
			const double median = part.empty() ? 0.0 : part[part.size() / 2];
			if (median * std::max(smooth, 1) < 200.0) {
				out << "\nwarning : a median of " << FormatValue(median, 3) << " counts per bin with SMOOTH " << std::max(smooth, 1) << " : SNIP falls to the low side of the noise, the background may be 10 % or more low ; a larger SMOOTH (or CRUNCH) helps";
			}
		}
		if (iter * width < fwhm) {
			out << "\nwarning : ITER " << iter << " bins (" << FormatValue(iter * width, 4) << ") is narrower than the FWHM (" << FormatValue(fwhm, 4) << ") : the background climbs into the peaks, ITER about 2 FWHM in bins";
		}
		this->Out(out.str());
		this->ToLog(out.str());
		this->SyncMemory();
		this->Display({refs.front(), Ref{'M', "B2", 1.0}}, false, false, false);
	}
} // namespace Viewer
