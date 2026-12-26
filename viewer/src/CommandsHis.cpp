#include <algorithm>
#include <cmath>
#include <stdexcept>

#include "TError.h"
#include "TH2.h"
#include "TH2Poly.h"
#include "TProfile.h"

#include "Session.hpp"

namespace Viewer {
	namespace {
		/// the same bins on every axis (HADD and HDIV need them, as damm's same dimensions and ranges)
		bool SameAxis(const TAxis& a, const TAxis& b) {
			if (a.GetNbins() != b.GetNbins()) {
				return false;
			}
			const double tolerance = 1e-9 * std::max(1.0, std::abs(a.GetXmax() - a.GetXmin()));
			for (int ii = 1; ii <= a.GetNbins() + 1; ++ii) {
				if (std::abs(a.GetBinLowEdge(ii) - b.GetBinLowEdge(ii)) > tolerance) {
					return false;
				}
			}
			return true;
		}

		std::string Shape(const TH1& h) {
			std::string text = std::to_string(h.GetNbinsX());
			if (h.GetDimension() == 2) {
				text += " x " + std::to_string(h.GetNbinsY());
			}
			return text + " bins, x " + FormatValue(h.GetXaxis()->GetXmin(), 6) + " to " + FormatValue(h.GetXaxis()->GetXmax(), 6) +
				   (h.GetDimension() == 2 ? ", y " + FormatValue(h.GetYaxis()->GetXmin(), 6) + " to " + FormatValue(h.GetYaxis()->GetXmax(), 6) : std::string());
		}
	} // namespace

	bool Session::HisCommand(const CommandLine& cmd) {
		const std::string& v = cmd.verb;
		if (v != "HADD" and v != "HDIV") {
			return false;
		}
		// damm : HADD kf IDI,IDO <,FI><,FO>  IDO = FO IDO + FI IDI ; HDIV kf IDI,IDO <,FI>  IDO = FI IDI / IDO ;
		// IDI from the file kf (N without one), IDO in the OU file and written back to it
		const std::string usage = v == "HADD" ? "HADD [kf] IDI,IDO[,FI[,FO]] : IDO of the OU file becomes FO IDO + FI IDI (FI, FO 1 without them)" : "HDIV [kf] IDI,IDO[,FI] : IDO of the OU file becomes FI IDI / IDO (0 where IDO is 0)";
		if (not this->OutputFile) {
			throw std::runtime_error(v + " writes to the OU file, open one first (OU file.root)");
		}
		char kf = 'N';
		std::vector<std::string> args;
		for (size_t ii = 0; ii < cmd.args.size(); ++ii) {
			const std::string up = cmd.Upper(ii);
			if (ii == 0 and up.size() == 1 and std::string("MNOPQRS").find(up[0]) != std::string::npos) {
				kf = up[0];
			} else {
				args.push_back(cmd.args[ii]);
			}
		}
		const size_t most = v == "HADD" ? 4 : 3;
		if (args.size() < 2 or args.size() > most) {
			throw std::runtime_error(usage);
		}
		auto factor = [&](size_t ii) {
			double value = 1.0;
			if (ii < args.size() and not this->Syms.Number(args[ii], value)) {
				throw std::runtime_error(v + " : " + args[ii] + " is not a number ; " + usage);
			}
			return value;
		};
		const double fi = factor(2);
		const double fo = factor(3);
		// IDI : an ID, a name or a glob of one plot
		CommandLine one;
		one.args = {std::string(1, kf), args[0]};
		const auto refs = this->ResolveIDs(one, 0, kf, false);
		if (refs.size() != 1) {
			throw std::runtime_error(args[0] + " is not one plot of " + std::string(1, kf));
		}
		auto input = this->FetchRef(refs.front());
		if (not input) {
			throw std::runtime_error("cannot read " + refs.front().name + " from " + std::string(1, kf));
		}
		// IDO : a plot of the OU file (its ID or name), or for HADD a new name
		std::string name = args[1];
		std::unique_ptr<TH1> output;
		{
			CommandLine o;
			o.args = {"O", args[1]};
			try {
				const auto found = this->ResolveIDs(o, 0, 'O', false);
				if (found.size() == 1) {
					name = found.front().name;
					output = this->Fetch('O', name);
				}
			} catch (const std::exception&) {
				// not in the OU file
			}
		}
		if (not output) {
			if (v == "HDIV") {
				throw std::runtime_error("HDIV divides by IDO, " + args[1] + " is not in the OU file " + this->OutputPath);
			}
			if (std::all_of(name.begin(), name.end(), [](unsigned char c) { return std::isdigit(c); })) {
				throw std::runtime_error(name + " is no ID of the OU file, give a name for a new plot");
			}
		}
		auto plain = [&](const TH1& h, const std::string& what) {
			if (h.InheritsFrom(TH2Poly::Class()) or h.InheritsFrom(TProfile::Class()) or h.GetDimension() > 2) {
				throw std::runtime_error(v + " adds and divides plain 1D and 2D plots, " + what + " is a " + h.ClassName());
			}
		};
		plain(*input, refs.front().name);
		if (output) {
			plain(*output, name);
			const bool same = input->GetDimension() == output->GetDimension() and SameAxis(*input->GetXaxis(), *output->GetXaxis()) and
							  (input->GetDimension() == 1 or SameAxis(*input->GetYaxis(), *output->GetYaxis()));
			if (not same) {
				throw std::runtime_error(v + " needs the same bins : " + refs.front().name + " has " + Shape(*input) + ", " + name + " has " + Shape(*output));
			}
		}
		// ROOT's notes on the weights structure are left out, they say nothing to the user
		const Int_t level = gErrorIgnoreLevel;
		gErrorIgnoreLevel = std::max(level, static_cast<Int_t>(kError));
		std::unique_ptr<TH1> result;
		if (v == "HADD") {
			if (output) {
				// TH1::Add(h1, h2, c1, c2) : c1 h1 + c2 h2
				result = DetachedClone(*output, name);
				result->Add(output.get(), input.get(), fo, fi);
			} else {
				result = DetachedClone(*input, name);
				result->Scale(fi);
			}
		} else {
			result = DetachedClone(*output, name);
			// c1 h1 / (c2 h2), ROOT gives 0 where h2 is 0
			result->Divide(input.get(), output.get(), fi, 1.0);
		}
		gErrorIgnoreLevel = level;
		this->WriteOutput(*result, name);
		const int nx = result->GetNbinsX() + 1, ny = result->GetNbinsY() + 1;
		const double total = result->GetDimension() == 2 ? static_cast<TH2*>(result.get())->Integral(0, nx, 0, ny) : result->Integral(0, nx);
		this->Out(v + " : " + name + " now holds " + FormatValue(total, 10) + " counts with the overflows" + (result->GetDimension() == 2 ? ", DD O " : ", D O ") + name + " shows it");
		return true;
	}
} // namespace Viewer
