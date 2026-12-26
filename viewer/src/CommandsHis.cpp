#include <algorithm>
#include <cmath>
#include <stdexcept>

#include "TError.h"
#include "TH2.h"
#include "TH2Poly.h"
#include "TH1D.h"
#include "TH2D.h"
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
		/// the counts of a plot in doubles (TH1D, TH2D) with its bins, titles and overflows, so factors, gain shifts and
		/// divisions keep their fractions (a TH2I would cut them)
		std::unique_ptr<TH1> ToDouble(const TH1& h, const std::string& name) {
			auto edges = [](const TAxis& a) {
				std::vector<double> e;
				for (int ii = 1; ii <= a.GetNbins() + 1; ++ii) {
					e.push_back(a.GetBinLowEdge(ii));
				}
				return e;
			};
			const auto ex = edges(*h.GetXaxis());
			std::unique_ptr<TH1> out;
			if (h.GetDimension() == 2) {
				const auto ey = edges(*h.GetYaxis());
				out = std::make_unique<TH2D>(name.c_str(), h.GetTitle(), h.GetNbinsX(), ex.data(), h.GetNbinsY(), ey.data());
			} else {
				out = std::make_unique<TH1D>(name.c_str(), h.GetTitle(), h.GetNbinsX(), ex.data());
			}
			out->SetDirectory(nullptr);
			out->GetXaxis()->SetTitle(h.GetXaxis()->GetTitle());
			out->GetYaxis()->SetTitle(h.GetYaxis()->GetTitle());
			out->GetZaxis()->SetTitle(h.GetZaxis()->GetTitle());
			const bool errors = h.GetSumw2N() > 0;
			if (errors) {
				out->Sumw2();
			}
			const int ny = h.GetDimension() == 2 ? h.GetNbinsY() + 1 : 0;
			for (int jj = 0; jj <= ny; ++jj) {
				for (int ii = 0; ii <= h.GetNbinsX() + 1; ++ii) {
					const int from = h.GetDimension() == 2 ? h.GetBin(ii, jj) : ii;
					const int to = h.GetDimension() == 2 ? out->GetBin(ii, jj) : ii;
					out->SetBinContent(to, h.GetBinContent(from));
					if (errors) {
						out->SetBinError(to, h.GetBinError(from));
					}
				}
			}
			out->SetEntries(h.GetEntries());
			return out;
		}

		/// a gain shift on one axis, f = A + B i (GSX, GSY), none : f = i
		struct AxisShift {
			bool on = false;
			double a = 0.0, b = 1.0;
		};

		/// where input bin i of an axis goes on the output axis : (output bin, part of the counts), damm's uniform
		/// spreading of the counts over the bin ; the parts past the ends of the output axis are lost
		std::vector<std::vector<std::pair<int, double>>> Spread(const TAxis& in, const TAxis& out, const AxisShift& s) {
			std::vector<std::vector<std::pair<int, double>>> parts(static_cast<size_t>(in.GetNbins() + 1));
			for (int ii = 1; ii <= in.GetNbins(); ++ii) {
				const double lo = s.a + s.b * in.GetBinLowEdge(ii);
				const double hi = s.a + s.b * in.GetBinUpEdge(ii);
				const int first = std::max(1, out.FindFixBin(lo));
				const int last = std::min(out.GetNbins(), out.FindFixBin(hi));
				for (int oo = first; oo <= last; ++oo) {
					const double overlap = std::min(hi, out.GetBinUpEdge(oo)) - std::max(lo, out.GetBinLowEdge(oo));
					if (overlap > 0.0) {
						parts[static_cast<size_t>(ii)].push_back({oo, overlap / (hi - lo)});
					}
				}
			}
			return parts;
		}
	} // namespace

	bool Session::HisCommand(const CommandLine& cmd) {
		const std::string& v = cmd.verb;
		// GSX XI1,XI2 XF1,XF2 : the x gain shift of SHIF and SHAD (XF = A + B XI through the two pairs), GSY y, GSXOF GSYOF off
		if (v == "GSX" or v == "GSY") {
			auto& spec = v == "GSX" ? this->GainX : this->GainY;
			if (cmd.args.size() != 4) {
				throw std::runtime_error(v + " XI1,XI2 XF1,XF2 : two places of the plot (axis values) and where they go");
			}
			std::array<double, 4> p{};
			for (size_t ii = 0; ii < 4; ++ii) {
				if (not this->Syms.Number(cmd.args[ii], p[ii])) {
					throw std::runtime_error(v + " : " + cmd.args[ii] + " is not a number");
				}
			}
			if (p[1] == p[0] or (p[3] - p[2]) / (p[1] - p[0]) <= 0.0) {
				throw std::runtime_error(v + " : XI1 and XI2 differ, and the shift keeps their order (B > 0)");
			}
			spec = p;
			const double b = (p[3] - p[2]) / (p[1] - p[0]);
			this->Out(std::string(v == "GSX" ? "x" : "y") + " gain shift for SHIF and SHAD : F = " + FormatValue(p[2] - b * p[0], 8) + " + " + FormatValue(b, 8) + " I");
			return true;
		}
		if (v == "GSXOF" or v == "GSYOF") {
			(v == "GSXOF" ? this->GainX : this->GainY).reset();
			return true;
		}
		if (v == "HSTA") {
			CommandLine dfil;
			dfil.verb = "DFIL";
			this->FileCommand(dfil);
			if (this->OutputPath.empty()) {
				this->Out("no OU file : HCOP HADD HDIV SHIF SHAD need one");
			}
			for (const auto* spec : {&this->GainX, &this->GainY}) {
				const char* axis = spec == &this->GainX ? "x" : "y";
				if (*spec) {
					const auto& p = **spec;
					const double b = (p[3] - p[2]) / (p[1] - p[0]);
					this->Out(std::string(axis) + " gain shift : " + FormatValue(p[0], 8) + "," + FormatValue(p[1], 8) + " to " + FormatValue(p[2], 8) + "," + FormatValue(p[3], 8) + " (F = " + FormatValue(p[2] - b * p[0], 8) + " + " + FormatValue(b, 8) + " I)");
				} else {
					this->Out(std::string(axis) + " gain shift : off");
				}
			}
			return true;
		}
		if (v != "HADD" and v != "HDIV" and v != "HCOP" and v != "SHIF" and v != "SHAD") {
			return false;
		}
		// damm : HCOP kf IDI,IDO <,F>  IDO = F IDI ; HADD kf IDI,IDO <,FI><,FO>  IDO = FO IDO + FI IDI ;
		// HDIV kf IDI,IDO <,FI>  IDO = FI IDI / IDO ; SHIF kf IDI,IDO <,FI>  IDO = FI IDI gain shifted ;
		// SHAD kf IDI,IDO <,FI><,FO>  IDO = FO IDO + FI IDI gain shifted ; IDI from the file kf (N without one),
		// IDO in the OU file and written back to it
		static const std::map<std::string, std::string> usages = {
			{"HCOP", "HCOP [kf] IDI,IDO[,F] : IDO of the OU file becomes F IDI (a new plot, or one with the same bins)"},
			{"HADD", "HADD [kf] IDI,IDO[,FI[,FO]] : IDO of the OU file becomes FO IDO + FI IDI (FI, FO 1 without them)"},
			{"HDIV", "HDIV [kf] IDI,IDO[,FI] : IDO of the OU file becomes FI IDI / IDO (0 where IDO is 0)"},
			{"SHIF", "SHIF [kf] IDI,IDO[,FI] : IDO of the OU file becomes FI IDI with the GSX / GSY gain shift"},
			{"SHAD", "SHAD [kf] IDI,IDO[,FI[,FO]] : IDO of the OU file becomes FO IDO + FI IDI with the GSX / GSY gain shift"},
		};
		const std::string& usage = usages.at(v);
		const bool shift = v == "SHIF" or v == "SHAD";
		if (not this->OutputFile) {
			throw std::runtime_error(v + " writes to the OU file, open one first (OU file.root)");
		}
		char kf = 'N';
		std::vector<std::string> args;
		for (size_t ii = 0; ii < cmd.args.size(); ++ii) {
			const std::string up = cmd.Upper(ii);
			if (ii == 0 and up.size() == 1 and std::string("MNOPQRST").find(up[0]) != std::string::npos) {
				kf = up[0];
			} else {
				args.push_back(cmd.args[ii]);
			}
		}
		const size_t most = (v == "HADD" or v == "SHAD") ? 4 : 3;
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
		// IDO : a plot of the OU file (its ID or name), or but for HDIV a new name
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
				throw std::runtime_error(v + " works on plain 1D and 2D plots, " + what + " is a " + h.ClassName());
			}
		};
		plain(*input, refs.front().name);
		if (output) {
			plain(*output, name);
			if (input->GetDimension() != output->GetDimension()) {
				throw std::runtime_error(v + " : " + refs.front().name + " is " + std::to_string(input->GetDimension()) + "D, " + name + " " + std::to_string(output->GetDimension()) + "D");
			}
			// a gain shift puts the counts on the bins of IDO, whatever they are ; the others need the same bins
			const bool same = SameAxis(*input->GetXaxis(), *output->GetXaxis()) and (input->GetDimension() == 1 or SameAxis(*input->GetYaxis(), *output->GetYaxis()));
			if (not shift and not same) {
				throw std::runtime_error(v + " needs the same bins : " + refs.front().name + " has " + Shape(*input) + ", " + name + " has " + Shape(*output));
			}
		}
		// ROOT's notes on the weights structure are left out, they say nothing to the user
		const Int_t level = gErrorIgnoreLevel;
		gErrorIgnoreLevel = std::max(level, static_cast<Int_t>(kError));
		std::unique_ptr<TH1> result;
		std::string note;
		if (v == "HCOP" or (v == "HADD" and not output)) {
			result = ToDouble(*input, name);
			result->Scale(fi);
		} else if (v == "HADD") {
			// TH1::Add(h1, h2, c1, c2) : c1 h1 + c2 h2
			auto mine = ToDouble(*output, name);
			result = ToDouble(*output, name);
			result->Add(mine.get(), input.get(), fo, fi);
		} else if (v == "HDIV") {
			auto mine = ToDouble(*output, name);
			result = ToDouble(*output, name);
			// c1 h1 / (c2 h2), ROOT gives 0 where h2 is 0
			result->Divide(input.get(), mine.get(), fi, 1.0);
		} else {
			// SHIF SHAD : the counts of each bin of IDI spread over the bins of IDO (or of IDI for a new IDO)
			// they cover after the shift ; the overflows of IDI have no place and are left out
			AxisShift sx, sy;
			for (auto [spec, s] : {std::make_pair(&this->GainX, &sx), std::make_pair(&this->GainY, &sy)}) {
				if (*spec) {
					const auto& p = **spec;
					s->on = true;
					s->b = (p[3] - p[2]) / (p[1] - p[0]);
					s->a = p[2] - s->b * p[0];
				}
			}
			const bool twod = input->GetDimension() == 2;
			auto frame = ToDouble(output ? *output : *input, name);
			auto shifted = ToDouble(*frame, name);
			shifted->Reset("ICES");
			const auto px = Spread(*input->GetXaxis(), *shifted->GetXaxis(), sx);
			const auto py = twod ? Spread(*input->GetYaxis(), *shifted->GetYaxis(), sy) : std::vector<std::vector<std::pair<int, double>>>(2, {{0, 1.0}});
			double moved = 0.0, lost = 0.0, flows = 0.0;
			const int nx = input->GetNbinsX(), ny = twod ? input->GetNbinsY() : 1;
			for (int jj = twod ? 0 : 1; jj <= (twod ? ny + 1 : 1); ++jj) {
				for (int ii = 0; ii <= nx + 1; ++ii) {
					const double c = twod ? input->GetBinContent(ii, jj) : input->GetBinContent(ii);
					if (c == 0.0) {
						continue;
					}
					if (ii == 0 or ii == nx + 1 or (twod and (jj == 0 or jj == ny + 1))) {
						flows += c;
						continue;
					}
					double kept = 0.0;
					for (const auto& [ox, fx] : px[static_cast<size_t>(ii)]) {
						for (const auto& [oy, fy] : py[static_cast<size_t>(jj)]) {
							const double part = c * fx * fy;
							shifted->AddBinContent(twod ? shifted->GetBin(ox, oy) : ox, part);
							kept += part;
						}
					}
					moved += kept;
					lost += c - kept;
				}
			}
			shifted->SetEntries(input->GetEntries());
			shifted->Scale(fi);
			if (v == "SHAD" and output) {
				result = ToDouble(*frame, name);
				result->Add(frame.get(), shifted.get(), fo, 1.0);
			} else {
				result = std::move(shifted);
			}
			note = std::string(sx.on or sy.on ? "" : " (no GSX / GSY : the counts only moved onto the bins of IDO)") + ", " + FormatValue(moved, 10) + " counts shifted";
			if (lost != 0.0) {
				note += ", " + FormatValue(lost, 10) + " went past the ends of " + name + " and are lost";
			}
			if (flows != 0.0) {
				note += ", the " + FormatValue(flows, 10) + " in the overflows of " + refs.front().name + " are left out";
			}
			if (not twod and sy.on) {
				note += ", GSY is for 2D plots";
			}
		}
		gErrorIgnoreLevel = level;
		this->WriteOutput(*result, name);
		const int nx = result->GetNbinsX() + 1, ny = result->GetNbinsY() + 1;
		const double total = result->GetDimension() == 2 ? static_cast<TH2*>(result.get())->Integral(0, nx, 0, ny) : result->Integral(0, nx);
		this->Out(v + " : " + name + " now holds " + FormatValue(total, 10) + " counts with the overflows" + note + (result->GetDimension() == 2 ? ", DD O " : ", D O ") + name + " shows it");
		return true;
	}
} // namespace Viewer
