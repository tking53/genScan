#include <algorithm>
#include <cmath>
#include <iomanip>
#include <sstream>
#include <stdexcept>

#include "TH2.h"

#include "Session.hpp"

namespace Viewer {
	void Session::SyncMemory() {
		this->Memory->Clear();
		if (TH1D* b1 = this->Buf.Get(1); b1 != nullptr) {
			this->Memory->Put("B1", *b1);
		}
		if (TH1D* b2 = this->Buf.Get(2); b2 != nullptr) {
			this->Memory->Put("B2", *b2);
		}
	}

	std::unique_ptr<TH1D> Session::Input1D(const Ref& ref) {
		auto his = this->FetchRef(ref);
		if (his->GetDimension() != 1) {
			throw std::runtime_error(ref.name + " is 2D, use a gate (GX, GY) or a projection (PJ) to get a 1D spectrum");
		}
		auto out = ToTH1D(*his, "B1");
		if (this->Buf.Crunch > 1) {
			out = CrunchHist(*out, this->Buf.Crunch);
		}
		return out;
	}

	std::unique_ptr<TH1D> Session::Gate(const Ref& ref, bool onx, double lo, double hi) {
		auto his = this->FetchRef(ref);
		auto* h2 = dynamic_cast<TH2*>(his.get());
		if (h2 == nullptr) {
			throw std::runtime_error(ref.name + " is not 2D");
		}
		if (hi < lo) {
			std::swap(lo, hi);
		}
		std::unique_ptr<TH1D> proj;
		if (onx) {
			// a gate on the x parameter gives the y spectrum
			const int b1 = std::max(1, h2->GetXaxis()->FindFixBin(lo)), b2 = std::min(h2->GetNbinsX(), h2->GetXaxis()->FindFixBin(hi));
			proj.reset(h2->ProjectionY("gate", b1, b2));
		} else {
			const int b1 = std::max(1, h2->GetYaxis()->FindFixBin(lo)), b2 = std::min(h2->GetNbinsY(), h2->GetYaxis()->FindFixBin(hi));
			proj.reset(h2->ProjectionX("gate", b1, b2));
		}
		proj->SetDirectory(nullptr);
		auto out = ToTH1D(*proj, "B1");
		out->SetTitle((ref.name + (onx ? " x gate " : " y gate ") + FormatValue(lo) + " to " + FormatValue(hi)).c_str());
		if (this->Buf.Crunch > 1) {
			out = CrunchHist(*out, this->Buf.Crunch);
		}
		return out;
	}

	std::unique_ptr<TH1D> Session::Project(const Ref& ref, int bid, double degr, double& total) {
		auto it = this->Bananas.find(bid);
		if (it == this->Bananas.end()) {
			if (not this->LoadBanana(bid)) {
				throw std::runtime_error("there is no banana " + std::to_string(bid) + " in memory or in the BAN file");
			}
			it = this->Bananas.find(bid);
		}
		auto his = this->FetchRef(ref);
		auto* h2 = dynamic_cast<TH2*>(his.get());
		if (h2 == nullptr) {
			throw std::runtime_error(ref.name + " is not 2D");
		}
		auto cut = it->second.MakeCut();
		const double angle = degr * M_PI / 180.0;
		const double c = std::cos(angle), s = std::sin(angle);
		const TAxis* ax = h2->GetXaxis();
		const TAxis* ay = h2->GetYaxis();
		// the projection axis : the x axis at 0 degrees, the y axis at 90, else the range of the banana along the axis
		int nbins = ax->GetNbins();
		double ulo = ax->GetXmin(), uhi = ax->GetXmax();
		if (std::fabs(s) > 1e-9 and std::fabs(c) > 1e-9) {
			ulo = 1e300;
			uhi = -1e300;
			for (const auto& p : it->second.points) {
				const double u = p.first * c + p.second * s;
				ulo = std::min(ulo, u);
				uhi = std::max(uhi, u);
			}
			const double width = std::fabs(ax->GetBinWidth(1) * c) + std::fabs(ay->GetBinWidth(1) * s);
			nbins = std::max(1, static_cast<int>(std::ceil((uhi - ulo) / width)));
			uhi = ulo + nbins * width;
		} else if (std::fabs(c) < 1e-9) {
			nbins = ay->GetNbins();
			ulo = ay->GetXmin() * (s > 0 ? 1 : -1);
			uhi = ay->GetXmax() * (s > 0 ? 1 : -1);
			if (ulo > uhi) {
				std::swap(ulo, uhi);
			}
		} else if (c < 0) {
			ulo = -ax->GetXmax();
			uhi = -ax->GetXmin();
		}
		auto out = std::make_unique<TH1D>("B1", (ref.name + " banana " + std::to_string(bid) + " at " + FormatValue(degr) + " deg").c_str(), nbins, ulo, uhi);
		out->SetDirectory(nullptr);
		total = 0.0;
		double xmin, ymin, xmax, ymax;
		cut->ComputeRange(xmin, ymin, xmax, ymax);
		const int bx1 = std::max(1, ax->FindFixBin(xmin)), bx2 = std::min(ax->GetNbins(), ax->FindFixBin(xmax));
		const int by1 = std::max(1, ay->FindFixBin(ymin)), by2 = std::min(ay->GetNbins(), ay->FindFixBin(ymax));
		for (int jj = by1; jj <= by2; ++jj) {
			const double y = ay->GetBinCenter(jj);
			for (int ii = bx1; ii <= bx2; ++ii) {
				const double v = h2->GetBinContent(ii, jj);
				if (v == 0.0) {
					continue;
				}
				const double x = ax->GetBinCenter(ii);
				if (cut->IsInside(x, y)) {
					out->Fill(x * c + y * s, v);
					total += v;
				}
			}
		}
		return out;
	}

	void Session::OutputBuffer(int which, const std::string& name) {
		TH1D* b = this->Buf.Get(which);
		if (b == nullptr) {
			throw std::runtime_error("buffer " + std::to_string(which) + " is empty");
		}
		std::string n = name;
		if (n.empty()) {
			n = "h" + std::to_string(this->NextID);
			this->NextID += this->IDStep;
		}
		this->WriteOutput(*b, n);
	}

	bool Session::BufferCommand(const CommandLine& cmd) {
		const std::string& v = cmd.verb;
		auto number = [&](size_t ii) {
			double value = 0.0;
			if (ii >= cmd.args.size() or not this->Syms.Number(cmd.args[ii], value)) {
				throw std::runtime_error(v + " needs a number as argument " + std::to_string(ii + 1));
			}
			return value;
		};
		auto buffer = [&](int which) {
			TH1D* b = this->Buf.Get(which);
			if (b == nullptr) {
				throw std::runtime_error("buffer " + std::to_string(which) + " is empty");
			}
			return b;
		};
		auto changed = [&]() { this->SyncMemory(); };
		if (v == "NUID") {
			this->NextID = static_cast<int>(number(0));
		} else if (v == "IDST") {
			this->IDStep = std::max(1, static_cast<int>(number(0)));
		} else if (v == "CRUN") {
			this->Buf.Crunch = std::max(1, static_cast<int>(number(0)));
		} else if (v == "GASP") {
			GainShift g;
			g.xi1 = number(0);
			g.xi2 = number(1);
			g.xf1 = number(2);
			g.xf2 = number(3);
			g.ncf = cmd.args.size() > 4 ? static_cast<int>(number(4)) : -1;
			g.set = true;
			this->Buf.Gasp = g;
		} else if (v == "SIDA" or v == "USDA") {
			this->Out("ROOT histograms keep their own type, " + v + " does nothing");
		} else if (v == "O1" or v == "O2") {
			this->OutputBuffer(v == "O1" ? 1 : 2, cmd.args.empty() ? std::string() : cmd.args[0]);
		} else if (v == "M1" or v == "M2") {
			buffer(v[1] - '0')->Scale(number(0));
			changed();
		} else if (v == "C1" or v == "C2") {
			const int which = v[1] - '0';
			this->Buf.Set(which, CrunchHist(*buffer(which), static_cast<int>(number(0))));
			changed();
		} else if (v == "S1" or v == "S2") {
			const int which = v[1] - '0';
			GainShift g = this->Buf.Gasp;
			if (cmd.args.size() >= 4) {
				g.xi1 = number(0);
				g.xi2 = number(1);
				g.xf1 = number(2);
				g.xf2 = number(3);
				g.ncf = cmd.args.size() > 4 ? static_cast<int>(number(4)) : -1;
				g.set = true;
			}
			if (not g.set) {
				throw std::runtime_error("set the gain shift first, GASP XI1,XI2,XF1,XF2,NCF");
			}
			this->Buf.Set(which, ShiftGain(*buffer(which), g));
			changed();
		} else if (v == "Z1" or v == "Z2") {
			this->Buf.Zero(v[1] - '0');
			changed();
		} else if (v == "A12" or v == "A21") {
			const double fac = cmd.args.empty() ? 1.0 : number(0);
			const int from = v[1] - '0', to = v[2] - '0';
			std::unique_ptr<TH1D> target;
			if (TH1D* t = this->Buf.Get(to); t != nullptr) {
				target.reset(static_cast<TH1D*>(t->Clone()));
				target->SetDirectory(nullptr);
			}
			AddScaled(target, *buffer(from), fac);
			this->Buf.Set(to, std::move(target));
			changed();
		} else if (v == "SWAP") {
			this->Buf.Swap();
			changed();
		} else if (v == "M2D1") {
			CombineInto(*buffer(2), *buffer(1), Combine::DIVIDE, cmd.args.empty() ? 1.0 : number(0));
			changed();
		} else if (v == "MX12" or v == "MN12") {
			CombineInto(*buffer(2), *buffer(1), v[1] == 'X' ? Combine::MAX : Combine::MIN, 1.0);
			changed();
		} else if (v == "MX21" or v == "MN21") {
			CombineInto(*buffer(1), *buffer(2), v[1] == 'X' ? Combine::MAX : Combine::MIN, 1.0);
			changed();
		} else if (v == "PR1" or v == "PR2") {
			TH1D* b = buffer(v[2] - '0');
			std::ostringstream out;
			out << b->GetTitle() << ", " << b->GetNbinsX() << " channels\n";
			for (int ii = 0; ii < b->GetNbinsX(); ii += 8) {
				out << std::setw(7) << ii << " :";
				for (int jj = ii; jj < std::min(ii + 8, b->GetNbinsX()); ++jj) {
					out << " " << std::setw(10) << FormatValue(b->GetBinContent(jj + 1), 8);
				}
				out << "\n";
			}
			this->Out(out.str());
		} else if (v == "D1" or v == "D2") {
			const int which = v[1] - '0';
			buffer(which);
			Ref r{'M', which == 1 ? "B1" : "B2", 1.0};
			auto saved = this->Settings.dl;
			if (cmd.args.size() >= 2) {
				// channels LO to HI of the buffer
				TH1D* b = buffer(which);
				const double width = b->GetXaxis()->GetBinWidth(1), origin = b->GetXaxis()->GetXmin();
				this->Settings.dl = std::make_pair(origin + number(0) * width, origin + (number(1) + 1) * width);
			}
			this->SyncMemory();
			this->Display({r}, false, false, false);
			this->Settings.dl = saved;
		} else if (v == "SUM1" or v == "SUM2") {
			TH1D* b = buffer(v[3] - '0');
			const int lo = static_cast<int>(number(0)), hi = static_cast<int>(number(1));
			const int b1 = std::max(1, lo + 1), b2 = std::min(b->GetNbinsX(), hi + 1);
			this->Out("sum of channels " + std::to_string(lo) + " to " + std::to_string(hi) + " of B" + v.substr(3) + " = " + FormatValue(b2 >= b1 ? b->Integral(b1, b2) : 0.0, 12) + " | " + FlowText(*b));
		} else if (v == "COMP") {
			TH1D* b1 = buffer(1);
			TH1D* b2 = buffer(2);
			const int n = std::min({static_cast<int>(number(0)), b1->GetNbinsX(), b2->GetNbinsX()});
			int mismatch = 0;
			double c1 = 0.0, c2 = 0.0;
			for (int ii = 1; ii <= n; ++ii) {
				c1 += b1->GetBinContent(ii);
				c2 += b2->GetBinContent(ii);
				if (b1->GetBinContent(ii) != b2->GetBinContent(ii)) {
					++mismatch;
				}
			}
			this->Out("first " + std::to_string(n) + " channels : B1 has " + FormatValue(c1, 12) + " counts, B2 has " + FormatValue(c2, 12) + ", " + std::to_string(mismatch) + " channels differ");
		} else if (v == "GEN") {
			const double ko = number(1), kx = number(2);
			const int n = static_cast<int>(number(3));
			if (n < 1) {
				throw std::runtime_error("GEN needs at least 1 channel");
			}
			auto h = std::make_unique<TH1D>("B1", ("GEN " + cmd.args[0]).c_str(), n, 0.0, static_cast<double>(n));
			for (int ii = 0; ii < n; ++ii) {
				h->SetBinContent(ii + 1, ko + kx * (ii + 1));
			}
			this->Buf.Set(1, std::move(h));
			changed();
		} else if (v == "SET1" or v == "SET2" or v == "ADD1" or v == "ADD2") {
			TH1D* b = buffer(v[3] - '0');
			const bool add = v[0] == 'A';
			int lo = 0, hi = 0;
			double ya = 0.0, yb = 0.0;
			if (cmd.args.size() == 2) {
				lo = hi = static_cast<int>(number(0));
				ya = yb = number(1);
			} else if (cmd.args.size() == 3) {
				lo = static_cast<int>(number(0));
				hi = static_cast<int>(number(1));
				ya = yb = number(2);
			} else if (cmd.args.size() >= 4) {
				lo = static_cast<int>(number(0));
				hi = static_cast<int>(number(1));
				ya = number(2);
				yb = number(3);
			} else {
				throw std::runtime_error(v + " needs ICN,YV or LO,HI,YV or LO,HI,YA,YB");
			}
			for (int ch = lo; ch <= hi and ch < b->GetNbinsX(); ++ch) {
				if (ch < 0) {
					continue;
				}
				const double y = (hi > lo) ? ya + (yb - ya) * (ch - lo) / static_cast<double>(hi - lo) : ya;
				b->SetBinContent(ch + 1, add ? b->GetBinContent(ch + 1) + y : y);
			}
			changed();
		} else if (v == "MSK1" or v == "MSK2") {
			TH1D* b = buffer(v[3] - '0');
			const int lo = static_cast<int>(number(0)), hi = static_cast<int>(number(1));
			if (cmd.args.size() < 3) {
				throw std::runtime_error(v + " needs LO,HI,MSK (MSK in hexadecimal)");
			}
			const long long mask = std::stoll(cmd.args[2], nullptr, 16);
			for (int ch = std::max(lo, 0); ch <= hi and ch < b->GetNbinsX(); ++ch) {
				b->SetBinContent(ch + 1, static_cast<double>(static_cast<long long>(b->GetBinContent(ch + 1)) & mask));
			}
			changed();
		} else if (v == "PBY" or v == "PBX") {
			// PBY [KF] ID,BIN[,BIN ...] or PBY [KF] ID BIN TO BIN [INC] : the x spectrum of each y bin on its own,
			// into P as <name>_y<bin> (and the OU file when one is open), then drawn ; PBX the y spectrum of each x bin
			const bool onx = v == "PBX";
			const std::string axis = onx ? "x" : "y";
			std::vector<std::string> args = cmd.args;
			CommandLine which;
			which.verb = v;
			size_t at = 0;
			if (not args.empty() and args[0].size() == 1 and std::string("MNOPQRST").find(static_cast<char>(std::toupper(static_cast<unsigned char>(args[0][0])))) != std::string::npos) {
				which.args.push_back(args[0]);
				at = 1;
			}
			if (at >= args.size()) {
				throw std::runtime_error(v + " needs a 2D plot and its " + axis + " bins : " + v + " Raw,7 or " + v + " Raw,7,12 or " + v + " Raw 7 TO 12");
			}
			which.args.push_back(args[at++]);
			std::vector<double> bins;
			for (; at < args.size(); ++at) {
				double value = 0.0;
				if (ToUpper(args[at]) == "TO") {
					double hi = 0.0;
					if (bins.empty() or at + 1 >= args.size() or not this->Syms.Number(args[at + 1], hi)) {
						throw std::runtime_error("BIN TO BIN needs numbers on both sides");
					}
					double inc = 1.0;
					if (at + 2 < args.size() and this->Syms.Number(args[at + 2], inc)) {
						at += 2;
					} else {
						at += 1;
					}
					inc = std::max(inc, 1e-9);
					for (double b = bins.back() + inc; b <= hi + 1e-9; b += inc) {
						bins.push_back(b);
					}
					continue;
				}
				if (not this->Syms.Number(args[at], value)) {
					throw std::runtime_error(v + " : " + args[at] + " is not a bin");
				}
				bins.push_back(value);
			}
			if (bins.empty()) {
				throw std::runtime_error(v + " needs the " + axis + " bins : " + v + " Raw,7 or " + v + " Raw,7,12 or " + v + " Raw 7 TO 12");
			}
			std::vector<Ref> shown;
			for (const auto& ref : this->ResolveIDs(which, 0, 'N', false)) {
				for (double b : bins) {
					// the bin that holds b, as GY B,B (PBY) or GX B,B (PBX)
					auto h = this->Gate(ref, onx, b, b);
					const std::string name = ref.name + "_" + axis + FormatValue(b);
					h->SetName(name.c_str());
					h->SetTitle((ref.name + " " + axis + " bin " + FormatValue(b)).c_str());
					this->Projections->Put(name, *h);
					if (this->OutputFile) {
						this->WriteOutput(*h, name);
					}
					this->Out(name + " : " + FormatValue(h->Integral(), 12) + " counts");
					shown.push_back({'P', name, 1.0});
				}
			}
			this->Out(std::to_string(shown.size()) + (shown.size() == 1 ? " projection is" : " projections are") + " in P (DIR P)" + (shown.size() > 1 and not this->Settings.stacked ? ", ST draws them one under the other" : ""));
			this->LastDS = {shown.front()};
			this->Display(shown, false, false, false);
		} else if (v == "PJAL") {
			if (this->BananaPrefix.empty()) {
				throw std::runtime_error("open a BAN file first, BAN prefix");
			}
			int done = 0;
			for (int id = 1; id <= 9999; ++id) {
				if (not this->LoadBanana(id)) {
					continue;
				}
				const Banana& b = this->Bananas[id];
				double total = 0.0;
				auto proj = this->Project({'N', b.hist, 1.0}, id, b.degr, total);
				std::string name = b.hist + "_B" + std::to_string(id) + "_P" + FormatValue(b.degr);
				this->Projections->Put(name, *proj);
				if (this->OutputFile) {
					this->WriteOutput(*proj, name);
				}
				this->Out("banana " + std::to_string(id) + " on " + b.hist + " : " + FormatValue(total, 12) + " counts, projection " + name);
				++done;
			}
			this->Out(std::to_string(done) + " bananas projected, they are in P");
		} else {
			// I, GX, GY and PJ with the S (shift), O (output) and A (add to B2) suffixes
			std::string base;
			for (const char* b : {"GX", "GY", "PJ", "I"}) {
				if (v.rfind(b, 0) == 0) {
					base = b;
					break;
				}
			}
			if (base.empty()) {
				return false;
			}
			const std::string suffix = v.substr(base.size());
			static const std::vector<std::string> allowed = {"", "S", "A", "SA", "O", "SO"};
			if (std::find(allowed.begin(), allowed.end(), suffix) == allowed.end()) {
				return false;
			}
			const bool shift = suffix.find('S') != std::string::npos;
			const bool output = suffix.find('O') != std::string::npos;
			const bool add = suffix.find('A') != std::string::npos;
			if (shift and not this->Buf.Gasp.set) {
				throw std::runtime_error("set the gain shift first, GASP XI1,XI2,XF1,XF2,NCF");
			}
			// the file code and the plain arguments
			char kf = 'N';
			std::vector<std::string> args;
			for (size_t ii = 0; ii < cmd.args.size(); ++ii) {
				const std::string up = ToUpper(cmd.args[ii]);
				if (ii == 0 and up.size() == 1 and std::string("MNOPQRST").find(up[0]) != std::string::npos) {
					kf = up[0];
				} else {
					args.push_back(cmd.args[ii]);
				}
			}
			auto num = [&](size_t ii) {
				double value = 0.0;
				if (ii >= args.size() or not this->Syms.Number(args[ii], value)) {
					throw std::runtime_error(v + " is missing a number");
				}
				return value;
			};
			auto refof = [&](const std::string& token) {
				CommandLine one;
				one.args = {std::string(1, kf), token};
				auto refs = this->ResolveIDs(one, 0, kf, false);
				if (refs.size() != 1) {
					throw std::runtime_error(token + " is not one plot");
				}
				return refs.front();
			};
			auto finish = [&](std::unique_ptr<TH1D> h, double fac) {
				if (shift) {
					h = ShiftGain(*h, this->Buf.Gasp);
				}
				this->Buf.Set(1, std::move(h));
				if (add) {
					std::unique_ptr<TH1D> target;
					if (TH1D* t = this->Buf.Get(2); t != nullptr) {
						target.reset(static_cast<TH1D*>(t->Clone()));
						target->SetDirectory(nullptr);
					}
					AddScaled(target, *this->Buf.Get(1), fac);
					this->Buf.Set(2, std::move(target));
				}
				if (output) {
					this->OutputBuffer(1, "");
				}
			};
			if (args.empty()) {
				throw std::runtime_error(v + " needs an ID");
			}
			std::vector<std::string> ids;
			size_t next = 1;
			const size_t want = (base == "I") ? 1 : (base == "PJ" ? 3 : 3);
			if (output and args.size() > want) {
				// the loop form, IDA,IDB
				const int a = static_cast<int>(num(0)), b = static_cast<int>(num(1));
				for (int id = a; id <= b; id += this->IDStep) {
					ids.push_back(std::to_string(id));
				}
				next = 2;
			} else {
				ids.push_back(args[0]);
			}
			if (base == "I") {
				const double fac = add ? (args.size() > next ? num(next) : 1.0) : 1.0;
				for (const auto& id : ids) {
					finish(this->Input1D(refof(id)), fac);
				}
			} else if (base == "GX" or base == "GY") {
				const double lo = num(next), hi = num(next + 1);
				const double fac = add ? (args.size() > next + 2 ? num(next + 2) : 1.0) : 1.0;
				for (const auto& id : ids) {
					finish(this->Gate(refof(id), base == "GX", lo, hi), fac);
				}
			} else {
				// PJ kf ID,BID,DEGR or PJO kf IDA,IDB,BIDA,BIDB,DEGR, the outer loop is on BID
				std::vector<int> bids;
				if (next == 2) {
					for (int b = static_cast<int>(num(2)); b <= static_cast<int>(num(3)); ++b) {
						bids.push_back(b);
					}
					next = 4;
				} else {
					bids.push_back(static_cast<int>(num(1)));
					next = 2;
				}
				const double degr = args.size() > next ? num(next) : 0.0;
				const double fac = add ? (args.size() > next + 1 ? num(next + 1) : 1.0) : 1.0;
				for (int bid : bids) {
					for (const auto& id : ids) {
						double total = 0.0;
						auto h = this->Project(refof(id), bid, degr, total);
						this->Out("banana " + std::to_string(bid) + " on " + id + " : " + FormatValue(total, 12) + " counts");
						finish(std::move(h), fac);
					}
				}
			}
			changed();
		}
		return true;
	}
} // namespace Viewer
