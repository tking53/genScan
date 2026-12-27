#include "Session.hpp"

#include <chrono>
#include <cmath>
#include <ctime>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <sstream>
#include <stdexcept>

namespace Viewer {
	namespace {
		/// the columns of FCSV, one row per peak per fit ; a file is appended to only with this header
		const std::string& FcsvHeader() {
			static const std::string header = "time,code,plot,method,lo,hi,points,free,chi2,ndf,qfn,converged,peak,x,dx,e,de,fwhm,dfwhm,fwhm_e,dfwhm_e,aslo,ashi,height,area,darea,flags,bkg_model,bkg_at_x,snip_scale,dsnip_scale,step_pc,dstep_pc";
			return header;
		}

		/// a number with up to 10 digits
		std::string Num(double v) {
			std::ostringstream t;
			t << std::setprecision(10) << v;
			return t.str();
		}

		/// a text field, quoted when it has a comma, a quote or a line break
		std::string Field(const std::string& s) {
			if (s.find_first_of(",\"\n\r") == std::string::npos) {
				return s;
			}
			std::string q = "\"";
			for (char c : s) {
				q += c;
				if (c == '"') {
					q += '"';
				}
			}
			return q + "\"";
		}

		std::string MethodName(FitMethod m) {
			switch (m) {
				case FitMethod::GFIT:
					return "GFIT";
				case FitMethod::RFIT:
					return "RFIT";
				case FitMethod::LFIT:
					return "LFIT";
				default:
					return "FIT";
			}
		}

		/// the first line of a file, empty when there is none
		std::string FirstLine(const std::string& path) {
			std::ifstream in(path);
			std::string line;
			std::getline(in, line);
			if (not line.empty() and line.back() == '\r') {
				line.pop_back();
			}
			return line;
		}

		/// a file to append to : new or empty (the header written), or one with the header of FCSV
		void FcsvOpen(const std::string& path) {
			std::error_code ec;
			if (std::filesystem::exists(path, ec) and std::filesystem::file_size(path, ec) > 0) {
				if (FirstLine(path) != FcsvHeader()) {
					throw std::runtime_error(path + " is not a file of FCSV (its first line is not the header of these columns) : give another name");
				}
				return;
			}
			std::ofstream o(path, std::ios::app);
			if (not o) {
				throw std::runtime_error("cannot write " + path);
			}
			o << FcsvHeader() << "\n";
		}
	}

	void Session::FcsvRecord(const FitResult& r, char code, const std::string& plot, FitMethod method) {
		const FitSetup& f = this->Fit;
		const DisplaySettings& s = this->Settings;
		const bool ecal = f.hasecal;
		const bool cal = ecal or s.cal[0] != 0.0 or s.cal[1] != 1.0 or s.cal[2] != 0.0;
		auto energy = [&](double x) { return ecal ? f.eco + f.eca * x + f.ecb * x * x : this->Energy(x); };
		auto slope = [&](double x) { return std::fabs(ecal ? f.eca + 2.0 * f.ecb * x : s.cal[1] + 2.0 * s.cal[2] * x); };
		const std::time_t now = std::time(nullptr);
		char stamp[32];
		std::strftime(stamp, sizeof(stamp), "%Y-%m-%d %H:%M:%S", std::localtime(&now));
		std::string model;
		if (r.snip) {
			model = "SNIP";
			if (not r.fixedbkg and not r.bkg.empty()) {
				model += " + NBC " + std::to_string(r.bkg.size());
			}
		} else if (r.fixedbkg) {
			model = "POINTS";
		} else {
			model = "NBC " + std::to_string(r.bkg.size());
		}
		std::ostringstream common;
		common << stamp << "," << code << "," << Field(plot) << "," << MethodName(method) << "," << Num(r.lo) << "," << Num(r.hi) << "," << r.npoints << "," << r.nfree << "," << Num(r.chi2) << "," << r.npoints - r.nfree << "," << Num(r.qfn) << "," << (r.converged ? 1 : 0);
		this->FcsvLast.clear();
		for (size_t k = 0; k < r.peaks.size(); ++k) {
			const auto& p = r.peaks[k];
			std::string flags;
			auto flag = [&](bool on, const char* name) {
				if (on) {
					flags += (flags.empty() ? "" : "|") + std::string(name);
				}
			};
			flag(p.atx, "at_dxmax");
			flag(p.atw, "at_wlim");
			flag(p.atasym, "at_alim");
			// fixed : by the peak (X, W in the cursor) unless VX / VW UIND or ULOC, by VX / VW FIX, or all in LFIT
			const bool ownx = p.lib < f.peaks.size() and f.peaks[p.lib].fixx;
			const bool ownw = p.lib < f.peaks.size() and f.peaks[p.lib].fixw;
			auto fixed = [&](Vary v, bool own) { return method == FitMethod::LFIT or v == Vary::FIX or (own and (v == Vary::CIND or v == Vary::CLOC)); };
			flag(fixed(f.vx, ownx), "fixed_x");
			flag(fixed(f.vw, ownw), "fixed_w");
			std::ostringstream row;
			row << common.str() << "," << k + 1 << "," << Num(p.x) << "," << Num(p.dx) << ",";
			if (cal) {
				row << Num(energy(p.x)) << "," << Num(p.dx * slope(p.x));
			} else {
				row << ",";
			}
			row << "," << Num(p.w) << "," << Num(p.dw) << ",";
			if (cal) {
				row << Num(p.w * slope(p.x)) << "," << Num(p.dw * slope(p.x));
			} else {
				row << ",";
			}
			row << "," << Num(p.aslo) << "," << Num(p.ashi) << "," << Num(p.height) << "," << Num(p.area) << "," << Num(p.darea) << "," << Field(flags) << "," << Field(model) << "," << Num(r.Background(p.x)) << ",";
			if (r.snip and r.snipfree) {
				row << Num(r.snipscale) << "," << Num(r.dsnipscale);
			} else {
				row << ",";
			}
			row << ",";
			double pc = 0.0, dpc = 0.0;
			if (r.woodon and r.Step(k, pc, dpc)) {
				row << Num(pc) << "," << Num(dpc);
			} else {
				row << ",";
			}
			this->FcsvLast.push_back(row.str());
		}
		if (this->FcsvOn) {
			this->FcsvWrite(this->FcsvPath);
		}
	}

	void Session::FcsvWrite(const std::string& path) {
		FcsvOpen(path);
		std::ofstream o(path, std::ios::app);
		if (not o) {
			throw std::runtime_error("cannot write " + path);
		}
		for (const auto& l : this->FcsvLast) {
			o << l << "\n";
		}
		if (not o) {
			throw std::runtime_error("writing " + path + " failed");
		}
		if (path == this->FcsvPath) {
			this->FcsvRows += static_cast<int>(this->FcsvLast.size());
		}
	}

	void Session::FcsvCommand(const CommandLine& cmd) {
		const std::string what = cmd.args.empty() ? std::string() : cmd.Upper(0);
		if (what.empty()) {
			if (this->FcsvOn) {
				this->Out("FCSV ON : every fit appends to " + this->FcsvPath + " (" + std::to_string(this->FcsvRows) + " rows so far), FCSV OFF stops it");
			} else {
				this->Out(std::string("FCSV is off") + (this->FcsvPath.empty() ? "" : " (the last file was " + this->FcsvPath + ")") + " : FCSV ON file.csv, FCSV ADD [file.csv]");
			}
			return;
		}
		if (what == "ON") {
			if (cmd.args.size() < 2) {
				throw std::runtime_error("FCSV ON needs a file : FCSV ON file.csv");
			}
			const std::string path = cmd.args[1];
			FcsvOpen(path);
			if (path != this->FcsvPath) {
				this->FcsvRows = 0;
			}
			this->FcsvPath = path;
			this->FcsvOn = true;
			this->Out("FCSV ON : every fit (FIT, GFIT, RFIT, LFIT) appends a row per peak to " + path);
		} else if (what == "OFF") {
			if (this->FcsvOn) {
				this->Out("FCSV OFF : " + std::to_string(this->FcsvRows) + " rows in " + this->FcsvPath);
			}
			this->FcsvOn = false;
		} else if (what == "ADD") {
			if (this->FcsvLast.empty()) {
				throw std::runtime_error("there is no fit yet to add");
			}
			std::string path = cmd.args.size() >= 2 ? cmd.args[1] : this->FcsvPath;
			if (path.empty()) {
				throw std::runtime_error("FCSV ADD needs a file (FCSV ADD file.csv) when none is open");
			}
			this->FcsvWrite(path);
			this->Out("FCSV ADD : " + std::to_string(this->FcsvLast.size()) + " rows to " + path);
		} else {
			throw std::runtime_error("FCSV ON file.csv, FCSV OFF, FCSV ADD [file.csv] or FCSV");
		}
	}
}
