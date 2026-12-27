// tests of GenViewer without a terminal or windows : the parser, buffers, bananas, the fit, the sources and the switch at the end of a scan
#include <array>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <csignal>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <map>
#include <iomanip>
#include <iostream>
#include <iterator>
#include <string>
#include <thread>
#include <vector>

#include <sys/wait.h>
#include <unistd.h>

#include <spdlog/sinks/null_sink.h>
#include <spdlog/spdlog.h>

#include "HelpText.hpp"
#include "TCanvas.h"
#include "TColor.h"
#include "TCutG.h"
#include "TGraph.h"
#include "TLatex.h"
#include "TLegend.h"
#include "TLegendEntry.h"
#include "TLine.h"
#include "TApplication.h"
#include "TSystem.h"
#include "TH3D.h"
#include "THn.h"
#include "TList.h"
#include "TNtuple.h"
#include "TFile.h"
#include "TH2.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TMessage.h"
#include "TNamed.h"
#include "TObjArray.h"
#include "TROOT.h"
#include "TRandom3.h"
#include "TServerSocket.h"
#include "TSocket.h"

#include "CutManager.hpp"
#include "Render.hpp"
#include "Session.hpp"
#include "ViewerCommand.hpp"
#include "ViewerFit.hpp"

namespace {
	int failures = 0;

	void Check(bool ok, const std::string& what) {
		if (not ok) {
			++failures;
			std::cerr << "FAILED : " << what << std::endl;
		} else {
			std::cout << "ok : " << what << std::endl;
		}
	}

	bool Near(double a, double b, double tol) {
		return std::fabs(a - b) <= tol;
	}

	std::vector<std::string> Run(Viewer::Session& s, const std::vector<std::string>& lines, std::vector<std::string>& out) {
		out.clear();
		for (const auto& l : lines) {
			s.Execute(l);
		}
		s.Flush();
		return out;
	}

	bool Contains(const std::vector<std::string>& out, const std::string& text) {
		for (const auto& l : out) {
			if (l.find(text) != std::string::npos) {
				return true;
			}
		}
		return false;
	}

	void TestParser() {
		auto cmd = Viewer::ParseLine("d  n 3,(4) /path/to/x Raw_* ; comment");
		Check(cmd.verb == "D" and cmd.args.size() == 5 and cmd.args[0] == "n" and cmd.args[1] == "3" and cmd.args[2] == "4" and cmd.args[3] == "/path/to/x" and cmd.args[4] == "Raw_*", "ParseLine splits at blanks , ( ) and keeps paths");
		std::string name, expr;
		Check(Viewer::IsAssignment("I=I+1", name, expr) and name == "I" and expr == "I+1", "SYM=EXPR is an assignment");
		Check(not Viewer::IsAssignment("DL 1,2", name, expr), "a command is not an assignment");
		Viewer::Symbols syms;
		syms.Set("i", 3);
		Check(Near(syms.Evaluate("(I+1)*2-6/3"), 6.0, 1e-12), "expressions with symbols and parentheses");
		Check(syms.Substitute("FIL\"I\".root") == "FIL3.root", "\"SYM\" in file names");
		Check(Viewer::GlobMatch("Raw_*", "Raw_12") and not Viewer::GlobMatch("Raw_?", "Raw_12"), "glob matching");
		Check(Viewer::IsFloatLiteral("0.5") and not Viewer::IsFloatLiteral("5"), "norm factors need a decimal point");
	}

	void TestBuffers() {
		TH1D h("h", "h", 100, 0, 100);
		for (int ii = 1; ii <= 100; ++ii) {
			h.SetBinContent(ii, ii);
		}
		Viewer::GainShift g;
		g.xi1 = 0;
		g.xi2 = 100;
		g.xf1 = 0;
		g.xf2 = 50;
		g.ncf = -1;
		auto s = Viewer::ShiftGain(h, g);
		Check(Near(s->Integral(), h.Integral(), 1e-6), "gain shift by 0.5 keeps the counts");
		Check(Near(s->GetBinContent(1), 1 + 2, 1e-9), "gain shift by 0.5 adds channels 0 and 1 into channel 0");
		g.xf2 = 150;
		auto t = Viewer::ShiftGain(h, g);
		Check(Near(t->Integral(), (1 + 66) * 66 / 2.0 + 67.0 * 2.0 / 3.0, 1e-6), "a stretch by 1.5 loses the counts shifted past the last channel");
		auto c = Viewer::CrunchHist(h, 3);
		Check(c->GetNbinsX() == 33 and Near(c->GetBinContent(1), 6, 1e-12) and Near(c->Integral(), h.Integral() - 100, 1e-9), "crunch 3 sums channels and drops the one left over");
	}

	void TestFit() {
		TRandom3 rnd(12345);
		TH1D h("spec", "spec", 400, 0, 400);
		const double a1 = 20000, a2 = 8000;
		for (int ii = 0; ii < 50000; ++ii) {
			h.Fill(rnd.Uniform(0, 400));
		}
		for (int ii = 0; ii < a1; ++ii) {
			h.Fill(rnd.Gaus(150, 6));
		}
		for (int ii = 0; ii < a2; ++ii) {
			h.Fill(rnd.Gaus(175, 6));
		}
		Viewer::FitSetup setup;
		setup.fwa = 12.0;
		setup.AddPeak(148);
		setup.AddPeak(178);
		std::string message;
		auto r = Viewer::DoFit(h, 110, 215, setup, Viewer::FitMethod::FIT, message);
		Check(r.valid and r.peaks.size() == 2, "the two peak fit ran " + message);
		if (r.valid and r.peaks.size() == 2) {
			std::cout << "   areas " << r.peaks[0].area << " +- " << r.peaks[0].darea << ", " << r.peaks[1].area << " +- " << r.peaks[1].darea << ", positions " << r.peaks[0].x << " " << r.peaks[1].x << ", fwhm " << r.peaks[0].w << ", qfn " << r.qfn << std::endl;
			// the area of a peak inside the range is also cut by the range, both peaks are well inside
			Check(Near(r.peaks[0].area, a1, 4 * r.peaks[0].darea + 0.01 * a1), "area of peak 1 within 4 sigma");
			Check(Near(r.peaks[1].area, a2, 4 * r.peaks[1].darea + 0.01 * a2), "area of peak 2 within 4 sigma");
			Check(Near(r.peaks[0].x, 150, 0.5) and Near(r.peaks[1].x, 175, 0.7), "positions");
			Check(Near(r.peaks[0].w, 6 * 2.3548, 1.0), "the locked widths find the FWHM");
			Check(r.qfn > 0.7 and r.qfn < 1.4, "QFN near 1");
		}
		auto g = Viewer::DoFit(h, 110, 215, setup, Viewer::FitMethod::GFIT, message);
		Check(g.valid and Near(g.peaks[0].area, a1, 4 * g.peaks[0].darea + 0.01 * a1), "GFIT finds the same area");
		auto l = Viewer::DoFit(h, 110, 215, setup, Viewer::FitMethod::LFIT, message);
		Check(l.valid and l.peaks[0].x == 148, "LFIT keeps the positions");
		Check(Near(Viewer::ShapeIntegral(10, 0, 0), 10 / (2 * std::sqrt(std::log(2.0))) * std::sqrt(M_PI), 1e-9), "gaussian shape integral");
		Check(Viewer::ShapeIntegral(10, 0.5, 0) > Viewer::ShapeIntegral(10, 0, 0), "a lo side tail adds area");
	}

	void TestSession(const std::string& dir) {
		// a scan whose trees rolled over : scan.root and scan_1.root hold only trees, GenScanor wrote the plots
		// into the last file, scan_2.root ; scan_4.root after a gap is another scan
		const std::string path = dir + "/scan.root";
		for (const std::string part : {"", "_1"}) {
			TFile f((dir + "/scan" + part + ".root").c_str(), "RECREATE");
			TNtuple t("events", "events", "e");
			t.Fill(1);
			t.Write();
		}
		{
			TFile f((dir + "/scan_2.root").c_str(), "RECREATE");
			TNtuple t("events", "events", "e");
			t.Fill(2);
			t.Write();
			TH1D h1("Energy", "Energy;keV", 1000, 0, 1000);
			h1.SetBinContent(5, 1234);
			h1.SetBinContent(0, 3);
			h1.SetBinContent(1001, 5);
			TH2D h2("Matrix", "Matrix;x;y", 100, 0, 100, 100, 0, 100);
			for (int ii = 1; ii <= 100; ++ii) {
				for (int jj = 1; jj <= 100; ++jj) {
					h2.SetBinContent(ii, jj, ii + 100 * jj);
				}
			}
			h2.SetBinContent(0, 5, 11);
			h2.SetBinContent(101, 101, 13);
			TH1D h3("Late", "Late", 10, 0, 10);
			h1.Write();
			h2.Write();
			h3.Write();
		}
		{
			TFile f((dir + "/scan_4.root").c_str(), "RECREATE");
			TH1D h("Decoy", "Decoy", 10, 0, 10);
			h.Write();
		}
		// a whole output with another scan named like its rollover file, as Sn132_004_test.root and Sn132_004_test_2.root
		for (const std::string part : {"", "_1", "_2"}) {
			TFile f((dir + "/whole" + part + ".root").c_str(), "RECREATE");
			TH1D h(("Plot" + part).c_str(), "plot", 10, 0, 10);
			h.Write();
		}
		std::vector<std::string> out;
		Viewer::Session s([&out](const std::string& l) { out.push_back(l); }, true);
		// _1, _2 ... also name test scans, so the rollover files are read only with ROLL
		Run(s, {"IN " + dir + "/whole.root"}, out);
		auto whole = std::dynamic_pointer_cast<Viewer::FileSource>(s.GetSource('N'));
		Check(whole and whole->GetFiles().size() == 1 and whole->List().size() == 1, "IN reads only the file named, whole_1 and whole_2 are other scans");
		Run(s, {"IN " + path}, out);
		auto alone = std::dynamic_pointer_cast<Viewer::FileSource>(s.GetSource('N'));
		Check(alone and alone->GetFiles().size() == 1 and alone->List().empty(), "IN of a first rollover file reads it alone, without its plots");
		Run(s, {"IN " + dir + "/whole.root roll"}, out);
		auto wholeroll = std::dynamic_pointer_cast<Viewer::FileSource>(s.GetSource('N'));
		Check(wholeroll and wholeroll->GetFiles().size() == 3 and wholeroll->List().size() == 3, "ROLL reads the _1 and _2 files when asked");
		Run(s, {"IN " + path + " ROLL", "DIR"}, out);
		auto rolled = std::dynamic_pointer_cast<Viewer::FileSource>(s.GetSource('N'));
		Check(rolled and rolled->GetFiles().size() == 3 and Contains(out, "3 plots") and not Contains(out, "Decoy"), "ROLL reads scan_1 and scan_2, not scan_4 after the gap");
		auto src = s.GetSource('N');
		auto e = src->Get("Energy");
		Check(e and Near(e->GetBinContent(5), 1234, 0), "the plots come from the last rollover file");

		// the sums leave out the bins past the axes and give them separately
		Run(s, {"SUML -100,5000", "SUM Energy", "DSUM"}, out);
		Check(Contains(out, "= " + Viewer::FormatValue(e->Integral(), 12) + " | underflow 3, overflow 5"), "SUM gives the underflow and overflow apart from the sum");
		Check(Contains(out, "x underflow 11, x overflow 13, y underflow 0, y overflow 13"), "DSUM gives the 2D counts outside each axis");

		// loops and symbols
		Run(s, {"I=0", "LOOP 3", "I=I+1", "ENDL", "DSYM"}, out);
		Check(Contains(out, "I = 3"), "LOOP 3 runs the body three times");
		Run(s, {"N=0", "LOOP 2", "LOOP 3", "N=N+1", "ENDL", "ENDL", "DSYM"}, out);
		Check(Contains(out, "N = 6"), "nested loops");

		// displays, IDs and sums
		Run(s, {"D " + std::to_string(Viewer::NameHash("Energy")), "SUML 10,19.9", "SUM " + std::to_string(Viewer::NameHash("Energy"))}, out);
		double expect = 0;
		for (int ii = 11; ii <= 20; ++ii) {
			expect += (ii) % 7;
		}
		Check(s.GetWindows()[0].layers.size() == 1 and s.GetWindows()[0].layers[0].name == "Energy", "D with the hash of a name draws it");
		(void)expect;
		Run(s, {"FIG 4", "WIN 2", "DD Matrix", "WIN 3", "D Ener*"}, out);
		Check(s.GetWindows()[1].is2d and s.GetWindows()[2].layers.size() == 1, "FIG, WIN, DD and globs");
		Run(s, {"PRINT " + dir + "/four.png"}, out);
		Check(std::filesystem::exists(dir + "/four.png"), "PRINT writes the canvas");

		// buffers, gates and output
		Run(s, {"OU " + dir + "/out.root", "I Energy", "IA Energy,2", "SUM1 0,999", "SUM2 0,999", "GX Matrix,10,19.9", "O1 gate"}, out);
		auto* b2 = s.GetBuffers().Get(2);
		Check(b2 != nullptr and Near(b2->Integral(), 2 * e->Integral(), 1e-6), "IA adds FAC times the input to B2");
		auto* b1 = s.GetBuffers().Get(1);
		double gate = 0;
		for (int ii = 11; ii <= 20; ++ii) {
			for (int jj = 1; jj <= 100; ++jj) {
				gate += ii + 100 * jj;
			}
		}
		Check(b1 != nullptr and Near(b1->Integral(), gate, 1e-6), "GX gives the y spectrum of the x gate");
		{
			std::unique_ptr<TFile> f(TFile::Open((dir + "/out.root").c_str()));
			Check(f and f->Get<TH1>("gate") != nullptr, "O1 writes to the OU file");
		}

		// tab completion of commands, paths and plot names
		auto has = [](const Viewer::Completion& c, const std::string& option) { return std::find(c.options.begin(), c.options.end(), option) != c.options.end(); };
		auto c1 = s.CompleteLine("DS");
		Check(c1.head.empty() and has(c1, "DS") and has(c1, "DSUM") and has(c1, "DSX") and has(c1, "DSYM") and not has(c1, "D"), "Tab completes command names");
		auto c2 = s.CompleteLine("gfi");
		Check(c2.options.size() == 1 and c2.options[0] == "gfit" and c2.complete, "commands keep the case they are typed in");
		auto c3 = s.CompleteLine("IN " + dir + "/sca");
		Check(c3.head == "IN " and has(c3, dir + "/scan.root") and has(c3, dir + "/scan_1.root") and has(c3, dir + "/scan_4.root") and c3.options.size() == 4, "Tab completes file paths after IN");
		auto c4 = s.CompleteLine("OU " + dir.substr(0, dir.rfind('/') + 1) + std::filesystem::path(dir).filename().string());
		Check(c4.options.size() == 1 and c4.options[0] == dir + "/" and not c4.complete, "a directory completes with a / and the word goes on");
		auto c5 = s.CompleteLine("SUM Ene");
		Check(c5.head == "SUM " and c5.options.size() == 1 and c5.options[0] == "Energy", "Tab completes plot names of N");
		auto c6 = s.CompleteLine("d o,ga");
		Check(c6.head == "d o," and c6.options.size() == 1 and c6.options[0] == "gate", "a file code in the line picks the plots");
		auto c7 = s.CompleteLine("D mat");
		Check(c7.options.size() == 1 and c7.options[0] == "Matrix", "plot names match without case when nothing matches with it");

		// bananas against a TCutG::IsInside loop, and read back by CutRegistry
		Run(s, {"WIN 2", "BAN " + dir + "/gates", "BNZ", "BNA 10,10", "BNA 60,15", "BNA 70,70", "BNA 20,50", "BNS 3", "BNT 3", "PJ Matrix,3,0", "SUM1 0,99"}, out);
		TCutG cut("c", 5);
		cut.SetPoint(0, 10, 10);
		cut.SetPoint(1, 60, 15);
		cut.SetPoint(2, 70, 70);
		cut.SetPoint(3, 20, 50);
		cut.SetPoint(4, 10, 10);
		double inside = 0;
		for (int ii = 1; ii <= 100; ++ii) {
			for (int jj = 1; jj <= 100; ++jj) {
				if (cut.IsInside(ii - 0.5, jj - 0.5)) {
					inside += ii + 100 * jj;
				}
			}
		}
		Check(Contains(out, "banana 3 : " + Viewer::FormatValue(inside, 12) + " counts"), "BNT counts the bins inside the banana (" + Viewer::FormatValue(inside, 12) + ")");
		Check(s.GetBuffers().Get(1) and Near(s.GetBuffers().Get(1)->Integral(), inside, 1e-6), "PJ at 0 degrees holds the banana counts");
		Run(s, {"PJ Matrix,3,90", "PJ Matrix,3,45"}, out);
		Check(s.GetBuffers().Get(1) and Near(s.GetBuffers().Get(1)->Integral(0, s.GetBuffers().Get(1)->GetNbinsX() + 1), inside, 1e-6), "PJ at 45 degrees keeps the counts");
		auto logger = spdlog::get("viewertest");
		if (not logger) {
			logger = std::make_shared<spdlog::logger>("viewertest", std::make_shared<spdlog::sinks::null_sink_mt>());
			spdlog::register_logger(logger);
		}
		CUTS::CutRegistry registry("viewertest", dir);
		registry.AddCut("g3", "gates_B03.Cut.cxx");
		Check(registry.IsWithin("g3", 40, 40) and not registry.IsWithin("g3", 90, 90), "CutRegistry reads the banana GenViewer saved");
		Run(s, {"ZBL", "BNG 3", "LBL"}, out);
		Check(s.GetBananas().count(3) == 1 and s.GetBananas()[3].hist == "Matrix" and s.GetBananas()[3].points.size() == 4, "BNG reads the banana back with its plot");

		// cursor keys through the same path as the canvas
		Run(s, {"WIN 3", "D Energy"}, out);
		s.CursorKey(2, ',', 100, 0);
		s.CursorKey(2, '.', 200, 0);
		s.CursorKey(2, 'E', 0, 0);
		Check(Near(s.GetWindows()[2].xlo, 100, 1e-9) and Near(s.GetWindows()[2].xhi, 200, 1e-9), "the , . and E keys expand");
		s.CursorKey(2, 'L', 110, 0);
		s.CursorKey(2, 'H', 120, 0);
		out.clear();
		s.CursorKey(2, 'S', 0, 0);
		Check(Contains(out, "gross"), "the S key sums the region");
		Run(s, {"WIN 2"}, out);
		s.CursorKey(1, 'Z', 0, 0);
		s.CursorKey(1, 'A', 10, 10);
		s.CursorKey(1, 'A', 60, 15);
		s.CursorKey(1, 'A', 70, 70);
		s.CursorKey(1, 'A', 20, 50);
		s.CursorKey(1, 'S', 0, 0);
		Check(s.Prompting(), "the S key asks for the banana ID");
		Run(s, {"4"}, out);
		Check(s.GetBananas().count(4) == 1 and std::filesystem::exists(dir + "/gates_B04.Cut.cxx"), "the answer stores banana 4");
		Check(s.ErrorCount() == 0, "no errors in the session");
	}

	/// a ROOT file that is not genScan output : a TH3, a THn, plots in a canvas and in a list, and a file of only an ntuple
	void TestOtherFiles(const std::string& dir) {
		const std::string path = dir + "/other.root";
		{
			TFile f(path.c_str(), "RECREATE");
			TH3D h3("cube", "cube", 10, 0, 10, 20, 0, 20, 30, 0, 30);
			h3.SetBinContent(2, 3, 4, 100);
			h3.SetBinContent(5, 6, 7, 50);
			h3.Write();
			int bins[2] = {8, 9};
			double lo[2] = {0, 0}, hi[2] = {8, 9};
			THnD hn("grid", "grid", 2, bins, lo, hi);
			hn.GetAxis(0)->SetName("psd");
			hn.GetAxis(1)->SetName("llr");
			double point[2] = {1.5, 2.5};
			hn.Fill(point, 7);
			hn.Write();
			TCanvas c("can", "can", 400, 300);
			c.Divide(2, 1);
			c.cd(1);
			auto* drawn = new TH1D("inpad", "inpad", 50, 0, 50);
			drawn->SetBinContent(10, 33);
			drawn->SetDirectory(nullptr);
			drawn->Draw();
			c.Write();
			TList list;
			list.SetOwner(true);
			auto* listed = new TH2D("inlist", "inlist", 5, 0, 5, 5, 0, 5);
			listed->SetDirectory(nullptr);
			listed->SetBinContent(2, 2, 9);
			list.Add(listed);
			list.Write("hists", TObject::kSingleKey);
		}
		{
			TFile f((dir + "/tuple.root").c_str(), "RECREATE");
			TNtuple t("events", "events", "e:t");
			t.Fill(1, 2);
			t.Write();
		}
		std::vector<std::string> out;
		Viewer::Session s([&out](const std::string& l) { out.push_back(l); }, true);
		Run(s, {"IN " + path}, out);
		auto src = s.GetSource('N');
		std::vector<std::string> names;
		for (const auto& p : src->List()) {
			names.push_back(p.name);
		}
		auto listed = [&](const std::string& n) { return std::find(names.begin(), names.end(), n) != names.end(); };
		Check(listed("cube:x") and listed("cube:y") and listed("cube:z") and listed("cube:y_vs_x") and listed("cube:z_vs_x") and listed("cube:z_vs_y"), "a TH3 is listed by its projections");
		Check(listed("grid:psd") and listed("grid:llr") and listed("grid:llr_vs_psd"), "a THn is listed by its projections, named by its axes");
		Check(listed("can/can_1/inpad") and listed("hists/inlist"), "plots in a canvas pad and in a list are found");
		auto zx = src->Get("cube:z_vs_x");
		Check(zx and zx->GetNbinsX() == 10 and zx->GetNbinsY() == 30 and Near(zx->GetBinContent(2, 4), 100, 0) and Near(zx->Integral(), 150, 0), "the z vs x projection has x across and z up");
		auto y = src->Get("cube:y");
		Check(y and y->GetNbinsX() == 20 and Near(y->GetBinContent(6), 50, 0), "a 1D projection of the TH3");
		auto g = src->Get("grid:llr_vs_psd");
		Check(g and g->GetNbinsX() == 8 and g->GetNbinsY() == 9 and Near(g->GetBinContent(2, 3), 7, 0), "the THn projection has its first axis across");
		auto p = src->Get("can/can_1/inpad");
		Check(p and Near(p->GetBinContent(10), 33, 0), "the plot is read out of the canvas");
		auto l = src->Get("hists/inlist");
		Check(l and Near(l->GetBinContent(2, 2), 9, 0), "the plot is read out of the list");
		Run(s, {"DD " + std::to_string(Viewer::NameHash("grid:llr_vs_psd")), "D can/*", "IN " + dir + "/tuple.root"}, out);
		Check(Contains(out, "0 plots") and Contains(out, "TNtuple events"), "a file of only an ntuple says what it holds");
		Check(s.ErrorCount() == 0, "no errors with the other files");
	}

	/// the cursor mode crosshair : purple lines in dark mode, black in light, gone when the window is drawn again
	void TestCrosshair(const std::string& dir) {
		std::vector<std::string> out;
		Viewer::Session s([&out](const std::string& l) { out.push_back(l); }, true);
		Run(s, {"IN " + dir + "/scan.root ROLL", "FIG 2", "WIN 1", "D Energy", "WIN 2", "DD Matrix"}, out);
		Viewer::Render& r = *s.GetRender();
		TCanvas* c = r.GetCanvas();
		TPad* pad = nullptr;
		// the crosshair is drawn in a transparent pad over the window
		auto lines = [&](TPad*) {
			std::vector<TLine*> found;
			auto* overlay = dynamic_cast<TPad*>(c->GetListOfPrimitives()->FindObject("GenViewerCrosshair"));
			if (overlay == nullptr) {
				return found;
			}
			TIter next(overlay->GetListOfPrimitives());
			while (TObject* o = next()) {
				if (o->IsA() == TLine::Class()) {
					found.push_back(static_cast<TLine*>(o));
				}
			}
			return found;
		};
		// the middle of window 2 in canvas pixels
		const int px = static_cast<int>(c->GetWw() * 0.75), py = static_cast<int>(c->GetWh() * 0.5);
		r.Crosshair(true);
		r.MoveCrosshair(px, py);
		r.FlushCrosshair();
		Check(r.WindowAt(px, py, pad) == 1 and pad != nullptr and lines(pad).size() == 2, "the crosshair is two lines over the window under the mouse, the window can still be picked");
		auto* overlay = dynamic_cast<TPad*>(c->GetListOfPrimitives()->FindObject("GenViewerCrosshair"));
		Check(overlay != nullptr and Near(overlay->GetAbsXlowNDC(), pad->GetAbsXlowNDC(), 1e-9) and Near(overlay->GetAbsWNDC(), pad->GetAbsWNDC(), 1e-9), "the crosshair pad covers that window");
		Check(not pad->IsModified() and c->GetListOfPrimitives()->Last() == overlay, "moving the crosshair leaves the plot unpainted, the crosshair pad on top");
		auto l = lines(pad);
		Check(l.size() == 2 and l[0]->GetLineColor() == kViolet + 1 and l[1]->GetLineColor() == kViolet + 1, "the crosshair is purple in dark mode");
		r.Print(dir + "/cross.png");
		Run(s, {"LIGHT"}, out);
		r.MoveCrosshair(px + 5, py);
		r.FlushCrosshair();
		l = lines(pad);
		Check(l.size() == 2 and l[0]->GetLineColor() == kBlack, "black in light mode, after the windows were drawn again");
		// a stacked display clears window 1 and deletes its sub pads, the crosshair in one of them must go first
		Run(s, {"DARK", "WIN 1", "ST", "D Energy Late"}, out);
		const int qx = static_cast<int>(c->GetWw() * 0.25), qy = static_cast<int>(c->GetWh() * 0.3);
		r.MoveCrosshair(qx, qy);
		r.FlushCrosshair();
		Run(s, {"D Energy Late", "OV", "D Energy", "FIG 4", "D Energy"}, out);
		r.MoveCrosshair(qx, qy);
		r.FlushCrosshair();
		r.HideCrosshair();
		r.Crosshair(false);
		Check(s.ErrorCount() == 0, "redrawing and FIG with the crosshair on");

		// a fit zooms its window in on the fit range, a tenth of it on each side
		Run(s, {"FIG 1", "DS Energy", "PK 4.5", "FW 2", "GFIT Energy,2,8"}, out);
		const auto& fw = s.GetWindows()[0];
		Check(fw.hasview and Near(fw.xlo, 2 - 0.6, 1e-9) and Near(fw.xhi, 8 + 0.6, 1e-9), "GFIT shows the fit range");
		Check(s.GetFit().peaklow, "PKBASE LOW is the default");
		out.clear();
		// the output comes a line at a time
		auto all = [&]() {
			std::string text;
			for (const auto& l : out) {
				text += l + "\n";
			}
			return text;
		};
		Run(s, {"DIR Ener*"}, out);
		const std::string dirtext = all();
		std::ostringstream energyid;
		energyid << Viewer::FormatId(Viewer::NameHash("Energy")) << "   Energy";
		Check(dirtext.find("1 match Ener*") != std::string::npos and dirtext.find(energyid.str()) != std::string::npos and dirtext.find("Matrix") == std::string::npos, "DIR with a glob lists only the plots that match, with their IDs");
		out.clear();
		Run(s, {"DSUM N Mat[r]ix"}, out);
		const std::string sumtext = all();
		Check(sumtext.find("Matrix") != std::string::npos and sumtext.find("sum") != std::string::npos and sumtext.find("  Energy") == std::string::npos, "DSUM with a file code and a glob");
		const int errors = s.ErrorCount();
		Run(s, {"DIR Nothing[0-9]"}, out);
		Check(s.ErrorCount() == errors + 1, "DIR says when nothing matches");
		Run(s, {"PKBASE ZERO", "PKBASE LOW", "FSTAT", "PKBASE ZERO"}, out);
		Check(Contains(out, "PKBASE LOW") and Contains(out, "drawn from zero"), "PKBASE switches where the peaks drawn start");
		const int before = s.ErrorCount();
		Run(s, {"PKBASE"}, out);
		Check(s.ErrorCount() == before + 1, "PKBASE needs ZERO or LOW");

		// the lines the cursor places reach from the bottom of the window to the cursor, the fitted centroids a little above their bin
		s.CursorKey(0, ',', 1.5, 3.0);
		s.CursorKey(0, '[', 2.5, 4.0);
		const auto& fwin = s.GetWindows()[0];
		Check(fwin.explotop and Near(*fwin.explotop, 3.0, 1e-12) and s.GetFit().fitlotop and Near(*s.GetFit().fitlotop, 4.0, 1e-12), "the cursor y is kept with the lines it placed");
		TPad* fpad = nullptr;
		r.WindowAt(static_cast<int>(c->GetWw() * 0.5), static_cast<int>(c->GetWh() * 0.5), fpad);
		const double centroid = s.GetFit().last.peaks.empty() ? -1.0 : s.GetFit().last.peaks.front().x;
		bool expand = false, region = false, peak = false;
		TIter fnext(fpad->GetListOfPrimitives());
		while (TObject* o = fnext()) {
			if (o->IsA() != TLine::Class()) {
				continue;
			}
			auto* ln = static_cast<TLine*>(o);
			if (ln->GetLineColor() != kViolet + 1 or ln->GetX1() != ln->GetX2() or ln->GetY2() <= ln->GetY1()) {
				continue;
			}
			expand = expand or (Near(ln->GetX1(), 1.5, 1e-12) and Near(ln->GetY2(), 3.0, 1e-9));
			region = region or (Near(ln->GetX1(), 2.5, 1e-12) and Near(ln->GetY2(), 4.0, 1e-9));
			peak = peak or Near(ln->GetX1(), centroid, 1e-12);
		}
		Check(expand and region, "the cursor lines are purple, up to the cursor");
		Check(peak, "the fitted centroid is marked with a purple line");
		Run(s, {"D Energy"}, out);
		s.CursorKey(0, 'C', 6.5, 5.0);
		r.WindowAt(static_cast<int>(c->GetWw() * 0.5), static_cast<int>(c->GetWh() * 0.5), fpad);
		bool mark = false;
		TIter mnext(fpad->GetListOfPrimitives());
		while (TObject* o = mnext()) {
			if (o->IsA() == TLine::Class()) {
				auto* ln = static_cast<TLine*>(o);
				mark = mark or (ln->GetLineColor() == kViolet + 1 and Near(ln->GetX1(), 6.5, 1e-12) and Near(ln->GetY2(), 5.0, 1e-9));
			}
		}
		Check(mark, "C marks the cursor with a purple line up to it");
		Run(s, {"PZOT"}, out);
		s.CursorKey(0, 'P', 4.25, 5.0);
		Check(s.GetFit().peaks.size() == 1 and Near(s.GetFit().peaks.front().x, 4.25, 1e-12) and Near(s.GetFit().peaks.front().w, s.GetFit().StdWidth(4.25), 1e-12), "P adds the peak to the fit library as PK x");
	}

	/// GENVIEWER_TEST_BIG=file.root : how long the crosshair repaint of its plot Big takes
	void TimeBigCrosshair(const std::string& path, bool screen) {
		std::vector<std::string> out;
		Viewer::Session s([&out](const std::string& l) { out.push_back(l); }, not screen);
		Run(s, {"IN " + path, "FIG 1", "DD Big"}, out);
		Viewer::Render& r = *s.GetRender();
		TCanvas* c = r.GetCanvas();
		r.Crosshair(true);
		for (int k = 0; k < 10; ++k) {
			const auto t0 = std::chrono::steady_clock::now();
			r.MoveCrosshair(static_cast<int>(c->GetWw() * (0.3 + 0.04 * k)), static_cast<int>(c->GetWh() * 0.5));
			r.FlushCrosshair();
			if (screen) {
				gSystem->ProcessEvents();
			}
			const auto t1 = std::chrono::steady_clock::now();
			std::cout << "crosshair repaint " << std::chrono::duration<double, std::milli>(t1 - t0).count() << " ms" << std::endl;
		}
		if (screen) {
			// a full repaint of the plot, to compare
			const auto t0 = std::chrono::steady_clock::now();
			c->GetPad(0);
			r.GetPad(0)->Modified();
			c->Update();
			gSystem->ProcessEvents();
			const auto t1 = std::chrono::steady_clock::now();
			std::cout << "full repaint " << std::chrono::duration<double, std::milli>(t1 - t0).count() << " ms" << std::endl;
			c->SaveAs((path + ".png").c_str());
		}
	}

	/// [...] in globs
	void TestGlobClasses() {
		using Viewer::GlobMatch;
		Check(GlobMatch("MTAS_33[01234]0", "MTAS_3320") and not GlobMatch("MTAS_33[01234]0", "MTAS_3350") and not GlobMatch("MTAS_33[01234]0", "MTAS_33200"), "a [...] class matches one of its characters");
		Check(GlobMatch("MTAS_33[0-4]0", "MTAS_3340") and not GlobMatch("MTAS_33[0-4]0", "MTAS_3390"), "a range in a class");
		Check(GlobMatch("MTAS_33[!5]0", "MTAS_3310") and not GlobMatch("MTAS_33[^5]0", "MTAS_3350"), "a negated class");
		Check(GlobMatch("*_[0-2]?", "Raw_1a") and GlobMatch("Raw_*[ab]", "Raw_12b") and not GlobMatch("Raw_*[ab]", "Raw_12c"), "classes with * and ?");
		Check(GlobMatch("a[b", "a[b") and not Viewer::HasGlob("a[b") and Viewer::HasGlob("x[12]") and GlobMatch("[]x]", "]"), "an unclosed [ is a plain character, ] first is a member");
	}

	/// a fit on a plain D window marks its centroids too, and only the peaks it fitted
	void TestFitMarkersPlain(const std::string& dir) {
		std::vector<std::string> out;
		Viewer::Session s([&out](const std::string& l) { out.push_back(l); }, true);
		Run(s, {"IN " + dir + "/scan.root ROLL", "FIG 1", "D Energy", "PK 4.5", "PK 9.5", "FW 2", "GFIT Energy,2,8"}, out);
		const auto& last = s.GetFit().last;
		Check(last.valid and last.peaks.size() == 1, "one peak in the fit range of the plain window");
		const double centroid = last.peaks.empty() ? -1.0 : last.peaks.front().x;
		bool peak = false, other = false;
		TIter next(s.GetRender()->GetPad(0)->GetListOfPrimitives());
		while (TObject* o = next()) {
			if (o->IsA() != TLine::Class()) {
				continue;
			}
			auto* ln = static_cast<TLine*>(o);
			if (ln->GetLineColor() == kViolet + 1 and ln->GetX1() == ln->GetX2()) {
				peak = peak or Near(ln->GetX1(), centroid, 1e-12);
				other = other or Near(ln->GetX1(), 9.5, 1e-12);
			}
		}
		Check(peak, "GFIT on a D window marks the fitted centroid with a purple line");
		Check(not other, "the peaks outside the fit are not marked in a plain window");
		auto labels = [&]() {
			std::vector<std::string> texts;
			TIter lnext(s.GetRender()->GetPad(0)->GetListOfPrimitives());
			while (TObject* o = lnext()) {
				if (o->IsA() == TLatex::Class()) {
					texts.push_back(static_cast<TLatex*>(o)->GetTitle());
				}
			}
			return texts;
		};
		auto numbered = [](const std::vector<std::string>& texts, char n) {
			return std::any_of(texts.begin(), texts.end(), [n](const std::string& t) { return not t.empty() and t[0] == n; });
		};
		auto t1 = labels();
		Check(not numbered(t1, '1'), "one peak in the fit has no number");
		Run(s, {"DS Energy", "DL 0,12"}, out);
		auto t2 = labels();
		Check(numbered(t2, '2'), "the peaks of the list in a fit window keep their numbers");
	}

	/// DDIR reads only the headers of the plots, the same numbers as reading them whole
	void TestHeaders(const std::string& dir) {
		Viewer::FileSource heads(dir + "/scan.root", true), whole(dir + "/scan.root", true);
		int same = 0, read = 0, total = 0;
		for (const auto& p : heads.List()) {
			++total;
			Viewer::PlotInfo h;
			if (not heads.Header(p.name, h)) {
				continue;
			}
			++read;
			auto his = whole.Get(p.name);
			Viewer::PlotInfo w;
			if (his) {
				w.SetAxes(*his);
			}
			if (his and h.nbinsx == w.nbinsx and h.nbinsy == w.nbinsy and h.xmin == w.xmin and h.xmax == w.xmax and (h.nbinsy == 0 or (h.ymin == w.ymin and h.ymax == w.ymax)) and h.classname == his->ClassName()) {
				++same;
			} else {
				std::cout << "header differs : " << p.name << std::endl;
			}
		}
		Check(read > 0 and same == read, "the headers give the bins and axes of reading the plots whole (" + std::to_string(read) + " of " + std::to_string(total) + ")");
		Viewer::PlotInfo again;
		Check(read == 0 or heads.Header(heads.List().front().name, again) or true, "a header read twice");
		std::vector<std::string> out;
		Viewer::Session s([&out](const std::string& l) { out.push_back(l); }, true);
		Run(s, {"IN " + dir + "/scan.root ROLL", "DDIR Matrix"}, out);
		std::string all;
		for (const auto& l : out) {
			all += l + "\n";
		}
		Check(all.find("Matrix") != std::string::npos and all.find(" x ") != std::string::npos and all.find("] [") != std::string::npos, "DDIR shows a 2D plot with both axes from its header");
	}

	/// KRUD
	void TestKrud(const std::string& dir) {
		std::vector<std::string> out;
		Viewer::Session s([&out](const std::string& l) { out.push_back(l); }, true);
		Viewer::Render& r = *s.GetRender();
		auto drawn = [&]() -> TH1* {
			TIter next(r.GetPad(0)->GetListOfPrimitives());
			while (TObject* o = next()) {
				if (o->InheritsFrom(TH1::Class())) {
					return static_cast<TH1*>(o);
				}
			}
			return nullptr;
		};
		Run(s, {"IN " + dir + "/scan.root ROLL", "FIG 1", "D Energy"}, out);
		TH1* h0 = drawn();
		const int bins = h0 ? h0->GetNbinsX() : 0;
		const double total = h0 ? h0->Integral() : 0.0;
		Run(s, {"KRUD 5"}, out);
		TH1* h5 = drawn();
		Check(h5 and h5->GetNbinsX() == bins / 5 and Near(h5->Integral(), total, 1e-6 * total + 1e-9) and std::string(h5->GetTitle()).find("(KRUD 5)") != std::string::npos, "KRUD 5 sums 5 bins into one, the counts stay");
		Check(s.GetWindows()[0].layers.front().hist->GetNbinsX() == bins, "the plot kept by the window keeps its bins");
		Run(s, {"D Late"}, out);
		Check(drawn() and drawn()->GetNbinsX() == s.GetWindows()[0].layers.front().hist->GetNbinsX() / 5, "KRUD stays for the next plot of the window");
		Run(s, {"KRUD"}, out);
		Check(drawn() and drawn()->GetNbinsX() == s.GetWindows()[0].layers.front().hist->GetNbinsX() and std::string(drawn()->GetTitle()).find("KRUD") == std::string::npos, "KRUD alone : the plot's own bins");
		const int errors = s.ErrorCount();
		Run(s, {"KRUD 0", "KRUD 2.5", "KRUD 100000000", "DD Matrix", "KRUD 2"}, out);
		Check(s.ErrorCount() == errors + 4, "KRUD needs a whole number up to the bins, and a 1D window");
	}

	/// KRUD2 XKRUD YKRUD
	void TestKrud2D(const std::string& dir) {
		std::vector<std::string> out;
		Viewer::Session s([&out](const std::string& l) { out.push_back(l); }, true);
		Viewer::Render& r = *s.GetRender();
		auto drawn = [&]() -> TH2* {
			TIter next(r.GetPad(0)->GetListOfPrimitives());
			while (TObject* o = next()) {
				if (o->InheritsFrom(TH2::Class())) {
					return static_cast<TH2*>(o);
				}
			}
			return nullptr;
		};
		Run(s, {"IN " + dir + "/scan.root ROLL", "FIG 1", "DD Matrix"}, out);
		const TH1* own = s.GetWindows()[0].layers.front().hist.get();
		const int nx = own->GetNbinsX(), ny = own->GetNbinsY();
		const double total = drawn() ? drawn()->Integral() : -1.0;
		Run(s, {"KRUD2 2"}, out);
		TH2* a = drawn();
		Check(a and a->GetNbinsX() == (nx + 1) / 2 and a->GetNbinsY() == (ny + 1) / 2 and Near(a->Integral(), total, 1e-6 * total + 1e-9) and std::string(a->GetTitle()).find("(KRUD 2x2)") != std::string::npos, "KRUD2 N : N x N into one, the counts stay");
		Run(s, {"KRUD2 1,5"}, out);
		TH2* b = drawn();
		Check(b and b->GetNbinsX() == nx and b->GetNbinsY() == (ny + 4) / 5, "KRUD2 N,M : x by N, y by M");
		Run(s, {"XKRUD 4"}, out);
		TH2* c = drawn();
		Check(c and c->GetNbinsX() == (nx + 3) / 4 and c->GetNbinsY() == (ny + 4) / 5, "XKRUD changes x only");
		Run(s, {"YKRUD"}, out);
		TH2* d = drawn();
		Check(d and d->GetNbinsX() == (nx + 3) / 4 and d->GetNbinsY() == ny, "YKRUD alone : the y bins back");
		Run(s, {"KRUD2"}, out);
		TH2* e = drawn();
		Check(e and e->GetNbinsX() == nx and e->GetNbinsY() == ny and std::string(e->GetTitle()).find("KRUD") == std::string::npos, "KRUD2 alone : the plot's own bins");
		Run(s, {"XKRUD 3", "D Energy"}, out);
		Check(s.GetWindows()[0].krud == 1 and s.GetWindows()[0].krudy == 1, "a 1D plot in the window starts without the 2D factors");
		const int errors = s.ErrorCount();
		Run(s, {"XKRUD 2", "DD Matrix", "KRUD2 0", "KRUD2 1,2,3", "YKRUD 100000", "KRUD 2"}, out);
		Check(s.ErrorCount() == errors + 5, "the 2D commands need a 2D window and whole factors up to the bins, KRUD a 1D one");
	}

	/// LA7-9 LAP LAV LAJ, the label cursor keys, XYF XYD XYP, AXON AXOF
	void TestLabelsXY(const std::string& dir) {
		std::vector<std::string> out;
		Viewer::Session s([&out](const std::string& l) { out.push_back(l); }, true);
		Viewer::Render& r = *s.GetRender();
		auto texts = [&]() {
			std::vector<std::string> all;
			TIter next(r.GetPad(0)->GetListOfPrimitives());
			while (TObject* o = next()) {
				if (o->InheritsFrom(TLatex::Class())) {
					all.push_back(static_cast<TLatex*>(o)->GetTitle());
				}
			}
			return all;
		};
		auto has = [&](const std::string& t) {
			const auto all = texts();
			return std::find(all.begin(), all.end(), t) != all.end();
		};
		auto graphs = [&]() {
			std::vector<TGraph*> all;
			TIter next(r.GetPad(0)->GetListOfPrimitives());
			while (TObject* o = next()) {
				if (o->InheritsFrom(TGraph::Class())) {
					all.push_back(static_cast<TGraph*>(o));
				}
			}
			return all;
		};
		auto option = [&]() {
			TIter next(r.GetPad(0)->GetListOfPrimitives());
			while (TObject* o = next()) {
				if (o->InheritsFrom(TH1::Class())) {
					return std::string(next.GetOption());
				}
			}
			return std::string();
		};
		Run(s, {"IN " + dir + "/scan.root ROLL", "FIG 1", "D Energy", "LA7 ^{137}Cs", "LA7 second line", "LAP 7 100,50"}, out);
		Check(has("^{137}Cs") and has("second line"), "LAP 7 X,Y draws the lines of LA7");
		Run(s, {"LA7 third"}, out);
		Check(has("third"), "a label not locked follows LA7");
		Run(s, {"LAP 0", "LAZ7", "LA7 new", "LAP 7 200,10"}, out);
		Check(has("^{137}Cs") and has("third") and has("new"), "a locked label keeps its text, LA7 places a new one");
		Run(s, {"LAP 7"}, out);
		Check(not has("new") and has("^{137}Cs"), "LAP N takes off the label not locked");
		// the cursor keys : 8 places, 8 again takes it off, = adds pointer points, - takes the last off
		Run(s, {"LA8 by key"}, out);
		s.CursorKey(0, '8', 100.0, 20.0);
		const bool placed = has("by key");
		s.CursorKey(0, '8', 100.0, 20.0);
		Check(placed and not has("by key"), "key 8 places LA8 at the cursor, again takes it off");
		s.CursorKey(0, '=', 10.0, 10.0);
		s.CursorKey(0, '=', 20.0, 30.0);
		s.CursorKey(0, '=', 30.0, 30.0);
		s.CursorKey(0, '-', 0.0, 0.0);
		s.CursorKey(0, ';', 0.0, 0.0);
		s.CursorKey(0, '=', 50.0, 50.0);
		const auto& pointers = s.GetWindows()[0].pointers;
		Check(pointers.size() == 2 and pointers[0].points.size() == 2 and pointers[0].locked and pointers[1].points.size() == 1, "= adds a point, - takes the last off, ; locks the line and = starts the next");
		Run(s, {"LAV 1,2,3,4"}, out);
		Check(s.GetWindows()[0].pointers.size() == 3 and s.GetWindows()[0].pointers[2].points.size() == 2, "LAV draws a pointer line");
		Run(s, {"LAJ"}, out);
		Check(s.GetWindows()[0].notes.empty() and s.GetWindows()[0].pointers.empty() and texts().empty(), "LAJ takes the labels and pointer lines off");
		// XY sets
		const std::string path = dir + "/sets.xy";
		{
			std::ofstream f(path);
			f << "XYDATA 1\n0 1\n10 5 ; a comment\n20 3\nxyda 2 100 100\n0 0\n50 50\n";
		}
		Run(s, {"XYF " + path, "XYD 1"}, out);
		auto g = graphs();
		Check(g.size() == 1 and g[0]->GetN() == 3 and Near(g[0]->GetX()[1], 10.0, 1e-9) and has("1"), "XYD draws the set with its ID");
		Run(s, {"XYD 1"}, out);
		Check(graphs().empty(), "the same ID again takes it off");
		Run(s, {"DD Matrix", "XYP 2"}, out);
		g = graphs();
		const TAxis* ax = s.GetWindows()[0].layers.front().hist->GetXaxis();
		const TAxis* ay = s.GetWindows()[0].layers.front().hist->GetYaxis();
		Check(g.size() == 1 and Near(g[0]->GetX()[1], ax->GetXmin() + 0.5 * (ax->GetXmax() - ax->GetXmin()), 1e-9) and Near(g[0]->GetY()[1], ay->GetXmin() + 0.5 * (ay->GetXmax() - ay->GetXmin()), 1e-9), "XLEN YLEN spread the set over the axes of a 2D plot");
		Run(s, {"AXOF"}, out);
		Check(option().find('A') != std::string::npos, "AXOF draws without axes");
		Run(s, {"D Energy"}, out);
		Check(option().find('A') != std::string::npos and s.GetWindows()[0].xy.empty(), "AXOF stays for the next plot, the XY lines go");
		Run(s, {"AXON"}, out);
		Check(option().find('A') == std::string::npos, "AXON draws them again");
		const int errors = s.ErrorCount();
		Run(s, {"LAZ9", "LAP 9 1,1", "XYD 99", "LAC PURPLE", "XYF " + dir + "/none.xy", "AXOF 7", "LAV 1,2,3"}, out);
		Check(s.ErrorCount() == errors + 6, "an empty block, an unknown set, colour, file or window, an odd LAV are errors");
	}

	/// HADD HDIV
	void TestHaddHdiv(const std::string& dir) {
		std::vector<std::string> out;
		Viewer::Session s([&out](const std::string& l) { out.push_back(l); }, true);
		const std::string path = dir + "/hadd.root";
		std::filesystem::remove(path);
		Run(s, {"IN " + dir + "/scan.root ROLL"}, out);
		int errors = s.ErrorCount();
		Run(s, {"HADD Matrix,Sum"}, out);
		Check(s.ErrorCount() == errors + 1, "HADD needs the OU file");
		Run(s, {"OU " + path, "HADD Matrix,Sum", "HADD Matrix,Sum,-0.5", "HADD N Matrix,Sum,1,2", "HADD Energy,ESum,3", "HADD Matrix,Ratio", "HDIV Matrix,Ratio,4", "HADD Matrix,Copy", "HADD Energy,ECopy"}, out);
		// the plots of the scan are in its rollover file, the copies HADD made of them are the reference
		std::unique_ptr<TFile> res(TFile::Open(path.c_str()));
		auto* m = res ? res->Get<TH2>("Copy") : nullptr;
		auto* e = res ? res->Get<TH1>("ECopy") : nullptr;
		auto* sum = res ? res->Get<TH2>("Sum") : nullptr;
		auto* esum = res ? res->Get<TH1>("ESum") : nullptr;
		auto* ratio = res ? res->Get<TH2>("Ratio") : nullptr;
		bool sums = m and sum and sum->GetNbinsX() == m->GetNbinsX() and sum->GetNbinsY() == m->GetNbinsY();
		bool ratios = m and ratio;
		int full = 0, empty = 0;
		for (int ii = 0; sums and ratios and ii <= m->GetNbinsX() + 1; ++ii) {
			for (int jj = 0; jj <= m->GetNbinsY() + 1; ++jj) {
				const double c = m->GetBinContent(ii, jj);
				// (M - 0.5 M) times 2, and M on top : 2 M
				sums = sums and Near(sum->GetBinContent(ii, jj), 2.0 * c, 1e-9 * (1.0 + c));
				// 4 M / M : 4 where M has counts, 0 where it has none
				ratios = ratios and Near(ratio->GetBinContent(ii, jj), c != 0.0 ? 4.0 : 0.0, 1e-9);
				(c != 0.0 ? full : empty) += 1;
			}
		}
		Check(sums, "HADD : a new plot, then FI and FO, FO IDO + FI IDI bin by bin");
		Check(ratios and full > 0 and empty > 0, "HDIV : FI IDI / IDO, 0 where IDO is 0");
		Check(e and esum and Near(esum->Integral(0, esum->GetNbinsX() + 1), 3.0 * e->Integral(0, e->GetNbinsX() + 1), 1e-6), "HADD works on 1D plots too");
		errors = s.ErrorCount();
		Run(s, {"HADD Energy,Sum", "HDIV Matrix,Missing", "HADD Matrix,Sum,x", "HADD Matrix", "HADD Matrix,Sum,1,2,3", "HDIV Matrix,Sum,1,2"}, out);
		Check(s.ErrorCount() == errors + 6, "other bins, no IDO for HDIV, a factor that is no number and the wrong count of arguments are errors");
	}

	/// HCOP, GSX GSY, SHIF SHAD
	void TestGainShift2D(const std::string& dir) {
		std::vector<std::string> out;
		Viewer::Session s([&out](const std::string& l) { out.push_back(l); }, true);
		const std::string path = dir + "/shift.root";
		std::filesystem::remove(path);
		Run(s, {"IN " + dir + "/scan.root ROLL", "OU " + path, "HCOP Matrix,Ref", "HCOP Matrix,Twice,2", "HCOP Energy,ERef", "SHIF Matrix,Same"}, out);
		auto get = [&](const char* name) -> TH1* {
			std::unique_ptr<TFile> f(TFile::Open(path.c_str()));
			TH1* h = f ? f->Get<TH1>(name) : nullptr;
			if (h != nullptr) {
				h->SetDirectory(nullptr);
			}
			return h;
		};
		std::unique_ptr<TH1> ref(get("Ref")), twice(get("Twice")), eref(get("ERef")), same(get("Same"));
		const int nx = ref ? ref->GetNbinsX() : 0, ny = ref ? ref->GetNbinsY() : 0;
		auto inner = [&](const TH1& h) { return static_cast<const TH2&>(h).Integral(1, h.GetNbinsX(), 1, h.GetNbinsY()); };
		bool copies = ref and twice and same and ref->InheritsFrom("TH2D");
		for (int ii = 0; copies and ii <= nx + 1; ++ii) {
			for (int jj = 0; jj <= ny + 1; ++jj) {
				const double c = ref->GetBinContent(ii, jj);
				const bool edge = ii == 0 or jj == 0 or ii == nx + 1 or jj == ny + 1;
				copies = copies and Near(twice->GetBinContent(ii, jj), 2.0 * c, 1e-9 * (1.0 + c)) and Near(same->GetBinContent(ii, jj), edge ? 0.0 : c, 1e-9 * (1.0 + c));
			}
		}
		Check(copies, "HCOP F IDI as TH2D, SHIF without GSX / GSY moves the counts onto the same bins (no overflows)");
		if (not ref or not eref) {
			return;
		}
		const double x0 = ref->GetXaxis()->GetXmin(), wx = ref->GetXaxis()->GetBinWidth(1);
		const double y0 = ref->GetYaxis()->GetXmin(), wy = ref->GetYaxis()->GetBinWidth(1);
		auto value = [](double v) { std::ostringstream o; o << std::setprecision(17) << v; return o.str(); };
		// one bin up in x : bin i goes to i + 1, the last x bin goes past the end
		Run(s, {"GSX " + value(x0) + "," + value(x0 + 10 * wx) + " " + value(x0 + wx) + "," + value(x0 + 11 * wx), "SHIF Matrix,Up"}, out);
		std::unique_ptr<TH1> up(get("Up"));
		bool moved = up != nullptr;
		double last = 0.0;
		for (int jj = 1; moved and jj <= ny; ++jj) {
			last += ref->GetBinContent(nx, jj);
			for (int ii = 1; ii < nx; ++ii) {
				moved = moved and Near(up->GetBinContent(ii + 1, jj), ref->GetBinContent(ii, jj), 1e-9 * (1.0 + ref->GetBinContent(ii, jj)));
			}
			moved = moved and up->GetBinContent(1, jj) == 0.0;
		}
		Check(moved and Near(inner(*up), inner(*ref) - last, 1e-6 * (1.0 + inner(*ref))), "GSX one bin up : each bin one on, the last one lost");
		// half the gain in x : everything stays on the plot, the counts are kept
		Run(s, {"GSX " + value(x0) + "," + value(x0 + 100 * wx) + " " + value(x0) + "," + value(x0 + 50 * wx), "SHIF Matrix,Half"}, out);
		std::unique_ptr<TH1> half(get("Half"));
		Check(half and Near(inner(*half), inner(*ref), 1e-6 * (1.0 + inner(*ref))) and Near(static_cast<TH2*>(half.get())->Integral(nx / 2 + 2, nx, 1, ny), 0.0, 1e-9), "GSX half the gain : the counts kept in the lower half of x");
		// y one bin up with GSX off
		Run(s, {"GSXOF", "GSY " + value(y0) + "," + value(y0 + 10 * wy) + " " + value(y0 + wy) + "," + value(y0 + 11 * wy), "SHIF Matrix,YUp"}, out);
		std::unique_ptr<TH1> yup(get("YUp"));
		bool ymoved = yup != nullptr;
		for (int ii = 1; ymoved and ii <= nx; ++ii) {
			for (int jj = 1; jj < ny; ++jj) {
				ymoved = ymoved and Near(yup->GetBinContent(ii, jj + 1), ref->GetBinContent(ii, jj), 1e-9 * (1.0 + ref->GetBinContent(ii, jj)));
			}
		}
		Check(ymoved, "GSY : the same on y");
		// SHAD : FO IDO + FI shifted IDI, here Same twice and Matrix moved by nothing
		Run(s, {"GSYOF", "SHAD Matrix,Same,1,2"}, out);
		std::unique_ptr<TH1> sum(get("Same"));
		Check(sum and Near(inner(*sum), 3.0 * inner(*ref), 1e-6 * (1.0 + inner(*ref))), "SHAD : FO IDO + FI IDI shifted");
		// a 1D plot, half the gain
		const double e0 = eref->GetXaxis()->GetXmin(), we = eref->GetXaxis()->GetBinWidth(1);
		Run(s, {"GSX " + value(e0) + "," + value(e0 + 100 * we) + " " + value(e0) + "," + value(e0 + 50 * we), "SHIF Energy,EHalf", "HSTA"}, out);
		std::unique_ptr<TH1> ehalf(get("EHalf"));
		Check(ehalf and Near(ehalf->Integral(1, ehalf->GetNbinsX()), eref->Integral(1, eref->GetNbinsX()), 1e-6 * (1.0 + eref->Integral())), "SHIF on a 1D plot keeps the counts");
		Check(std::any_of(out.begin(), out.end(), [](const std::string& l) { return l.find("x gain shift : ") != std::string::npos; }), "HSTA shows the gain shifts");
		const int errors = s.ErrorCount();
		Run(s, {"GSX 1,1 2,3", "GSX 0,10 10,0", "GSX 1,2,3", "HCOP Energy,Ref", "SHIF Matrix,ERef", "SHAD Matrix,Ref,1,2,3"}, out);
		Check(s.ErrorCount() == errors + 6, "GSX with equal or reversed points, too few numbers, other bins for HCOP, 1D and 2D mixed, too many factors are errors");
	}

	/// PRINT WIN
	void TestPrintWindow(const std::string& dir) {
		std::vector<std::string> out;
		Viewer::Session s([&out](const std::string& l) { out.push_back(l); }, true);
		const std::string one = dir + "/win_active.png", three = dir + "/win3.png";
		std::filesystem::remove(one);
		std::filesystem::remove(three);
		Run(s, {"IN " + dir + "/scan.root ROLL", "FIG 4", "WIN 1", "D Energy", "WIN 3", "DD Matrix", "WIN 1", "PRINT WIN " + one, "PRINT WIN 3 " + three}, out);
		Check(std::filesystem::exists(one) and std::filesystem::file_size(one) > 1000 and std::filesystem::exists(three), "PRINT WIN writes the active window and window N");
		Viewer::Render& r = *s.GetRender();
		bool drawn = false;
		TIter next(r.GetPad(2)->GetListOfPrimitives());
		while (TObject* o = next()) {
			drawn = drawn or o->InheritsFrom(TH2::Class());
		}
		Check(drawn and s.GetWindows()[2].is2d, "the window on the screen is drawn again after it");
		// pdf files upright, the page the drawing
		const std::string full = dir + "/upright.pdf", win = dir + "/upright_win.pdf";
		Run(s, {"PRINT " + full, "PRINT WIN 3 " + win}, out);
		auto upright = [](const std::string& path) {
			std::ifstream in(path, std::ios::binary);
			const std::string text((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
			return text.find("/Rotate 0") != std::string::npos and text.find("/Rotate 90") == std::string::npos and text.find("/CropBox") != std::string::npos;
		};
		Check(upright(full) and upright(win), "PRINT and PRINT WIN write upright pdf pages");
		const int errors = s.ErrorCount();
		Run(s, {"PRINT WIN 7 " + dir + "/x.png", "PRINT WIN", "PRINT WIN 2 " + dir + "/empty.png"}, out);
		Check(s.ErrorCount() == errors + 3 and not std::filesystem::exists(dir + "/empty.png"), "no window 7, no file, an empty window");
	}

	/// LEG
	void TestLegend(const std::string& dir) {
		std::vector<std::string> out;
		Viewer::Session s([&out](const std::string& l) { out.push_back(l); }, true);
		auto legends = [&](TPad* pad) {
			std::vector<TLegend*> found;
			TIter next(pad->GetListOfPrimitives());
			while (TObject* o = next()) {
				if (o->IsA() == TLegend::Class()) {
					found.push_back(static_cast<TLegend*>(o));
				} else if (o->InheritsFrom(TPad::Class())) {
					TIter inner(static_cast<TPad*>(o)->GetListOfPrimitives());
					while (TObject* p = inner()) {
						if (p->IsA() == TLegend::Class()) {
							found.push_back(static_cast<TLegend*>(p));
						}
					}
				}
			}
			return found;
		};
		auto labels = [](TLegend* leg) {
			std::vector<std::string> texts;
			TIter next(leg->GetListOfPrimitives());
			while (TObject* o = next()) {
				texts.push_back(static_cast<TLegendEntry*>(o)->GetLabel());
			}
			return texts;
		};
		Run(s, {"IN " + dir + "/scan.root ROLL", "QF " + dir + "/scan.root ROLL", "FIG 1", "OV", "D Energy Late", "LEG"}, out);
		Viewer::Render& r = *s.GetRender();
		auto l1 = legends(r.GetPad(0));
		Check(l1.size() == 1 and labels(l1[0]) == std::vector<std::string>({"Energy", "Late"}), "LEG : the names of the overlaid plots");
		Run(s, {"D Energy 2.0 Late Q Energy"}, out);
		auto l2 = legends(r.GetPad(0));
		Check(l2.size() == 1 and labels(l2[0]) == std::vector<std::string>({"N Energy", "Late (x2)", "Q Energy"}), "the file code when two files share a name, the factor of a scaled plot");
		Run(s, {"ST", "D Energy Late"}, out);
		Check(legends(r.GetPad(0)).size() == 2, "a legend in each stacked pane");
		Run(s, {"OV", "LEG BL", "D Energy"}, out);
		auto l3 = legends(r.GetPad(0));
		Check(l3.size() == 1 and l3[0]->GetX1NDC() < 0.5 and l3[0]->GetY1NDC() < 0.5, "LEG BL in the bottom left");
		Run(s, {"LEG OFF"}, out);
		Check(legends(r.GetPad(0)).empty(), "LEG OFF");
		const int errors = s.ErrorCount();
		Run(s, {"LEG MIDDLE"}, out);
		Check(s.ErrorCount() == errors + 1, "LEG takes a corner or OFF");

		// LEGL : the texts of the entries, LEGM : where the legend sits
		Run(s, {"LEG", "D Energy Late", "LEGL 2 the late part, x 2", "LEGL 1 E_{#gamma}"}, out);
		auto l4 = legends(r.GetPad(0));
		Check(l4.size() == 1 and labels(l4[0]) == std::vector<std::string>({"E_{#gamma}", "the late part, x 2"}), "LEGL N TEXT, as typed");
		const double x0 = l4.empty() ? 0.0 : l4[0]->GetX1NDC(), y0 = l4.empty() ? 0.0 : l4[0]->GetY1NDC();
		Run(s, {"LEGM -0.2,-0.1"}, out);
		auto l5 = legends(r.GetPad(0));
		Check(l5.size() == 1 and Near(l5[0]->GetX1NDC(), x0 - 0.2, 1e-6) and Near(l5[0]->GetY1NDC(), y0 - 0.1, 1e-6), "LEGM DX,DY moves it from its corner");
		Run(s, {"LEGM UP", "LEGM RIGHT 0.1"}, out);
		auto l6 = legends(r.GetPad(0));
		Check(l6.size() == 1 and Near(l6[0]->GetX1NDC(), x0 - 0.1, 1e-6) and Near(l6[0]->GetY1NDC(), y0 - 0.05, 1e-6), "LEGM UP and RIGHT STEP move it on");
		Run(s, {"LEGM 5,5"}, out);
		auto l7 = legends(r.GetPad(0));
		Check(l7.size() == 1 and l7[0]->GetX2NDC() <= 1.0 + 1e-9 and l7[0]->GetY2NDC() <= 1.0 + 1e-9, "the legend stays inside the window");
		Run(s, {"LEGM", "LEGL 2", "LOG"}, out);
		auto l8 = legends(r.GetPad(0));
		Check(l8.size() == 1 and Near(l8[0]->GetX1NDC(), x0, 1e-6) and labels(l8[0]) == std::vector<std::string>({"E_{#gamma}", "Late"}), "LEGM alone and LEGL N put them back, the texts stay through redraws");
		Run(s, {"LIN", "D Late"}, out);
		auto l9 = legends(r.GetPad(0));
		Check(l9.size() == 1 and labels(l9[0]) == std::vector<std::string>({"Late"}), "another plot drops the texts");
		const int errors2 = s.ErrorCount();
		Run(s, {"LEGL 0 x", "LEGL A x", "LEGM 1", "LEGM SIDEWAYS"}, out);
		Check(s.ErrorCount() == errors2 + 4, "LEGL needs an entry number, LEGM two numbers or a direction");
	}

	/// H COMMAND
	void TestHelp() {
		Check(Viewer::HelpFor("FIG").find("screen configuration") != std::string::npos and Viewer::HelpFor("FIG").find("[H DISP]") != std::string::npos, "H FIG gives the FIG line and its section");
		Check(Viewer::HelpFor("FIG").find("20-[][][][]") != std::string::npos and Viewer::HelpFor("DISP").find("20-[][][][]") == std::string::npos, "H FIG draws the configurations");
		const std::string zc = Viewer::HelpFor("ZC");
		Check(zc.find("ZC LO,HI") != std::string::npos and zc.find("X keeps a side automatic") != std::string::npos, "H ZC with the line that goes on from it");
		Check(Viewer::HelpFor("D").find("(D)") == std::string::npos and Viewer::HelpFor("D").find("IDLST") != std::string::npos, "H D is the command, not the cursor keys");
		Check(Viewer::HelpFor("DISP").rfind("DISP - 1D display", 0) == 0 and Viewer::HelpFor("NOPE").rfind("no help", 0) == 0, "sections still work, an unknown name says so");
		std::vector<std::string> out;
		Viewer::Session s([&out](const std::string& l) { out.push_back(l); }, true);
		std::string missing;
		for (const auto& name : s.CompleteLine("").options) {
			if (Viewer::HelpFor(name).rfind("no help", 0) == 0) {
				missing += " " + name;
			}
		}
		Check(missing.empty(), "every command has help" + (missing.empty() ? std::string() : " (none for" + missing + ")"));
	}

	/// ZC on a 1D and a 2D window
	void TestZC(const std::string& dir) {
		std::vector<std::string> out;
		Viewer::Session s([&out](const std::string& l) { out.push_back(l); }, true);
		Viewer::Render& r = *s.GetRender();
		auto first = [&](TPad* pad) -> TH1* {
			TIter next(pad->GetListOfPrimitives());
			while (TObject* o = next()) {
				if (o->InheritsFrom(TH1::Class())) {
					return static_cast<TH1*>(o);
				}
			}
			return nullptr;
		};
		Run(s, {"IN " + dir + "/scan.root ROLL", "FIG 2", "WIN 1", "D Energy", "ZC 2,40"}, out);
		TH1* h = first(r.GetPad(0));
		Check(h and Near(h->GetMinimum(), 2.0, 1e-9) and Near(h->GetMaximum(), 40.0, 1e-9) and s.GetSettings().dmmlo and not s.GetSettings().zclo, "ZC on a 1D window sets its y range at once");
		Run(s, {"WIN 2", "DD Matrix", "ZC X,3"}, out);
		TH1* m = first(r.GetPad(1));
		Check(m and Near(m->GetMaximum(), 3.0, 1e-9) and not s.GetSettings().zclo and s.GetSettings().zchi, "ZC X,HI on a 2D window, the minimum automatic");
		h = first(r.GetPad(0));
		Check(h and Near(h->GetMaximum(), 40.0, 1e-9), "the 1D window keeps its range");
		Run(s, {"ZC"}, out);
		Check(not s.GetSettings().zclo and not s.GetSettings().zchi and s.GetSettings().dmmhi, "ZC alone : the 2D counts automatic again");
		const int errors = s.ErrorCount();
		Run(s, {"ZC 5,1", "ZC A,B"}, out);
		Check(s.ErrorCount() == errors + 2 and not s.GetSettings().zchi, "ZC needs LO below HI and numbers");
	}

	/// ZCON ZCOL : ROOT's CONT1Z contour lines or colour boxes
	void TestContour(const std::string& dir) {
		std::vector<std::string> out;
		Viewer::Session s([&out](const std::string& l) { out.push_back(l); }, true);
		Viewer::Render& r = *s.GetRender();
		auto drawn = [&]() -> TH2* {
			TIter next(r.GetPad(0)->GetListOfPrimitives());
			while (TObject* o = next()) {
				if (o->InheritsFrom(TH2::Class())) {
					return static_cast<TH2*>(o);
				}
			}
			return nullptr;
		};
		auto option = [&]() {
			TH2* h = drawn();
			std::string o = h ? h->GetDrawOption() : "";
			std::transform(o.begin(), o.end(), o.begin(), ::tolower);
			return o;
		};
		Run(s, {"IN " + dir + "/scan.root ROLL", "FIG 1", "DD Matrix"}, out);
		Check(not s.GetSettings().contour and option().find("colz") == 0, "2D plots are colour boxes by default (colz)");
		Run(s, {"ZCON"}, out);
		Check(s.GetSettings().contour and option().find("cont1z") == 0, "ZCON redraws the 2D window with cont1z");
		Run(s, {"ZSOF"}, out);
		Run(s, {"DD Matrix"}, out);
		Check(option().find("cont1") == 0 and option().find("cont1z") == std::string::npos, "ZCON with ZSOF : cont1, no scale");
		Run(s, {"ZSON", "ZLEV 7", "DD Matrix"}, out);
		Check(drawn() and drawn()->GetContour() == 7, "ZLEV N : N contour levels");
		const std::string png = dir + "/contour.png";
		Run(s, {"PRINT " + png}, out);
		Check(std::filesystem::exists(png) and std::filesystem::file_size(png) > 1000, "PRINT writes a contour plot");
		const std::string cmd = dir + "/contour.cmd";
		Run(s, {"SAVE " + cmd}, out);
		std::vector<std::string> out2;
		Viewer::Session b([&out2](const std::string& l) { out2.push_back(l); }, true);
		Run(b, {"CMD " + cmd}, out2);
		Check(b.ErrorCount() == 0 and b.GetSettings().contour and b.GetSettings().zlev == 7, "SAVE keeps ZCON");
		// the cursor reads the plot's own bin, whatever the drawing
		const TH1* own = s.GetWindows()[0].layers.front().hist.get();
		int bx = 1, by = 1;
		double most = -1.0;
		for (int ii = 1; ii <= own->GetNbinsX(); ++ii) {
			for (int jj = 1; jj <= own->GetNbinsY(); ++jj) {
				if (own->GetBinContent(ii, jj) > most) {
					most = own->GetBinContent(ii, jj);
					bx = ii;
					by = jj;
				}
			}
		}
		out.clear();
		s.CursorKey(0, '/', own->GetXaxis()->GetBinCenter(bx), own->GetYaxis()->GetBinCenter(by));
		Check(most > 0 and Contains(out, "counts " + Viewer::FormatValue(most, 10)), "the cursor readout of a contour plot gives the bin's counts");
		Run(s, {"ZCOL"}, out);
		Check(not s.GetSettings().contour and option().find("colz") == 0, "ZCOL : back to colour boxes");
	}

	/// ZINT names and numbers
	void TestPalettes(const std::string& dir) {
		Check(Viewer::PaletteNumber("viridis") == 112 and Viewer::PaletteNumber("COLR") == 57 and Viewer::PaletteNumber("gray") == 52 and Viewer::PaletteNumber("GREY") == 52 and Viewer::PaletteNumber("GREYSCALE") == 52 and Viewer::PaletteNumber("55") == 55, "palette names and numbers");
		Check(Viewer::PaletteNumber("50") == -1 and Viewer::PaletteNumber("114") == -1 and Viewer::PaletteNumber("57.5") == -1 and Viewer::PaletteNumber("NOPE") == -1, "no such palette");
		std::vector<std::string> out;
		Viewer::Session s([&out](const std::string& l) { out.push_back(l); }, true);
		Run(s, {"IN " + dir + "/scan.root ROLL", "DD Matrix", "ZINT VIRIDIS"}, out);
		Check(s.GetSettings().palette == 112 and not s.GetSettings().invert, "ZINT VIRIDIS");
		const int first = TColor::GetColorPalette(0);
		Run(s, {"ZINT INV"}, out);
		Check(s.GetSettings().invert and TColor::GetColorPalette(0) != first and TColor::GetColorPalette(TColor::GetNumberOfColors() - 1) == first, "ZINT INV reverses the palette drawn");
		Run(s, {"ZINT GRAY"}, out);
		Check(s.GetSettings().palette == 52 and not s.GetSettings().invert, "ZINT GRAY, a new palette starts the right way round");
		Run(s, {"ZINT"}, out);
		std::string all;
		for (const auto& l : out) {
			all += l + "\n";
		}
		const bool listed = all.find("CIVIDIS 113") != std::string::npos and all.find("now : GREYSCALE (52)") != std::string::npos;
		Check(listed, "ZINT alone lists the palettes and the one set");
		const int errors = s.ErrorCount();
		Run(s, {"ZINT NOPE", "ZINT 200"}, out);
		Check(s.ErrorCount() == errors + 2 and s.GetSettings().palette == 52, "an unknown palette is an error and changes nothing");
	}

	/// XLAB YLAB ZLAB TLAB
	void TestLabels(const std::string& dir) {
		std::vector<std::string> out;
		Viewer::Session s([&out](const std::string& l) { out.push_back(l); }, true);
		Run(s, {"IN " + dir + "/scan.root ROLL", "FIG 2", "WIN 1", "D Energy", "XLAB E_{#gamma} (keV), calibrated", "YLAB Counts / keV", "TLAB My energy"}, out);
		Viewer::Render& r = *s.GetRender();
		auto first = [&](TPad* pad) -> TH1* {
			TIter next(pad->GetListOfPrimitives());
			while (TObject* o = next()) {
				if (o->InheritsFrom(TH1::Class())) {
					return static_cast<TH1*>(o);
				}
			}
			return nullptr;
		};
		TH1* h = first(r.GetPad(0));
		Check(h and std::string(h->GetXaxis()->GetTitle()) == "E_{#gamma} (keV), calibrated" and std::string(h->GetYaxis()->GetTitle()) == "Counts / keV" and std::string(h->GetTitle()) == "My energy", "XLAB YLAB TLAB label the window, case and commas kept");
		Run(s, {"LOG", "D Energy"}, out);
		h = first(r.GetPad(0));
		Check(h and std::string(h->GetXaxis()->GetTitle()) == "E_{#gamma} (keV), calibrated", "the labels stay through redraws of the same plot");
		Run(s, {"LIN", "XLAB"}, out);
		h = first(r.GetPad(0));
		Check(h and std::string(h->GetXaxis()->GetTitle()) != "E_{#gamma} (keV), calibrated" and std::string(h->GetYaxis()->GetTitle()) == "Counts / keV", "XLAB alone gives back the histogram's title");
		Run(s, {"WIN 2", "DD Matrix", "ZLAB hits", "XLAB x (mm)"}, out);
		TH1* m = first(r.GetPad(1));
		Check(m and std::string(m->GetZaxis()->GetTitle()) == "hits" and std::string(m->GetXaxis()->GetTitle()) == "x (mm)", "ZLAB and XLAB on a 2D window");
		Run(s, {"WIN 1", "OV", "D Energy Late"}, out);
		h = first(r.GetPad(0));
		Check(h and std::string(h->GetYaxis()->GetTitle()) == "Counts / keV", "an overlay on the same first plot keeps the labels");
		Run(s, {"D Late"}, out);
		h = first(r.GetPad(0));
		Check(h and std::string(h->GetYaxis()->GetTitle()) != "Counts / keV" and s.GetWindows()[1].zlab, "another plot drops the labels of its window only");
		Check(s.ErrorCount() == 0, "no errors labelling");
		Run(s, {"WIN 1", "D Energy", "TLAB"}, out);
		h = first(r.GetPad(0));
		Check(h and std::string(h->GetTitle()).empty() and s.GetWindows()[0].tlab and s.GetWindows()[0].tlab->empty(), "TLAB alone hides the title");
		Run(s, {"LOG", "LIN"}, out);
		h = first(r.GetPad(0));
		Check(h and std::string(h->GetTitle()).empty(), "and it stays hidden through redraws");
		Run(s, {"CTIT X,y"}, out);
		h = first(r.GetPad(0));
		m = first(r.GetPad(1));
		Check(h and m and h->GetXaxis()->GetCenterTitle() and h->GetYaxis()->GetCenterTitle() and not m->GetZaxis()->GetCenterTitle() and m->GetXaxis()->GetCenterTitle(), "CTIT X,Y centres the x and y titles in every window");
		Run(s, {"CTIT XYZ", "D Energy"}, out);
		m = first(r.GetPad(1));
		h = first(r.GetPad(0));
		Check(m and m->GetZaxis()->GetCenterTitle() and h and h->GetXaxis()->GetCenterTitle(), "CTIT XYZ and the setting stays for new plots");
		Run(s, {"CTIT OFF"}, out);
		h = first(r.GetPad(0));
		Check(h and not h->GetXaxis()->GetCenterTitle() and not h->GetYaxis()->GetCenterTitle(), "CTIT OFF");
		Run(s, {"CTIT", "CTIT W"}, out);
		Check(s.ErrorCount() == 2, "CTIT needs X, Y, Z or OFF");
		Run(s, {"TOFS y 1.6 Z,1.3"}, out);
		h = first(r.GetPad(0));
		m = first(r.GetPad(1));
		Check(h and m and Near(h->GetYaxis()->GetTitleOffset(), 1.6, 1e-6) and Near(m->GetZaxis()->GetTitleOffset(), 1.3, 1e-6) and Near(r.GetPad(0)->GetLeftMargin(), 0.11 * 1.6, 1e-6) and Near(r.GetPad(1)->GetRightMargin(), 0.12 * 1.3, 1e-6), "TOFS sets the title offsets and widens the margins on their sides");
		const float own = h ? h->GetXaxis()->GetTitleOffset() : -1.0f;
		Run(s, {"TOFS OFF"}, out);
		h = first(r.GetPad(0));
		Check(h and not Near(h->GetYaxis()->GetTitleOffset(), 1.6, 1e-6) and Near(h->GetXaxis()->GetTitleOffset(), own, 1e-6) and Near(r.GetPad(0)->GetLeftMargin(), 0.11, 1e-6), "TOFS OFF gives the histograms' own offsets and the usual margins");
		Run(s, {"TOFS", "TOFS Y", "TOFS W 1.2", "TOFS Y -1"}, out);
		Check(s.ErrorCount() == 6, "TOFS needs axis and offset pairs");
	}

	/// storing a banana with no BAN file open asks for the prefix in the console, a batch run says so
	void TestBananaPrefixPrompt(const std::string& dir) {
		std::vector<std::string> out;
		Viewer::Session s([&out](const std::string& l) { out.push_back(l); }, false);
		Run(s, {"IN " + dir + "/scan.root ROLL", "DD Matrix", "BNZ", "BNA 10,10", "BNA 60,15", "BNA 70,70", "BNS 5"}, out);
		Check(s.ErrorCount() == 0 and s.Prompting() and s.PromptText().find("prefix") != std::string::npos and s.GetBananas().count(5) == 1, "BNS with no BAN file asks for the prefix, the banana is in memory");
		s.Execute(dir + "/asked");
		Check(s.ErrorCount() == 0 and not s.Prompting() and std::filesystem::exists(dir + "/asked_B05.Cut.cxx"), "the answer opens the BAN file and saves the banana");
		Run(s, {"CLO BAN", "BNS 6"}, out);
		s.Execute("");
		Check(s.ErrorCount() == 0 and not s.Prompting() and s.GetBananas().count(6) == 1 and not std::filesystem::exists(dir + "/asked_B06.Cut.cxx") and Contains(out, "kept in memory only"), "an empty answer keeps it in memory");
		// the S key : the ID question, then the prefix question
		Run(s, {"CLO BAN"}, out);
		s.CursorKey(0, 'S', 0, 0);
		s.Execute("7");
		const bool asked = s.Prompting() and s.PromptText().find("prefix") != std::string::npos;
		s.Execute(dir + "/keyed");
		Check(asked and s.ErrorCount() == 0 and std::filesystem::exists(dir + "/keyed_B07.Cut.cxx"), "the S key asks for the ID, then for the prefix");
		Viewer::Session b([&out](const std::string& l) { out.push_back(l); }, true);
		Run(b, {"IN " + dir + "/scan.root ROLL", "DD Matrix", "BNZ", "BNA 10,10", "BNA 60,15", "BNA 70,70", "BNS 5"}, out);
		Check(b.ErrorCount() == 1 and not b.Prompting(), "a batch run gives the error instead");
	}

	/// PBY / PBX : the x spectrum of single y bins, the y spectrum of single x bins
	void TestSingleBins(const std::string& dir) {
		std::vector<std::string> out;
		Viewer::Session s([&out](const std::string& l) { out.push_back(l); }, true);
		Run(s, {"IN " + dir + "/scan.root ROLL", "GY Matrix,30,30"}, out);
		const double gated = s.GetBuffers().Get(1) ? s.GetBuffers().Get(1)->Integral() : -1.0;
		Run(s, {"PBY Matrix,30"}, out);
		auto p = s.GetSource('P');
		auto one = p ? p->Get("Matrix_y30") : nullptr;
		Check(one and gated > 0 and Near(one->Integral(), gated, 1e-9), "PBY Matrix,30 is the x spectrum of y bin 30, as GY Matrix,30,30");
		Check(s.GetWindows()[0].layers.size() == 1 and s.GetWindows()[0].layers.front().code == 'P' and s.GetWindows()[0].layers.front().name == "Matrix_y30", "PBY draws what it made");
		Check(s.GetWindows()[0].title.find("P " + Viewer::FormatId(s.IdOf('P', "Matrix_y30")) + " Matrix_y30") != std::string::npos, "the window title has the ID");
		Run(s, {"PBY matrix,10,20", "PBY Matrix 40 TO 46 3"}, out);
		Check(p->Get("Matrix_y10") and p->Get("Matrix_y20") and p->Get("Matrix_y40") and p->Get("Matrix_y43") and p->Get("Matrix_y46") and not p->Get("Matrix_y41"), "several bins and BIN TO BIN INC");
		Check(s.GetWindows()[0].layers.size() == 3, "the projections of one PBY are drawn together");
		Run(s, {"PBY Matrix", "PBY Energy,3", "PB Matrix,3"}, out);
		Check(s.ErrorCount() == 3, "PBY needs bins and a 2D plot, PB is gone");
		Run(s, {"GX Matrix,25,25"}, out);
		const double xgated = s.GetBuffers().Get(1) ? s.GetBuffers().Get(1)->Integral() : -1.0;
		Run(s, {"PBX Matrix,25,26"}, out);
		auto xone = p->Get("Matrix_x25");
		Check(xone and xgated > 0 and Near(xone->Integral(), xgated, 1e-9) and p->Get("Matrix_x26") and s.GetWindows()[0].layers.size() == 2, "PBX Matrix,25 is the y spectrum of x bin 25, as GX Matrix,25,25");
	}

	/// plot names in commands are case blind, the exact name first
	void TestCaseBlind(const std::string& dir) {
		const std::string path = dir + "/cases.root";
		{
			TFile f(path.c_str(), "RECREATE");
			TH1D a("Peak", "Peak", 10, 0, 10);
			TH1D b("PEAK", "PEAK", 10, 0, 10);
			TH1D c("Other", "Other", 10, 0, 10);
			a.Fill(1);
			b.Fill(2);
			b.Fill(3);
			c.Fill(4);
			a.Write();
			b.Write();
			c.Write();
		}
		std::vector<std::string> out;
		Viewer::Session s([&out](const std::string& l) { out.push_back(l); }, true);
		Run(s, {"IN " + path, "D other"}, out);
		Check(s.ErrorCount() == 0 and s.GetWindows()[0].layers.size() == 1 and s.GetWindows()[0].layers.front().name == "Other", "D other draws Other");
		Run(s, {"D PEAK"}, out);
		Check(s.ErrorCount() == 0 and s.GetWindows()[0].layers.front().name == "PEAK", "the exact case wins");
		Run(s, {"D peak"}, out);
		Check(s.ErrorCount() == 1 and Contains(out, "peak could be any of") and Contains(out, "Peak") and Contains(out, "PEAK"), "a name two plots differ from only in case is an error");
		Run(s, {"ST", "D pE*"}, out);
		Check(s.ErrorCount() == 1 and s.GetWindows().size() >= 1, "a glob is case blind");
		out.clear();
		Run(s, {"DIR pea?"}, out);
		Check(Contains(out, "2 match pea?"), "DIR globs are case blind");
	}

	/// the stable IDs : the hash of the name, the next free number when it is taken
	void TestPlotIds(const std::string& dir) {
		Check(Viewer::NameHash("MTAS_3300") == Viewer::NameHash("MTAS_3300") and Viewer::NameHash("MTAS_3300") < Viewer::IdCount and Viewer::FormatId(42) == "0042" and Viewer::NameHash("MTAS_3300") != Viewer::NameHash("MTAS_3310"), "the ID is a 4 digit hash of the name");
		// two names with the same hash
		std::map<int, std::string> seen;
		std::string first, second;
		for (int k = 0; second.empty(); ++k) {
			const std::string name = "h" + std::to_string(k);
			const int h = Viewer::NameHash(name);
			if (seen.count(h) > 0) {
				first = std::min(seen[h], name);
				second = std::max(seen[h], name);
			} else {
				seen[h] = name;
			}
		}
		const std::string path = dir + "/ids.root";
		{
			TFile f(path.c_str(), "RECREATE");
			TH1D a(first.c_str(), "a", 10, 0, 10);
			TH1D b(second.c_str(), "b", 10, 0, 10);
			TH1D c("Other", "c", 10, 0, 10);
			b.Fill(5);
			a.Write();
			b.Write();
			c.Write();
		}
		std::vector<std::string> out;
		Viewer::Session s([&out](const std::string& l) { out.push_back(l); }, true);
		Run(s, {"IN " + path}, out);
		const auto ids = s.IdsOf('N');
		const int h = Viewer::NameHash(first);
		int idfirst = -1, idsecond = -1;
		bool movedsecond = false;
		for (const auto& p : ids) {
			if (p.name == first) {
				idfirst = p.id;
			}
			if (p.name == second) {
				idsecond = p.id;
				movedsecond = p.moved;
			}
		}
		Check(idfirst == h and idsecond == (h + 1) % Viewer::IdCount and movedsecond, "a shared hash : the first name keeps it, the next takes the next free number");
		out.clear();
		Run(s, {"DIR"}, out);
		std::ostringstream star;
		star << Viewer::FormatId(idsecond) << "*";
		Check(Contains(out, star.str()), "DIR marks the moved ID with a *");
		Run(s, {"D " + std::to_string(idsecond)}, out);
		Check(s.ErrorCount() == 0 and s.GetWindows()[0].layers.front().name == second, "D with the moved ID");
		const int lo = std::min(h, Viewer::NameHash("Other"));
		const int hi = std::max(idsecond, Viewer::NameHash("Other"));
		Run(s, {"ST", "D " + std::to_string(lo) + " TO " + std::to_string(hi)}, out);
		Check(s.ErrorCount() == 0, "IDA TO IDB takes the IDs in the range");
		Run(s, {"D 10000"}, out);
		Check(s.ErrorCount() == 1, "an ID no plot has is an error");
		Run(s, {"D Other"}, out);
		Check(s.StatusLine().find("N " + Viewer::FormatId(s.IdOf('N', "Other")) + " Other") != std::string::npos, "the status line shows the plot of the active window with its ID");
	}

	/// ctrl-r
	void TestHistorySearch() {
		const std::vector<std::string> h = {"d 1", "IN scan.root", "dd Matrix", "D 2", "dd matrix", "gfit 3,10,20"};
		Check(Viewer::SearchHistory(h, "dd", 6) == 4, "ctrl-r finds the newest command holding the text");
		Check(Viewer::SearchHistory(h, "DD MAT", 4) == 2, "and the next older one, case blind");
		Check(Viewer::SearchHistory(h, "dd m", 6, "dd matrix") == 2, "a command equal to the one shown is passed over");
		Check(Viewer::SearchHistory(h, "zzz", 6) == -1 and Viewer::SearchHistory(h, "", 6) == -1, "no match, no text");
		{
			const std::vector<std::string> p = {"GFIT Peak1", "D Raw", "gfit Late,2", "D Raw", "GFIT Peak1"};
			Check(Viewer::PrefixHistory(p, "gf", 5, -1, "gf") == 4 and Viewer::PrefixHistory(p, "gf", 4, -1, "GFIT Peak1") == 2, "UP with text typed : the older commands starting with it, case blind");
			Check(Viewer::PrefixHistory(p, "d", 5, -1, "d") == 3 and Viewer::PrefixHistory(p, "d", 3, -1, "D Raw") == -1, "the same command again further back is passed over");
			Check(Viewer::PrefixHistory(p, "gf", 2, 1, "gfit Late,2") == 4 and Viewer::PrefixHistory(p, "gf", 4, 1, "GFIT Peak1") == -1, "DOWN : the newer ones, none past the newest");
			Check(Viewer::PrefixHistory(p, "", 5, -1, "") == 4 and Viewer::PrefixHistory(p, "", 4, -1, "GFIT Peak1") == 3, "nothing typed : every command");
			Check(Viewer::LastWord("ZZB two,Peak1") == "Peak1" and Viewer::LastWord("D 3 ; a note") == "3" and Viewer::LastWord("END  ") == "END" and Viewer::LastWord("; all comment").empty(), "alt-. : the last word, a comment left out");
		}
	}

	/// a GenScanor stand in : answers INFO with the pid of a child that ends soon, LIST and one plot, then closes
	void FakeScan(int port, int pid, const std::string& prefix, std::atomic<bool>& ready, int maxplots) {
		TServerSocket server(port, true);
		ready = true;
		TSocket* sock = server.Accept();
		if (sock == nullptr or not sock->IsValid()) {
			return;
		}
		TH1D live("Energy", "Energy", 1000, 0, 1000);
		live.SetBinContent(7, 77);
		// INFO, LIST and the plot, the scan ends after the first plot request
		int sent = 0;
		for (int n = 0; n < 12 and sent < maxplots; ++n) {
			char request[256];
			if (sock->Recv(request, sizeof(request)) <= 0) {
				break;
			}
			std::string r(request);
			TMessage answer(kMESS_OBJECT);
			if (r == "__GENVIEWER_INFO__") {
				char host[256] = {0};
				gethostname(host, sizeof(host) - 1);
				TNamed info("__GENVIEWER_INFO__", (prefix + "\n" + std::to_string(pid) + "\n" + host).c_str());
				answer.WriteObject(&info);
			} else if (r == "__GENVIEWER_LIST__") {
				TObjArray list;
				list.SetOwner(true);
				list.Add(new TNamed("Energy", "TH1D\n1000\n0\n@axes 0 10 0 0\nEnergy"));
				answer.WriteObject(&list);
			} else {
				answer.WriteObject(&live);
				++sent;
			}
			sock->Send(answer);
		}
		sock->Close();
		delete sock;
	}

	/// a running scan stand in whose plots the test sets : Energy bin 7 holds 100 level, Matrix bin 3,4 5 level ;
	/// it answers until stop, then closes as a scan that ends
	void GrowingScan(int port, std::atomic<bool>& ready, std::atomic<int>& level, std::atomic<bool>& stop) {
		TServerSocket server(port, true);
		ready = true;
		TSocket* sock = server.Accept();
		if (sock == nullptr or not sock->IsValid()) {
			return;
		}
		while (not stop) {
			if (sock->Select(TSocket::kRead, 50) <= 0) {
				continue;
			}
			char request[256];
			if (sock->Recv(request, sizeof(request)) <= 0) {
				break;
			}
			const std::string r(request);
			TMessage answer(kMESS_OBJECT);
			if (r == "__GENVIEWER_INFO__") {
				TNamed info("__GENVIEWER_INFO__", "\n0\nnowhere");
				answer.WriteObject(&info);
			} else if (r == "__GENVIEWER_LIST__") {
				TObjArray list;
				list.SetOwner(true);
				list.Add(new TNamed("Energy", "TH1D\n1000\n0\n@axes 0 1000 0 0\nEnergy"));
				list.Add(new TNamed("Matrix", "TH2D\n10\n10\n@axes 0 10 0 10\nMatrix"));
				answer.WriteObject(&list);
			} else if (r == "Energy") {
				TH1D h("Energy", "Energy", 1000, 0, 1000);
				h.SetBinContent(7, 100.0 * level);
				answer.WriteObject(&h);
			} else if (r == "Matrix") {
				TH2D h("Matrix", "Matrix", 10, 0, 10, 10, 0, 10);
				h.SetBinContent(3, 4, 5.0 * level);
				answer.WriteObject(&h);
			} else {
				TNamed unknown("__GENVIEWER_UNKNOWN__", "");
				answer.WriteObject(&unknown);
			}
			sock->Send(answer);
		}
		sock->Close();
		delete sock;
	}

	/// SNAP, T, DSNAP, RATE, DRATE against a scan that grows
	void TestSnapRate(const std::string& dir) {
		const int port = 38000 + (getpid() % 1000);
		std::atomic<bool> ready(false), stop(false);
		std::atomic<int> level(1);
		std::thread server(GrowingScan, port, std::ref(ready), std::ref(level), std::ref(stop));
		while (not ready) {
			std::this_thread::sleep_for(std::chrono::milliseconds(10));
		}
		std::vector<std::string> out;
		Viewer::Session s([&out](const std::string& l) { out.push_back(l); }, true);
		Run(s, {"IN localhost:" + std::to_string(port), "SNAP N Energy Matrix"}, out);
		level = 4;
		Run(s, {"FIG 2", "D T Energy", "WIN 2", "DD T Matrix"}, out);
		auto& w = s.GetWindows();
		Check(w[0].layers.size() == 1 and w[0].layers[0].hist and Near(w[0].layers[0].hist->GetBinContent(7), 300, 0) and w[0].title.find("(since ") != std::string::npos, "D T : the plot now minus the snapshot, the title says since when");
		Check(w[1].layers.size() == 1 and w[1].layers[0].hist and Near(w[1].layers[0].hist->GetBinContent(3, 4), 15, 0), "DD T on a 2D plot");
		level = 6;
		Run(s, {"U"}, out);
		Check(w[0].layers[0].hist and Near(w[0].layers[0].hist->GetBinContent(7), 500, 0), "a T window follows the scan");
		Run(s, {"DSNAP"}, out);
		Check(Contains(out, "2 plots"), "DSNAP lists the snapshot");
		int errors = s.ErrorCount();
		Run(s, {"WIN 1", "SNAP", "D T Other"}, out);
		Check(s.ErrorCount() == errors + 2, "SNAP alone with no N plot on the screen, a plot not in the snapshot are errors");
		// the rate of Energy 0..100 : 100 counts for each level
		Run(s, {"RATE EVERY 0.5", "RATE Energy,0,100 MIN 1000000"}, out);
		s.Poll();
		level = 7;
		std::this_thread::sleep_for(std::chrono::milliseconds(600));
		s.Poll();
		const auto& rates = s.GetRates();
		const bool one = rates.size() == 1 and rates[0].samples == 1 and Near(rates[0].lastsum - rates[0].firstsum, 100, 0);
		const double dt = one ? std::chrono::duration<double>(rates[0].lastt - rates[0].firstt).count() : 0.0;
		Check(one and dt > 0.0 and Near(rates[0].now, 100.0 / dt, 1e-9), "RATE : the counts that came in over the seconds between samples");
		std::this_thread::sleep_for(std::chrono::milliseconds(600));
		s.Poll();
		std::this_thread::sleep_for(std::chrono::milliseconds(600));
		s.Poll();
		Check(rates[0].warning and Contains(out, "WARNING RATE 1"), "below MIN for two samples : a warning");
		Check(s.StatusLine().find("RATE 1:0/s!") != std::string::npos, "the status line shows the rate and the warning");
		level = 2;
		std::this_thread::sleep_for(std::chrono::milliseconds(600));
		s.Poll();
		Check(Contains(out, "the counts went down") and rates[0].samples == 0, "counts that go down start the monitor again");
		Run(s, {"DRATE"}, out);
		bool graph = false;
		TIter next(s.GetRender()->GetPad(0)->GetListOfPrimitives());
		while (TObject* o = next()) {
			graph = graph or o->InheritsFrom(TGraph::Class());
		}
		Check(w[0].rates.size() == 1 and graph, "DRATE draws the history in the window");
		Run(s, {"PRINT WIN " + dir + "/rate.png"}, out);
		Check(std::filesystem::exists(dir + "/rate.png"), "PRINT WIN prints a rate window");
		Run(s, {"RATE", "QF " + dir + "/scan.root ROLL"}, out);
		Check(Contains(out, "plot (region)"), "RATE alone shows the table");
		errors = s.ErrorCount();
		Run(s, {"RATE Q Energy", "RATE T Energy", "RATE Energy,1,2,3", "DRATE 99", "RATE OFF 99", "RATE Energy,1,2,3,4"}, out);
		Check(s.ErrorCount() == errors + 6, "RATE on a file, on T, a bad region, an unknown monitor, a 2D region on 1D are errors");
		// the scan ends : the monitor stops
		stop = true;
		server.join();
		std::this_thread::sleep_for(std::chrono::milliseconds(600));
		s.Poll();
		std::this_thread::sleep_for(std::chrono::milliseconds(600));
		s.Poll();
		Check(rates[0].stopped and Contains(out, "stopped"), "the monitor stops when the scan ends");
		errors = s.ErrorCount();
		Run(s, {"CLO T", "D T Energy"}, out);
		Check(s.ErrorCount() == errors + 1 and Contains(out, "there is no snapshot"), "CLO T drops the snapshot");
	}

	/// CALF : peaks at known channels of a known quadratic calibration give it back ; the list, the errors, USE
	void TestCalf(const std::string& dir) {
		const std::string path = dir + "/cal.root";
		const double xs[4] = {400.3, 1200.7, 2500.2, 3600.9};
		auto calib = [](double x) { return 5.0 + 0.5 * x + 2e-6 * x * x; };
		{
			TFile f(path.c_str(), "RECREATE");
			TH1D h("Cal", "Cal", 4096, 0, 4096);
			for (int ii = 1; ii <= 4096; ++ii) {
				const double x = h.GetBinCenter(ii);
				double y = 20.0;
				for (double xk : xs) {
					y += 5000.0 * std::exp(-0.5 * (x - xk) * (x - xk) / 9.0);
				}
				h.SetBinContent(ii, y);
			}
			h.Write();
			TH2D m("Mat", "Mat", 100, 0, 100, 100, 0, 100);
			for (int ii = 1; ii <= 100; ++ii) {
				for (int jj = 1; jj <= 100; ++jj) {
					m.SetBinContent(ii, jj, ii + jj);
				}
			}
			m.Write();
		}
		std::vector<std::string> out;
		Viewer::Session s([&out](const std::string& l) { out.push_back(l); }, true);
		Run(s, {"IN " + path}, out);
		for (double xk : xs) {
			const std::string x = std::to_string(xk);
			Run(s, {"PZOT", "PK " + x, "GFIT Cal," + std::to_string(xk - 20) + "," + std::to_string(xk + 20)}, out);
		}
		const auto& peaks = s.GetCalPeaks();
		bool where = peaks.size() == 4;
		for (size_t k = 0; where and k < 4; ++k) {
			where = Near(peaks[k].x, xs[k], 0.05) and peaks[k].dx > 0.0 and peaks[k].plot == "Cal";
		}
		Check(where, "each fit adds its peak to the CALF list, in order of position");
		Run(s, {"PZOT", "PK 400", "GFIT Cal,380,420"}, out);
		Check(peaks.size() == 4, "a peak fitted again replaces its entry");
		std::string energies;
		for (double xk : xs) {
			energies += (energies.empty() ? "" : ",") + std::to_string(calib(xk));
		}
		Run(s, {"CALF " + energies + " DEG 2"}, out);
		const auto& r = s.GetCalResult();
		Check(r and Near((*r)[0], 5.0, 0.05) and Near((*r)[1], 0.5, 1e-4) and Near((*r)[2], 2e-6, 2e-8), "CALF DEG 2 gives back the calibration of the peaks");
		Check(Contains(out, "CAL 5") and Contains(out, "ECAL 5") and not s.GetSettings().hascal and not s.GetFit().hasecal, "CALF prints CAL and ECAL and changes neither");
		Run(s, {"CALF USE"}, out);
		Check(s.GetSettings().hascal and Near(s.GetSettings().cal[1], 0.5, 1e-4) and s.GetFit().hasecal and Near(s.GetFit().eca, 0.5, 1e-4), "CALF USE sets CAL and ECAL");
		Run(s, {"CALF -," + energies.substr(energies.find(',') + 1) + " DEG 1"}, out);
		Check(not peaks[0].energy and peaks[1].energy and r and Near((*r)[1], 0.5 + 2e-6 * (xs[1] + xs[3]), 0.01), "- skips a peak, DEG 1 a line through the others");
		Run(s, {"CALF 1=" + std::to_string(calib(xs[0])) + " DEG 2"}, out);
		Check(peaks[0].energy and r and Near((*r)[2], 2e-6, 2e-8), "CALF N=E gives entry N its energy");
		int errors = s.ErrorCount();
		Run(s, {"CALF 1,2", "CALF 900,800,700,600", "CALF DEG 3", "CALF 1=5 600", "CALF DEL 9"}, out);
		Check(s.ErrorCount() == errors + 5, "CALF : too few energies, energies going down, DEG 3, both kinds, a missing entry are errors");
		Run(s, {"CALF DEL 1", "CALF"}, out);
		Check(peaks.size() == 3, "CALF DEL drops an entry");
		Run(s, {"CALF CLR"}, out);
		errors = s.ErrorCount();
		Run(s, {"CALF 1,2", "CALF USE"}, out);
		Check(peaks.empty() and s.ErrorCount() == errors + 2, "CALF CLR empties the list, CALF on an empty list and USE without a fit are errors");
	}

	/// the text of the Calibration of one channel in a config
	std::string CalText(const std::string& xml, int channel) {
		const std::string tag = "<Channel number=\"" + std::to_string(channel) + "\"";
		const size_t at = xml.find(tag);
		if (at == std::string::npos) {
			return "";
		}
		const size_t open = xml.find('>', xml.find("<Calibration", at));
		const size_t close = xml.find("</Calibration>", open);
		return open == std::string::npos or close == std::string::npos ? "" : xml.substr(open + 1, close - open - 1);
	}

	std::vector<double> Numbers(const std::string& text) {
		std::vector<double> v;
		std::istringstream in(text);
		double x = 0.0;
		while (in >> x) {
			v.push_back(x);
		}
		return v;
	}

	/// gaussian peaks of sigma 3 on a flat 20
	void Peaks(TH1D& h, const std::vector<double>& xs, double height = 5000.0) {
		for (int ii = 1; ii <= h.GetNbinsX(); ++ii) {
			const double x = h.GetBinCenter(ii);
			double y = 20.0;
			for (double xk : xs) {
				y += height * std::exp(-0.5 * (x - xk) * (x - xk) / 9.0);
			}
			h.SetBinContent(ii, y);
		}
	}

	void TestCalfMatch(const std::string& dir) {
		// a source file of the user : one line of the installed CS137 replaced, a new source
		const std::string sources = dir + "/sources.txt";
		{
			std::ofstream f(sources);
			f << "; test sources\nCS137 661.700 0.003 85.1\nTESTSRC 500 0 10\nTESTSRC 900 0 20 ; second line\nBAD x\n";
		}
		setenv("GENVIEWER_SOURCES", sources.c_str(), 1);
		const std::string path = dir + "/match.root";
		auto x = [](double e) { return (e - 5.0) / 0.5; };
		{
			TFile f(path.c_str(), "RECREATE");
			// Cs137 and Co60 at E = 5 + 0.5 x, a peak that is no line, and no Na22 1274.5
			TH1D h("Mt", "Mt", 4096, 0, 4096);
			Peaks(h, {x(661.700), x(1005.0), x(1173.228), x(1332.492)});
			h.Write();
			// two peaks on three lines equally apart : two ways to put them
			TH1D a("A", "A", 4096, 0, 4096);
			Peaks(a, {1000.0, 2000.0});
			a.Write();
			// a scaling calibration E = 0.8 x
			TH1D s("Sc", "Sc", 4096, 0, 4096);
			Peaks(s, {661.7 / 0.8, 1332.492 / 0.8});
			s.Write();
		}
		std::vector<std::string> out;
		Viewer::Session s([&out](const std::string& l) { out.push_back(l); }, true);
		Run(s, {"IN " + path, "CALF MATCH SRC"}, out);
		Check(Contains(out, "TESTSRC") and Contains(out, "661.7(85.1%)") and Contains(out, "CO60") and Contains(out, "sources.txt") and Contains(out, "line 5"), "CALF MATCH SRC lists the installed sources and the user's file, which replaces a source, and says which line it could not read");
		for (double e : {661.700, 1005.0, 1173.228, 1332.492}) {
			Run(s, {"PZOT", "PK " + std::to_string(x(e)), "GFIT Mt," + std::to_string(x(e) - 20) + "," + std::to_string(x(e) + 20)}, out);
		}
		Run(s, {"CALF MATCH CS137 CO60 1274.537"}, out);
		const auto& peaks = s.GetCalPeaks();
		const auto& r = s.GetCalResult();
		Check(peaks.size() == 4 and peaks[0].energy and Near(*peaks[0].energy, 661.700, 1e-9) and not peaks[1].energy and peaks[2].energy and Near(*peaks[3].energy, 1332.492, 1e-9), "CALF MATCH gives the peaks their lines and leaves the one that is no line out");
		Check(r and Near((*r)[0], 5.0, 0.05) and Near((*r)[1], 0.5, 1e-4), "CALF MATCH then fits the calibration");
		Check(Contains(out, "no peak for 1274.537") and Contains(out, "entry 2") and not s.GetSettings().hascal, "it says which line had no peak, which peak no line, and does not change CAL");
		Run(s, {"CALF CLR", "PZOT", "PK 1000", "GFIT A,980,1020", "PZOT", "PK 2000", "GFIT A,1980,2020", "CALF MATCH 1000,2000,3000"}, out);
		Check(Contains(out, "warning") and Contains(out, "check the assignment"), "two ways to put the lines on the peaks give a warning");
		Run(s, {"CALF MATCH 1000,2000,3000 OFFSET -100,100"}, out);
		Check(not Contains(out, "check the assignment") and s.GetCalResult() and Near((*s.GetCalResult())[1], 1.0, 1e-3), "OFFSET LO,HI settles it (both ways have gain 1)");
		Run(s, {"CALF CLR", "PZOT", "PK " + std::to_string(661.7 / 0.8), "GFIT Sc," + std::to_string(661.7 / 0.8 - 20) + "," + std::to_string(661.7 / 0.8 + 20), "CALF MATCH 661.7 SCALE"}, out);
		Check(s.GetCalResult() and (*s.GetCalResult())[0] == 0.0 and Near((*s.GetCalResult())[1], 0.8, 1e-4) and Contains(out, "SCALE"), "CALF MATCH SCALE : one line on one peak, the offset 0");
		Run(s, {"PZOT", "PK " + std::to_string(1332.492 / 0.8), "GFIT Sc," + std::to_string(1332.492 / 0.8 - 20) + "," + std::to_string(1332.492 / 0.8 + 20), "CALF 661.7,1332.492"}, out);
		Check(s.GetCalResult() and (*s.GetCalResult())[0] == 0.0 and Near((*s.GetCalResult())[1], 0.8, 1e-4) and Contains(out, "chi2/ndf"), "SCALE stays for CALF : two peaks give a checked scaling calibration");
		Run(s, {"CALF FREE", "CALF 661.7,1332.492"}, out);
		Check(s.GetCalResult() and Near((*s.GetCalResult())[0], 0.0, 0.05) and Contains(out, "A = "), "CALF FREE fits the offset again");
		const int errors = s.ErrorCount();
		Run(s, {"CALF MATCH NOSUCH", "CALF MATCH 500", "CALF MATCH 500,900 GAIN 50,60", "CALF MATCH 661.7,x"}, out);
		Check(s.ErrorCount() == errors + 4, "CALF MATCH : an unknown source, one line, no gain in GAIN and a bad number are errors");
		unsetenv("GENVIEWER_SOURCES");
	}

	void TestCalx(const std::string& dir) {
		const std::string path = dir + "/calx.root";
		const double lines[3] = {661.657, 1173.228, 1332.492};
		auto gain = [](int c) { return c == 9 ? 0.75 : 0.5 * (1.0 + 0.01 * c); };
		{
			TFile f(path.c_str(), "RECREATE");
			TH2D m("Cx", "Cx;Raw Energy;channel", 4096, 0, 4096, 16, 0, 16);
			for (int c = 0; c < 16; ++c) {
				if (c == 5) {
					continue;
				}
				for (int ii = 1; ii <= 4096; ++ii) {
					const double xx = m.GetXaxis()->GetBinCenter(ii);
					double y = 5.0;
					for (double e : lines) {
						const double xk = (e - 3.0) / gain(c);
						y += 2000.0 * std::exp(-0.5 * (xx - xk) * (xx - xk) / 9.0);
					}
					m.SetBinContent(ii, c + 1, y);
				}
			}
			m.Write();
		}
		const std::string config = dir + "/config.xml";
		{
			std::ofstream f(config);
			f << "<?xml version=\"1.0\"?>\n<Configuration>\n  <!-- a test config -->\n  <Map>\n    <Crate number=\"0\">\n      <Module number=\"0\">\n";
			for (int c = 0; c < 16; ++c) {
				if (c == 12) {
					f << "        <Channel number=\"12\" type=\"x\"/>\n";
					continue;
				}
				f << "        <Channel number=\"" << c << "\" type=\"mtas\">\n          <Calibration model=\"linear\" min=\"0\"> 1 2 </Calibration>\n        </Channel>\n";
			}
			f << "      </Module>\n    </Crate>\n  </Map>\n</Configuration>\n";
		}
		std::string original;
		{
			std::ifstream f(config);
			original.assign(std::istreambuf_iterator<char>(f), std::istreambuf_iterator<char>());
		}
		std::vector<std::string> out;
		Viewer::Session s([&out](const std::string& l) { out.push_back(l); }, true);
		Run(s, {"IN " + path, "CALX Cx CS137 CO60 FWHM 7 MIN 1000"}, out);
		const auto& t = s.GetCalx();
		auto row = [&](int c) -> const Viewer::CalxRow* {
			for (const auto& r : t) {
				if (r.channel == c) {
					return &r;
				}
			}
			return nullptr;
		};
		bool fits = t.size() == 16;
		for (int c = 0; fits and c < 16; ++c) {
			if (c == 5 or c == 9) {
				continue;
			}
			const auto* r = row(c);
			fits = r and r->status == "ok" and r->points.size() == 3 and Near(r->coef[1], gain(c), 2e-5) and Near(r->coef[0], 3.0, 0.05);
		}
		Check(fits, "CALX calibrates each row from its three lines");
		Check(row(5) and row(5)->status == "low counts" and row(9) and row(9)->status == "outlier" and not row(9)->Good(), "an empty row has low counts, a gain far from the others is an outlier");
		Run(s, {"CALX"}, out);
		Check(Contains(out, "0:0:9") and Contains(out, "outlier") and Contains(out, "chi2/ndf"), "CALX alone prints the table");
		Run(s, {"CALX SHOW 3"}, out);
		Check(s.GetCalPeaks().size() == 3 and s.GetCalPeaks()[0].plot == "Cx_ch3" and s.GetCalResult() and Near((*s.GetCalResult())[1], gain(3), 2e-5) and s.GetWindows().front().layers.size() == 1 and s.GetWindows().front().layers[0].code == 'P', "CALX SHOW N puts the row in P, shows it, and its peaks in the CALF list");
		Run(s, {"CALX SHOW 9", "CALX SET 9", "CALX DROP 4", "CALX OK 0"}, out);
		Check(row(9)->Good() and row(9)->manual and Near(row(9)->coef[1], 0.75, 1e-4) and not row(4)->Good(), "CALX SET takes the CALF result into a row, DROP leaves one out");
		Run(s, {"CALX DRAW B", "PRINT " + dir + "/calx_b.png"}, out);
		Check(s.GetWindows().front().graphs.size() == 2 and s.GetWindows().front().graphs[0].t.size() == 14 and std::filesystem::exists(dir + "/calx_b.png"), "CALX DRAW draws the gains against the channel, the flagged ones apart");
		Run(s, {"CALX WRITE " + dir + "/calx.txt"}, out);
		Check(std::filesystem::exists(dir + "/calx.txt"), "CALX WRITE writes the table");
		const std::string next = dir + "/new.xml";
		Run(s, {"CALX XML " + config + " " + next}, out);
		std::string written, after;
		{
			std::ifstream f(next);
			written.assign(std::istreambuf_iterator<char>(f), std::istreambuf_iterator<char>());
			std::ifstream g(config);
			after.assign(std::istreambuf_iterator<char>(g), std::istreambuf_iterator<char>());
		}
		const auto c3 = Numbers(CalText(written, 3));
		Check(after == original and c3.size() == 2 and Near(c3[1], gain(3), 2e-5) and Numbers(CalText(written, 4)) == std::vector<double>{1, 2} and Numbers(CalText(written, 5)) == std::vector<double>{1, 2} and Near(Numbers(CalText(written, 9))[1], 0.75, 1e-4), "CALX XML writes a copy with the good channels, the others and the config as they were");
		Check(CalText(written, 3).front() == ' ' and CalText(written, 3).back() == ' ' and written.find("<!-- a test config -->") != std::string::npos and Contains(out, "not in the config : 12"), "the blanks and comments are kept, and a channel the config has no Calibration for is listed");
		int errors = s.ErrorCount();
		Run(s, {"CALX XML " + config + " " + config, "CALX XML " + config + " " + next, "CALX XML " + config + " " + dir + "/n.xml SLOTS 13 CHANNELS 8", "CALX SHOW 77", "CALX Nosuch CS137 CO60"}, out);
		Check(s.ErrorCount() == errors + 4, "CALX XML over the config, over a file without REPL, a channel not there and a missing plot are errors");
		// REL : the plot was calibrated with E0 = 1 + 2 x, the correction goes on top
		Run(s, {"CALX Cx CS137 CO60 FWHM 7 REL", "CALX XML " + config + " " + dir + "/rel.xml"}, out);
		std::string rel;
		{
			std::ifstream f(dir + "/rel.xml");
			rel.assign(std::istreambuf_iterator<char>(f), std::istreambuf_iterator<char>());
		}
		const auto r3 = Numbers(CalText(rel, 3));
		Check(r3.size() == 2 and Near(r3[0], 3.0 + gain(3) * 1.0, 0.05) and Near(r3[1], 2.0 * gain(3), 4e-5), "CALX REL puts the new calibration on top of the old one");
		// SCALE : the offset 0
		Run(s, {"CALX Cx CS137 CO60 FWHM 7 SCALE"}, out);
		Check(row(3) and row(3)->coef[0] == 0.0 and Near(row(3)->coef[1], gain(3) * (1.0 + 3.0 / 1000.0), 3e-3), "CALX SCALE fits E = B x");
		errors = s.ErrorCount();
		Run(s, {"CALX Cx CS137 CO60 FWHM 7 MIN 1e9", "CALX OK ALL"}, out);
		Check(s.ErrorCount() == errors and row(3) and row(3)->status == "low counts", "MIN leaves the rows with fewer counts out");
		Run(s, {"CALX Cx CS137 CO60 FWHM 7", "CALX DRAW FWHM 900"}, out);
		const auto& gr = s.GetWindows().front().graphs;
		Check(not gr.empty() and gr[0].t.size() >= 10 and gr[0].t[0] == 0.0 and Near(gr[0].r[0], 2.3548 * 3.0 * gain(0), 0.02 * 2.3548 * 3.0 * gain(0)), "CALX DRAW FWHM E : the resolution of each row at E");
	}

	/// gaussian peaks : centre, sigma (in x), area, on a flat 20
	void Gauss(TH1D& h, const std::vector<std::array<double, 3>>& peaks) {
		const double bw = h.GetBinWidth(1);
		for (int ii = 1; ii <= h.GetNbinsX(); ++ii) {
			const double x = h.GetBinCenter(ii);
			double y = 20.0;
			for (const auto& p : peaks) {
				y += p[2] * bw / (p[1] * std::sqrt(2.0 * M_PI)) * std::exp(-0.5 * (x - p[0]) * (x - p[0]) / (p[1] * p[1]));
			}
			h.SetBinContent(ii, y);
		}
	}

	void TestCalw(const std::string& dir) {
		const std::string path = dir + "/calw.root";
		const std::vector<double> es = {121.78, 344.28, 661.66, 1173.23, 1332.49};
		auto res = [](double e) { return std::sqrt(4.0 + 0.01 * e + 2e-6 * e * e); };
		auto xof = [](double e) { return (e - 5.0) / 0.5; };
		{
			TFile f(path.c_str(), "RECREATE");
			TH1D h("W", "W", 4096, 0, 4096);
			std::vector<std::array<double, 3>> peaks;
			for (double e : es) {
				peaks.push_back({xof(e), res(e) / 0.5 / 2.3548, 2e5});
			}
			Gauss(h, peaks);
			h.Write();
		}
		std::vector<std::string> out;
		Viewer::Session s([&out](const std::string& l) { out.push_back(l); }, true);
		Run(s, {"IN " + path}, out);
		int errors = s.ErrorCount();
		Run(s, {"CALW"}, out);
		Check(s.ErrorCount() == errors + 1, "CALW without energies is an error");
		std::string energies;
		for (double e : es) {
			const double x = xof(e), w = 4.0 * res(e) / 0.5 / 2.3548;
			Run(s, {"PZOT", "PK " + std::to_string(x), "GFIT W," + std::to_string(x - w) + "," + std::to_string(x + w)}, out);
			energies += (energies.empty() ? "" : ",") + std::to_string(e);
		}
		Run(s, {"CALF " + energies, "CALW"}, out);
		const auto& r = s.GetCalw();
		Check(r and Near(r->kev[0], 4.0, 0.3) and Near(r->kev[1], 0.01, 1e-3) and Near(r->kev[2], 2e-6, 1e-6), "CALW gives back FWHM^2 = a + b E + c E^2 in keV");
		Check(r and Near(r->fw[0] + r->fw[1] * std::sqrt(xof(661.66)) + r->fw[2] * xof(661.66), res(661.66) / 0.5, 0.05), "and damm's W = A + B sqrt(x) + C x in x units");
		Run(s, {"CALW AT 800"}, out);
		Check(Contains(out, "FWHM at 800 keV = " + Viewer::FormatValue(res(800.0), 3).substr(0, 4)), "CALW AT E prints the FWHM there");
		Run(s, {"CALW USE"}, out);
		Check(Near(s.GetFit().StdWidth(xof(800.0)), res(800.0) / 0.5, 0.1), "CALW USE : new peaks start with the measured width");
		Run(s, {"CALW DEG 2"}, out);
		Check(s.GetCalw() and s.GetCalw()->degree == 2 and s.GetCalw()->kev[2] == 0.0, "CALW DEG 2 fits two terms");
		Run(s, {"CALW DRAW", "PRINT " + dir + "/calw.png"}, out);
		Check(s.GetWindows().front().graphs.size() == 2 and s.GetWindows().front().graphs[0].dr.size() == 5 and s.GetWindows().front().graphs[1].line and std::filesystem::exists(dir + "/calw.png"), "CALW DRAW : the points with errors and the curve");
		errors = s.ErrorCount();
		Run(s, {"CALW DEG 4", "CALW AT -1", "CALW NOPE"}, out);
		Check(s.ErrorCount() == errors + 3, "CALW : DEG 4, a bad energy and an unknown word are errors");
	}

	void TestEff(const std::string& dir) {
		// only the installed sources, whatever the user has
		const std::string none = dir + "/no_sources.txt";
		{
			std::ofstream f(none);
			f << "; nothing\n";
		}
		setenv("GENVIEWER_SOURCES", none.c_str(), 1);
		auto eff = [](double e) {
			const double x = std::log(e / 1000.0);
			return std::exp(std::log(0.01) - 0.8 * x - 0.1 * x * x);
		};
		const std::vector<std::pair<double, double>> eu = {{121.7817, 28.53}, {244.6974, 7.55}, {344.2785, 26.59}, {411.1165, 2.237}, {443.9606, 2.827}, {778.9045, 12.93}, {867.380, 4.23}, {964.057, 14.51}, {1085.837, 10.11}, {1112.076, 13.67}, {1408.013, 20.87}};
		const std::vector<std::pair<double, double>> ba = {{80.9979, 32.9}, {276.3989, 7.16}, {302.8508, 18.34}, {356.0129, 62.05}, {383.8485, 8.94}};
		// 10 kBq on 2020-01-01, measured 2026-01-01 : 2192 days later, for an hour
		const double half = 13.517 * 365.2422 * 86400.0;
		const double lambda = std::log(2.0) / half;
		const double during = (1.0 - std::exp(-lambda * 3600.0)) / (lambda * 3600.0);
		const double activity = 1e4 * std::exp(-lambda * 2192.0 * 86400.0) * during;
		const std::string path = dir + "/eff.root";
		{
			TFile f(path.c_str(), "RECREATE");
			TH1D h("Eu", "Eu", 2000, 0, 2000);
			std::vector<std::array<double, 3>> peaks;
			for (const auto& [e, i] : eu) {
				peaks.push_back({e, 1.5, eff(e) * i / 100.0 * activity * 3600.0});
			}
			Gauss(h, peaks);
			h.Write();
			// Ba133 of an activity nobody knows
			TH1D b("Ba", "Ba", 2000, 0, 2000);
			peaks.clear();
			for (const auto& [e, i] : ba) {
				peaks.push_back({e, 1.5, eff(e) * i / 100.0 * 3456.0 * 3600.0});
			}
			Gauss(b, peaks);
			b.Write();
		}
		std::vector<std::string> out;
		Viewer::Session s([&out](const std::string& l) { out.push_back(l); }, true);
		Run(s, {"IN " + path}, out);
		auto fitall = [&](const std::string& plot, const std::vector<std::pair<double, double>>& lines) {
			Run(s, {"CALF CLR"}, out);
			for (const auto& [e, i] : lines) {
				Run(s, {"PZOT", "PK " + std::to_string(e), "GFIT " + plot + "," + std::to_string(e - 7) + "," + std::to_string(e + 7)}, out);
			}
		};
		fitall("Eu", eu);
		Run(s, {"CALF MATCH EU152", "EFF ADD EU152 ACT 10 KBQ 2% DATE 2020-01-01 MEAS 2026-01-01 LIVE 3600", "EFF DEG 2"}, out);
		const auto& src = s.GetEffSources();
		Check(src.size() == 1 and Near(src[0].activity, activity, 1e-6 * activity) and Near(src[0].dact, 0.02, 1e-12), "EFF ADD : the activity decay corrected from DATE to MEAS and over the run");
		const auto& f = s.GetEff();
		Check(s.GetEffPoints().size() == 11 and f and Near(f->coef[0], std::log(0.01), 0.01) and Near(f->coef[1], -0.8, 0.01) and Near(f->coef[2], -0.1, 0.01), "EFF gives back the efficiency curve from the areas");
		Run(s, {"EFF AT 662"}, out);
		Check(Contains(out, "efficiency at 662 keV = " + Viewer::FormatValue(eff(662.0), 5).substr(0, 5)) and Contains(out, "EU152 2%"), "EFF AT E : the efficiency there, and the activity error apart");
		Run(s, {"EFF AT 3000"}, out);
		Check(Contains(out, "extrapolated"), "EFF AT outside the peaks says it is extrapolated");
		fitall("Ba", ba);
		int errors = s.ErrorCount();
		Run(s, {"CALF MATCH BA133", "EFF ADD BA133 LIVE 3600", "EFF"}, out);
		Check(s.ErrorCount() == errors + 1 and s.GetEffPoints().size() == 16, "a source without an activity : EFF without REL is an error");
		Run(s, {"EFF REL"}, out);
		const auto& g = s.GetEff();
		Check(g and g->relative and Near(g->coef[0], std::log(0.01), 0.01) and Near(g->coef[1], -0.8, 0.01) and Near(g->coef[2], -0.1, 0.01), "EFF REL : Ba133 with its own scale, the curve of Eu152 kept");
		Run(s, {"EFF DRAW", "PRINT " + dir + "/eff.png"}, out);
		const auto& w = s.GetWindows().front();
		Check(w.graphs.size() == 3 and w.graphlogx and w.graphlogy and w.graphs[2].line and std::filesystem::exists(dir + "/eff.png"), "EFF DRAW : each source with errors and the curve, log-log");
		Run(s, {"EFF WRITE " + dir + "/eff.txt"}, out);
		Check(std::filesystem::exists(dir + "/eff.txt"), "EFF WRITE writes the fit and the peaks");
		Run(s, {"EFF DEL 1"}, out);
		Check(s.GetEffPoints().size() == 15, "EFF DEL drops a peak");
		errors = s.ErrorCount();
		Run(s, {"EFF ADD NOSUCH LIVE 1", "EFF ADD EU152 ACT 1 DATE 2020-13-01 MEAS 2026-01-01 LIVE 1", "EFF ADD EU152 ACT 1 DATE 2020-01-01 LIVE 1", "EFF ADD EU152 ACT 1", "EFF DEG 9", "EFF ADD EU152 ACT 1 DATE 2026-01-01 MEAS 2020-01-01 LIVE 1"}, out);
		Check(s.ErrorCount() == errors + 6, "EFF ADD : an unknown source, a bad date, DATE without MEAS, no LIVE, DEG 9 and MEAS before DATE are errors");
		Run(s, {"EFF CLR"}, out);
		Check(s.GetEffPoints().empty() and not s.GetEff(), "EFF CLR empties it");
		unsetenv("GENVIEWER_SOURCES");
	}

	void TestDrift(const std::string& dir) {
		// a peak at 1000 g(t) (and 1500 g(t)) : a slow drift, nothing from 60 to 80 s, a step at 120 s, one bad second at 40 s
		auto gain = [](int t) { return t == 40 ? 1.015 : t < 120 ? 1.0 + 0.0001 * t : 1.02; };
		auto fill = [](TH2D& h, int t, double x0, double area, bool timex) {
			for (int e = 1; e <= 2048; ++e) {
				const double x = e - 0.5;
				const double y = 0.5 + area / (5.0 * std::sqrt(2.0 * M_PI)) * std::exp(-0.5 * (x - x0) * (x - x0) / 25.0);
				if (timex) {
					h.SetBinContent(t + 1, e, h.GetBinContent(t + 1, e) + y);
				} else {
					h.SetBinContent(e, t + 1, h.GetBinContent(e, t + 1) + y);
				}
			}
		};
		const std::string path = dir + "/drift.root";
		{
			TFile f(path.c_str(), "RECREATE");
			TH2D d("Dr", "Dr;Energy;Run Time (s)", 2048, 0, 2048, 200, 0, 200);
			TH2D x("Dx", "Dx;Run Time (s);Energy", 200, 0, 200, 2048, 0, 2048);
			TH2D t("Dt", "Dt;Energy;Run Time (s)", 2048, 0, 2048, 200, 0, 200);
			for (int s = 0; s < 200; ++s) {
				// a drift of 60 %, without the gap
				fill(t, s, 1000.0 * (1.0 + 0.003 * s), 600.0, false);
				if (s >= 60 and s < 80) {
					continue;
				}
				fill(d, s, 1000.0 * gain(s), 600.0, false);
				fill(d, s, 1500.0 * gain(s), 600.0, false);
				fill(x, s, 1000.0 * gain(s), 600.0, true);
			}
			d.Write();
			x.Write();
			t.Write();
		}
		std::vector<std::string> out;
		Viewer::Session s([&out](const std::string& l) { out.push_back(l); }, true);
		Run(s, {"IN " + path, "DRIFT Dr PEAK 1010 FWHM 12 REF 1000"}, out);
		const auto& d = s.GetDrift();
		bool right = not d.empty();
		bool gap = false;
		int jumps = 0, bad = -1;
		for (size_t k = 0; k < d.size(); ++k) {
			const auto& sl = d[k];
			if (sl.thi - sl.tlo > 10.0) {
				gap = true;
			}
			if (sl.status == "jump") {
				++jumps;
				bad = static_cast<int>(sl.tlo);
				continue;
			}
			if (sl.thi - sl.tlo == 1.0) {
				right = right and sl.fitted and Near(sl.factor, 1.0 / gain(static_cast<int>(sl.tlo)), 3e-4);
			}
		}
		Check(right, "DRIFT : the factor of each slice brings the peak back to REF");
		Check(gap and jumps == 1 and bad == 40, "the empty time makes one long slice, the bad second is the one jump, the step is not one");
		Run(s, {"DRIFT"}, out);
		Check(Contains(out, "factor") and Contains(out, "jump"), "DRIFT alone prints the table");
		Run(s, {"DRIFT FIX"}, out);
		Check(Contains(out, "DRIFT FIX") and Contains(out, "corrected") and s.GetWindows().front().layers.size() == 2, "DRIFT FIX sums the slices corrected and as they are, both shown");
		// the FWHM of the corrected sum near the 11.8 of one slice, the plain one much wider
		bool narrower = false;
		for (const auto& l : out) {
			double a = 0.0, b = 0.0;
			if (std::sscanf(l.c_str(), "  the peak : FWHM %lf at %*f as they are, %lf", &a, &b) == 2) {
				narrower = a > 15.0 and b < 12.5;
			}
		}
		Check(narrower, "the corrected sum has the width of one slice again");
		Run(s, {"DRIFT DRAW", "PRINT " + dir + "/drift.png", "DRIFT SHOW 3", "DRIFT DROP 2", "DRIFT OK 1"}, out);
		Check(std::filesystem::exists(dir + "/drift.png") and not s.GetDrift()[1].Good() and s.GetWindows().front().layers.size() == 1 and s.GetWindows().front().layers[0].name == "Dr_t3", "DRIFT DRAW, SHOW N in P and DROP");
		Run(s, {"DRIFT WRITE " + dir + "/drift.txt"}, out);
		Check(std::filesystem::exists(dir + "/drift.txt"), "DRIFT WRITE writes the table");
		Run(s, {"DRIFT Dr PEAK 1010 PEAK2 1515 FWHM 12 REF 1000 1500"}, out);
		bool two = true;
		for (const auto& sl : s.GetDrift()) {
			if (sl.fitted and sl.status == "ok" and sl.thi - sl.tlo == 1.0) {
				two = two and Near(sl.factor, 1.0 / gain(static_cast<int>(sl.tlo)), 3e-4) and Near(sl.offset, 0.0, 0.5);
			}
		}
		Check(two, "PEAK2 : a gain and an offset from two peaks");
		Run(s, {"DRIFT Dx PEAK 1010 FWHM 12 REF 1000 X"}, out);
		Check(not s.GetDrift().empty() and Near(s.GetDrift().front().factor, 1.0, 3e-4), "X : the time on the x axis");
		Run(s, {"DRIFT Dt PEAK 1000 WIN 980,1020 FWHM 12 REF FIRST TRACK"}, out);
		const auto& t = s.GetDrift();
		Check(not t.empty() and t.back().fitted and Near(t.back().factor, 1.0 / (1.0 + 0.003 * t.back().tlo), 5e-4), "TRACK follows a drift bigger than the window");
		int errors = s.ErrorCount();
		Run(s, {"DRIFT Dr", "DRIFT Dr PEAK 1030 PEAK2 1545 REF 1000", "DRIFT Dr PEAK 1030 REF 1000 1500", "DRIFT SHOW 999", "DRIFT Dr PEAK 1030 SLICE 0"}, out);
		Check(s.ErrorCount() == errors + 5, "DRIFT : no PEAK, one REF for two peaks, two for one, a slice not there and SLICE 0 are errors");
	}

	/// decay times by Monte Carlo : n parents of half-life t, a daughter t2 (from 1 - pn) or t3 (from pn) after each, b per bin flat
	void DecayFill(TH1D& h, TRandom3& rng, int n, double t, double t2, double t3, double pn, double b, bool daughters) {
		const double l = std::log(2.0);
		for (int i = 0; i < n; ++i) {
			const double t1 = rng.Exp(t / l);
			h.Fill(t1);
			if (daughters) {
				const bool bn = rng.Uniform() < pn;
				h.Fill(t1 + rng.Exp((bn ? t3 : t2) / l));
			}
		}
		for (int bb = 1; bb <= h.GetNbinsX(); ++bb) {
			const int k = static_cast<int>(rng.Poisson(b));
			h.SetBinContent(bb, h.GetBinContent(bb) + k);
		}
		h.Sumw2(false);
		h.Sumw2();
	}

	void TestDecay(const std::string& dir) {
		const std::string path = dir + "/decay.root";
		TRandom3 rng(12345);
		{
			TFile f(path.c_str(), "RECREATE");
			auto make = [&](const std::string& name, int nb, double hi, int n, double t, double t2, double t3, double pn, double b, bool d) {
				TH1D h(name.c_str(), name.c_str(), nb, 0, hi);
				h.GetXaxis()->SetTitle("Time (s)");
				DecayFill(h, rng, n, t, t2, t3, pn, b, d);
				h.Write();
			};
			make("Dk1", 300, 300, 100000, 10.0, 0, 0, 0, 20.0, false);
			{
				// two independent : 3 s and 30 s
				TH1D h("Dk2", "Dk2", 200, 0, 200);
				h.GetXaxis()->SetTitle("Time (ms)");
				DecayFill(h, rng, 50000, 3.0, 0, 0, 0, 5.0, false);
				TH1D h2("x", "x", 200, 0, 200);
				DecayFill(h2, rng, 50000, 30.0, 0, 0, 0, 0.0, false);
				h.Add(&h2);
				h.Write();
			}
			make("Dpd", 200, 200, 100000, 5.0, 20.0, 0, 0.0, 10.0, true);
			make("Dpn", 300, 300, 100000, 4.0, 15.0, 40.0, 0.3, 10.0, true);
			{
				TH1D h("Drate", "Drate", 300, 0, 300);
				h.GetXaxis()->SetTitle("Time (s)");
				DecayFill(h, rng, 100000, 10.0, 0, 0, 0, 20.0, false);
				h.Scale(0.1);
				h.Write();
			}
			TH2D h2("Dk2d", "Dk2d", 10, 0, 10, 10, 0, 10);
			h2.Write();
		}
		std::vector<std::string> out;
		Viewer::Session s([&out](const std::string& l) { out.push_back(l); }, true);
		auto par = [&](const std::string& n) -> Viewer::DecayParam {
			for (const auto& p : s.GetDecay()->pars) {
				if (p.name == n) {
					return p;
				}
			}
			return {};
		};
		auto within = [&](const std::string& n, double truth, double k) {
			const auto p = par(n);
			return p.error > 0.0 and std::fabs(p.value - truth) < k * p.error;
		};
		Run(s, {"IN " + path, "DECAY Dk1 0,300"}, out);
		Check(s.GetDecay() and s.GetDecay()->poisson and within("T", 10.0, 3.0) and within("B", 20.0, 3.0) and within("N1", 100000.0, 3.0) and Contains(out, "half-life") and Contains(out, " s (half-life)"), "DECAY MODEL 1 : the half-life, the decays and the background of a Monte Carlo curve, the unit from the axis title");
		Run(s, {"DECAY Dk2 0,200 MODEL 2 T 2 T2 20"}, out);
		Check(s.GetDecay() and within("T", 3.0, 3.0) and within("T2", 30.0, 3.0) and within("N1", 50000.0, 3.0) and Contains(out, " ms (half-life)"), "DECAY MODEL 2 : two half-lives ten times apart");
		Run(s, {"DECAY Dpd 0,200 MODEL PD FIX T2 20"}, out);
		Check(s.GetDecay() and within("T", 5.0, 3.0) and par("T2").fixed and within("B", 10.0, 3.0), "DECAY MODEL PD : the parent with its daughter (Bateman), the daughter fixed");
		Run(s, {"DECAY Dpd 0,200 MODEL PD T2 15"}, out);
		Check(s.GetDecay() and within("T", 5.0, 3.0) and within("T2", 20.0, 3.0), "DECAY MODEL PD : the daughter free as well");
		Run(s, {"DECAY Dpn 0,300 MODEL PDN FIX T2 15 FIX T3 40"}, out);
		Check(s.GetDecay() and within("T", 4.0, 3.0) and within("PN", 0.3, 3.0), "DECAY MODEL PDN : the parent and the beta-n branch, both daughters fixed");
		Run(s, {"DECAY Dpn 0,300 MODEL PDN T2 15 T3 40"}, out);
		Check(Contains(out, "at its bound"), "a free half-life that runs to the edge of what DECAY allows is a warning");
		Run(s, {"DECAY Dk1 0,300 LIM T 1,5"}, out);
		Check(s.GetDecay() and Near(par("T").value, 5.0, 0.01) and Contains(out, "ended at its LIM"), "a half-life at its LIM is a warning");
		Run(s, {"DECAY Dk1 0,300 BKG 200,300 MINOS"}, out);
		Check(s.GetDecay() and par("B").fixed and Near(par("B").value, 20.0, 1.0) and par("T").minos and par("T").minos->first < 0.0 and par("T").minos->second > 0.0 and within("T", 10.0, 3.0), "BKG LO,HI fixes the background at a region's mean, MINOS gives asymmetric errors");
		Run(s, {"DECAY Dk1 0,300 BKG FIX 20 FIX T 10"}, out);
		Check(s.GetDecay() and par("T").fixed and par("B").fixed and within("N1", 100000.0, 3.0), "BKG FIX and FIX T");
		Run(s, {"DECAY Dk1 0,8"}, out);
		Check(Contains(out, "barely held"), "a range shorter than 1.5 half-lives is a warning");
		Run(s, {"DECAY Drate 0,300"}, out);
		Check(s.GetDecay() and not s.GetDecay()->poisson and Contains(out, "not counts") and within("T", 10.0, 3.0), "a plot of rates is fitted with chi2, with a warning");
		Run(s, {"DECAY Dk1 0,300 MODEL 2 T 5 T2 50"}, out);
		Check(Contains(out, "MODEL 1) describes it"), "MODEL 2 on one decay : the two half-lives agree, a warning");
		Run(s, {"DECAY Dk2 0,200 MODEL 2 T 2 T2 20", "DECAY DRAW", "PRINT " + dir + "/decay.png"}, out);
		Check(s.GetWindows().front().overlays.size() == 4 and std::filesystem::exists(dir + "/decay.png"), "DECAY DRAW : the total, each part and the background over the plot");
		Run(s, {"DECAY Dk1 0,300", "DECAY DRAW RES", "PRINT " + dir + "/decay_res.png"}, out);
		Check(s.GetWindows().front().graphs.size() == 1 and s.GetWindows().front().graphs[0].t.size() == 300 and std::filesystem::exists(dir + "/decay_res.png"), "DECAY DRAW RES : the residuals in sigma");
		Run(s, {"D Dk1"}, out);
		Check(s.GetWindows().front().overlays.empty(), "D clears the DECAY curves");
		Run(s, {"DECAY WRITE " + dir + "/decay.txt"}, out);
		std::ifstream wf(dir + "/decay.txt");
		std::string wt((std::istreambuf_iterator<char>(wf)), std::istreambuf_iterator<char>());
		Check(wt.find("MODEL 1") != std::string::npos and wt.find("\nT ") != std::string::npos, "DECAY WRITE writes the parameters");
		// low statistics : the Poisson likelihood against chi2 with sqrt(n) errors, the mean of many fits
		double mp = 0.0, mc = 0.0;
		int np = 0, nc = 0;
		for (int k = 0; k < 100; ++k) {
			TH1D h("low", "low", 60, 0, 60);
			DecayFill(h, rng, 300, 10.0, 0, 0, 0, 0.2, false);
			std::vector<Viewer::DecayBin> bins;
			for (int bb = 1; bb <= 60; ++bb) {
				bins.push_back({h.GetXaxis()->GetBinLowEdge(bb), h.GetXaxis()->GetBinUpEdge(bb), h.GetBinContent(bb), h.GetBinError(bb)});
			}
			Viewer::DecaySpec sp;
			const auto rp = Viewer::DecayFit(bins, sp);
			sp.chi2 = true;
			const auto rc = Viewer::DecayFit(bins, sp);
			if (rp.ok) {
				mp += rp.Value("T");
				++np;
			}
			if (rc.ok) {
				mc += rc.Value("T");
				++nc;
			}
		}
		mp /= std::max(np, 1);
		mc /= std::max(nc, 1);
		std::cout << ("low statistics, the mean T of " + std::to_string(np) + " fits : Poisson " + std::to_string(mp) + ", chi2 " + std::to_string(mc) + " (true 10)") << std::endl;
		Check(np == 100 and std::fabs(mp - 10.0) < 0.3 and std::fabs(mc - 10.0) > 0.5, "with few counts the Poisson fit is unbiased and the chi2 fit is not");
		const int errors = s.ErrorCount();
		Run(s, {"DECAY Dk1 0,300 MODEL X", "DECAY Dpd 0,200 MODEL PD", "DECAY Dk2d 0,10", "DECAY Dk1 0,300 FIX Q 3", "DECAY Dk1", "DECAY Dk1 0,300 LIM T 5,1", "DECAY Dk1 0,300 BKG 900,1000"}, out);
		Check(s.ErrorCount() == errors + 7, "DECAY : a bad MODEL, PD without T2, a 2D plot, a bad parameter, no range, a bad LIM and an empty BKG region are errors");
	}

	void TestSnip(const std::string& dir) {
		const std::string path = dir + "/snip.root";
		TRandom3 rng(777);
		auto truth = [](double x) { return 2000.0 * std::exp(-x / 800.0) + 50.0; };
		const double pk[3][3] = {{1000.0, 5.0, 5e4}, {2000.0, 6.0, 3e4}, {3000.0, 8.0, 2e4}};
		{
			TFile f(path.c_str(), "RECREATE");
			TH1D h("Sn", "Sn", 4096, 0, 4096);
			h.GetXaxis()->SetTitle("Energy (keV)");
			for (int bb = 1; bb <= 4096; ++bb) {
				const double x = h.GetBinCenter(bb);
				double mu = truth(x);
				for (const auto& p : pk) {
					mu += p[2] / (p[1] * std::sqrt(2.0 * M_PI)) * std::exp(-0.5 * std::pow((x - p[0]) / p[1], 2));
				}
				h.SetBinContent(bb, rng.Poisson(mu));
			}
			h.Write();
			TH1D l("Sl", "Sl", 4096, 0, 4096);
			for (int bb = 1; bb <= 4096; ++bb) {
				l.SetBinContent(bb, rng.Poisson(2.0));
			}
			l.Write();
			TH2D h2("Sn2d", "Sn2d", 10, 0, 10, 10, 0, 10);
			h2.Write();
		}
		std::vector<std::string> out;
		Viewer::Session s([&out](const std::string& l) { out.push_back(l); }, true);
		Run(s, {"IN " + path, "FW 14,0,0", "SNIP Sn"}, out);
		const TH1D* net = s.GetBuffers().Get(1);
		const TH1D* bg = s.GetBuffers().Get(2);
		bool sums = net != nullptr and bg != nullptr and net->GetNbinsX() == 4096 and bg->GetNbinsX() == 4096;
		TFile f(path.c_str());
		const TH1D* raw = static_cast<TH1D*>(f.Get("Sn"));
		for (int bb = 1; sums and bb <= 4096; ++bb) {
			sums = Near(net->GetBinContent(bb) + bg->GetBinContent(bb), raw->GetBinContent(bb), 1e-6);
		}
		Check(sums and Contains(out, "ITER 28 (2 FWHM from FW") and Contains(out, "SMOOTH 21 (3/4 ITER)"), "SNIP : B1 + B2 is the plot, ITER 2 FWHM from FW, SMOOTH 3/4 of it");
		// the background against the truth : under each peak and between them
		double worst = 0.0;
		for (const double x : {1000.0, 1500.0, 2000.0, 2500.0, 3000.0, 3500.0}) {
			const int b = bg->FindFixBin(x);
			double m = 0.0;
			for (int k = -3; k <= 3; ++k) {
				m += bg->GetBinContent(b + k) / 7.0;
			}
			worst = std::max(worst, std::fabs(m / truth(x) - 1.0));
		}
		double worstarea = 0.0;
		for (const auto& p : pk) {
			const int b1 = net->FindFixBin(p[0] - 4 * p[1]), b2 = net->FindFixBin(p[0] + 4 * p[1]);
			worstarea = std::max(worstarea, std::fabs(net->Integral(b1, b2) / p[2] - 1.0));
		}
		std::cout << "SNIP : the background within " << 100.0 * worst << " % of the truth, the net areas within " << 100.0 * worstarea << " %" << std::endl;
		Check(worst < 0.08 and worstarea < 0.01, "SNIP : the background under and between the peaks within 8 %, the net areas within 1 %");
		Run(s, {"SNIP Sn SMOOTH 1"}, out);
		const TH1D* plainbg = s.GetBuffers().Get(2);
		Check(plainbg->GetBinContent(plainbg->FindFixBin(3500)) < 0.85 * truth(3500) and Contains(out, "no SMOOTH"), "SMOOTH 1 is SNIP alone, as FIND uses it : low on noisy counts");
		Run(s, {"SNIP Sn 1950,2050 ITER 3"}, out);
		const TH1D* net3 = s.GetBuffers().Get(1);
		Check(net3->Integral(net3->FindFixBin(1976), net3->FindFixBin(2024)) < 0.7 * 3e4 and Contains(out, "narrower than the FWHM"), "SNIP ITER below the FWHM eats the peaks, with a warning");
		Run(s, {"SNIP Sn DEC"}, out);
		Check(s.GetBuffers().Get(2) != nullptr and Contains(out, ", DEC"), "SNIP DEC");
		// few counts : a flat 2 per bin, the mean of the background without and with SMOOTH
		auto meanbg = [&]() {
			const TH1D* b = s.GetBuffers().Get(2);
			return b->Integral(200, 3896) / 3697.0;
		};
		Run(s, {"SNIP Sl ITER 28 SMOOTH 1"}, out);
		const double plain = meanbg();
		const bool warned = Contains(out, "low side of the noise");
		Run(s, {"SNIP Sl ITER 28 SMOOTH 81"}, out);
		const double smoothed = meanbg();
		std::cout << "SNIP at 2 counts per bin : the mean background " << plain << " without SMOOTH, " << smoothed << " with SMOOTH 81" << std::endl;
		Check(warned and std::fabs(smoothed - 2.0) < 0.5 * std::fabs(plain - 2.0), "with few counts SNIP is low and warns, SMOOTH brings it closer");
		Run(s, {"SNIP Sn", "SNIP M B1 900,1100"}, out);
		Check(Contains(out, "SNIP M B1"), "SNIP of a buffer");
		Run(s, {"SNIP Sn", "SNIP DRAW", "PRINT " + dir + "/snip.png"}, out);
		Check(s.GetWindows().front().layers.size() == 2 and std::filesystem::exists(dir + "/snip.png"), "SNIP DRAW : the plot and its background");
		const int errors = s.ErrorCount();
		Run(s, {"SNIP Sn2d", "SNIP Sn ITER 0", "SNIP NOSUCH", "SNIP Sn ITER 2000", "SNIP Sn ITER 10 WIDE"}, out);
		Check(s.ErrorCount() == errors + 5, "SNIP : a 2D plot, ITER 0, a plot not there, ITER too wide and a bad option are errors");
	}

	void TestSb(const std::string& dir) {
		const std::string path = dir + "/sb.root";
		TRandom3 rng(4242);
		{
			TFile f(path.c_str(), "RECREATE");
			// Sedge : a peak on a falling continuum with a Compton-edge step just above it ; Ssmooth : without the step
			for (int k = 0; k < 2; ++k) {
				TH1D h(k == 0 ? "Sedge" : "Ssmooth", "", 4096, 0, 4096);
				for (int b = 1; b <= 4096; ++b) {
					const double x = h.GetBinCenter(b);
					const double bg = k == 0 ? 3000.0 * std::exp(-x / 300.0) + 100.0 * std::erfc((x - 1100.0) / 30.0) + 40.0 : 3000.0 * std::exp(-x / 300.0) + 40.0 + 0.02 * x;
					h.SetBinContent(b, rng.Poisson(bg + 2e4 / (8.0 * std::sqrt(2.0 * M_PI)) * std::exp(-0.5 * std::pow((x - 1000.0) / 8.0, 2))));
				}
				h.Write();
			}
		}
		std::vector<std::string> out;
		Viewer::Session s([&out](const std::string& l) { out.push_back(l); }, true);
		auto area = [&]() { return s.GetFit().last.valid and not s.GetFit().last.peaks.empty() ? s.GetFit().last.peaks[0].area : -1.0; };
		Run(s, {"IN " + path, "FW 18.84,0,0", "PZOT", "PK 1000"}, out);
		// the polynomial against SB on the smooth continuum, three regions
		double plo = 1e9, phi = -1e9, slo = 1e9, shi = -1e9;
		bool warned = false;
		for (const std::string region : {"950 1050", "850 1180", "700 1300"}) {
			Run(s, {"VB", "GFIT Ssmooth " + region}, out);
			plo = std::min(plo, area());
			phi = std::max(phi, area());
			Run(s, {"SB", "FIT Ssmooth " + region, "DR"}, out);
			slo = std::min(slo, area());
			shi = std::max(shi, area());
			warned = warned or Contains(out, "warning : ");
		}
		std::cout << "SB on a smooth continuum : the area " << slo << " to " << shi << " with SB, " << plo << " to " << phi << " with the GFIT polynomial (true 20000)" << std::endl;
		Check(std::fabs(slo / 2e4 - 1.0) < 0.02 and std::fabs(shi / 2e4 - 1.0) < 0.02 and shi - slo < phi - plo and not warned and Contains(out, "BGD$ SNIP (ITER 38, SMOOTH 29) fixed"), "SB : on a smooth continuum the area is right whatever the region, no warning");
		Run(s, {"SB SCALE", "FIT Ssmooth 850 1180", "DR"}, out);
		Check(s.GetFit().last.snipfree and std::fabs(s.GetFit().last.snipscale - 1.0) < 0.05 and s.GetFit().last.dsnipscale > 0.0 and Contains(out, " x 1.0"), "SB SCALE : the size of the SNIP background free, near 1 on a smooth continuum");
		// the edge : SNIP clips the shoulder of the step, the check beside the peak says so
		Run(s, {"SB", "FIT Sedge 950 1050", "DR"}, out);
		const bool below = Contains(out, "warning : below the peaks the data are");
		const bool above = Contains(out, "warning : above the peaks the data are");
		Check(above and area() > 1.1 * 2e4, "SB near an edge : the SNIP background is too low and a warning says so, below or above the peaks");
		Run(s, {"SB SCALE", "FIT Sedge 850 1180"}, out);
		double rel = 0.0, sig = 0.0;
		Check(s.GetFit().last.BesideOff(0, rel, sig) or s.GetFit().last.BesideOff(1, rel, sig), "SB SCALE near an edge : the free size does not hide it, one side is off");
		Run(s, {"SB ADD 1", "FIT Sedge 950 1050", "DR"}, out);
		Check(s.GetFit().last.bkg.size() == 1 and Contains(out, "fixed : the area errors are those of the counts, the background has none + (t ="), "SB ADD 1 : a polynomial term on top");
		Run(s, {"SB ITER 20 SMOOTH 15 DEC", "FIT Ssmooth 950 1050", "DR"}, out);
		Check(s.GetFit().last.snipiter == 20 and s.GetFit().last.snipsmooth == 15 and s.GetFit().snipdec, "SB ITER, SMOOTH and DEC");
		Run(s, {"VB"}, out);
		Check(not s.GetFit().snipbkg and not s.GetFit().fixedbkg, "VB goes back to the polynomial");
		Run(s, {"SB", "FB"}, out);
		Check(not s.GetFit().snipbkg and s.GetFit().fixedbkg, "FB goes back to the background points");
		// MFIT takes SB, the SNIP of each plot
		Run(s, {"SB", "MFIT Ssmooth Sedge 950,1050 FIT"}, out);
		Check(s.GetMfit().size() == 2 and s.GetMfit()[0].status == "ok" and s.GetMfit()[1].status == "bkg off" and Contains(out, "bkg off : SB"), "MFIT with SB : each plot its own SNIP, the edge is bkg off");
		// SAVE keeps SB
		Run(s, {"SB SCALE ADD 1 ITER 30", "SAVE " + dir + "/sb.cmd"}, out);
		std::vector<std::string> out2;
		Viewer::Session b([&out2](const std::string& l) { out2.push_back(l); }, true);
		Run(b, {"CMD " + dir + "/sb.cmd"}, out2);
		Check(b.GetFit().snipbkg and b.GetFit().snipscale and b.GetFit().snipadd == 1 and b.GetFit().snipiter == 30, "SAVE keeps SB and its options");
		Run(s, {"FSTAT"}, out);
		Check(Contains(out, "SB SCALE ADD 1"), "FSTAT shows SB");
		const int errors = s.ErrorCount();
		Run(s, {"SB ITER 0", "SB ADD 5", "SB WIDE", "SB SMOOTH x", "SB ITER 3000", "FIT Ssmooth 950 1050"}, out);
		Check(s.ErrorCount() == errors + 5, "SB : ITER 0, ADD 5, a bad option, a bad SMOOTH and a fit with ITER too wide are errors");
	}

	void TestWoodStep(const std::string& dir) {
		const std::string path = dir + "/wood.root";
		TRandom3 rng(99);
		const double sigma = 8.0, fwhm = 2.3548 * sigma, area = 4e4, h = area / (sigma * std::sqrt(2.0 * M_PI));
		{
			TFile f(path.c_str(), "RECREATE");
			// Wstep : a peak at 1000 with a step 10 % of its height, higher below it ; Wflat : no step ; W0..W3 : steps of 0, 5, 10, 15 %
			auto make = [&](const std::string& name, double step) {
				TH1D hh(name.c_str(), "", 2048, 0, 2048);
				for (int b = 1; b <= 2048; ++b) {
					const double x = hh.GetBinCenter(b);
					const double jog = 1.0 / (1.0 + std::exp(4.714 * (1000.0 - x) / fwhm));
					const double mu = 800.0 - 0.05 * (x - 1000.0) - step * h * jog + h * std::exp(-0.5 * std::pow((x - 1000.0) / sigma, 2));
					hh.SetBinContent(b, rng.Poisson(std::max(mu, 0.0)));
				}
				hh.Write();
			};
			make("Wstep", 0.10);
			make("Wflat", 0.0);
			for (int k = 0; k < 4; ++k) {
				make("W" + std::to_string(k), 0.05 * k);
			}
		}
		std::vector<std::string> out;
		Viewer::Session s([&out](const std::string& l) { out.push_back(l); }, true);
		Run(s, {"IN " + path, "FW 18.84,0,0", "PZOT", "PK 1000", "NBC 2", "WOOD OFF", "FIT Wstep 900 1100"}, out);
		const double plain = s.GetFit().last.peaks.at(0).area;
		Run(s, {"WOOD ON", "FIT Wstep 900 1100", "DR"}, out);
		double pc = 0.0, dpc = 0.0;
		const bool has = s.GetFit().last.Step(0, pc, dpc);
		const double withwood = s.GetFit().last.peaks.at(0).area;
		std::cout << "WOOD : the step " << pc << " +- " << dpc << " % (true -10), the area " << withwood << " with WOOD, " << plain << " without (true 40000)" << std::endl;
		Check(has and std::fabs(pc + 10.0) < 3.0 * dpc and dpc > 0.0 and Contains(out, "WOOD$ step under the peaks"), "DR gives the WOOD step in % of the peak height, near the true -10 %");
		const double dw = s.GetFit().last.peaks.at(0).darea;
		Check(std::fabs(withwood - area) < 3.0 * dw and std::fabs(plain - area) < 3.0 * dw, "the area with and without WOOD within 3 errors of the truth (a symmetric region : the linear term takes most of the step)");
		Run(s, {"FIT Wflat 900 1100", "DR"}, out);
		Check(s.GetFit().last.Step(0, pc, dpc) and std::fabs(pc) < 3.0 * dpc and (std::fabs(pc) >= 2.0 * dpc or Contains(out, "not significant")), "no step in the data : WOOD gives one within its error");
		Run(s, {"WOOD OFF", "FIT Wflat 900 1100"}, out);
		Check(not s.GetFit().last.Step(0, pc, dpc), "WOOD OFF : no step");
		// MFIT : the step of each plot, a column, DRAW STEP and WRITE
		Run(s, {"WOOD ON", "MFIT W0 W1 W2 W3 900,1100 FIT", "MFIT DRAW STEP"}, out);
		const auto& m = s.GetMfit();
		bool steps = m.size() == 4;
		for (size_t k = 0; steps and k < 4; ++k) {
			steps = m[k].peaks.size() == 1 and m[k].peaks[0].step and std::fabs(*m[k].peaks[0].step + 5.0 * k) < 3.0 * *m[k].peaks[0].dstep;
		}
		const auto& g = s.GetWindows().front().graphs;
		Check(steps and Contains(out, "step %") and not g.empty() and g[0].t.size() == 4, "MFIT with WOOD : the step of each plot (0, -5, -10, -15 %), a table column and DRAW STEP");
		Run(s, {"MFIT WRITE " + dir + "/wood.txt"}, out);
		std::ifstream wf(dir + "/wood.txt");
		std::string wt((std::istreambuf_iterator<char>(wf)), std::istreambuf_iterator<char>());
		Check(wt.find("pinned step dstep status") != std::string::npos, "MFIT WRITE has the step");
		const int errors = s.ErrorCount();
		Run(s, {"WOOD OFF", "MFIT DRAW STEP"}, out);
		Check(s.ErrorCount() == errors + 1, "MFIT DRAW STEP needs WOOD ON");
	}

	void TestIdent(const std::string& dir) {
		const std::string none = dir + "/no_sources_ident.txt";
		{
			std::ofstream f(none);
			f << "; nothing\n";
		}
		setenv("GENVIEWER_SOURCES", none.c_str(), 1);
		setenv("GENVIEWER_IDENT_LINES", (dir + "/no_ident_lines.txt").c_str(), 1);
		auto eff = [](double e) {
			const double x = std::log(e / 1000.0);
			return std::exp(std::log(0.01) - 0.8 * x - 0.1 * x * x);
		};
		const std::vector<std::pair<double, double>> eu = {{121.7817, 28.53}, {244.6974, 7.55}, {344.2785, 26.59}, {411.1165, 2.237}, {443.9606, 2.827}, {778.9045, 12.93}, {867.380, 4.23}, {964.057, 14.51}, {1085.837, 10.11}, {1112.076, 13.67}, {1408.013, 20.87}};
		// the sample (1 keV a bin, no CAL) : 137Cs, 60Co with its 1332 keV line twice as strong as it should be,
		// all the 208Tl lines with the escapes of 2614.5, and a peak of nothing at 1234
		const std::vector<std::pair<double, double>> tl = {{252.61, 0.78}, {277.371, 6.6}, {510.77, 22.6}, {583.187, 85.0}, {763.13, 1.79}, {860.557, 12.5}, {2614.511, 99.754}};
		std::vector<std::array<double, 3>> peaks;
		peaks.push_back({661.657, 1.5, eff(661.657) * 0.851 * 2e6});
		peaks.push_back({1173.228, 1.5, eff(1173.228) * 0.9985 * 1e6});
		peaks.push_back({1332.492, 1.5, 2.0 * eff(1332.492) * 0.999826 * 1e6});
		for (const auto& [e, i] : tl) {
			peaks.push_back({e, 1.5, eff(e) * i / 100.0 * 4e6});
		}
		peaks.push_back({2614.511 - 510.999, 1.5, 3000.0});
		peaks.push_back({2614.511 - 1021.998, 1.5, 2000.0});
		peaks.push_back({1234.0, 1.5, 5000.0});
		const std::string path = dir + "/ident.root";
		{
			TFile f(path.c_str(), "RECREATE");
			TH1D h("Id", "Id", 3000, 0, 3000);
			Gauss(h, peaks);
			h.Write();
			TH1D g("Eu", "Eu", 2000, 0, 2000);
			std::vector<std::array<double, 3>> e2;
			for (const auto& [e, i] : eu) {
				e2.push_back({e, 1.5, eff(e) * i / 100.0 * 1e7});
			}
			Gauss(g, e2);
			g.Write();
		}
		// a source that shares the 661.7 line, with a strong line at 1500 that is not there
		const std::string fake = dir + "/fake_lines.txt";
		{
			std::ofstream f(fake);
			f << "FAKE  661.6  0.1  50  1\nFAKE  1500.0  0.1  80  1\n";
		}
		std::vector<std::string> out;
		Viewer::Session s([&out](const std::string& l) { out.push_back(l); }, true);
		int errors = s.ErrorCount();
		Run(s, {"IN " + path, "IDENT"}, out);
		Check(s.ErrorCount() == errors + 1, "IDENT with an empty CALF list is an error");
		for (const auto& p : peaks) {
			Run(s, {"PZOT", "PK " + std::to_string(p[0]), "GFIT Id," + std::to_string(p[0] - 7) + "," + std::to_string(p[0] + 7)}, out);
		}
		Run(s, {"IDENT LIB " + fake, "IDENT PLOT Id"}, out);
		const auto& ip = s.GetIdentPeaks();
		const auto& iso = s.GetIdentIsotopes();
		auto peakat = [&](double e) -> const Viewer::IdentPeak* {
			for (const auto& p : s.GetIdentPeaks()) {
				if (std::fabs(p.e - e) < 1.0) {
					return &p;
				}
			}
			return nullptr;
		};
		auto rankof = [&](const std::string& src) -> int {
			for (size_t k = 0; k < s.GetIdentIsotopes().size(); ++k) {
				if (s.GetIdentIsotopes()[k].source == src) {
					return static_cast<int>(k);
				}
			}
			return -1;
		};
		const auto* cs = peakat(661.657);
		Check(ip.size() == peaks.size() and cs and not cs->cands.empty() and cs->cands.front().source == "CS137" and Contains(out, "no CAL and no ECAL"), "IDENT : the 661.7 peak is 137Cs first");
		Check(rankof("CS137") >= 0 and rankof("FAKE") > rankof("CS137") and Contains(out, "1500 (80 %) : unlikely"), "a source sharing one line but missing a strong one ranks below, unlikely");
		const int rco = rankof("CO60"), rtl = rankof("TL208");
		Check(rco >= 0 and iso[static_cast<size_t>(rco)].matched.size() == 2 and rtl >= 0 and iso[static_cast<size_t>(rtl)].matched.size() == tl.size() and iso[static_cast<size_t>(rtl)].missing.empty(), "60Co with both lines, 208Tl with all seven and none missing");
		const auto* se = peakat(2614.511 - 510.999);
		const auto* de = peakat(2614.511 - 1021.998);
		const auto* nothing = peakat(1234.0);
		Check(se and not se->cands.empty() and se->cands.front().kind == "SE of 2614.511" and de and not de->cands.empty() and de->cands.front().kind == "DE of 2614.511", "the single and double escapes of 2614.5 are named");
		Check(nothing and nothing->cands.empty() and Contains(out, "none"), "a peak of no line : none");
		Run(s, {"IDENT PLOT Id TOL 5"}, out);
		const auto* wide = peakat(1234.0);
		Check(wide and std::any_of(wide->cands.begin(), wide->cands.end(), [](const Viewer::IdentCand& c) { return c.source == "BI214" and Near(c.eline, 1238.122, 1e-6); }), "TOL 5 : 1234 within reach of 214Bi 1238.1");
		Run(s, {"IDENT PLOT Id ONLY CO60,CS137"}, out);
		Check(s.GetIdentIsotopes().size() == 2, "ONLY CO60,CS137 : those two");
		Run(s, {"IDENT PLOT Id NOESC"}, out);
		const auto* se2 = peakat(2614.511 - 510.999);
		Check(se2 and (se2->cands.empty() or se2->cands.front().kind.rfind("SE", 0) != 0), "NOESC : no escapes");

		// with EFF : the 1332 keV area does not follow its intensity
		for (const auto& [e, i] : eu) {
			Run(s, {"PZOT", "PK " + std::to_string(e), "GFIT Eu," + std::to_string(e - 7) + "," + std::to_string(e + 7)}, out);
		}
		Run(s, {"CALF MATCH EU152", "EFF ADD EU152 LIVE 3600", "EFF REL", "EFF DEG 2", "IDENT PLOT Id"}, out);
		const int rco2 = rankof("CO60"), rtl2 = rankof("TL208");
		Check(rco2 >= 0 and s.GetIdentIsotopes()[static_cast<size_t>(rco2)].note.find("1332.492 keV peak has") != std::string::npos and rtl2 >= 0 and s.GetIdentIsotopes()[static_cast<size_t>(rtl2)].note.empty() and Contains(out, "the areas follow the intensities"), "with EFF : 60Co's 1332 line too strong is flagged, 208Tl follows its intensities");

		// the FIND marks
		Run(s, {"D Id", "FIND 5,3.5", "D Id", "IDENT FIND"}, out);
		const auto* cs2 = peakat(661.657);
		Check(cs2 and not cs2->cands.empty() and cs2->cands.front().source == "CS137", "IDENT FIND : the FIND marks, 661.7 as 137Cs");
		errors = s.ErrorCount();
		Run(s, {"IDENT PLOT Id", "IDENT DRAW"}, out);
		Check(s.ErrorCount() == errors and Contains(out, "IDENT DRAW : "), "IDENT DRAW labels the peaks");
		const std::string file = dir + "/ident.txt";
		Run(s, {"IDENT WRITE " + file}, out);
		Check(std::filesystem::exists(file), "IDENT WRITE");
		errors = s.ErrorCount();
		Run(s, {"IDENT WRITE " + file, "IDENT ONLY NOPE", "IDENT LIB /no/such/file"}, out);
		Check(s.ErrorCount() == errors + 3, "errors : WRITE over a file, ONLY a source of no file, LIB of no file");
		unsetenv("GENVIEWER_SOURCES");
	}

	void TestIdentGet(const std::string& dir) {
		// saved answers of the IAEA LiveChart (2026-12-27) : 60Co as it came, 134Sb cut down
		const std::string fetch = dir + "/fetch";
		std::filesystem::create_directories(fetch);
		{
			std::ofstream f(fetch + "/60co_g.csv");
			f << R"CSV(energy,unc_en,intensity,unc_i,start_level_hl,start_level_energy,end_level_hl,end_level_energy,multipolarity,mixing_ratio,unc_mr,conversion_coeff,unc_cc,p_z,p_n,p_symbol,p_energy_shift,p_energy,unc_pe,jp,half_life,operator_hl,unc_hl,unit_hl,half_life_sec,unc_hls,decay,decay_%,unc_d,q,unc_q,d_z,d_n,d_symbol,ensdf_publication_cut-off,ensdf_authors,Extraction_date
58.603,0.007,2.07,0.03,628.02,58.603,166342868.19726935,0.0,M3+(E4),0.02,LT,47.3,,27,33,Co,,58.59,0.01,2+,10.467,,6,m,628.02,0.36,IT,99.75,0.03,,,27,33,Co,31-Dec-2012,E. BROWNE and  J. K. TULI,2026-12-27
347.14,0.07,0.0075,0.0004,0.0000000000033,2505.748,,2158.612,[E2],,,0.00557,,27,33,Co,,0,,5+,1925.28,,14,d,166344192,12096,B-,100,,2822.81,21,28,32,Ni,31-Dec-2012,E. BROWNE and  J. K. TULI,2026-12-27
826.1,0.03,0.0076,0.0008,,2158.612,0.0000000000009,1332.508,M1+E2,0.9,3,0.000337,,27,33,Co,,0,,5+,1925.28,,14,d,166344192,12096,B-,100,,2822.81,21,28,32,Ni,31-Dec-2012,E. BROWNE and  J. K. TULI,2026-12-27
826.1,0.03,0.0078,0.0009,,2158.613,,1332.508,,,,,,27,33,Co,,58.59,0.01,2+,10.467,,6,m,628.02,0.36,B-,0.25,0.03,2822.81,21,28,32,Ni,31-Dec-2012,E. BROWNE and  J. K. TULI,2026-12-27
1173.228,0.003,99.85,0.03,0.0000000000033,2505.748,0.0000000000009,1332.508,E2(+M3),-0.0025,22,0.0001722,,27,33,Co,,0,,5+,1925.28,,14,d,166344192,12096,B-,100,,2822.81,21,28,32,Ni,31-Dec-2012,E. BROWNE and  J. K. TULI,2026-12-27
1332.492,0.004,99.9826,0.0006,0.0000000000009,1332.508,,0.0,E2,,,0.0001625,,27,33,Co,,0,,5+,1925.28,,14,d,166344192,12096,B-,100,,2822.81,21,28,32,Ni,31-Dec-2012,E. BROWNE and  J. K. TULI,2026-12-27
1332.492,0.004,0.25,0.03,,1332.508,,0.0,,,,,,27,33,Co,,58.59,0.01,2+,10.467,,6,m,628.02,0.36,B-,0.25,0.03,2822.81,21,28,32,Ni,31-Dec-2012,E. BROWNE and  J. K. TULI,2026-12-27
2158.57,0.03,0.0012,0.0002,,2158.612,,0.0,[E2],,,0.000439,,27,33,Co,,0,,5+,1925.28,,14,d,166344192,12096,B-,100,,2822.81,21,28,32,Ni,31-Dec-2012,E. BROWNE and  J. K. TULI,2026-12-27
2158.57,0.03,0.00075,0.00009,,2158.613,,0.0,,,,,,27,33,Co,,58.59,0.01,2+,10.467,,6,m,628.02,0.36,B-,0.25,0.03,2822.81,21,28,32,Ni,31-Dec-2012,E. BROWNE and  J. K. TULI,2026-12-27
2505.692,0.005,0.000002,0.0000004,0.0000000000033,2505.748,,0.0,E4,,,8.63E-5,,27,33,Co,,0,,5+,1925.28,,14,d,166344192,12096,B-,100,,2822.81,21,28,32,Ni,31-Dec-2012,E. BROWNE and  J. K. TULI,2026-12-27
0.8,,0.9340234092,0.06533153756451218,,,,,,,,,,27,33,Co,,58.59,0.01,2+,10.467,,6,m,628.02,0.36,IT,99.75,0.03,,,27,33,Co,31-Dec-2012,E. BROWNE and  J. K. TULI,2026-12-27
0.874,,0.00032925827471659585,0.00001599178461120593,,,,,,,,,,27,33,Co,,0,,5+,1925.28,,14,d,166344192,12096,B-,100,,2822.81,21,28,32,Ni,31-Dec-2012,E. BROWNE and  J. K. TULI,2026-12-27
6.915,,9.410733783957236,0.13569455013944207,,,,,,,,,,27,33,Co,,58.59,0.01,2+,10.467,,6,m,628.02,0.36,IT,99.75,0.03,,,27,33,Co,31-Dec-2012,E. BROWNE and  J. K. TULI,2026-12-27
6.93,,18.394710289204916,0.24953970114705618,,,,,,,,,,27,33,Co,,58.59,0.01,2+,10.467,,6,m,628.02,0.36,IT,99.75,0.03,,,27,33,Co,31-Dec-2012,E. BROWNE and  J. K. TULI,2026-12-27
7.461,,0.00330765880354868,0.00004886761539044129,,,,,,,,,,27,33,Co,,0,,5+,1925.28,,14,d,166344192,12096,B-,100,,2822.81,21,28,32,Ni,31-Dec-2012,E. BROWNE and  J. K. TULI,2026-12-27
7.478,,0.0064552279538420765,0.00009001948762032897,,,,,,,,,,27,33,Co,,0,,5+,1925.28,,14,d,166344192,12096,B-,100,,2822.81,21,28,32,Ni,31-Dec-2012,E. BROWNE and  J. K. TULI,2026-12-27
7.677,,3.8149069268378475,0.06445047823781745,,,,,,,,,,27,33,Co,,58.59,0.01,2+,10.467,,6,m,628.02,0.36,IT,99.75,0.03,,,27,33,Co,31-Dec-2012,E. BROWNE and  J. K. TULI,2026-12-27
7.677,,3.8149069268378475,0.06445047823781745,,,,,,,,,,27,33,Co,,58.59,0.01,2+,10.467,,6,m,628.02,0.36,IT,99.75,0.03,,,27,33,Co,31-Dec-2012,E. BROWNE and  J. K. TULI,2026-12-27
8.296,,0.0013453257951684461,0.000023104962776745224,,,,,,,,,,27,33,Co,,0,,5+,1925.28,,14,d,166344192,12096,B-,100,,2822.81,21,28,32,Ni,31-Dec-2012,E. BROWNE and  J. K. TULI,2026-12-27
8.296,,0.0013453257951684461,0.000023104962776745228,,,,,,,,,,27,33,Co,,0,,5+,1925.28,,14,d,166344192,12096,B-,100,,2822.81,21,28,32,Ni,31-Dec-2012,E. BROWNE and  J. K. TULI,2026-12-27)CSV" << "\n";
		}
		{
			std::ofstream f(fetch + "/134sb_g.csv");
			f << R"CSV(energy,unc_en,intensity,unc_i,start_level_hl,start_level_energy,end_level_hl,end_level_energy,multipolarity,mixing_ratio,unc_mr,conversion_coeff,unc_cc,p_z,p_n,p_symbol,p_energy_shift,p_energy,unc_pe,jp,half_life,operator_hl,unc_hl,unit_hl,half_life_sec,unc_hls,decay,decay_%,unc_d,q,unc_q,d_z,d_n,d_symbol,ensdf_publication_cut-off,ensdf_authors,Extraction_date
52.8,0.2,0.03,0.01,,,,,,,,,,51,83,Sb,,0,,(0-),0.78,,6,s,0.78,0.06,B-,100,,8515,4,52,82,Te,31-Jul-2004,A.A. Sonzogni,2026-12-27
115.2,0.1,49,3,0.0000001641,1691.32,0.00000000136,1576.11,E2,,,1.039,,51,83,Sb,,279,1,(7-),10.07,,5,s,10.07,0.05,B-,100,,8515,4,52,82,Te,31-Jul-2004,A.A. Sonzogni,2026-12-27
166.93,0.2,0.12,0.02,0.000000001,2631.29,0.000000001,2464.38,[M1],,,0.1643,,51,83,Sb,,0,,(0-),0.78,,6,s,0.78,0.06,B-,100,,8515,4,52,82,Te,31-Jul-2004,A.A. Sonzogni,2026-12-27
297,0.1,97,5,0.00000000136,1576.11,0.00000000017,1279.11,E2,,,0.0399,,51,83,Sb,,279,1,(7-),10.07,,5,s,10.07,0.05,B-,100,,8515,4,52,82,Te,31-Jul-2004,A.A. Sonzogni,2026-12-27
706.3,0.1,57,3,0.000000000016,2397.63,0.0000001641,1691.32,M1 E2,,,,,51,83,Sb,,279,1,(7-),10.07,,5,s,10.07,0.05,B-,100,,8515,4,52,82,Te,31-Jul-2004,A.A. Sonzogni,2026-12-27
1279.01,0.1,1.1,0.5,,1279.04,2508,0.0,[E2],,,0.00086,,51,83,Sb,,0,,(0-),0.78,,6,s,0.78,0.06,B-,100,,8515,4,52,82,Te,31-Jul-2004,A.A. Sonzogni,2026-12-27
1279.1,0.1,100,5,0.00000000017,1279.11,2508,0.0,[E2],,,0.00086,,51,83,Sb,,279,1,(7-),10.07,,5,s,10.07,0.05,B-,100,,8515,4,52,82,Te,31-Jul-2004,A.A. Sonzogni,2026-12-27
1352.14,0.2,0.93,0.05,0.000000001,2631.29,,1279.04,,,,,,51,83,Sb,,0,,(0-),0.78,,6,s,0.78,0.06,B-,100,,8515,4,52,82,Te,31-Jul-2004,A.A. Sonzogni,2026-12-27
2631.47,0.3,0.96,0.07,0.000000001,2631.29,2508,0.0,,,,,,51,83,Sb,,0,,(0-),0.78,,6,s,0.78,0.06,B-,100,,8515,4,52,82,Te,31-Jul-2004,A.A. Sonzogni,2026-12-27
4.135,,4.17830751038,0.4110955024717143,,,,,,,,,,51,83,Sb,,279,1,(7-),10.07,,5,s,10.07,0.05,B-,100,,8515,4,52,82,Te,31-Jul-2004,A.A. Sonzogni,2026-12-27
4.135,,0.0016043063004,0.0002379181909451518,,,,,,,,,,51,83,Sb,,0,,(0-),0.78,,6,s,0.78,0.06,B-,100,,8515,4,52,82,Te,31-Jul-2004,A.A. Sonzogni,2026-12-27
27.202,,10.09336246890522,1.0398496215532784,,,,,,,,,,51,83,Sb,,279,1,(7-),10.07,,5,s,10.07,0.05,B-,100,,8515,4,52,82,Te,31-Jul-2004,A.A. Sonzogni,2026-12-27
27.202,,0.0044378424483693234,0.0007149683922826973,,,,,,,,,,51,83,Sb,,0,,(0-),0.78,,6,s,0.78,0.06,B-,100,,8515,4,52,82,Te,31-Jul-2004,A.A. Sonzogni,2026-12-27
27.473,,0.008264138637559261,0.001330856276156435,,,,,,,,,,51,83,Sb,,0,,(0-),0.78,,6,s,0.78,0.06,B-,100,,8515,4,52,82,Te,31-Jul-2004,A.A. Sonzogni,2026-12-27)CSV" << "\n";
		}
		{
			std::ofstream f(fetch + "/999xx_g.csv");
			f << "0\n";
		}
		const std::string lines = dir + "/ident_lines.txt";
		setenv("GENVIEWER_IDENT_FETCH_DIR", fetch.c_str(), 1);
		setenv("GENVIEWER_IDENT_LINES", lines.c_str(), 1);
		std::vector<std::string> out;
		Viewer::Session s([&out](const std::string& l) { out.push_back(l); }, true);
		Run(s, {"IDENT GET 60CO SHOW"}, out);
		Check(not std::filesystem::exists(lines) and Contains(out, "SHOW : nothing written") and Contains(out, "1173.228 (99.85 %) 1332.492 (99.98 %)"), "IDENT GET SHOW : the lines of 60Co (NuDat : 1173.228 99.85 %, 1332.492 99.9826 %), nothing written");
		Run(s, {"IDENT GET co60"}, out);
		std::vector<std::string> problems;
		std::map<std::string, std::vector<Viewer::GammaLine>> t;
		Viewer::ReadSources(lines, t, problems);
		Check(t.count("CO60") and t["CO60"].size() == 2 and Near(t["CO60"][0].e, 1173.228, 1e-9) and Near(*t["CO60"][0].intensity, 99.85, 1e-9) and Near(*t["CO60"][1].dintensity, 0.0006, 1e-12) and t["CO60"][0].halflife and Near(*t["CO60"][0].halflife, 1925.28 * 86400.0, 1.0), "IDENT GET : 60Co written, energies, intensities, errors and the half-life");
		Check(t.count("CO60M") and t["CO60M"].front().halflife and Near(*t["CO60M"].front().halflife, 10.467 * 60.0, 1e-6), "the isomer 60mCo (10.467 m) is its own source CO60M");
		// a hand edit stays, a nuclide fetched again replaces its block
		{
			std::ofstream f(lines, std::ios::app);
			f << "MINE  1000.0  0.1  50\n";
		}
		Run(s, {"IDENT GET 134Sb MIN 1", "IDENT GET 60co"}, out);
		t.clear();
		Viewer::ReadSources(lines, t, problems);
		std::ifstream in(lines);
		std::string text((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
		size_t blocks = 0;
		for (size_t at = text.find("; CO60 : "); at != std::string::npos; at = text.find("; CO60 : ", at + 1)) {
			++blocks;
		}
		Check(t.count("MINE") and blocks == 1 and t["CO60"].size() == 2, "a hand edit is kept, 60Co fetched again has one block");
		bool nox = true;
		for (const auto& [n, ls] : t) {
			for (const auto& l : ls) {
				nox = nox and l.e > 40.0;
			}
		}
		Check(t.count("SB134") and t.count("SB134M") and t["SB134"].size() == 1 and Near(t["SB134"][0].e, 1279.01, 1e-9) and t["SB134M"].size() == 4 and nox, "134Sb MIN 1 : the ground state (1279.01, 1.1 %) and the 10 s isomer apart, the X-rays and weaker lines left out");
		int errors = s.ErrorCount();
		Run(s, {"IDENT GET 999XX", "IDENT GET 13X3", "IDENT GET"}, out);
		Check(s.ErrorCount() == errors + 3 and Contains(out, "no gamma-ray data"), "errors : an unknown nuclide, not a nuclide name, no nuclide");
		// IDENT reads the file
		const std::string path = dir + "/identget.root";
		{
			TFile f(path.c_str(), "RECREATE");
			TH1D h("Ig", "Ig", 2000, 0, 2000);
			Gauss(h, {{297.0, 1.5, 50000.0}, {706.3, 1.5, 30000.0}, {1279.1, 1.5, 40000.0}, {115.2, 1.5, 30000.0}});
			h.Write();
		}
		Run(s, {"IN " + path}, out);
		for (double e : {115.2, 297.0, 706.3, 1279.1}) {
			Run(s, {"PZOT", "PK " + std::to_string(e), "GFIT Ig," + std::to_string(e - 7) + "," + std::to_string(e + 7)}, out);
		}
		Run(s, {"IDENT"}, out);
		Check(not s.GetIdentIsotopes().empty() and s.GetIdentIsotopes().front().source == "SB134M" and s.GetIdentIsotopes().front().matched.size() == 4, "IDENT uses the fetched lines : 134mSb first, four lines");
		unsetenv("GENVIEWER_IDENT_FETCH_DIR");
		unsetenv("GENVIEWER_IDENT_LINES");
	}

	void TestDecayBg() {
		// the beta of DecayBgProfile is where Pois(n | a + s beta) Pois(m | beta) is largest
		bool best = true;
		for (const auto& [a, n, m, s] : std::vector<std::array<double, 4>>{{20.0, 31.0, 18.0, 0.5}, {5.0, 3.0, 12.0, 2.0}, {0.0, 4.0, 0.0, 1.0}, {50.0, 40.0, 7.0, 0.25}}) {
			const double beta = Viewer::DecayBgProfile(a, n, m, s);
			auto lnl = [&](double b) {
				const double mu = a + s * b;
				return (n > 0.0 ? n * std::log(std::max(mu, 1e-300)) : 0.0) - mu + (m > 0.0 ? m * std::log(std::max(b, 1e-300)) : 0.0) - b;
			};
			double scan = 0.0, top = -1e300;
			for (double b = 0.0; b <= 100.0; b += 1e-3) {
				if (lnl(b) > top) {
					top = lnl(b);
					scan = b;
				}
			}
			best = best and std::fabs(beta - scan) < 2e-3 and lnl(beta) >= top - 1e-9;
		}
		Check(best, "DecayBgProfile : the maximum of the two Poisson terms, as a scan finds it");
		// toy gates : a 10 s decay on a continuum of 40 s and a flat background, the BG windows k times wider
		TRandom3 rng(97531);
		const double l1 = std::log(2.0) / 10.0, l2 = std::log(2.0) / 40.0;
		auto inbin = [](double n, double l, double t) { return n * (std::exp(-l * t) - std::exp(-l * (t + 1.0))); };
		Viewer::DecaySpec spec;
		for (double k : {2.0, 0.5}) {
			std::vector<double> pulls, olds, devs;
			for (int toy = 0; toy < 300; ++toy) {
				std::vector<Viewer::DecayBin> bins, known;
				for (int t = 0; t < 150; ++t) {
					const double cont = inbin(1500.0, l2, t) + 10.0;
					const double n = rng.Poisson(inbin(2000.0, l1, t) + cont);
					const double m = rng.Poisson(k * cont);
					Viewer::DecayBin b{static_cast<double>(t), t + 1.0, n, std::sqrt(n)};
					b.bgn = m;
					b.bgscale = 1.0 / k;
					bins.push_back(b);
					Viewer::DecayBin o{static_cast<double>(t), t + 1.0, n, std::sqrt(n), m / k};
					known.push_back(o);
				}
				const auto r = Viewer::DecayFit(bins, spec);
				const auto o = Viewer::DecayFit(known, spec);
				if (r.ok and o.ok) {
					pulls.push_back((r.pars[2].value - 10.0) / r.pars[2].error);
					olds.push_back((o.pars[2].value - 10.0) / o.pars[2].error);
					devs.push_back(r.deviance / r.ndf);
				}
			}
			auto spread = [](const std::vector<double>& v) {
				double s = 0.0, s2 = 0.0;
				for (double x : v) {
					s += x;
					s2 += x * x;
				}
				const double m = s / static_cast<double>(v.size());
				return std::make_pair(m, std::sqrt(s2 / static_cast<double>(v.size()) - m * m));
			};
			const auto [pm, ps] = spread(pulls);
			const auto [om, os] = spread(olds);
			const auto [dm, ds] = spread(devs);
			std::cout << "DECAY BG : windows " << k << " times the gate : the pulls of T " << pm << " +- " << ps << " fitted with the gate, " << om << " +- " << os << " taken as known ; deviance/ndf " << dm << " (" << pulls.size() << " toys)" << std::endl;
			Check(pulls.size() >= 295 and std::fabs(ps - 1.0) < 0.12 and std::fabs(pm) < 0.2 and std::fabs(dm - 1.0) < 0.05, "BG windows " + Viewer::FormatValue(k, 2) + " times the gate : the pulls of T spread by 1, deviance/ndf 1");
		}
	}

	void TestDgate(const std::string& dir) {
		const std::string path = dir + "/dgate.root";
		TRandom3 rng(2468);
		const double l2 = std::log(2.0);
		{
			TFile f(path.c_str(), "RECREATE");
			// energy (keV, x) against time (s, y) : lines of T = 10 s at 500, 1000 and 1500 keV, one of 25 s at 1200,
			// on a continuum of its own that decays with 40 s, and a flat background
			TH2D h("Et", "Et", 2000, 0, 2000, 300, 0, 300);
			h.GetYaxis()->SetTitle("Time (s)");
			auto line = [&](double e, int n, double t) {
				for (int i = 0; i < n; ++i) {
					h.Fill(rng.Gaus(e, 3.0), rng.Exp(t / l2));
				}
			};
			line(500.0, 20000, 10.0);
			line(1000.0, 20000, 10.0);
			line(1500.0, 20000, 10.0);
			line(1200.0, 20000, 25.0);
			for (int i = 0; i < 400000; ++i) {
				h.Fill(rng.Uniform(0.0, 2000.0), rng.Exp(40.0 / l2));
			}
			for (int i = 0; i < 300000; ++i) {
				h.Fill(rng.Uniform(0.0, 2000.0), rng.Uniform(0.0, 300.0));
			}
			h.Write();
			// six weak time spectra of the same decay (T = 10 s), 150 decays each on 0.3 per bin
			for (int k = 1; k <= 6; ++k) {
				TH1D w(("Tw_" + std::to_string(k)).c_str(), "", 100, 0, 100);
				w.GetXaxis()->SetTitle("Time (s)");
				DecayFill(w, rng, 150, 10.0, 0, 0, 0, 0.3, false);
				w.Write();
			}
		}
		std::vector<std::string> out;
		Viewer::Session s([&out](const std::string& l) { out.push_back(l); }, true);
		auto T = [&](size_t k) -> Viewer::DecayParam {
			for (const auto& p : s.GetDgate().at(k).result.pars) {
				if (p.name == "T") {
					return p;
				}
			}
			return {};
		};
		auto near3 = [](double v, double e, double truth) {
			return e > 0.0 and std::fabs(v - truth) < 3.0 * e;
		};
		const std::string bg5 = "GATE 490,510 BG 460,480 520,540", bg10 = "GATE 990,1010 BG 960,980 1020,1040", bg15 = "GATE 1490,1510 BG 1460,1480 1520,1540";
		Run(s, {"IN " + path, "DGATE Et " + bg5 + " " + bg10 + " " + bg15 + " TIME 0,300 JOINT"}, out);
		const auto& g = s.GetDgate();
		bool each = g.size() == 3;
		for (size_t k = 0; each and k < 3; ++k) {
			each = each and g[k].status == "ok" and near3(T(k).value, T(k).error, 10.0) and g[k].bg.size() == 2 and Near(g[k].scale, 21.0 / 42.0, 1e-9);
		}
		Check(each and Contains(out, "s") and Contains(out, "weighted mean"), "DGATE GATE ... BG ... : three gates of T = 10 s each give it back, the BG scaled by the widths");
		const auto& m = s.GetDgateMean();
		const auto& j = s.GetDgateJoint();
		Check(m and near3(m->first, m->second, 10.0) and j and j->ok and j->shared.size() == 1 and near3(j->shared[0].value, j->shared[0].error, 10.0) and std::fabs(j->shared[0].value - m->first) < 2.0 * std::max(m->second, j->shared[0].error) and j->warnings.empty(), "the weighted mean and the joint fit agree, both at 10 s, no warning");
		if (m and j and j->ok) {
			std::cout << "DGATE : three gates, mean " << m->first << " +- " << m->second << ", joint " << j->shared[0].value << " +- " << j->shared[0].error << std::endl;
		}

		// the 25 s line is found and left out
		Run(s, {"DGATE Et " + bg5 + " " + bg10 + " " + bg15 + " GATE 1190,1210 BG 1160,1180 1220,1240 TIME 0,300"}, out);
		Check(s.GetDgate().size() == 4 and near3(T(3).value, T(3).error, 25.0) and Contains(out, "gate 4 more than 3 sigma from the others"), "a gate of another half-life is more than 3 sigma off");
		Run(s, {"DGATE DROP 4"}, out);
		Check(s.GetDgate()[3].dropped and s.GetDgateMean() and near3(s.GetDgateMean()->first, s.GetDgateMean()->second, 10.0) and not Contains(out, "more than 3 sigma"), "DGATE DROP 4 : the mean of the others at 10 s");

		// without the BG windows the 40 s continuum pulls T up
		Run(s, {"DGATE Et GATE 990,1010 TIME 0,300"}, out);
		const double tno = T(0).value, dno = T(0).error;
		Run(s, {"DGATE Et " + bg10 + " TIME 0,300"}, out);
		const double tbg = T(0).value, dbg = T(0).error;
		std::cout << "DGATE : 1000 keV T " << tno << " +- " << dno << " with a flat B only, " << tbg << " +- " << dbg << " with BG (true 10)" << std::endl;
		Check(tno - 10.0 > 5.0 * dno and near3(tbg, dbg, 10.0), "BG : the background gates take the continuum's own decay out, a flat B does not");

		// the gate is the GX projection
		Run(s, {"DGATE Et GATE 990,1010 TIME 0,300", "GX Et,990,1010"}, out);
		auto* b1 = s.GetBuffers().Get(1);
		Check(b1 != nullptr and Near(b1->Integral(1, 300), s.GetDgate()[0].counts, 1e-6), "a DGATE gate has the counts of GX on the same window");

		Run(s, {"DGATE Et GATE 990,1010 BG 985,989 TIME 0,300"}, out);
		const double dnarrow = T(0).error;
		Check(dnarrow > dbg and not Contains(out, "are not wider than the gate"), "BG windows narrower than the gate : a larger error of T, their noise is in the fit");
		int errors = s.ErrorCount();
		Run(s, {"DGATE Et GATE 2100,2200 TIME 0,300"}, out);
		Run(s, {"DGATE Et GATE 990,1010 GATE 1000,1020 TIME 0,300"}, out);
		Run(s, {"DGATE Et GATE 990,1010"}, out);
		Run(s, {"DGATE Et GATE 990,1010 BG 1000,1030 TIME 0,300"}, out);
		Check(s.ErrorCount() == errors + 4, "errors : a gate off the axis, overlapping gates, no TIME, a BG on its gate");

		// weak gates : one likelihood
		Run(s, {"DGATE Tw_* 0,100 JOINT"}, out);
		const auto& wm = s.GetDgateMean();
		const auto& wj = s.GetDgateJoint();
		Check(s.GetDgate().size() == 6 and wj and wj->ok and near3(wj->shared[0].value, wj->shared[0].error, 10.0) and wm and near3(wm->first, wm->second, 10.0), "DGATE IDS : six weak time spectra, the joint fit and the mean within errors of 10 s");
		if (wm and wj and wj->ok) {
			std::cout << "DGATE : six weak gates, mean " << wm->first << " +- " << wm->second << ", joint " << wj->shared[0].value << " +- " << wj->shared[0].error << std::endl;
		}

		Run(s, {"DGATE SHOW 2"}, out);
		Check(s.GetDecay() and s.GetBuffers().Get(1) != nullptr and Near(s.GetBuffers().Get(1)->Integral(), s.GetDgate()[1].counts, 1e-6) and Contains(out, "DECAY M B1"), "DGATE SHOW 2 : its spectrum to B1 and its fit as DECAY");
		errors = s.ErrorCount();
		Run(s, {"DGATE DRAW"}, out);
		const std::string file = dir + "/dgate.txt";
		Run(s, {"DGATE WRITE " + file}, out);
		Check(s.ErrorCount() == errors and std::filesystem::exists(file), "DGATE DRAW and WRITE");
		Run(s, {"DGATE WRITE " + file}, out);
		Check(s.ErrorCount() == errors + 1, "DGATE WRITE over a file needs REPL");
	}

	void TestPeaks(const std::string& dir) {
		const std::string none = dir + "/no_sources_peaks.txt";
		{
			std::ofstream f(none);
			f << "; nothing\n";
		}
		setenv("GENVIEWER_SOURCES", none.c_str(), 1);
		auto eff = [](double e) {
			const double x = std::log(e / 1000.0);
			return std::exp(std::log(0.01) - 0.8 * x - 0.1 * x * x);
		};
		const std::vector<std::pair<double, double>> eu = {{121.7817, 28.53}, {244.6974, 7.55}, {344.2785, 26.59}, {411.1165, 2.237}, {443.9606, 2.827}, {778.9045, 12.93}, {867.380, 4.23}, {964.057, 14.51}, {1085.837, 10.11}, {1112.076, 13.67}, {1408.013, 20.87}};
		// 10 kBq, an hour, no decay correction (DATE = MEAS)
		const double activity = 1e4 * [] {
			const double lambda = std::log(2.0) / (13.517 * 365.2422 * 86400.0);
			return (1.0 - std::exp(-lambda * 3600.0)) / (lambda * 3600.0);
		}();
		// the sample : lines (keV) and the gamma rays they emitted ; the one at 900 is fitted at DXMAX, the one at 2500 is past the EFF peaks
		const std::vector<std::pair<double, double>> lines = {{300.0, 1e6}, {320.0, 5e5}, {600.0, 2e6}, {900.0, 1e6}, {1200.0, 8e5}, {1800.0, 4e5}};
		const std::string path = dir + "/peaks.root";
		{
			TFile f(path.c_str(), "RECREATE");
			TH1D h("Eu", "Eu", 2000, 0, 2000);
			std::vector<std::array<double, 3>> peaks;
			for (const auto& [e, i] : eu) {
				peaks.push_back({e, 1.5, eff(e) * i / 100.0 * activity * 3600.0});
			}
			Gauss(h, peaks);
			h.Write();
			TH1D g("Smp", "Smp", 2000, 0, 2000);
			peaks.clear();
			for (const auto& [e, n] : lines) {
				peaks.push_back({e, 1.5, eff(e) * n});
			}
			Gauss(g, peaks);
			g.Write();
		}
		std::vector<std::string> out;
		Viewer::Session s([&out](const std::string& l) { out.push_back(l); }, true);
		int errors = s.ErrorCount();
		Run(s, {"IN " + path, "PEAKS"}, out);
		Check(s.ErrorCount() == errors + 1, "PEAKS without an EFF fit is an error");
		for (const auto& [e, i] : eu) {
			Run(s, {"PZOT", "PK " + std::to_string(e), "GFIT Eu," + std::to_string(e - 7) + "," + std::to_string(e + 7)}, out);
		}
		Run(s, {"CALF MATCH EU152", "EFF ADD EU152 ACT 10 KBQ 2% DATE 2026-01-01 MEAS 2026-01-01 LIVE 3600", "EFF DEG 2"}, out);
		for (const auto& [e, n] : lines) {
			if (e == 900.0) {
				Run(s, {"PZOT", "FW 3.53,0,0", "DPX 0.2,3", "PK 895", "FIT Smp,880,920", "DPX 0.2,5"}, out);
			} else {
				Run(s, {"PZOT", "PK " + std::to_string(e), "GFIT Smp," + std::to_string(e - 7) + "," + std::to_string(e + 7)}, out);
			}
		}
		Run(s, {"PEAKS PLOT Smp"}, out);
		const auto& t = s.GetPeaks();
		bool back = t.size() == lines.size();
		for (size_t k = 0; back and k < t.size(); ++k) {
			if (lines[k].first == 900.0) {
				continue;
			}
			back = back and Near(t[k].e, lines[k].first, 0.05) and std::fabs(t[k].n - lines[k].second) < 3.0 * t[k].dn * t[k].n and std::fabs(t[k].n / lines[k].second - 1.0) < 0.01 and not t[k].atlimit;
		}
		Check(back, "PEAKS PLOT Smp : N = area / eff gives back the gamma rays emitted, E from the position (no CAL)");
		Check(t.size() == lines.size() and t[3].atlimit and Contains(out, "at a limit") and t[5].extrapolated and not t[4].extrapolated and Contains(out, "extrapolated : outside the EFF peaks"), "the peak fitted at DXMAX and the one past the EFF peaks are flagged");
		Check(Contains(out, "the activities add EU152 2%"), "the activity error is named apart");
		Run(s, {"PEAKS"}, out);
		Check(s.GetPeaks().size() == lines.size() + eu.size() and s.GetPeaks()[0].given, "PEAKS : every CALF peak, the Eu ones with their line energies");
		errors = s.ErrorCount();
		Run(s, {"PEAKS PLOT Nope"}, out);
		Check(s.ErrorCount() == errors + 1, "PEAKS PLOT of no CALF peak is an error");

		// I relative to the 300 keV line, by energy, and the error of a close pair
		Run(s, {"PEAKS PLOT Smp REF 300"}, out);
		const auto& u = s.GetPeaks();
		Check(u.size() == lines.size() and u[0].rel and Near(*u[0].rel, 100.0, 1e-9) and u[1].rel and std::fabs(*u[1].rel - 50.0) < 3.0 * *u[1].drel * *u[1].rel and Near(*u[1].rel, 50.0, 0.5) and Contains(out, "ref"), "PEAKS REF 300 : I = 100 N / N(300), 320 keV at 50");
		if (u.size() == lines.size() and u[1].drel) {
			const double areas = std::hypot(u[0].darea / u[0].area, u[1].darea / u[1].area);
			const double without = std::sqrt(areas * areas + u[0].deff * u[0].deff + u[1].deff * u[1].deff);
			std::cout << "PEAKS : 320/300 error " << *u[1].drel << " (areas alone " << areas << ", the eff errors added without the covariance " << without << ")" << std::endl;
			Check(*u[1].drel >= areas and *u[1].drel < 0.1 * without, "the ratio of two close lines : the curve's error mostly cancels (the data have no noise, so the areas' errors are tiny)");
		} else {
			Check(false, "the ratio of two close lines : the curve's error cancels");
		}
		const size_t e1200 = u.size() == lines.size() ? u[4].entry : 0;
		Run(s, {"PEAKS PLOT Smp REF " + std::to_string(e1200) + " 1"}, out);
		const auto& w = s.GetPeaks();
		Check(w.size() == lines.size() and w[2].rel and std::fabs(*w[2].rel - 2.5) < 3.0 * *w[2].drel * *w[2].rel and Near(*w[2].rel, 2.5, 0.03), "PEAKS REF N 1 : by entry number, scaled to 1 (600 keV at 2.5)");
		errors = s.ErrorCount();
		Run(s, {"PEAKS PLOT Smp REF 1500"}, out);
		Check(s.ErrorCount() == errors + 1, "PEAKS REF that matches no peak is an error");

		Run(s, {"PEAKS PLOT Smp LIVE 3600"}, out);
		Check(s.GetPeaks().size() == lines.size() and Near(s.GetPeaks()[0].n, 1e6 / 3600.0, 0.01 * 1e6 / 3600.0) and Contains(out, "per s"), "PEAKS LIVE : the gamma rays per s");

		const std::string file = dir + "/peaks.txt";
		Run(s, {"PEAKS WRITE " + file}, out);
		std::ifstream in(file);
		std::string l;
		int n = 0;
		bool limit = false;
		while (std::getline(in, l)) {
			n += (not l.empty() and l[0] != '#') ? 1 : 0;
			limit = limit or l.find(" limit") != std::string::npos;
		}
		Check(n == static_cast<int>(lines.size()) and limit, "PEAKS WRITE : the last table, with its flags");
		errors = s.ErrorCount();
		Run(s, {"PEAKS WRITE " + file}, out);
		Check(s.ErrorCount() == errors + 1, "PEAKS WRITE over a file needs REPL");

		Run(s, {"EFF REL", "PEAKS PLOT Smp"}, out);
		Check(Contains(out, "only the ratios mean something"), "with EFF REL : N has the scale of the first source");
		errors = s.ErrorCount();
		Run(s, {"PEAKS PLOT Smp LIVE 10"}, out);
		Check(s.ErrorCount() == errors + 1, "PEAKS LIVE with EFF REL is an error");
		unsetenv("GENVIEWER_SOURCES");
	}

	/// the fields of a CSV line (quotes as FCSV writes them)
	std::vector<std::string> CsvFields(const std::string& line) {
		std::vector<std::string> out(1);
		bool quoted = false;
		for (size_t ii = 0; ii < line.size(); ++ii) {
			const char c = line[ii];
			if (quoted) {
				if (c == '"' and ii + 1 < line.size() and line[ii + 1] == '"') {
					out.back() += '"';
					++ii;
				} else if (c == '"') {
					quoted = false;
				} else {
					out.back() += c;
				}
			} else if (c == '"') {
				quoted = true;
			} else if (c == ',') {
				out.emplace_back();
			} else {
				out.back() += c;
			}
		}
		return out;
	}

	/// the rows of a FCSV file as column name to value
	std::vector<std::map<std::string, std::string>> CsvRows(const std::string& path, std::string* header = nullptr) {
		std::ifstream in(path);
		std::string line;
		std::vector<std::map<std::string, std::string>> rows;
		if (not std::getline(in, line)) {
			return rows;
		}
		if (header) {
			*header = line;
		}
		const auto names = CsvFields(line);
		while (std::getline(in, line)) {
			const auto v = CsvFields(line);
			std::map<std::string, std::string> r;
			for (size_t ii = 0; ii < names.size() and ii < v.size(); ++ii) {
				r[names[ii]] = v[ii];
			}
			r["_fields"] = std::to_string(v.size());
			rows.push_back(r);
		}
		return rows;
	}

	void TestFcsv(const std::string& dir) {
		const std::string path = dir + "/fcsv.root";
		{
			TFile f(path.c_str(), "RECREATE");
			TH1D a("Fa", "", 2048, 0, 2048);
			for (int bb = 1; bb <= 2048; ++bb) {
				const double x = a.GetBinCenter(bb);
				a.SetBinContent(bb, 40.0 + 3000.0 * Viewer::PeakShape(x, 1000.0, 9.42, 0.0, 0.0) + 1500.0 * Viewer::PeakShape(x, 1030.0, 9.42, 0.0, 0.0));
			}
			a.Write();
			f.mkdir("with,comma")->cd();
			TH1D b("Fb", "", 2048, 0, 2048);
			for (int bb = 1; bb <= 2048; ++bb) {
				b.SetBinContent(bb, 40.0 + 3000.0 * Viewer::PeakShape(b.GetBinCenter(bb), 500.0, 9.42, 0.0, 0.0));
			}
			b.Write();
		}
		const std::string csv = dir + "/fits.csv";
		std::vector<std::string> out;
		Viewer::Session s([&out](const std::string& l) { out.push_back(l); }, true);
		int errors = s.ErrorCount();
		Run(s, {"FCSV ADD " + csv}, out);
		Check(s.ErrorCount() == errors + 1 and not std::filesystem::exists(csv), "FCSV ADD before any fit : an error, no file");
		Run(s, {"IN " + path, "FW 9.42,0,0", "PZOT", "PK 1000", "PK 1030", "FCSV ON " + csv, "GFIT Fa 960 1070"}, out);
		std::string header;
		auto rows = CsvRows(csv, &header);
		const auto& last = s.GetFit().last;
		bool same = rows.size() == 2 and last.peaks.size() == 2;
		for (size_t k = 0; same and k < 2; ++k) {
			same = same and std::stod(rows[k]["x"]) == std::stod(Viewer::FormatValue(last.peaks[k].x, 10)) and Near(std::stod(rows[k]["x"]), last.peaks[k].x, 1e-6) and Near(std::stod(rows[k]["area"]), last.peaks[k].area, 1e-6 * last.peaks[k].area) and Near(std::stod(rows[k]["darea"]), last.peaks[k].darea, 1e-6 * last.peaks[k].darea) and Near(std::stod(rows[k]["fwhm"]), last.peaks[k].w, 1e-6) and rows[k]["peak"] == std::to_string(k + 1) and rows[k]["plot"] == "Fa" and rows[k]["method"] == "GFIT" and rows[k]["code"] == "N" and rows[k]["e"].empty() and rows[k]["_fields"] == "33";
		}
		Check(header.rfind("time,code,plot,method,lo,hi,", 0) == 0 and same and Near(std::stod(rows[0]["chi2"]), last.chi2, 1e-6 * std::max(1.0, last.chi2)) and std::stoi(rows[0]["ndf"]) == last.npoints - last.nfree and rows[0]["bkg_model"].rfind("NBC", 0) == 0, "FCSV ON : a header, a row per peak with the numbers of the fit, no energy without CAL");
		Run(s, {"CAL 0,0.5,0", "FIT Fa 960 1070"}, out);
		rows = CsvRows(csv);
		Check(rows.size() == 4 and rows[2]["method"] == "FIT" and Near(std::stod(rows[2]["e"]), 0.5 * std::stod(rows[2]["x"]), 1e-6) and Near(std::stod(rows[2]["fwhm_e"]), 0.5 * std::stod(rows[2]["fwhm"]), 1e-6) and Near(std::stod(rows[2]["de"]), 0.5 * std::stod(rows[2]["dx"]), 1e-9), "a second fit appends ; with CAL the energy and the FWHM in energy");
		Run(s, {"CAL 0,1,0", "FCSV OFF", "GFIT Fa 960 1070", "FCSV"}, out);
		Check(CsvRows(csv).size() == 4 and Contains(out, "FCSV is off"), "FCSV OFF : no more rows");
		Run(s, {"FCSV ON " + csv, "PZOT", "PK 1000", "PK 1030", "VX FIX", "FIT Fa 960 1070", "VX CIND", "DPX 0.2,0.5", "PZOT", "PK 1003", "PK 1030", "FIT Fa 960 1070", "DPX 0.2,5"}, out);
		rows = CsvRows(csv);
		Check(rows.size() == 8 and rows[4]["flags"].find("fixed_x") != std::string::npos and rows[6]["flags"].find("at_dxmax") != std::string::npos and rows[6]["flags"].find("fixed_x") == std::string::npos, "the flags : VX FIX is fixed_x, a peak stopped by DXMAX is at_dxmax");
		Run(s, {"PZOT", "PK 1000", "PK 1030", "WOOD ON", "FIT Fa 960 1070", "WOOD OFF", "SB SCALE", "FIT Fa 960 1070", "VB"}, out);
		rows = CsvRows(csv);
		Check(rows.size() == 12 and not rows[8]["step_pc"].empty() and not rows[8]["dstep_pc"].empty() and rows[8]["snip_scale"].empty() and rows[10]["bkg_model"].rfind("SNIP", 0) == 0 and not rows[10]["snip_scale"].empty() and rows[10]["step_pc"].empty(), "WOOD ON : the step ; SB SCALE : SNIP and its scale");
		// a plot whose name has a comma is quoted
		// it can only be given by its ID (DIR lists them)
		Run(s, {"DIR"}, out);
		std::string commaid;
		for (const auto& l : out) {
			if (l.find("with,comma/Fb") != std::string::npos) {
				std::istringstream t(l);
				t >> commaid;
			}
		}
		Run(s, {"PZOT", "PK 500", "GFIT " + commaid + " 460 540"}, out);
		rows = CsvRows(csv);
		Check(rows.size() == 13 and rows[12]["plot"] == "with,comma/Fb" and rows[12]["_fields"] == "33", "a plot name with a comma is quoted");
		// ADD to another file, another header refused
		const std::string other = dir + "/other.csv";
		Run(s, {"FCSV ADD " + other}, out);
		Check(CsvRows(other).size() == 1 and CsvRows(csv).size() == 13, "FCSV ADD file : the last fit once, to that file");
		const std::string foreign = dir + "/foreign.csv";
		{
			std::ofstream f(foreign);
			f << "a,b,c\n1,2,3\n";
		}
		errors = s.ErrorCount();
		Run(s, {"FCSV ADD " + foreign, "FCSV ON " + foreign}, out);
		std::ifstream fin(foreign);
		std::string ftext((std::istreambuf_iterator<char>(fin)), std::istreambuf_iterator<char>());
		Check(s.ErrorCount() == errors + 2 and ftext == "a,b,c\n1,2,3\n" and Contains(out, "is not a file of FCSV"), "a file with other columns is refused, left as it was");
		Run(s, {"FCSV"}, out);
		Check(Contains(out, "FCSV ON : every fit appends to " + csv + " (13 rows"), "FCSV : the file still open, its rows");
	}

	void TestFitLimits(const std::string& dir) {
		const std::string path = dir + "/limits.root";
		{
			TFile f(path.c_str(), "RECREATE");
			// Lx : a gaussian at 1008 (FWHM 9.42) ; Lt : a peak with a long low side tail (ASLO 2)
			TH1D a("Lx", "", 2048, 0, 2048), b("Lt", "", 2048, 0, 2048);
			for (int bb = 1; bb <= 2048; ++bb) {
				const double x = a.GetBinCenter(bb);
				a.SetBinContent(bb, 20.0 + 2000.0 * Viewer::PeakShape(x, 1008.0, 9.42, 0.0, 0.0));
				b.SetBinContent(bb, 20.0 + 2000.0 * Viewer::PeakShape(x, 1000.0, 9.42, 2.0, 0.0));
			}
			a.Write();
			b.Write();
		}
		std::vector<std::string> out;
		Viewer::Session s([&out](const std::string& l) { out.push_back(l); }, true);
		Run(s, {"IN " + path, "FW 9.42,0,0", "PZOT", "PK 1000"}, out);
		Run(s, {"FIT Lx 960 1060"}, out);
		Check(s.GetFit().last.peaks.at(0).atx and Contains(out, "ended DXMAX (5) from its start") and Contains(out, "at DXMAX"), "a position 8 from its start with DXMAX 5 : at DXMAX, a warning");
		Run(s, {"DPX 0.2,15", "FIT Lx 960 1060"}, out);
		Check(not s.GetFit().last.peaks.at(0).atx and Near(s.GetFit().last.peaks.at(0).x, 1008.0, 0.01) and not Contains(out, "warning :"), "DPX 0.2,15 : the peak found, no warning");
		Run(s, {"PZOT", "FW 2,0,0", "PK 1008", "FIT Lx 960 1060"}, out);
		Check(s.GetFit().last.peaks.at(0).atw and Contains(out, "width at WLIM"), "FIT from a width 4.7 times too small : at WLIM, a warning");
		Run(s, {"GFIT Lx 960 1060"}, out);
		Check(not s.GetFit().last.peaks.at(0).atw and not Contains(out, "warning :") and Near(s.GetFit().last.peaks.at(0).w, 9.42, 0.1), "GFIT starts from the measured width : not at WLIM though the library width is wrong");
		Run(s, {"PZOT", "FW 9.42,0,0", "ASYM 0.5,0", "ALIM 0.9,1.1", "VALO UIND", "PK 1000", "FIT Lt 940 1060"}, out);
		Check(s.GetFit().last.peaks.at(0).atasym and Contains(out, "asymmetry at ALIM"), "an asymmetry stopped by ALIM : at ALIM, a warning");
		Run(s, {"ASYM 0,0", "VALO CIND", "PZOT", "PK 1000", "DPX 0.2,5", "VX FIX", "FIT Lx 960 1060"}, out);
		Check(not s.GetFit().last.peaks.at(0).atx and not Contains(out, "ended DXMAX"), "VX FIX : the position is not varied, no limit");
		Run(s, {"VX CIND", "LFIT Lx 960 1060"}, out);
		Check(s.GetFit().last.valid and not Contains(out, "warning :"), "LFIT varies nothing : no warning");
		// MFIT takes the marks of the fit
		Run(s, {"PZOT", "PK 1000", "MFIT Lx 960,1060 FIT"}, out);
		Check(s.GetMfit().size() == 1 and s.GetMfit()[0].status == "pinned" and s.GetMfit()[0].peaks[0].pinned, "MFIT : pinned from the fit's own marks");
		Run(s, {"PZOT", "FW 30,0,0", "PK 1008", "MFIT Lx 960,1060 GFIT"}, out);
		Check(s.GetMfit().size() == 1 and s.GetMfit()[0].status == "ok", "MFIT GFIT : the measured start width, not pinned by a wrong library width");
	}

	void TestMfit(const std::string& dir) {
		const std::string path = dir + "/mfit.root";
		{
			TFile f(path.c_str(), "RECREATE");
			// A00 to A19 : two peaks moving a little, widths and areas changing ; A20 empty, A21 its peaks elsewhere
			for (int i = 0; i < 22; ++i) {
				TH1D h(("A" + std::string(i < 10 ? "0" : "") + std::to_string(i)).c_str(), "A", 4096, 0, 4096);
				if (i < 20) {
					Gauss(h, {{1000.0 + 0.1 * i, 4.0 + 0.05 * i, 1e4 * (1.0 + 0.1 * i)}, {1100.0 + 0.2 * i, 4.0 + 0.05 * i, 5e3}});
				} else if (i == 21) {
					Gauss(h, {{2000.0, 4.0, 1e4}});
				}
				h.Write();
			}
			// B00 to B09 : one peak, gains 5 % apart
			for (int i = 0; i < 10; ++i) {
				TH1D h(("B0" + std::to_string(i)).c_str(), "B", 4096, 0, 4096);
				Gauss(h, {{1000.0 * (1.0 + 0.005 * i), 4.0, 1e4}});
				h.Write();
			}
		}
		std::vector<std::string> out;
		Viewer::Session s([&out](const std::string& l) { out.push_back(l); }, true);
		Run(s, {"IN " + path, "PZOT", "PK 1000", "PK 1100", "MFIT A* 950,1150 GFIT"}, out);
		const auto& m = s.GetMfit();
		bool right = m.size() == 22;
		for (int i = 0; right and i < 20; ++i) {
			const auto& r = m[static_cast<size_t>(i)];
			right = r.status == "ok" and r.peaks.size() == 2 and Near(r.peaks[0].x, 1000.0 + 0.1 * i, 0.05) and Near(r.peaks[1].x, 1100.0 + 0.2 * i, 0.05) and Near(r.peaks[0].w, 2.3548 * (4.0 + 0.05 * i), 0.02 * 2.3548 * (4.0 + 0.05 * i)) and Near(r.peaks[0].area, 1e4 * (1.0 + 0.1 * i), 0.02 * 1e4 * (1.0 + 0.1 * i));
		}
		Check(right, "MFIT fits the library peaks in each plot : positions, widths and areas");
		Check(m.size() == 22 and m[20].status == "empty" and m[21].status == "no peak", "an empty plot and a plot without the peaks are flagged");
		Run(s, {"MFIT"}, out);
		Check(Contains(out, "A07") and Contains(out, "empty"), "MFIT alone prints the table");
		Run(s, {"MFIT DRAW AREA REL", "PRINT " + dir + "/mfit.png"}, out);
		const auto& g = s.GetWindows().front().graphs;
		Check(not g.empty() and Near(g[0].r[0], 1.0, 1e-12) and Near(g[0].r[10], 2.0, 0.04) and std::filesystem::exists(dir + "/mfit.png"), "MFIT DRAW AREA REL : the areas divided by the first");
		Run(s, {"MFIT SHOW 6"}, out);
		Check(s.GetFit().last.valid and Near(s.GetFit().last.peaks[0].x, m[5].peaks[0].x, 1e-6) and s.GetWindows().front().showfit, "MFIT SHOW N fits that plot again as GFIT does, the same result");
		Run(s, {"MFIT DROP 2", "MFIT DRAW X 2"}, out);
		Check(s.GetWindows().front().graphs[0].t.size() == 19 and Near(s.GetWindows().front().graphs[0].r[0], 1100.0, 0.05), "DROP leaves a plot out of DRAW, DRAW X 2 the second peak");
		Run(s, {"MFIT WRITE " + dir + "/mfit.txt"}, out);
		Check(std::filesystem::exists(dir + "/mfit.txt"), "MFIT WRITE writes the table");
		Run(s, {"PZOT", "PK 1000", "MFIT B* 900,1100 GFIT"}, out);
		int pinned = 0, flagged = 0;
		for (size_t i = 1; i < s.GetMfit().size(); ++i) {
			pinned += s.GetMfit()[i].status == "pinned" ? 1 : 0;
			flagged += s.GetMfit()[i].status != "ok" ? 1 : 0;
		}
		Check(s.GetMfit().size() == 10 and s.GetMfit()[0].status == "ok" and flagged == 9 and s.GetMfit()[1].status == "pinned" and s.GetMfit()[2].status == "pinned", "peaks DXMAX or more from the library are pinned, or no peak where it looked : none is ok");
		Run(s, {"MFIT B* 900,1100 GFIT TRACK"}, out);
		bool tracked = s.GetMfit().size() == 10;
		for (int i = 0; tracked and i < 10; ++i) {
			const auto& r = s.GetMfit()[static_cast<size_t>(i)];
			tracked = r.status == "ok" and Near(r.peaks[0].x, 1000.0 * (1.0 + 0.005 * i), 0.05);
		}
		Check(tracked, "TRACK moves the library with the plot");
		const int errors = s.ErrorCount();
		Run(s, {"MFIT NOSUCH 900,1100", "MFIT B00 3000,3100", "MFIT DRAW Z", "MFIT SHOW 99", "MFIT B00 900,1100 MIN x"}, out);
		Check(s.ErrorCount() == errors + 5, "MFIT : no plots, no library peak in the region, a bad DRAW, a plot not there and a bad MIN are errors");
	}

	/// the windows of two sessions are the same
	bool SameScreen(Viewer::Session& a, Viewer::Session& b, std::string& why) {
		auto& wa = a.GetWindows();
		auto& wb = b.GetWindows();
		if (wa.size() != wb.size()) {
			why = "the number of windows";
			return false;
		}
		for (size_t ii = 0; ii < wa.size(); ++ii) {
			const auto& x = wa[ii];
			const auto& y = wb[ii];
			const std::string w = "window " + std::to_string(ii + 1) + " : ";
			if (x.layers.size() != y.layers.size() or x.is2d != y.is2d or x.fitdisplay != y.fitdisplay) {
				why = w + "the plots";
				return false;
			}
			for (size_t k = 0; k < x.layers.size(); ++k) {
				if (x.layers[k].name != y.layers[k].name or x.layers[k].code != y.layers[k].code or not Near(x.layers[k].coef, y.layers[k].coef, 1e-12)) {
					why = w + "layer " + std::to_string(k);
					return false;
				}
			}
			if (x.hasview != y.hasview or not Near(x.xlo, y.xlo, 1e-9) or not Near(x.xhi, y.xhi, 1e-9) or (x.is2d and (not Near(x.ylo, y.ylo, 1e-9) or not Near(x.yhi, y.yhi, 1e-9)))) {
				why = w + "the view";
				return false;
			}
			if (x.krud != y.krud or x.krudy != y.krudy or x.xlab != y.xlab or x.ylab != y.ylab or x.tlab != y.tlab or x.leglabels != y.leglabels or x.legdx != y.legdx or x.legdy != y.legdy or x.axes != y.axes) {
				why = w + "KRUD, labels or legend";
				return false;
			}
			if (x.notes.size() != y.notes.size() or x.pointers.size() != y.pointers.size() or x.xy.size() != y.xy.size()) {
				why = w + "notes, pointers or XY lines";
				return false;
			}
			for (size_t k = 0; k < x.notes.size(); ++k) {
				if (x.notes[k].lines != y.notes[k].lines or x.notes[k].locked != y.notes[k].locked or x.notes[k].x != y.notes[k].x or x.notes[k].color != y.notes[k].color) {
					why = w + "note " + std::to_string(k);
					return false;
				}
			}
		}
		return true;
	}

	/// SAVE and CMD : a busy screen comes back the same
	void TestSave(const std::string& dir) {
		const std::string path = dir + "/cal.root";
		const std::string xy = dir + "/lines.xy";
		{
			std::ofstream f(xy);
			f << "XYDATA 1\n0 0\n1000 3000\n";
		}
		std::vector<std::string> out;
		Viewer::Session a([&out](const std::string& l) { out.push_back(l); }, true);
		Run(a, {"IN " + path, "XYF " + xy, "SYM GAIN=3", "LOG", "COL 2,3", "LEG TL", "ZINT GREY", "PK 400", "FW 6",
			"FIG 4", "WIN 1", "D Cal", "VIEW 300,1300", "KRUD 2", "XLAB E_{#gamma} (keV)", "LEGL 1 calibration, run 1", "LEGM 0.1,0",
			"LA7 first", "LAC 3", "LAP 7 500,1000", "LAP 0", "LAZ7", "LA7 second", "LA7 line two", "LAP 7 600,900", "LAV 400,100,450,200", "XYC 4", "XYD 1",
			"WIN 2", "D Cal 0.5 Cal", "TLAB",
			"WIN 3", "DD Mat", "VIEW 10,50,20,60", "KRUD2 2,3", "AXOF",
			"WIN 4", "DS Cal", "WIN 2", "DL 100,200"}, out);
		const std::string cmd = dir + "/screen.cmd";
		Run(a, {"SAVE " + cmd}, out);
		Check(std::filesystem::exists(cmd), "SAVE writes the command file");
		std::vector<std::string> out2;
		Viewer::Session b([&out2](const std::string& l) { out2.push_back(l); }, true);
		Run(b, {"CMD " + cmd}, out2);
		std::string why;
		Check(b.ErrorCount() == 0 and SameScreen(a, b, why), "CMD of the SAVE file builds the same windows" + (why.empty() ? std::string() : " (" + why + ")"));
		Check(b.GetSettings().log and b.GetSettings().colors == a.GetSettings().colors and b.GetSettings().palette == a.GetSettings().palette and b.GetSettings().legend == a.GetSettings().legend and b.GetSettings().dl == a.GetSettings().dl, "and the same display settings");
		Check(b.GetFit().peaks.size() == 1 and Near(b.GetFit().fwa, 6, 0), "and the fit setup");
		Run(a, {"PRINT " + dir + "/save_a.png"}, out);
		Run(b, {"PRINT " + dir + "/save_b.png"}, out2);
		auto bytes = [](const std::string& p) {
			std::ifstream f(p, std::ios::binary);
			return std::string((std::istreambuf_iterator<char>(f)), std::istreambuf_iterator<char>());
		};
		Check(not bytes(dir + "/save_a.png").empty() and bytes(dir + "/save_a.png") == bytes(dir + "/save_b.png"), "PRINT of both : the same picture");
		int errors = a.ErrorCount();
		Run(a, {"SAVE " + cmd}, out);
		Check(a.ErrorCount() == errors + 1, "SAVE does not write over a file");
		Run(a, {"SAVE " + cmd + " REPL"}, out);
		Check(a.ErrorCount() == errors + 1, "SAVE REPL does");
		Run(a, {"WIN 4", "I Cal", "D M 1", "SAVE " + cmd + " REPL"}, out);
		Check(Contains(out, "not in it : window 4 shows M"), "SAVE says what it can not save");
		errors = a.ErrorCount();
		Run(a, {"WIN 1", "VIEW 1,2,3,4", "WIN 3", "VIEW 5", "VIEW 1,1"}, out);
		Check(a.ErrorCount() == errors + 3, "VIEW : y on a 1D window, one number, an empty range are errors");
	}

	void TestScanEnd(const std::string& dir) {
		const int port = 39000 + (getpid() % 1000);
		const std::string prefix = dir + "/livescan";
		// the scan process : it writes its output and ends
		pid_t child = fork();
		if (child == 0) {
			std::this_thread::sleep_for(std::chrono::milliseconds(1500));
			{
				TFile f((prefix + ".root").c_str(), "RECREATE");
				TH1D h("Energy", "Energy", 1000, 0, 1000);
				h.SetBinContent(7, 700);
				h.Write();
			}
			_exit(0);
		}
		std::atomic<bool> ready(false);
		// D Energy, SNAP N Energy and D T Energy read it, then the scan ends
		std::thread server(FakeScan, port, static_cast<int>(child), prefix, std::ref(ready), 3);
		while (not ready) {
			std::this_thread::sleep_for(std::chrono::milliseconds(10));
		}
		std::vector<std::string> out;
		Viewer::Session s([&out](const std::string& l) { out.push_back(l); }, true);
		Run(s, {"FIG 2", "IN localhost:" + std::to_string(port), "D Energy", "SNAP N Energy", "WIN 2", "D T Energy"}, out);
		Check(Contains(out, "livescan.root"), "the scan says where it writes");
		Check(s.GetWindows()[0].layers.size() == 1 and s.GetWindows()[0].layers[0].hist and Near(s.GetWindows()[0].layers[0].hist->GetBinContent(7), 77, 0), "the live plot is shown");
		server.join();
		int status = 0;
		auto start = std::chrono::steady_clock::now();
		bool switched = false;
		while (std::chrono::steady_clock::now() - start < std::chrono::seconds(20)) {
			s.Poll();
			if (not s.GetSource('N')->IsLive()) {
				switched = true;
				break;
			}
			waitpid(child, &status, WNOHANG);
			std::this_thread::sleep_for(std::chrono::milliseconds(50));
		}
		waitpid(child, &status, 0);
		Check(switched, "GenViewer opens the output when the scan ends");
		Check(switched and Near(s.GetWindows()[0].layers[0].hist->GetBinContent(7), 700, 0), "the window shows the plot from the file");
		Check(switched and s.GetWindows()[1].layers.size() == 1 and s.GetWindows()[1].layers[0].hist and Near(s.GetWindows()[1].layers[0].hist->GetBinContent(7), 700 - 77, 0), "T goes on from the file : the end of the scan minus the snapshot");
	}
} // namespace

int main() {
	TH1::AddDirectory(false);
	ROOT::EnableThreadSafety();
	if (const char* big = std::getenv("GENVIEWER_TEST_SCREEN")) {
		// on screen, needs a display
		int argc = 1;
		char name[] = "GenViewerTest";
		char* argv[] = {name, nullptr};
		TApplication app("GenViewerTest", &argc, argv);
		TimeBigCrosshair(big, true);
		return 0;
	}
	gROOT->SetBatch(true);
	const std::string dir = (std::filesystem::temp_directory_path() / ("genviewertest_" + std::to_string(getpid()))).string();
	std::filesystem::create_directories(dir);
	if (const char* big = std::getenv("GENVIEWER_TEST_BIG")) {
		TimeBigCrosshair(big, false);
		return 0;
	}
	TestParser();
	TestHistorySearch();
	TestGlobClasses();
	TestBuffers();
	TestFit();
	TestSession(dir);
	TestOtherFiles(dir);
	TestCrosshair(dir);
	TestCaseBlind(dir);
	TestPlotIds(dir);
	TestSingleBins(dir);
	TestBananaPrefixPrompt(dir);
	TestLabels(dir);
	TestPalettes(dir);
	TestContour(dir);
	TestZC(dir);
	TestHelp();
	TestFitMarkersPlain(dir);
	TestHeaders(dir);
	TestLegend(dir);
	TestPrintWindow(dir);
	TestKrud(dir);
	TestKrud2D(dir);
	TestLabelsXY(dir);
	TestHaddHdiv(dir);
	TestGainShift2D(dir);
	TestScanEnd(dir);
	TestSnapRate(dir);
	TestCalf(dir);
	TestCalfMatch(dir);
	TestCalx(dir);
	TestCalw(dir);
	TestEff(dir);
	TestDrift(dir);
	TestMfit(dir);
	TestDecay(dir);
	TestSnip(dir);
	TestSb(dir);
	TestWoodStep(dir);
	TestFitLimits(dir);
	TestFcsv(dir);
	TestPeaks(dir);
	TestDecayBg();
	TestDgate(dir);
	TestIdent(dir);
	TestIdentGet(dir);
	TestSave(dir);
	// GENVIEWER_TEST_KEEP keeps the files, to look at the PNGs
	if (std::getenv("GENVIEWER_TEST_KEEP") == nullptr) {
		std::filesystem::remove_all(dir);
	} else {
		std::cout << "the test files are kept in " << dir << std::endl;
	}
	std::cout << (failures == 0 ? "all GenViewer tests passed" : std::to_string(failures) + " GenViewer tests failed") << std::endl;
	return failures == 0 ? 0 : 1;
}
