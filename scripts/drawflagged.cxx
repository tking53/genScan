// Draws a grid of the flagged traces that GenPileupTester saved in the examples folder of its out.root.
// Each cell: the baseline subtracted trace on top, the filter (blue) and the threshold (red) below.
// A pulse was found where the blue line goes above the red one.
//
//   root -l 'drawflagged.cxx("pu_d0.root")'            first 12 hits, 4 x 3
//   root -l 'drawflagged.cxx("pu_d0.root", 12)'        the next 12
//   root -l 'drawflagged.cxx("pu_d0.root", 0, 5, 4)'   5 x 4 grid
//   root -l -b -q 'drawflagged.cxx("pu_d0.root", 0, 4, 3, "d0.pdf")'   every hit, one page per grid, into d0.pdf
//
// Written by Claude.
#include <algorithm>
#include <cctype>
#include <iostream>
#include <string>
#include <vector>

#include "TCanvas.h"
#include "TDirectory.h"
#include "TFile.h"
#include "TH1.h"
#include "TKey.h"
#include "TLatex.h"
#include "TPad.h"

namespace {
	/// @brief hit number of a key named hit<N>_trace, -1 for any other key
	int HitNumber(const std::string& name) {
		const std::string prefix = "hit";
		const std::string suffix = "_trace";
		if( name.size() <= prefix.size() + suffix.size() || name.compare(0, prefix.size(), prefix) != 0 || name.compare(name.size() - suffix.size(), suffix.size(), suffix) != 0 ) {
			return -1;
		}
		const std::string digits = name.substr(prefix.size(), name.size() - prefix.size() - suffix.size());
		if( !std::all_of(digits.begin(), digits.end(), [](unsigned char c) { return std::isdigit(c) != 0; }) ) {
			return -1;
		}
		return std::stoi(digits);
	}

	void DrawCell(TDirectory* dir, int hit, double x1, double y1, double x2, double y2) {
		const std::string base = "hit" + std::to_string(hit);
		auto trace = dynamic_cast<TH1*>(dir->Get((base + "_trace").c_str()));
		auto filter = dynamic_cast<TH1*>(dir->Get((base + "_filter").c_str()));
		auto threshold = dynamic_cast<TH1*>(dir->Get((base + "_threshold").c_str()));
		if( trace == nullptr || filter == nullptr || threshold == nullptr ) {
			return;
		}
		const double split = y1 + 0.55 * (y2 - y1);
		auto mother = gPad;

		auto top = new TPad(("top" + std::to_string(hit)).c_str(), "", x1, split, x2, y2);
		top->SetBottomMargin(0.0);
		top->SetTopMargin(0.12);
		top->SetLeftMargin(0.14);
		top->SetRightMargin(0.03);
		top->Draw();
		top->cd();
		// The title of the trace says how many pulses were found after and before the main one
		const std::string title = trace->GetTitle();
		const auto comma = title.find(", ");
		const std::string counts = comma == std::string::npos ? title : title.substr(comma + 2);
		trace->SetStats(false);
		trace->SetTitle("");
		trace->SetLineColor(kBlack);
		trace->GetYaxis()->SetLabelSize(0.07);
		trace->GetYaxis()->SetTitle("");
		trace->Draw("hist");
		TLatex label;
		label.SetNDC();
		label.SetTextSize(0.08);
		label.DrawLatex(0.15, 0.91, ("hit " + std::to_string(hit) + " : " + counts).c_str());
		mother->cd();

		auto bottom = new TPad(("bottom" + std::to_string(hit)).c_str(), "", x1, y1, x2, split);
		bottom->SetTopMargin(0.0);
		bottom->SetBottomMargin(0.18);
		bottom->SetLeftMargin(0.14);
		bottom->SetRightMargin(0.03);
		bottom->Draw();
		bottom->cd();
		filter->SetStats(false);
		filter->SetTitle("");
		filter->SetLineColor(kBlue);
		threshold->SetLineColor(kRed);
		const double high = std::max(filter->GetMaximum(), threshold->GetMaximum());
		filter->SetMaximum(1.1 * high);
		filter->SetMinimum(std::min(filter->GetMinimum(), 0.0) * 1.1);
		filter->GetXaxis()->SetLabelSize(0.08);
		filter->GetYaxis()->SetLabelSize(0.08);
		filter->GetXaxis()->SetTitle("");
		filter->GetYaxis()->SetTitle("");
		filter->Draw("hist");
		threshold->Draw("hist same");
		mother->cd();
	}
}

void drawflagged(const std::string& filename, int first = 0, int nx = 4, int ny = 3, const std::string& pdf = "") {
	auto file = TFile::Open(filename.c_str());
	if( file == nullptr || file->IsZombie() ) {
		std::cout << "Cannot open " << filename << std::endl;
		return;
	}
	auto dir = dynamic_cast<TDirectory*>(file->Get("examples"));
	if( dir == nullptr ) {
		std::cout << filename << " has no examples folder, is it a GenPileupTester output?" << std::endl;
		return;
	}
	if( nx < 1 || ny < 1 ) {
		std::cout << "The grid needs at least one column and one row" << std::endl;
		return;
	}

	// Hit numbers saved in the file, in order
	std::vector<int> hits;
	for( auto obj : *dir->GetListOfKeys() ) {
		const int hit = HitNumber(obj->GetName());
		if( hit >= 0 ) {
			hits.push_back(hit);
		}
	}
	std::sort(hits.begin(), hits.end());
	if( hits.empty() ) {
		std::cout << "No flagged traces in " << filename << std::endl;
		return;
	}

	const int percanvas = nx * ny;
	const int nhits = static_cast<int>(hits.size());
	const bool topdf = !pdf.empty();
	// For a pdf every hit is drawn, otherwise only one canvas from the first hit
	const int start = topdf ? 0 : std::max(0, first);
	const int stop = topdf ? nhits : std::min(nhits, start + percanvas);
	if( start >= stop ) {
		std::cout << "Only " << nhits << " flagged traces in " << filename << std::endl;
		return;
	}

	int page = 0;
	for( int begin = start; begin < stop; begin += percanvas, ++page ) {
		const int last = std::min(stop, begin + percanvas) - 1;
		const std::string title = filename + ", hits " + std::to_string(begin) + " to " + std::to_string(last);
		auto canvas = new TCanvas(("flagged" + std::to_string(page)).c_str(), title.c_str(), 400 * nx, 300 * ny);
		for( int ii = 0; ii < percanvas && begin + ii < stop; ++ii ) {
			const int col = ii % nx;
			const int row = ii / nx;
			canvas->cd();
			DrawCell(dir, hits[begin + ii], static_cast<double>(col) / nx, 1.0 - static_cast<double>(row + 1) / ny, static_cast<double>(col + 1) / nx, 1.0 - static_cast<double>(row) / ny);
		}
		canvas->Update();
		if( topdf ) {
			// pdf( opens a file with several pages, pdf) closes it
			const bool firstpage = (begin == start);
			const bool lastpage = (begin + percanvas >= stop);
			std::string name = pdf;
			if( firstpage && !lastpage ) {
				name += "(";
			} else if( lastpage && !firstpage ) {
				name += ")";
			}
			canvas->Print(name.c_str(), "pdf");
		}
	}
	std::cout << nhits << " flagged traces in " << filename << std::endl;
}
