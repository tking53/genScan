// Fits the deuteron edge of a GenTof response matrix (light vs neutron energy), slice by slice in neutron energy.
// A neutron of energy E gives a deuteron at most 8/9 E, so the light of each slice ends at the light of that recoil,
// smeared by the light resolution. The edges give the deuteron light output L_d(E_d) and the light resolution.
//
//   root -l -b -q 'GenTofEdge.cxx("run2tof.root", "run2edge")'
//   root -l -b -q 'GenTofEdge.cxx("run2tof.root", "run2edge", "response_relativistic_psd", 0.5, 10.0)'
//
// input      : GenTof output
// prefix     : output name, writes prefix.root, prefix.pdf and prefix.yaml
// histogram  : response matrix, x light (keVee), y neutron energy (MeV)
// emin, emax : neutron energy range (MeV)
// width      : slice width relative to the energy, slices have at least 3 energy bins
// min_counts : counts a slice needs
//
// Each slice is fitted with (a + b (L - L_e)) * erfc((L - L_e) / (sqrt(2) sigma)) / 2 + c, and kept when the fit
// converged, the edge L_e is known to 5 %, is above twice the light threshold and is not above the edges of higher
// energy slices. Through the edges (E_d = 8/9 of the mean neutron energy of the slice):
//   Cecil    : L = a E - b (1 - exp(-c E^d))
//   Kornilov : L = L0 E^2 / (E + L1)
// and through sigma / L_e : sqrt(alpha^2 + beta^2 / L + gamma^2 / L^2).
//
// Written by Claude.
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iostream>
#include <limits>
#include <memory>
#include <sstream>
#include <string>
#include <vector>

#include "TCanvas.h"
#include "TF1.h"
#include "TFile.h"
#include "TFitResult.h"
#include "TFitResultPtr.h"
#include "TGraph.h"
#include "TGraphErrors.h"
#include "TH1D.h"
#include "TH2.h"
#include "TLegend.h"
#include "TLine.h"
#include "TMath.h"
#include "TPad.h"
#include "TStyle.h"

namespace {
	struct Slice {
		int first = 0; ///< first energy bin
		int last = 0; ///< last energy bin
		double low = 0.0; ///< neutron energy range (MeV)
		double high = 0.0;
		double energy = 0.0; ///< mean neutron energy (MeV)
		TH1D* light = nullptr; ///< light of the slice, with the fit
		TF1* fit = nullptr;
		bool good = false;
		double edge = 0.0; ///< keVee
		double edge_error = 0.0;
		double sigma = 0.0; ///< keVee
		double sigma_error = 0.0;
		double threshold = 0.0; ///< lowest light with counts
	};

	/// p : a, b, edge, sigma, c
	double EdgeShape(double* x, double* p) {
		const double distance = x[0] - p[2];
		return (p[0] + p[1] * distance) * 0.5 * TMath::Erfc(distance / (std::sqrt(2.0) * p[3])) + p[4];
	}

	double Cecil(double* x, double* p) {
		return p[0] * x[0] - p[1] * (1.0 - std::exp(-p[2] * std::pow(x[0], p[3])));
	}

	double Kornilov(double* x, double* p) {
		return p[0] * x[0] * x[0] / (x[0] + p[1]);
	}

	double Resolution(double* x, double* p) {
		return std::sqrt(p[0] * p[0] + p[1] * p[1] / x[0] + p[2] * p[2] / (x[0] * x[0]));
	}

	std::string Text(double value, int precision = 4) {
		std::ostringstream stream;
		stream.precision(precision);
		stream << value;
		return stream.str();
	}

	/// light of the energy bins [first, last], edge seed where the smoothed light falls fastest, then the edge fit
	Slice FitSlice(TH2* response, TH1D* energies, int first, int last, int index) {
		Slice slice;
		slice.first = first;
		slice.last = last;
		slice.low = response->GetYaxis()->GetBinLowEdge(first);
		slice.high = response->GetYaxis()->GetBinUpEdge(last);
		energies->GetXaxis()->SetRange(first, last);
		slice.energy = energies->GetMean();
		energies->GetXaxis()->SetRange();

		const std::string name = "slice_" + std::to_string(index);
		slice.light = response->ProjectionX(name.c_str(), first, last);
		slice.light->SetDirectory(nullptr);
		slice.light->SetTitle(("E_{n} " + Text(slice.low) + " - " + Text(slice.high) + " MeV; Light (keVee); Counts").c_str());

		// rebin to about 80 bins between the threshold and the light holding 99.5 % of the counts
		const int nbins = slice.light->GetNbinsX();
		const double total = slice.light->Integral(1, nbins);
		int threshold_bin = 1;
		while (threshold_bin < nbins and slice.light->GetBinContent(threshold_bin) <= 0.0) {
			++threshold_bin;
		}
		int top_bin = nbins;
		double sum = 0.0;
		for (int ii = 1; ii <= nbins; ++ii) {
			sum += slice.light->GetBinContent(ii);
			if (sum >= 0.995 * total) {
				top_bin = ii;
				break;
			}
		}
		slice.threshold = slice.light->GetBinLowEdge(threshold_bin);
		const double top = slice.light->GetXaxis()->GetBinUpEdge(top_bin);
		int factor = std::max(1, (top_bin - threshold_bin) / 80);
		while (nbins % factor != 0) {
			--factor;
		}
		slice.light->Rebin(factor);

		std::unique_ptr<TH1D> smooth(static_cast<TH1D*>(slice.light->Clone((name + "_smooth").c_str())));
		smooth->SetDirectory(nullptr);
		smooth->Smooth(2);
		// seed : the recoil hump is the maximum of counts x light (the low light counts near the threshold have little
		// light), the edge where the counts above it fall to half of it
		const int rebinned = slice.light->GetNbinsX();
		const int search_first = std::max(2, slice.light->FindBin(2.0 * slice.threshold));
		const int search_last = std::min(rebinned - 1, slice.light->FindBin(top) + 5);
		int hump = -1;
		double weighted = 0.0;
		for (int ii = search_first; ii <= search_last; ++ii) {
			const double value = smooth->GetBinContent(ii) * slice.light->GetBinCenter(ii);
			if (value > weighted) {
				weighted = value;
				hump = ii;
			}
		}
		if (hump < 0) {
			return slice;
		}
		int seed = -1;
		for (int ii = hump + 1; ii <= rebinned; ++ii) {
			if (smooth->GetBinContent(ii) < 0.5 * smooth->GetBinContent(hump)) {
				seed = ii;
				break;
			}
		}
		if (seed < 0) {
			return slice;
		}

		const double edge = slice.light->GetBinCenter(seed);
		const double sigma = 0.1 * edge;
		const double plateau = std::max(1.0, smooth->GetBinContent(slice.light->FindBin(edge - 2.0 * sigma)));
		const double above = smooth->GetBinContent(slice.light->FindBin(edge + 4.0 * sigma));
		const double fit_low = std::max(slice.threshold, edge - 3.0 * sigma - 0.15 * edge);
		const double fit_high = edge + 4.0 * sigma;
		TF1 shape((name + "_fit").c_str(), EdgeShape, fit_low, fit_high, 5);
		shape.SetParNames("a", "b", "edge", "sigma", "c");
		shape.SetParameters(plateau, 0.0, edge, sigma, std::min(above, 0.5 * plateau));
		shape.SetParLimits(2, 0.5 * edge, 1.5 * edge);
		shape.SetParLimits(3, 0.01 * edge, 0.5 * edge);
		shape.SetParLimits(4, 0.0, plateau);
		shape.SetLineColor(kRed);
		TFitResultPtr result = slice.light->Fit(&shape, "QRLS");
		slice.fit = slice.light->GetFunction(shape.GetName());
		if (static_cast<int>(result) != 0 or not result.Get() or not result->IsValid() or not slice.fit) {
			return slice;
		}
		slice.edge = slice.fit->GetParameter(2);
		slice.edge_error = slice.fit->GetParError(2);
		slice.sigma = slice.fit->GetParameter(3);
		slice.sigma_error = slice.fit->GetParError(3);
		// an edge near the threshold is the threshold, not the deuteron edge
		slice.good = slice.sigma > 0.0 and slice.edge > 2.0 * slice.threshold and slice.edge_error < 0.05 * slice.edge and slice.sigma < 0.4 * slice.edge;
		return slice;
	}
}

void GenTofEdge(const std::string& input, const std::string& prefix, const std::string& histogram = "response_relativistic_llr",
		double emin = 0.5, double emax = 10.0, double width = 0.05, double min_counts = 2000.0) {
	std::unique_ptr<TFile> file(TFile::Open(input.c_str(), "READ"));
	if (not file or file->IsZombie()) {
		std::cerr << "can't open " << input << std::endl;
		return;
	}
	auto stored = dynamic_cast<TH2*>(file->Get(histogram.c_str()));
	if (not stored) {
		std::cerr << "no 2D histogram " << histogram << " in " << input << std::endl;
		return;
	}
	auto response = static_cast<TH2*>(stored->Clone("response"));
	response->SetDirectory(nullptr);
	file->Close();

	// slices : merge energy bins until the slice is wide enough and has enough counts
	TAxis* energy_axis = response->GetYaxis();
	const int nlight = response->GetNbinsX();
	std::unique_ptr<TH1D> energies(response->ProjectionY("energies", 1, nlight));
	energies->SetDirectory(nullptr);
	const int first_bin = std::max(1, energy_axis->FindBin(emin));
	const int last_bin = std::min(energy_axis->GetNbins(), energy_axis->FindBin(emax));
	std::vector<Slice> slices;
	int first = first_bin;
	while (first <= last_bin) {
		bool complete = false;
		int last = first;
		for (; last <= last_bin; ++last) {
			const double low = energy_axis->GetBinLowEdge(first);
			const double high = energy_axis->GetBinUpEdge(last);
			const double counts = response->Integral(1, nlight, first, last);
			if (last - first + 1 >= 3 and high - low >= width * 0.5 * (low + high) and counts >= min_counts) {
				complete = true;
				break;
			}
		}
		if (not complete) {
			break;
		}
		slices.push_back(FitSlice(response, energies.get(), first, last, static_cast<int>(slices.size())));
		first = last + 1;
	}

	// the edge rises with the energy : going down from the highest slice, an edge above the lowest edge of the slices
	// above it is not a deuteron edge (a slice below the light threshold has only random background with no edge)
	double lowest_above = std::numeric_limits<double>::infinity();
	for (auto slice = slices.rbegin(); slice != slices.rend(); ++slice) {
		if (not slice->good) {
			continue;
		}
		if (slice->edge > lowest_above) {
			slice->good = false;
			continue;
		}
		lowest_above = slice->edge;
	}

	// edges and resolution
	auto edges = new TGraphErrors();
	edges->SetName("edge");
	edges->SetTitle("deuteron edge; Deuteron energy E_{d} = 8/9 E_{n} (MeV); Light (keVee)");
	auto resolution = new TGraphErrors();
	resolution->SetName("resolution");
	resolution->SetTitle("light resolution at the edge; Light (keVee); #sigma / L");
	int good = 0;
	for (const auto& slice : slices) {
		if (not slice.good) {
			continue;
		}
		const int point = edges->GetN();
		edges->SetPoint(point, 8.0 / 9.0 * slice.energy, slice.edge);
		edges->SetPointError(point, 8.0 / 9.0 * (slice.high - slice.low) / std::sqrt(12.0), slice.edge_error); // slice width as energy error
		resolution->SetPoint(point, slice.edge, slice.sigma / slice.edge);
		resolution->SetPointError(point, slice.edge_error, slice.sigma_error / slice.edge);
		++good;
	}
	std::cout << good << " of " << slices.size() << " slices fitted between " << emin << " and " << emax << " MeV" << std::endl;
	if (good < 5) {
		std::cerr << "not enough edges for the light output fits" << std::endl;
		return;
	}

	const double ed_max = 8.0 / 9.0 * emax * 1.05;
	// Cecil has 4 correlated parameters and local minima : several starts, the best chi2 is kept
	auto cecil = new TF1("cecil", Cecil, 0.0, ed_max, 4);
	cecil->SetParNames("a", "b", "c", "d");
	cecil->SetParLimits(0, 0.0, 1.0e5);
	cecil->SetParLimits(1, 0.0, 1.0e6);
	cecil->SetParLimits(2, 0.0, 10.0);
	cecil->SetParLimits(3, 0.1, 3.0);
	cecil->SetLineColor(kRed);
	const std::vector<std::vector<double>> starts = {
		{830.0, 2820.0, 0.25, 0.93}, // EJ-301 protons (Cecil) in keVee
		{620.0, 1850.0, 0.29, 0.96},
		{600.0, 1000.0, 0.5, 1.0},
		{500.0, 300.0, 1.0, 1.5},
		{700.0, 4000.0, 0.15, 0.9},
	};
	std::vector<double> best;
	double best_chi2 = -1.0;
	for (const auto& start : starts) {
		cecil->SetParameters(start.data());
		TFitResultPtr result = edges->Fit(cecil, "QSN");
		if (static_cast<int>(result) == 0 and (best_chi2 < 0.0 or cecil->GetChisquare() < best_chi2)) {
			best_chi2 = cecil->GetChisquare();
			best.assign(cecil->GetParameters(), cecil->GetParameters() + 4);
		}
	}
	if (not best.empty()) {
		cecil->SetParameters(best.data());
	}
	edges->Fit(cecil, "QS");
	auto kornilov = new TF1("kornilov", Kornilov, 0.0, ed_max, 2);
	kornilov->SetParNames("L0", "L1");
	kornilov->SetParameters(600.0, 2.5);
	kornilov->SetLineColor(kBlue);
	edges->Fit(kornilov, "QS+");
	auto resolution_fit = new TF1("resolution_fit", Resolution, 0.0, 1.0e4, 3);
	resolution_fit->SetParNames("alpha", "beta", "gamma");
	resolution_fit->SetParameters(0.1, 1.0, 1.0);
	resolution_fit->SetLineColor(kRed);
	resolution->Fit(resolution_fit, "QS");

	auto chi2_ndf = [](TF1* fit) {
		return fit->GetNDF() > 0 ? fit->GetChisquare() / fit->GetNDF() : 0.0;
	};
	std::cout << "Cecil    L = a E - b (1 - exp(-c E^d)) : a " << cecil->GetParameter(0) << " b " << cecil->GetParameter(1) << " c " << cecil->GetParameter(2) << " d " << cecil->GetParameter(3) << " chi2/ndf " << chi2_ndf(cecil) << std::endl;
	std::cout << "Kornilov L = L0 E^2 / (E + L1)         : L0 " << kornilov->GetParameter(0) << " L1 " << kornilov->GetParameter(1) << " chi2/ndf " << chi2_ndf(kornilov) << std::endl;
	std::cout << "resolution sigma / L = sqrt(alpha^2 + beta^2 / L + gamma^2 / L^2) : alpha " << std::abs(resolution_fit->GetParameter(0)) << " beta " << std::abs(resolution_fit->GetParameter(1)) << " gamma " << std::abs(resolution_fit->GetParameter(2)) << " chi2/ndf " << chi2_ndf(resolution_fit) << std::endl;

	// edge curves on the response : L_d(8/9 E) and 3 sigma above
	auto curve = new TGraph();
	curve->SetName("edge_curve");
	auto curve_high = new TGraph();
	curve_high->SetName("edge_curve_3sigma");
	for (int ii = 0; ii <= 200; ++ii) {
		const double energy = emin + (emax - emin) * ii / 200.0;
		const double light = cecil->Eval(8.0 / 9.0 * energy);
		if (light <= 0.0) {
			continue;
		}
		curve->SetPoint(curve->GetN(), light, energy);
		curve_high->SetPoint(curve_high->GetN(), light * (1.0 + 3.0 * resolution_fit->Eval(light)), energy);
	}
	curve->SetLineColor(kRed);
	curve->SetLineWidth(2);
	curve_high->SetLineColor(kRed);
	curve_high->SetLineStyle(2);
	curve_high->SetLineWidth(2);

	// pdf : slices 4 x 3 per page, then the edges, the resolution and the response
	gStyle->SetOptStat(0);
	const std::string pdf = prefix + ".pdf";
	TCanvas canvas("canvas", "canvas", 1600, 1200);
	canvas.Print((pdf + "[").c_str());
	std::vector<std::unique_ptr<TLine>> lines;
	const int per_page = 12;
	for (size_t ii = 0; ii < slices.size(); ++ii) {
		if (ii % per_page == 0) {
			if (ii > 0) {
				canvas.Print(pdf.c_str());
			}
			canvas.Clear();
			canvas.Divide(4, 3);
		}
		canvas.cd(static_cast<int>(ii % per_page) + 1);
		const auto& slice = slices[ii];
		TH1D* light = slice.light;
		const double reach = slice.edge > 0.0 ? 1.6 * slice.edge : light->GetXaxis()->GetXmax();
		light->GetXaxis()->SetRangeUser(slice.threshold, reach);
		std::string title = "E_{n} " + Text(slice.low) + " - " + Text(slice.high) + " MeV";
		title += slice.good ? ", edge " + Text(slice.edge) + " #pm " + Text(slice.edge_error, 2) + " keVee" : ", rejected";
		light->SetTitle((title + "; Light (keVee); Counts").c_str());
		light->Draw("hist");
		if (slice.fit) {
			slice.fit->Draw("same");
		}
		if (slice.good) {
			lines.emplace_back(new TLine(slice.edge, 0.0, slice.edge, light->GetMaximum()));
			lines.back()->SetLineColor(slice.good ? kGreen + 2 : kGray);
			lines.back()->SetLineStyle(2);
			lines.back()->Draw();
		}
	}
	canvas.Print(pdf.c_str());

	canvas.Clear();
	canvas.Divide(2, 1);
	canvas.cd(1);
	edges->SetMarkerStyle(20);
	edges->Draw("AP");
	TLegend legend(0.15, 0.75, 0.6, 0.88);
	legend.AddEntry(cecil, ("Cecil, #chi^{2}/ndf " + Text(chi2_ndf(cecil), 3)).c_str(), "l");
	legend.AddEntry(kornilov, ("Kornilov, #chi^{2}/ndf " + Text(chi2_ndf(kornilov), 3)).c_str(), "l");
	legend.Draw();
	canvas.cd(2);
	resolution->SetMarkerStyle(20);
	resolution->Draw("AP");
	canvas.Print(pdf.c_str());

	TCanvas overlay("response_edge", "response with the deuteron edge", 1600, 1200);
	overlay.SetLogz();
	response->SetTitle((histogram + " with L_{d}(8/9 E_{n}) (solid) and 3 #sigma above (dashed)").c_str());
	response->Draw("colz");
	curve->Draw("L same");
	curve_high->Draw("L same");
	overlay.Print(pdf.c_str());
	canvas.Print((pdf + "]").c_str());

	// root file
	TFile output((prefix + ".root").c_str(), "RECREATE");
	for (const auto& slice : slices) {
		slice.light->GetXaxis()->SetRange();
		slice.light->Write();
	}
	edges->Write();
	resolution->Write();
	curve->Write();
	curve_high->Write();
	overlay.Write();
	output.Close();

	// yaml with the parameters
	std::ofstream yaml(prefix + ".yaml");
	yaml << "input: " << input << "\n";
	yaml << "histogram: " << histogram << "\n";
	yaml << "neutron_energy: {min: " << emin << ", max: " << emax << "} # MeV\n";
	yaml << "slices: {fitted: " << good << ", total: " << slices.size() << "}\n";
	yaml << "cecil: # L = a E - b (1 - exp(-c E^d)), E deuteron energy (MeV), L light (keVee)\n";
	yaml << "  a: " << cecil->GetParameter(0) << "\n  b: " << cecil->GetParameter(1) << "\n  c: " << cecil->GetParameter(2) << "\n  d: " << cecil->GetParameter(3) << "\n  chi2_ndf: " << chi2_ndf(cecil) << "\n";
	yaml << "kornilov: # L = L0 E^2 / (E + L1)\n";
	yaml << "  L0: " << kornilov->GetParameter(0) << "\n  L1: " << kornilov->GetParameter(1) << "\n  chi2_ndf: " << chi2_ndf(kornilov) << "\n";
	yaml << "resolution: # sigma / L = sqrt(alpha^2 + beta^2 / L + gamma^2 / L^2), L in keVee\n";
	yaml << "  alpha: " << std::abs(resolution_fit->GetParameter(0)) << "\n  beta: " << std::abs(resolution_fit->GetParameter(1)) << "\n  gamma: " << std::abs(resolution_fit->GetParameter(2)) << "\n  chi2_ndf: " << chi2_ndf(resolution_fit) << "\n";
	yaml << "points: # [neutron energy low, high, mean (MeV), deuteron energy (MeV), edge (keVee), edge error, sigma (keVee), sigma error]\n";
	for (const auto& slice : slices) {
		if (slice.good) {
			yaml << "  - [" << slice.low << ", " << slice.high << ", " << slice.energy << ", " << 8.0 / 9.0 * slice.energy << ", " << slice.edge << ", " << slice.edge_error << ", " << slice.sigma << ", " << slice.sigma_error << "]\n";
		}
	}
	std::cout << "wrote " << prefix << ".root, " << pdf << " and " << prefix << ".yaml" << std::endl;
}
