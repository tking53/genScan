// GenBayesUnfold tests : synthetic response functions with known weights
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iostream>
#include <memory>
#include <random>
#include <string>
#include <vector>

#include <spdlog/spdlog.h>

#include <TFile.h>
#include <TGraph.h>
#include <TH1D.h>
#include <TH2D.h>
#include <THStack.h>
#include <TList.h>
#include <TNamed.h>
#include <TTree.h>

#include "BayesConfig.hpp"
#include "ResponseSet.hpp"
#include "RichardsonLucy.hpp"
#include "Unfold.hpp"

namespace {
	int Failures = 0;

	void Check(bool ok, const std::string& what) {
		if (not ok) {
			++Failures;
			std::cout << "FAILED : " << what << std::endl;
		}
	}

	bool Near(double a, double b, double tol) {
		return std::fabs(a - b) <= tol;
	}

	// x : 400 bins of 10 keV ; y : 20 states of 200 keV (centres 100 to 3900)
	constexpr int NX = 400, NY = 20;
	constexpr double XMAX = 4000.0;

	/// the response of a gamma ray of energy e per bin of x : a full-energy peak (60 %), a flat Compton shelf to the
	/// Compton edge (30 %), a single escape peak (10 %, in the peak below 1022 keV) ; eff of it detected
	std::vector<double> Shape(double e, double eff) {
		std::vector<double> v(NX, 0.0);
		const double w = XMAX / NX;
		const double sigma = 10.0 + 0.01 * e;
		const double edge = e * (1.0 - 1.0 / (1.0 + 2.0 * e / 511.0));
		const double esc = e > 1022.0 ? 0.1 : 0.0;
		for (int i = 0; i < NX; ++i) {
			const double x = (i + 0.5) * w;
			auto g = [&](double c) { return w * std::exp(-0.5 * std::pow((x - c) / sigma, 2)) / (sigma * std::sqrt(2.0 * M_PI)); };
			v[i] += (0.6 + 0.1 - esc) * g(e) + esc * g(e - 511.0);
			if (x < edge) {
				v[i] += 0.3 * w / edge;
			}
		}
		for (double& a : v) {
			a *= eff;
		}
		return v;
	}

	double Eff(int j) {
		return 0.5 + 0.4 * j / (NY - 1.0);
	}

	/// the true incident counts : four states
	std::vector<double> Truth() {
		std::vector<double> t(NY, 0.0);
		t[2] = 200000.0;
		t[7] = 500000.0;
		t[11] = 100000.0;
		t[16] = 300000.0;
		return t;
	}

	/// what a weight is with Normalize (each response summed to 1 over x) : the counts the state puts in the data,
	/// incident times its efficiency (the sum of its shape)
	std::vector<double> Detected() {
		std::vector<double> t = Truth();
		for (int j = 0; j < NY; ++j) {
			double s = 0.0;
			for (double v : Shape((j + 0.5) * XMAX / NY, Eff(j))) {
				s += v;
			}
			t[j] *= s;
		}
		return t;
	}

	struct Files {
		std::string dir, resp, data, list, bkg, data2, wrong;
	};

	/// the matrix (1e6 events per state, eff detected), the data (Poisson of the truth), the same as a list of TH1,
	/// a background, data with it, and data of another binning
	Files Make(const std::string& dir) {
		Files f{dir, dir + "/resp.root", dir + "/data.root", dir + "/list.root", dir + "/bkg.root", dir + "/data2.root", dir + "/wrong.root"};
		TH2D m("resp", "", NX, 0, XMAX, NY, 0, XMAX);
		std::vector<std::vector<double>> norm(NY);
		for (int j = 0; j < NY; ++j) {
			const double e = m.GetYaxis()->GetBinCenter(j + 1);
			norm[j] = Shape(e, Eff(j));
			for (int i = 0; i < NX; ++i) {
				m.SetBinContent(i + 1, j + 1, 1.0e6 * norm[j][i]);
			}
		}
		{
			TFile out(f.resp.c_str(), "RECREATE");
			m.Write();
		}
		{
			TFile out(f.list.c_str(), "RECREATE");
			for (int j = 0; j < NY; ++j) {
				std::unique_ptr<TH1D> h(m.ProjectionX(("lvl_" + std::to_string(j + 1)).c_str(), j + 1, j + 1));
				h->Write();
			}
		}
		std::mt19937_64 rng(4242);
		const auto t = Truth();
		TH1D d("data", "", NX, 0, XMAX), b("bkg", "", NX, 0, XMAX), d2("data", "", NX, 0, XMAX);
		for (int i = 0; i < NX; ++i) {
			double mu = 0.0;
			for (int j = 0; j < NY; ++j) {
				mu += t[j] * norm[j][i];
			}
			const double x = (i + 0.5) * XMAX / NX;
			const double bg = 2000.0 * std::exp(-x / 600.0) + 20.0;
			b.SetBinContent(i + 1, bg);
			std::poisson_distribution<long long> p(mu), p2(mu + bg);
			d.SetBinContent(i + 1, static_cast<double>(p(rng)));
			d2.SetBinContent(i + 1, static_cast<double>(p2(rng)));
		}
		{
			TFile out(f.data.c_str(), "RECREATE");
			d.Write();
		}
		{
			TFile out(f.bkg.c_str(), "RECREATE");
			b.Write();
		}
		{
			TFile out(f.data2.c_str(), "RECREATE");
			d2.Write();
		}
		{
			TFile out(f.wrong.c_str(), "RECREATE");
			TH1D w("data", "", NX + 1, 0, XMAX);
			w.Write();
		}
		return f;
	}

	std::string Matrix(const Files& f, const std::string& out, const std::string& extra, const std::string& data = "") {
		// the CPU (double) is the reference ; the GPU tests say Compute themselves
		const std::string compute = extra.find("Compute:") == std::string::npos ? "Compute: {Device: cpu}\n" : "";
		return "Data: {File: " + (data.empty() ? f.data : data) + ", Hist: data}\nResponse: {Mode: Matrix2D, File: " + f.resp + ", Hist: resp}\nOutput: " + out + "\n" + compute + extra;
	}

	struct Out {
		std::vector<double> weight, error, tag, norm, fraction, fractionerror;
		std::vector<int> index;
	};

	Out ReadTree(const std::string& path) {
		Out o;
		TFile f(path.c_str(), "READ");
		auto* t = f.Get<TTree>("weights");
		if (t == nullptr) {
			return o;
		}
		int index = 0;
		double w = 0.0, e = 0.0, tag = 0.0, norm = 0.0;
		t->SetBranchAddress("index", &index);
		t->SetBranchAddress("weight", &w);
		t->SetBranchAddress("error", &e);
		t->SetBranchAddress("tag", &tag);
		t->SetBranchAddress("norm", &norm);
		double fr = 0.0, fe = 0.0;
		t->SetBranchAddress("fraction", &fr);
		t->SetBranchAddress("fraction_error", &fe);
		for (Long64_t k = 0; k < t->GetEntries(); ++k) {
			t->GetEntry(k);
			o.fraction.push_back(fr);
			o.fractionerror.push_back(fe);
			o.index.push_back(index);
			o.weight.push_back(w);
			o.error.push_back(e);
			o.tag.push_back(tag);
			o.norm.push_back(norm);
		}
		return o;
	}

	bool Throws(const std::function<void()>& f, const std::string& part) {
		try {
			f();
		} catch (const std::exception& e) {
			const bool ok = std::string(e.what()).find(part) != std::string::npos;
			if (not ok) {
				std::cout << "  (the message was : " << e.what() << ")" << std::endl;
			}
			return ok;
		}
		return false;
	}

	void TestRecovery(const Files& f) {
		const std::string out = f.dir + "/norm.root";
		auto c = Bayesian::ParseConfig(Matrix(f, out, "Range: [50, 4000]\nNormalize: true\nIterations: {Max: 20000, Tolerance: 1.0e-10}\n"), "norm.yaml");
		const auto u = Bayesian::RunUnfold(c);
		const auto o = ReadTree(out);
		const auto t = Detected();
		bool near = o.weight.size() == NY;
		double others = 0.0, total = 0.0;
		for (size_t j = 0; near and j < NY; ++j) {
			if (t[j] > 0.0) {
				near = near and Near(o.weight[j], t[j], 0.03 * t[j]);
				std::cout << "state " << j + 1 << " : " << o.weight[j] << " (true " << t[j] << ")" << std::endl;
			} else {
				others += o.weight[j];
			}
			total += t[j];
		}
		Check(near, "Normalize : the four weights within 3 % of the truth (the counts each puts in the data)");
		double fs = 0.0, fe0 = 0.0;
		for (size_t j = 0; j < o.fraction.size(); ++j) {
			fs += o.fraction[j];
			fe0 += o.fractionerror[j];
		}
		Check(o.fraction.size() == NY and Near(fs, 1.0, 1e-9) and fe0 == 0.0, "without replicas : the fractions sum to 1, no errors");
		Check(others < 0.02 * total, "Normalize : the states with no counts have less than 2 % of the total (" + std::to_string(others / total) + ")");
		TFile in(out.c_str(), "READ");
		auto* data = in.Get<TH1D>("data");
		auto* folded = in.Get<TH1D>("folded");
		auto* resp = in.Get<TH2D>("response");
		auto* chi = in.Get<TH1D>("chi2_bins");
		auto* g = in.Get<TGraph>("chi2_iter");
		Check(data and folded and resp and chi and g and in.Get<THStack>("weights_history") and in.Get<TNamed>("config") and in.Get<TNamed>("result") and in.Get<TH1D>("unfolded") and in.Get<TH1D>("responses/R_8"), "the output has data, folded, response, chi2_bins, chi2_iter, weights_history, unfolded, responses/R_N, config, result");
		if (not (data and folded and resp and chi and g)) {
			return;
		}
		Check(Near(folded->Integral(), data->Integral(), 1e-6 * data->Integral()), "the folded sum is the data's");
		Check(data->GetNbinsX() == 395 and Near(data->GetXaxis()->GetXmin(), 50.0, 1e-9) and resp->GetNbinsX() == 395 and Near(resp->GetXaxis()->GetXmin(), 50.0, 1e-9), "Range [50, 4000] : the data and the response from 50 (395 bins)");
		bool sign = true;
		double sum = 0.0;
		for (int i = 1; i <= data->GetNbinsX(); ++i) {
			const double r = data->GetBinContent(i) - folded->GetBinContent(i);
			sign = sign and (r == 0.0 or (r > 0.0) == (chi->GetBinContent(i) > 0.0));
			sum += std::fabs(chi->GetBinContent(i));
		}
		Check(sign and Near(sum, g->GetY()[g->GetN() - 1], 1e-6 * sum), "chi2_bins : positive where the data are above the fit, its absolute sum the final chi2");
		const double ndf = 395.0 - NY;
		std::cout << "chi2/ndf " << g->GetY()[g->GetN() - 1] / ndf << " after " << u.fit.iterations << " iterations, stopped by " << u.fit.stop << std::endl;
		Check(g->GetY()[g->GetN() - 1] / ndf < 1.3, "chi2/ndf below 1.3 on Poisson data");
		// the history ends at the final weights
		auto* stack = in.Get<THStack>("weights_history");
		bool last = stack and stack->GetHists()->GetSize() == NY;
		for (int j = 0; last and j < NY; ++j) {
			auto* h = static_cast<TH1*>(stack->GetHists()->At(j));
			last = last and Near(h->GetBinContent(h->GetNbinsX()), o.weight[j], 1e-9 * std::max(1.0, o.weight[j]));
		}
		Check(last, "weights_history : one TH1 per state, ending at the final weights");
		auto* r8 = in.Get<TH1D>("responses/R_8");
		Check(r8 and Near(r8->Integral(), o.weight[7] * resp->Integral(1, 395, 8, 8), 1e-6 * r8->Integral()), "responses/R_8 : the response times its weight");
	}

	void TestNormalizeSame(const Files& f) {
		const std::string a = f.dir + "/n1.root", b = f.dir + "/n0.root";
		Bayesian::RunUnfold(Bayesian::ParseConfig(Matrix(f, a, "Normalize: true\nIterations: {Max: 50000, Tolerance: 1.0e-13}\nHistory: {Every: 1000}\n"), "n1"));
		Bayesian::RunUnfold(Bayesian::ParseConfig(Matrix(f, b, "Normalize: false\nIterations: {Max: 50000, Tolerance: 1.0e-13}\nHistory: {Every: 1000}\n"), "n0"));
		const auto o1 = ReadTree(a), o0 = ReadTree(b);
		const auto t = Truth();
		bool ratio = o1.weight.size() == NY and o0.weight.size() == NY;
		for (size_t j = 0; ratio and j < NY; ++j) {
			if (t[j] > 0.0) {
				// R_norm = norm R : the weights are 1 / norm larger
				ratio = ratio and Near(o1.weight[j] * o1.norm[j], o0.weight[j], 2e-3 * o0.weight[j]) and Near(o0.norm[j], 1.0, 0.0);
			}
		}
		TFile f1(a.c_str(), "READ"), f0(b.c_str(), "READ");
		auto* h1 = f1.Get<TH1D>("folded");
		auto* h0 = f0.Get<TH1D>("folded");
		double diff = 0.0;
		for (int i = 1; h1 and h0 and i <= h1->GetNbinsX(); ++i) {
			diff = std::max(diff, std::fabs(h1->GetBinContent(i) - h0->GetBinContent(i)) / std::max(1.0, h0->GetBinContent(i)));
		}
		Check(ratio and h1 and h0 and diff < 2e-3, "Normalize true and false : the same folded spectrum, the weights in the ratio of the norms (" + std::to_string(diff) + ")");
		// the matrix is 1e6 emitted per row : without Normalize a weight is the incident counts / 1e6
		bool incident = o0.weight.size() == NY;
		for (size_t j = 0; incident and j < NY; ++j) {
			if (t[j] > 0.0) {
				incident = incident and Near(o0.weight[j] * 1.0e6, t[j], 0.03 * t[j]);
			}
		}
		Check(incident, "Normalize false with a response per emitted event : the weights are the incident counts (here / 1e6)");
	}

	void TestResponseRange(const Files& f) {
		const std::string out = f.dir + "/rr.root";
		Bayesian::RunUnfold(Bayesian::ParseConfig(Matrix(f, out, "ResponseRange: [500, 3000]\nNormalize: true\nIterations: {Max: 200}\n"), "rr"));
		const auto o = ReadTree(out);
		bool in = o.tag.size() == 13;
		for (double t : o.tag) {
			in = in and t >= 500.0 and t <= 3000.0;
		}
		Check(in, "ResponseRange [500, 3000] : the 13 states with centres 500 to 2900");
	}

	void TestList(const Files& f) {
		const std::string a = f.dir + "/m.root", b = f.dir + "/l.root";
		const std::string common = "Range: [50, 4000]\nNormalize: true\nIterations: {Max: 3000, Tolerance: 0}\n";
		Bayesian::RunUnfold(Bayesian::ParseConfig(Matrix(f, a, common), "m"));
		std::string list = "Data: {File: " + f.data + ", Hist: data}\nResponse:\n  Mode: List\n  File: " + f.list + "\n  Hists:\n";
		for (int j = 1; j <= NY; ++j) {
			list += "    - {Hist: lvl_" + std::to_string(j) + ", Tag: " + std::to_string(200 * j - 100) + "}\n";
		}
		Bayesian::RunUnfold(Bayesian::ParseConfig(list + "Output: " + b + "\nCompute: {Device: cpu}\n" + common, "l"));
		const auto om = ReadTree(a), ol = ReadTree(b);
		bool same = om.weight.size() == NY and ol.weight.size() == NY;
		for (size_t j = 0; same and j < NY; ++j) {
			same = same and Near(om.weight[j], ol.weight[j], 1e-9 * std::max(1.0, om.weight[j])) and Near(om.tag[j], ol.tag[j], 1e-9);
		}
		Check(same, "Matrix2D and List of the same responses : the same weights and tags");
	}

	void TestBackground(const Files& f) {
		const std::string a = f.dir + "/bg.root", b = f.dir + "/nobg.root";
		const std::string common = "Range: [50, 4000]\nNormalize: true\nIterations: {Max: 20000, Tolerance: 1.0e-10}\n";
		Bayesian::RunUnfold(Bayesian::ParseConfig(Matrix(f, a, common + "Background: {File: " + f.bkg + ", Hist: bkg}\n", f.data2), "bg"));
		Bayesian::RunUnfold(Bayesian::ParseConfig(Matrix(f, b, common, f.data2), "nobg"));
		const auto ob = ReadTree(a), on = ReadTree(b);
		const auto t = Detected();
		bool near = ob.weight.size() == NY;
		double extra = 0.0, total = 0.0;
		for (size_t j = 0; near and j < NY; ++j) {
			if (t[j] > 0.0) {
				near = near and Near(ob.weight[j], t[j], 0.03 * t[j]);
			}
			extra += on.weight[j] - ob.weight[j];
			total += t[j];
		}
		TFile in(a.c_str(), "READ");
		Check(near and in.Get<TH1D>("background"), "a fixed background : the weights within 3 % of the truth, the background in the output");
		Check(extra > 0.05 * total, "without the background its counts go into the weights (" + std::to_string(extra / total) + " of the total more)");
	}

	void TestReplicas(const Files& f) {
		const std::string out = f.dir + "/rep.root";
		const auto u = Bayesian::RunUnfold(Bayesian::ParseConfig(Matrix(f, out, "Range: [50, 4000]\nNormalize: true\nIterations: {Max: 3000, Tolerance: 1.0e-9}\nErrors: {Replicas: 40, Seed: 7}\n"), "rep"));
		const auto o = ReadTree(out);
		const auto t = Truth();
		bool sized = o.error.size() == NY;
		for (size_t j = 0; sized and j < NY; ++j) {
			if (t[j] > 0.0) {
				// about the Poisson error of the counts the state puts in the data
				const double expect = std::sqrt(Detected()[j]);
				std::cout << "state " << j + 1 << " : error " << o.error[j] << " (Poisson of its counts " << expect << ")" << std::endl;
				sized = sized and o.error[j] > 0.5 * expect and o.error[j] < 3.0 * expect;
			}
		}
		TFile in(out.c_str(), "READ");
		auto* cov = in.Get<TH2D>("covariance");
		// the fractions : w / sum w, summing to 1 ; their errors from the replicas, a little below error / sum w (the sum moves
		// with each weight)
		double wsum = 0.0, fsum = 0.0;
		for (size_t j = 0; j < o.weight.size(); ++j) {
			wsum += o.weight[j];
			fsum += o.fraction[j];
		}
		bool frac = o.fraction.size() == NY and Near(fsum, 1.0, 1e-9);
		for (size_t j = 0; frac and j < NY; ++j) {
			frac = frac and Near(o.fraction[j], o.weight[j] / wsum, 1e-12);
			if (t[j] > 0.0) {
				std::cout << "state " << j + 1 << " : fraction " << o.fraction[j] << " +- " << o.fractionerror[j] << " (error / sum " << o.error[j] / wsum << ")" << std::endl;
				frac = frac and o.fractionerror[j] > 0.0 and o.fractionerror[j] < 1.5 * o.error[j] / wsum;
			}
		}
		auto* hf = in.Get<TH1D>("unfolded_fraction");
		Check(frac and hf and Near(hf->Integral(), 1.0, 1e-9) and Near(hf->GetBinError(8), o.fractionerror[7], 1e-12), "fraction = weight / sum, summing to 1, its error from the replicas ; unfolded_fraction the same");
		Check(sized and cov and cov->GetNbinsX() == NY and Near(std::sqrt(cov->GetBinContent(8, 8)), o.error[7], 1e-6 * o.error[7]) and u.replicas == 40, "Replicas 40 : errors near the Poisson error of each state's counts, the covariance (its diagonal the errors squared)");
	}

	void TestErrors(const Files& f) {
		Check(Throws([&] { Bayesian::RunUnfold(Bayesian::ParseConfig(Matrix(f, f.dir + "/w.root", "", f.wrong), "w")); }, "binning"), "data of another binning : refused, the message names the binnings");
		Check(Throws([&] { Bayesian::ParseConfig("Response: {Mode: Matrix2D, File: a, Hist: b}\n", "nodata.yaml"); }, "nodata.yaml : Data is missing"), "no Data : an error naming the key and the file");
		Check(Throws([&] { Bayesian::ParseConfig("Data: {File: a, Hist: b}\nResponse: {Mode: Cube, File: a, Hist: b}\n", "m.yaml"); }, "Mode Cube is not known"), "an unknown Mode : an error");
		Check(Throws([&] { Bayesian::ParseConfig("Data: {File: a, Hist: b}\nResponse: {Mode: Matrix2D, File: a, Hist: b}\nRange: [400, 50]\n", "r.yaml"); }, "low end"), "a Range low above high : an error");
		Check(Throws([&] { Bayesian::RunUnfold(Bayesian::ParseConfig(Matrix(f, f.dir + "/x.root", "Range: [5000, 6000]\n"), "x")); }, "no bin of the data"), "a Range outside the data : an error");
		Check(Throws([&] { Bayesian::RunUnfold(Bayesian::ParseConfig(Matrix(f, f.dir + "/x.root", "ResponseRange: [5000, 6000]\n"), "x")); }, "no response function is left"), "a ResponseRange with no state : an error");
		{
			TFile out((f.dir + "/neg.root").c_str(), "RECREATE");
			TH1D d("data", "", NX, 0, XMAX);
			d.SetBinContent(10, -3.0);
			d.Write();
		}
		Check(Throws([&] { Bayesian::RunUnfold(Bayesian::ParseConfig(Matrix(f, f.dir + "/x.root", "", f.dir + "/neg.root"), "x")); }, "negative counts"), "negative data : an error, the background should be given instead");
		Check(Throws([&] { Bayesian::ParseConfig("Data: {File: a, Hist: b}\nResponse: {Mode: Matrix2D, File: a, Hist: b}\nErrors: {Replicas: 1}\n", "e.yaml"); }, "Replicas"), "Replicas 1 : an error");
		Check(Bayesian::ParseConfig("Data: {File: a, Hist: b}\nResponse: {Mode: Matrix2D, File: a, Hist: b}\nOutput: out/run7\n", "p").output == "out/run7" and Bayesian::ParseConfig("Data: {File: a, Hist: b}\nResponse: {Mode: Matrix2D, File: a, Hist: b}\nOutput: out/run7.root\n", "p").output == "out/run7" and Bayesian::OutputPrefix("a.rootx") == "a.rootx", "Output is a prefix : run7 and run7.root both give run7");
		Bayesian::RunUnfold(Bayesian::ParseConfig(Matrix(f, f.dir + "/prefix", "Iterations: {Max: 10}\n"), "prefix"));
		Check(std::filesystem::exists(f.dir + "/prefix.root"), "Output prefix : prefix.root written");
		// the output may not be an input
		const std::string dataprefix = f.data.substr(0, f.data.size() - 5);
		const auto sizebefore = std::filesystem::file_size(f.data);
		Check(Throws([&] { Bayesian::RunUnfold(Bayesian::ParseConfig(Matrix(f, dataprefix, ""), "o1")); }, "is the Data file") and std::filesystem::file_size(f.data) == sizebefore, "Output the data's prefix : refused, the data untouched");
		Check(Throws([&] { Bayesian::RunUnfold(Bayesian::ParseConfig(Matrix(f, f.resp, ""), "o2")); }, "is the Response file"), "Output the response file : refused");
		Check(Throws([&] { Bayesian::RunUnfold(Bayesian::ParseConfig(Matrix(f, f.dir + "/./bkg", "Background: {File: " + f.bkg + ", Hist: bkg}\n"), "o3")); }, "is the Background file"), "Output the background file through ./ : refused");
		{
			std::error_code ec;
			std::filesystem::create_symlink(f.data, f.dir + "/link.root", ec);
			if (not ec) {
				Check(Throws([&] { Bayesian::RunUnfold(Bayesian::ParseConfig(Matrix(f, f.dir + "/link", ""), "o4")); }, "is the Data file"), "Output a link to the data : refused");
			}
		}
		{
			const std::string cfg = f.dir + "/myrun.log";
			std::ofstream(cfg) << Matrix(f, f.dir + "/myrun", "");
			Check(Throws([&] { Bayesian::CheckOutputs(Bayesian::LoadConfig(cfg)); }, "is the config"), "a config named prefix.log : refused (the log would overwrite it)");
		}
		{
			std::string list = "Data: {File: " + f.data + ", Hist: data}\nResponse:\n  Mode: List\n  Hists:\n    - {Hist: lvl_1, File: " + f.list + "}\nOutput: " + f.list + "\nCompute: {Device: cpu}\n";
			Check(Throws([&] { Bayesian::RunUnfold(Bayesian::ParseConfig(list, "o5")); }, "Response.Hists[0]"), "Output a file of a List : refused");
		}
		const auto c = Bayesian::ParseConfig("Data: {File: a, Hist: b}\nResponse: {Mode: Matrix2D, File: a, Hist: b}\nNormalise: true\n", "typo.yaml");
		Check(not c.normalize, "a misspelt key (Normalise) is left out with a warning");
	}

	/// the configs of configs/Bayesian : read without errors, the keys as their comments say
	void TestExamples() {
		const std::string dir = BAYES_EXAMPLE_DIR;
		const auto m = Bayesian::LoadConfig(dir + "/matrix2d.yaml");
		Check(m.mode == Bayesian::ResponseMode::Matrix2D and m.matrix.hist == "response_matrix" and m.range and m.range->first == 50.0 and m.responserange and m.normalize and m.maxiterations == 5000 and not m.background and m.replicas == 0 and m.output == "unfold_matrix", "configs/Bayesian/matrix2d.yaml reads as it says");
		const auto l = Bayesian::LoadConfig(dir + "/list.yaml");
		Check(l.mode == Bayesian::ResponseMode::List and l.list.size() == 4 and l.list[1].tag and *l.list[1].tag == 1279.0 and l.list[0].ref.file == "levels.root" and l.list[3].ref.file == "more_levels.root" and l.chi2target and l.replicas == 50 and l.compute.device == "auto" and l.output == "unfold_list", "configs/Bayesian/list.yaml reads as it says");
	}

	/// the GPU against the CPU on the same problem : float against double
	void TestGpu(const Files& f) {
		const auto gpus = Bayesian::GpuDevices();
		if (gpus.empty()) {
			std::cout << "no OpenCL GPU (or built without OpenCL) : the GPU tests are skipped" << std::endl;
			Check(Throws([&] { Bayesian::RunUnfold(Bayesian::ParseConfig(Matrix(f, f.dir + "/g.root", "Compute: {Device: gpu}\n"), "g")); }, "Device gpu"), "Device gpu without a GPU : an error");
			return;
		}
		std::cout << "GPU : " << gpus.front() << std::endl;
		const std::string common = "Range: [50, 4000]\nNormalize: true\nIterations: {Max: 3000, Tolerance: 0}\nHistory: {Every: 500}\n";
		const std::string a = f.dir + "/cpu.root", b = f.dir + "/gpu.root";
		const auto uc = Bayesian::RunUnfold(Bayesian::ParseConfig(Matrix(f, a, common + "Compute: {Device: cpu}\n"), "cpu"));
		const auto ug = Bayesian::RunUnfold(Bayesian::ParseConfig(Matrix(f, b, common + "Compute: {Device: gpu}\n"), "gpu"));
		const auto oc = ReadTree(a), og = ReadTree(b);
		const auto t = Detected();
		double worst = 0.0, total = 0.0, absdiff = 0.0;
		bool same = oc.weight.size() == NY and og.weight.size() == NY;
		for (size_t j = 0; same and j < NY; ++j) {
			total += oc.weight[j];
			absdiff += std::fabs(og.weight[j] - oc.weight[j]);
			if (t[j] > 0.0) {
				worst = std::max(worst, std::fabs(og.weight[j] - oc.weight[j]) / oc.weight[j]);
			}
		}
		std::cout << "GPU against CPU after 3000 iterations : the four weights within " << worst << " (relative), all of them " << absdiff / total << " of the total" << std::endl;
		Check(same and worst < 1e-4 and absdiff < 1e-4 * total, "GPU (float) and CPU (double) : the weights within 1e-4");
		TFile fc(a.c_str(), "READ"), fg(b.c_str(), "READ");
		auto* hc = fc.Get<TH1D>("folded");
		auto* hg = fg.Get<TH1D>("folded");
		double fold = 0.0;
		for (int i = 1; hc and hg and i <= hc->GetNbinsX(); ++i) {
			if (hc->GetBinContent(i) > 10.0) {
				fold = std::max(fold, std::fabs(hg->GetBinContent(i) - hc->GetBinContent(i)) / hc->GetBinContent(i));
			}
		}
		const double cc = uc.fit.chi2.back(), cg = ug.fit.chi2.back();
		std::cout << "folded within " << fold << ", chi2 " << cg << " against " << cc << std::endl;
		Check(hc and hg and fold < 1e-4 and std::fabs(cg - cc) < 1e-3 * cc, "GPU and CPU : the folded spectrum within 1e-4, chi2 within 1e-3");
		bool path = ug.fit.chi2.size() == uc.fit.chi2.size();
		for (size_t k = 0; path and k < uc.fit.chi2.size(); k += 100) {
			path = path and std::fabs(ug.fit.chi2[k] - uc.fit.chi2[k]) < 1e-3 * uc.fit.chi2[k];
		}
		Check(path, "GPU and CPU : chi2 the same at every 100th iteration");
		// with a tolerance both stop near the same iteration ; at 1e-6 float rounding decides the iteration, the weights agree
		for (const std::string& tv : {std::string("1.0e-5"), std::string("1.0e-6")}) {
			const std::string tol = "Range: [50, 4000]\nNormalize: true\nIterations: {Max: 20000, Tolerance: " + tv + "}\n";
			const auto tc = Bayesian::RunUnfold(Bayesian::ParseConfig(Matrix(f, f.dir + "/tc.root", tol + "Compute: {Device: cpu}\n"), "tc"));
			const auto tgr = Bayesian::RunUnfold(Bayesian::ParseConfig(Matrix(f, f.dir + "/tg.root", tol + "Compute: {Device: gpu}\n"), "tg"));
			double wd = 0.0;
			for (size_t j = 0; j < NY; ++j) {
				if (t[j] > 0.0) {
					wd = std::max(wd, std::fabs(tgr.fit.weights[j] - tc.fit.weights[j]) / tc.fit.weights[j]);
				}
			}
			std::cout << "Tolerance " << tv << " : the CPU stops at " << tc.fit.iterations << ", the GPU at " << tgr.fit.iterations << ", the weights within " << wd << std::endl;
			const bool close = tv == "1.0e-5" ? std::abs(tc.fit.iterations - tgr.fit.iterations) <= std::max(5, tc.fit.iterations / 20) : true;
			Check(tc.fit.stop == "the tolerance" and tgr.fit.stop == "the tolerance" and close and wd < 1e-3, "Tolerance " + tv + " : both stop by the tolerance" + std::string(tv == "1.0e-5" ? " within 5 % of the same iteration" : "") + ", the weights within 1e-3");
		}
		// the replicas : the same Poisson copies (the seed), so the same errors
		const std::string rep = "Range: [50, 4000]\nNormalize: true\nIterations: {Max: 1000, Tolerance: 0}\nErrors: {Replicas: 10, Seed: 99}\nHistory: {Every: 1000}\n";
		const auto rc = Bayesian::RunUnfold(Bayesian::ParseConfig(Matrix(f, f.dir + "/rc.root", rep + "Compute: {Device: cpu}\n"), "rc"));
		const auto rg = Bayesian::RunUnfold(Bayesian::ParseConfig(Matrix(f, f.dir + "/rg.root", rep + "Compute: {Device: gpu}\n"), "rg"));
		double err = 0.0;
		for (size_t j = 0; j < NY; ++j) {
			if (t[j] > 0.0) {
				err = std::max(err, std::fabs(rg.errors[j] - rc.errors[j]) / rc.errors[j]);
			}
		}
		std::cout << "replica errors : GPU within " << err << " of the CPU" << std::endl;
		Check(rg.errors.size() == NY and err < 0.01, "Replicas on the GPU : the errors of the CPU within 1 % (the same copies of the data)");
		// auto takes the GPU
		Check(Bayesian::ParseConfig("Data: {File: a, Hist: b}\nResponse: {Mode: Matrix2D, File: a, Hist: b}\n", "d").compute.device == "auto", "Compute.Device is auto by default");
		Check(Throws([&] { Bayesian::ParseConfig("Data: {File: a, Hist: b}\nResponse: {Mode: Matrix2D, File: a, Hist: b}\nCompute: {Device: tpu}\n", "d"); }, "auto, cpu or gpu"), "an unknown Compute.Device : an error");
		Check(Throws([&] { Bayesian::RunUnfold(Bayesian::ParseConfig(Matrix(f, f.dir + "/g9.root", "Compute: {Device: gpu, Index: 9}\n"), "g9")); }, "there is no GPU 9"), "Device gpu, Index 9 : an error listing the GPUs");
	}

	void TestHistory(const Files& f) {
		const std::string out = f.dir + "/h.root";
		Bayesian::RunUnfold(Bayesian::ParseConfig(Matrix(f, out, "Iterations: {Max: 1000, Tolerance: 0}\nHistory: {Every: 100}\n"), "h"));
		TFile in(out.c_str(), "READ");
		auto* stack = in.Get<THStack>("weights_history");
		auto* h = stack ? static_cast<TH1*>(stack->GetHists()->At(0)) : nullptr;
		Check(h and h->GetNbinsX() == 11 and Near(h->GetXaxis()->GetBinLowEdge(11), 1000.0, 1e-9), "History Every 100 over 1000 iterations : 11 points (0, 100, ... 1000)");
	}
}

int main() {
	spdlog::set_level(spdlog::level::warn);
	TH1::AddDirectory(false);
	const std::string dir = (std::filesystem::temp_directory_path() / ("genbayestest_" + std::to_string(::getpid()))).string();
	std::filesystem::create_directories(dir);
	const Files f = Make(dir);
	TestRecovery(f);
	TestNormalizeSame(f);
	TestResponseRange(f);
	TestList(f);
	TestBackground(f);
	TestReplicas(f);
	TestErrors(f);
	TestHistory(f);
	TestExamples();
	TestGpu(f);
	if (std::getenv("GENBAYES_TEST_KEEP")) {
		std::cout << "the test files are kept in " << dir << std::endl;
	} else {
		std::filesystem::remove_all(dir);
	}
	if (Failures > 0) {
		std::cout << Failures << " GenBayesUnfold tests failed" << std::endl;
		return EXIT_FAILURE;
	}
	std::cout << "all GenBayesUnfold tests passed" << std::endl;
	return EXIT_SUCCESS;
}
