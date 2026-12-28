// GenBayesUnfold tests : synthetic response functions with known weights
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <functional>
#include <map>
#include <iostream>
#include <memory>
#include <random>
#include <sstream>
#include <string>
#include <vector>

#include <spdlog/spdlog.h>

#include <TFile.h>
#include <TGraph.h>
#include <TH1D.h>
#include <TH2D.h>
#include <THStack.h>
#include <TList.h>
#include <TMacro.h>
#include <TObjString.h>
#include <TParameter.h>
#include <TTree.h>

#include "Backend.hpp"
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

	/// the spread over the replicas, as GenBayesUnfold computes the errors
	std::vector<double> SpreadOf(const std::vector<std::vector<double>>& values) {
		const size_t m = values.empty() ? 0 : values.front().size();
		const double n = static_cast<double>(values.size());
		std::vector<double> mean(m, 0.0), var(m, 0.0);
		for (const auto& v : values) {
			for (size_t j = 0; j < m; ++j) {
				mean[j] += v[j] / n;
			}
		}
		for (const auto& v : values) {
			for (size_t j = 0; j < m; ++j) {
				var[j] += (v[j] - mean[j]) * (v[j] - mean[j]) / (n - 1.0);
			}
		}
		for (double& x : var) {
			x = std::sqrt(x);
		}
		return var;
	}

	/// the start branch of an output's tree replicas : each entry's factors of the response states, and the alias of the
	/// first state, empty when there is no branch
	struct Starts {
		std::vector<std::vector<double>> factors;
		std::vector<double> alias, first;
	};

	Starts ReadStarts(const std::string& path) {
		Starts s;
		TFile in(path.c_str(), "READ");
		auto* t = in.Get<TTree>("replicas");
		if (t == nullptr or t->GetBranch("start") == nullptr) {
			return s;
		}
		std::vector<double>* p = nullptr;
		t->SetBranchAddress("start", &p);
		for (long long k = 0; k < t->GetEntries(); ++k) {
			t->GetEntry(k);
			s.factors.push_back(*p);
		}
		t->ResetBranchAddresses();
		for (auto* o : *t->GetListOfAliases()) {
			const std::string n = o->GetName();
			if (n.rfind("start_", 0) == 0) {
				const long long c = t->Draw(n.c_str(), "", "goff");
				s.alias.assign(t->GetV1(), t->GetV1() + c);
				const long long c0 = t->Draw("start[0]", "", "goff");
				s.first.assign(t->GetV1(), t->GetV1() + c0);
				break;
			}
		}
		return s;
	}

	/// the tree replicas of an output against its run : one entry per replica, the spread of every branch the
	/// reported errors bit for bit (the weights and free scales, fractions, incident counts, feedings, levels, Sums)
	void CheckTree(const std::string& path, const Bayesian::UnfoldResult& u, const std::string& what) {
		TFile in(path.c_str(), "READ");
		auto* t = in.Get<TTree>("replicas");
		if (t == nullptr) {
			Check(false, "the tree replicas of " + what + " : missing");
			return;
		}
		const std::vector<std::string> names{"weight", "scale", "fraction", "incident", "feeding", "level_incident", "level_feeding", "sum_feeding"};
		std::map<std::string, std::vector<double>*> at;
		std::map<std::string, std::vector<std::vector<double>>> values;
		for (const auto& n : names) {
			if (t->GetBranch(n.c_str()) != nullptr) {
				at[n] = nullptr;
				t->SetBranchAddress(n.c_str(), &at[n]);
			}
		}
		for (long long k = 0; k < t->GetEntries(); ++k) {
			t->GetEntry(k);
			for (auto& [n, p] : at) {
				values[n].push_back(*p);
			}
		}
		t->ResetBranchAddresses();
		const size_t m = u.values.feeding.size();
		const std::vector<double> weights(u.errors.begin(), u.errors.begin() + static_cast<long>(m)), scales(u.errors.begin() + static_cast<long>(m), u.errors.end());
		std::vector<double> sums;
		for (const auto& s : u.sums) {
			sums.push_back(s.feedingerror);
		}
		bool ok = t->GetEntries() == u.replicas and SpreadOf(values["weight"]) == weights and SpreadOf(values["fraction"]) == u.errorsof.fraction and SpreadOf(values["incident"]) == u.errorsof.incident and SpreadOf(values["feeding"]) == u.errorsof.feeding and SpreadOf(values["level_incident"]) == u.errorsof.levelincident and SpreadOf(values["level_feeding"]) == u.errorsof.levelfeeding;
		ok = ok and (scales.empty() ? at.count("scale") == 0 : SpreadOf(values["scale"]) == scales);
		ok = ok and (u.sums.empty() ? at.count("sum_feeding") == 0 : SpreadOf(values["sum_feeding"]) == sums);
		Check(ok, "the tree replicas of " + what + " : " + std::to_string(t->GetEntries()) + " entries, the spread of every branch the errors bit for bit");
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
		TH1D d("data", "the data;E (keV);counts", NX, 0, XMAX), b("bkg", "", NX, 0, XMAX), d2("data", "", NX, 0, XMAX);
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

	/// the lines of a TMacro of the output (info/config, info/result, ...), joined by new lines ; empty when it is not there
	std::string MacroText(TFile& in, const std::string& name, bool* found = nullptr) {
		auto* m = in.Get<TMacro>(name.c_str());
		if (found != nullptr) {
			*found = m != nullptr;
		}
		std::string s;
		if (m == nullptr) {
			return s;
		}
		TIter next(m->GetListOfLines());
		while (auto* l = static_cast<TObjString*>(next())) {
			s += l->GetString().Data();
			s += "\n";
		}
		return s;
	}

	/// the histogram name of file : every cell (under- and overflow too), its error, its axes and its class are those of h
	bool SameHist(TFile& in, const std::string& name, const std::string& file, const std::string& hist) {
		auto* a = in.Get<TH1>(name.c_str());
		TFile src(file.c_str(), "READ");
		auto* b = src.Get<TH1>(hist.c_str());
		if (a == nullptr or b == nullptr or std::string(a->ClassName()) != b->ClassName() or a->GetNcells() != b->GetNcells() or a->GetDimension() != b->GetDimension()) {
			std::cout << "  (" << name << " : " << (a ? a->ClassName() : "missing") << " against " << (b ? b->ClassName() : "missing") << ")" << std::endl;
			return false;
		}
		for (int i = 0; i < a->GetNcells(); ++i) {
			if (a->GetBinContent(i) != b->GetBinContent(i) or a->GetBinError(i) != b->GetBinError(i)) {
				std::cout << "  (" << name << " : cell " << i << " " << a->GetBinContent(i) << " against " << b->GetBinContent(i) << ")" << std::endl;
				return false;
			}
		}
		const TAxis* ax[] = {a->GetXaxis(), a->GetYaxis()};
		const TAxis* bx[] = {b->GetXaxis(), b->GetYaxis()};
		for (int d = 0; d < a->GetDimension() and d < 2; ++d) {
			if (std::string(ax[d]->GetTitle()) != bx[d]->GetTitle()) {
				std::cout << "  (" << name << " : the axis title " << ax[d]->GetTitle() << " against " << bx[d]->GetTitle() << ")" << std::endl;
				return false;
			}
			for (int i = 1; i <= ax[d]->GetNbins() + 1; ++i) {
				if (ax[d]->GetBinLowEdge(i) != bx[d]->GetBinLowEdge(i)) {
					return false;
				}
			}
		}
		return true;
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
		auto c = Bayesian::ParseConfig(Matrix(f, out, "Range: [50, 4000]\nNormalize: true\nWriteResponses: true\nIterations: {Max: 20000, Tolerance: 1.0e-10}\n"), "norm.yaml");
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
		auto* data = in.Get<TH1D>("data/data");
		auto* folded = in.Get<TH1D>("folded/data");
		auto* resp = in.Get<TH2D>("response/data");
		auto* chi = in.Get<TH1D>("chi2_bins/data");
		auto* g = in.Get<TGraph>("chi2_iter");
		Check(data and folded and resp and chi and g and in.Get<THStack>("weights_history") and in.Get<TMacro>("info/config") and in.Get<TMacro>("info/result") and in.Get<TH1D>("unfolded") and in.Get<TH1D>("responses/R_8/data"), "the output has data, folded, response, chi2_bins, chi2_iter, weights_history, unfolded, responses/R_N, info/config, info/result");
		Check(in.Get<TObject>("config") == nullptr and in.Get<TObject>("result") == nullptr, "nothing of the config or the result is left in the top directory");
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
		auto* r8 = in.Get<TH1D>("responses/R_8/data");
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
		auto* h1 = f1.Get<TH1D>("folded/data");
		auto* h0 = f0.Get<TH1D>("folded/data");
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
		Check(near and in.Get<TH1D>("background/data"), "a fixed background : the weights within 3 % of the truth, the background in the output");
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
		Check(m.mode == Bayesian::ResponseMode::Matrix2D and m.matrix.hist == "response_matrix" and m.spectra.size() == 1 and m.spectra[0].xrange and m.spectra[0].xrange->first == 50.0 and m.responserange and m.normalize and m.maxiterations == 5000 and m.spectra[0].backgrounds.empty() and m.replicas == 0 and m.output == "unfold_matrix", "configs/Bayesian/matrix2d.yaml reads as it says");
		const auto l = Bayesian::LoadConfig(dir + "/list.yaml");
		Check(l.mode == Bayesian::ResponseMode::List and l.list.size() == 4 and l.list[1].tag and *l.list[1].tag == 1279.0 and l.list[0].ref.file == "levels.root" and l.list[3].ref.file == "more_levels.root" and l.chi2target and l.replicas == 50 and l.compute.device == "auto" and l.output == "unfold_list", "configs/Bayesian/list.yaml reads as it says");
		const auto k = Bayesian::LoadConfig(std::string(BAYES_EXAMPLE_DIR) + "/cascades.yaml");
		Check(k.mode == Bayesian::ResponseMode::Files and k.spectra.size() == 3 and k.spectra[1].triangle and k.spectra[1].yrange and k.spectra[0].name == "total" and k.simulated.given and k.simulated.byname.at("Mo105_0L") == 1.0e7 and k.simulated.fallback == 1.0e6 and k.replicas == 20 and k.output == "unfold_cascades", "configs/Bayesian/cascades.yaml reads as it says");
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
		auto* hc = fc.Get<TH1D>("folded/data");
		auto* hg = fg.Get<TH1D>("folded/data");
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

	// ---- several spectra : cascades, one file each, a TH1 (total) and two TH2 (imo, c) with y <= x ----
	constexpr int CX = 200, CB = 100;
	constexpr double CMAX = 4000.0;

	struct Cascade {
		std::string name;
		std::vector<int> levels;
		double truth;
		double simulated;
	};

	std::vector<Cascade> Cascades() {
		return {
			// in the order of their names, as the glob reads them
			{"T_0L", {0}, 100000.0, 1.0e7},
			{"T_1600L_0L", {1600, 0}, 150000.0, 1.0e6},
			{"T_1600L_800L_0L", {1600, 800, 0}, 0.0, 1.0e6},
			{"T_2400L_0L", {2400, 0}, 0.0, 1.0e6},
			{"T_2400L_800L_0L", {2400, 800, 0}, 300000.0, 1.0e6},
			{"T_3200L_0L", {3200, 0}, 200000.0, 1.0e6},
			{"T_3200L_800L_0L", {3200, 800, 0}, 100000.0, 1.0e6},
			{"T_800L_0L", {800, 0}, 200000.0, 1.0e6},
		};
	}

	/// a binned gaussian over n bins of [0, max)
	std::vector<double> Gauss(double c, int n, double max) {
		std::vector<double> v(n, 0.0);
		const double w = max / n, s = 15.0 + 0.01 * c;
		for (int i = 0; i < n; ++i) {
			const double x = (i + 0.5) * w;
			v[i] = w * std::exp(-0.5 * std::pow((x - c) / s, 2)) / (s * std::sqrt(2.0 * M_PI));
		}
		return v;
	}

	/// the response of a cascade per emitted event : total (CX), imo and c (CB x CB, x fastest)
	struct CShape {
		std::vector<double> total, imo, c;
	};

	CShape CascadeShape(const Cascade& k) {
		CShape s{std::vector<double>(CX, 0.0), std::vector<double>(CB * CB, 0.0), std::vector<double>(CB * CB, 0.0)};
		const double w2 = CMAX / CB;
		auto add2 = [&](std::vector<double>& h, const std::vector<double>& gx, const std::vector<double>& gy, double a) {
			for (int iy = 0; iy < CB; ++iy) {
				for (int ix = 0; ix < CB; ++ix) {
					h[iy * CB + ix] += a * gx[ix] * gy[iy];
				}
			}
		};
		// keep y <= x exactly (the bin centres), as the simulation would
		auto lower = [&]() {
			for (auto* h : {&s.imo, &s.c}) {
				for (int iy = 0; iy < CB; ++iy) {
					for (int ix = 0; ix < iy; ++ix) {
						(*h)[iy * CB + ix] = 0.0;
					}
				}
			}
		};
		const double top = k.levels.front();
		if (top == 0.0) {
			// the ground state : only the beta, a low continuum on the diagonal
			const double eff = 0.4;
			for (int b = 0; b < 12; ++b) {
				const double e = 60.0 + 50.0 * b, a = eff / 12.0;
				const auto g1 = Gauss(e, CX, CMAX), g2 = Gauss(e, CB, CMAX);
				for (int i = 0; i < CX; ++i) {
					s.total[i] += a * g1[i];
				}
				add2(s.imo, g2, g2, a);
				add2(s.c, g2, g2, 0.5 * a);
			}
			lower();
			return s;
		}
		const double eff = 0.8;
		const auto sum1 = Gauss(top, CX, CMAX), sum2 = Gauss(top, CB, CMAX);
		for (int i = 0; i < CX; ++i) {
			const double x = (i + 0.5) * CMAX / CX;
			s.total[i] = eff * (0.7 * sum1[i] + (x < top ? 0.3 * (CMAX / CX) / top : 0.0));
		}
		std::vector<double> gammas;
		for (size_t l = 0; l + 1 < k.levels.size(); ++l) {
			gammas.push_back(k.levels[l] - k.levels[l + 1]);
		}
		const double n = gammas.size();
		double biggest = 0.0;
		for (double e : gammas) {
			biggest = std::max(biggest, e);
			const auto gy = Gauss(e, CB, CMAX);
			add2(s.imo, sum2, gy, eff * 0.7 / n);
			// a shelf in x from the gamma to the sum, at y the gamma (y <= x)
			std::vector<double> shelf(CB, 0.0);
			for (int ix = 0; ix < CB; ++ix) {
				const double x = (ix + 0.5) * w2;
				shelf[ix] = (x >= e and x <= top) ? w2 / std::max(w2, top - e + w2) : 0.0;
			}
			add2(s.imo, shelf, gy, eff * 0.3 / n);
		}
		// c : the biggest gamma at the sum, and a flat band below it
		std::vector<double> band(CB, 0.0);
		for (int iy = 0; iy < CB; ++iy) {
			const double y = (iy + 0.5) * w2;
			band[iy] = y < biggest ? w2 / biggest : 0.0;
		}
		add2(s.c, sum2, Gauss(biggest, CB, CMAX), eff * 0.5);
		add2(s.c, sum2, band, eff * 0.5);
		lower();
		return s;
	}

	void WriteTriple(const std::string& path, const CShape& s, double scale, bool skipc = false, int ybins = CB, double above = 0.0) {
		TFile out(path.c_str(), "RECREATE");
		TH1D t("total", "", CX, 0, CMAX);
		TH2D a("imo", "", CB, 0, CMAX, ybins, 0, CMAX), c("c", "", CB, 0, CMAX, CB, 0, CMAX);
		for (int i = 0; i < CX; ++i) {
			t.SetBinContent(i + 1, scale * s.total[i]);
		}
		for (int iy = 0; iy < CB; ++iy) {
			for (int ix = 0; ix < CB; ++ix) {
				if (iy < ybins) {
					a.SetBinContent(ix + 1, iy + 1, scale * s.imo[iy * CB + ix]);
				}
				c.SetBinContent(ix + 1, iy + 1, scale * s.c[iy * CB + ix]);
			}
		}
		if (above > 0.0) {
			a.SetBinContent(10, 60, above);
		}
		t.Write();
		a.Write();
		if (not skipc) {
			c.Write();
		}
	}

	struct CFiles {
		std::string dir, data, above, glob, list;
	};

	/// the cascade files (N simulated x the shape), the data (Poisson of the truth), the same with counts above the
	/// diagonal, and a List file
	CFiles MakeCascades(const std::string& base) {
		CFiles f{base + "/casc", base + "/casc_data.root", base + "/casc_above.root", base + "/casc/T_*.root", base + "/casc_list.root"};
		std::filesystem::create_directories(f.dir);
		CShape sum{std::vector<double>(CX, 0.0), std::vector<double>(CB * CB, 0.0), std::vector<double>(CB * CB, 0.0)};
		{
			TFile lf(f.list.c_str(), "RECREATE");
		}
		for (const auto& k : Cascades()) {
			const CShape s = CascadeShape(k);
			WriteTriple(f.dir + "/" + k.name + ".root", s, k.simulated);
			for (size_t i = 0; i < s.total.size(); ++i) {
				sum.total[i] += k.truth * s.total[i];
			}
			for (size_t i = 0; i < s.imo.size(); ++i) {
				sum.imo[i] += k.truth * s.imo[i];
				sum.c[i] += k.truth * s.c[i];
			}
			// the same as a List : one file, named histograms
			TFile lf(f.list.c_str(), "UPDATE");
			TH1D t((k.name + "_total").c_str(), "", CX, 0, CMAX);
			TH2D a((k.name + "_imo").c_str(), "", CB, 0, CMAX, CB, 0, CMAX), c((k.name + "_c").c_str(), "", CB, 0, CMAX, CB, 0, CMAX);
			for (int i = 0; i < CX; ++i) {
				t.SetBinContent(i + 1, k.simulated * s.total[i]);
			}
			for (int i = 0; i < CB * CB; ++i) {
				a.SetBinContent(i % CB + 1, i / CB + 1, k.simulated * s.imo[i]);
				c.SetBinContent(i % CB + 1, i / CB + 1, k.simulated * s.c[i]);
			}
			t.Write();
			a.Write();
			c.Write();
		}
		std::mt19937_64 rng(777);
		auto poisson = [&](std::vector<double>& v) {
			for (double& x : v) {
				if (x > 0.0) {
					std::poisson_distribution<long long> p(x);
					x = static_cast<double>(p(rng));
				}
			}
		};
		poisson(sum.total);
		poisson(sum.imo);
		poisson(sum.c);
		WriteTriple(f.data, sum, 1.0);
		WriteTriple(f.above, sum, 1.0, false, CB, 500.0);
		return f;
	}

	std::string CascadeConfig(const CFiles& f, const std::string& out, const std::string& extra, const std::string& data = "", const std::string& response = "") {
		const std::string d = data.empty() ? f.data : data;
		const std::string compute = extra.find("Compute:") == std::string::npos ? "Compute: {Device: cpu}\n" : "";
		return "Data:\n"
			"  - {Name: total, File: " + d + ", Hist: total, Range: [100, 4000]}\n"
			"  - {Name: imo, File: " + d + ", Hist: imo, Range: [[0, 4000], [0, 4000]], Triangle: lower}\n"
			"  - {Name: c, File: " + d + ", Hist: c, Triangle: lower}\n"
			+ (response.empty() ? "Response: {Mode: Files, Files: " + f.glob + "}\n" : response)
			+ "Output: " + out + "\n" + compute + extra;
	}

	struct LevelOut {
		std::vector<double> level, feeding, error, incident;
	};

	LevelOut ReadLevels(const std::string& path) {
		LevelOut o;
		TFile f(path.c_str(), "READ");
		auto* t = f.Get<TTree>("levels");
		if (t == nullptr) {
			return o;
		}
		double l = 0.0, fe = 0.0, er = 0.0, in = 0.0;
		t->SetBranchAddress("level", &l);
		t->SetBranchAddress("feeding", &fe);
		t->SetBranchAddress("feeding_error", &er);
		t->SetBranchAddress("incident", &in);
		for (Long64_t k = 0; k < t->GetEntries(); ++k) {
			t->GetEntry(k);
			o.level.push_back(l);
			o.feeding.push_back(fe);
			o.error.push_back(er);
			o.incident.push_back(in);
		}
		return o;
	}

	/// the true feeding per level (incident summed per feeding level, over the total)
	std::map<int, double> TrueFeeding() {
		std::map<int, double> m;
		double sum = 0.0;
		for (const auto& k : Cascades()) {
			m[k.levels.front()] += k.truth;
			sum += k.truth;
		}
		for (auto& [l, v] : m) {
			v /= sum;
		}
		return m;
	}

	const std::string Simulated = "Simulated: {Default: 1000000, T_0L: 10000000}\n";

	void TestCascades(const std::string& base) {
		{
			std::string nuc;
			std::vector<int> lv;
			Check(Bayesian::ParseCascade("Mo105_3200L_76L_0L", nuc, lv) and nuc == "Mo105" and lv == std::vector<int>({3200, 76, 0}), "Mo105_3200L_76L_0L : Mo105, the levels 3200 76 0");
			Check(not Bayesian::ParseCascade("Mo105_3200.5L_0L", nuc, lv) and not Bayesian::ParseCascade("Mo105", nuc, lv) and not Bayesian::ParseCascade("Mo105_3200_0", nuc, lv), "names not of a cascade are refused");
		}
		const CFiles f = MakeCascades(base);
		const auto cs = Cascades();
		const size_t m = cs.size();
		const std::string fit = "Iterations: {Max: 20000, Tolerance: 1.0e-9}\n";
		// the joint fit with Simulated, and replicas
		const std::string a = base + "/joint.root";
		const auto u = Bayesian::RunUnfold(Bayesian::ParseConfig(CascadeConfig(f, a, fit + Simulated + "Errors: {Replicas: 20, Seed: 5}\n"), "joint"));
		CheckTree(a, u, "three spectra of cascades (Files, levels of several cascades)");
		double tsum = 0.0;
		for (const auto& k : cs) {
			tsum += k.truth;
		}
		bool near = u.values.incident.size() == m;
		for (size_t j = 0; u.values.incident.size() == m and j < m; ++j) {
			std::cout << cs[j].name << " : incident " << u.values.incident[j] << " +- " << (u.errorsof.incident.empty() ? 0.0 : u.errorsof.incident[j]) << " (true " << cs[j].truth << ")" << std::endl;
			near = near and std::fabs(u.values.incident[j] - cs[j].truth) < 0.03 * tsum / m + 4.0 * u.errorsof.incident[j];
		}
		Check(near, "cascades, jointly : the incident counts near the truth (each within 4 errors and 3 % of the mean)");
		const auto lv = ReadLevels(a);
		const auto tf = TrueFeeding();
		bool lnear = lv.level.size() == tf.size();
		double fsum = 0.0;
		for (size_t k = 0; lnear and k < lv.level.size(); ++k) {
			const double t = tf.at(static_cast<int>(lv.level[k]));
			std::cout << "level " << lv.level[k] << " : feeding " << lv.feeding[k] << " +- " << lv.error[k] << " (true " << t << ")" << std::endl;
			lnear = lnear and std::fabs(lv.feeding[k] - t) < 0.01 + 4.0 * lv.error[k];
			fsum += lv.feeding[k];
		}
		Check(lnear and Near(fsum, 1.0, 1e-9), "the feeding per level (with Simulated : the g.s. 10x) near the truth, summing to 1");
		// the 3200 level : its two cascades are anticorrelated, the error of the sum is below the errors added
		{
			size_t k3200 = 0;
			for (size_t k = 0; k < lv.level.size(); ++k) {
				if (lv.level[k] == 3200.0) {
					k3200 = k;
				}
			}
			const double added = u.errorsof.feeding[5] + u.errorsof.feeding[6];
			std::cout << "level 3200 : error " << lv.error[k3200] << ", its two cascades' errors added " << added << std::endl;
			Check(lv.error[k3200] > 0.0 and lv.error[k3200] < added, "the error of a level's feeding is from the replicas (below its cascades' errors added)");
		}
		Check(u.segmentchi2.size() == 3 and u.fit.ndf > 0 and u.fit.chi2.back() / u.fit.ndf < 1.3, "three spectra : chi2/ndf below 1.3 (" + std::to_string(u.fit.chi2.back() / u.fit.ndf) + ")");
		{
			TFile in(a.c_str(), "READ");
			auto* d1 = in.Get<TH1D>("data/total");
			auto* d2 = in.Get<TH2D>("data/imo");
			auto* f2 = in.Get<TH2D>("folded/c");
			auto* c2 = in.Get<TH2D>("chi2_bins/imo");
			auto* gi = in.Get<TGraph>("chi2_iter_spectra/c");
			Check(d1 and d2 and f2 and c2 and gi and in.Get<TH1D>("unfolded_levels") and in.Get<TH1D>("unfolded_levels_feeding") and in.Get<TH1D>("unfolded_feeding") and in.Get<TH1D>("unfolded_incident") and in.Get<TTree>("levels") and in.Get<TH2D>("response/total") and not in.Get<TH2D>("response/imo"), "the output : data/, folded/, chi2_bins/ per spectrum (TH1 or TH2), chi2_iter_spectra/, the levels, response/ only for the TH1");
			Check(not in.GetDirectory("responses"), "responses/ only with WriteResponses");
			Check(d1 and d1->GetNbinsX() == 195 and d2 and d2->GetNbinsX() == CB and d2->GetNbinsY() == CB and d2->GetBinContent(10, 60) == 0.0, "the ranges : total from 100 (195 bins), imo whole, its upper triangle 0");
			auto* ul = in.Get<TH1D>("unfolded");
			Check(ul and std::string(ul->GetXaxis()->GetBinLabel(1)) == "T_0L", "unfolded : by number, the cascade names as labels");
		}
		// without Simulated : the g.s. comes out 10x too low
		{
			const auto n = Bayesian::RunUnfold(Bayesian::ParseConfig(CascadeConfig(f, base + "/nosim.root", fit), "nosim"));
			const double gs = n.values.feeding[0], gs10 = u.values.feeding[0];
			const double ratio = (n.values.incident[0] / n.values.incident[5]) / (u.values.incident[0] / u.values.incident[5]);
			std::cout << "without Simulated the g.s. feeding is " << gs << " against " << gs10 << " (its incident relative to T_3200L_0L x " << ratio << ")" << std::endl;
			Check(Near(ratio, 0.1, 0.002) and gs < 0.2 * gs10, "without Simulated : the g.s. (10x simulated) comes out 10x too low");
			bool sameweights = true;
			for (size_t j = 0; j < m; ++j) {
				sameweights = sameweights and Near(n.fit.weights[j], u.fit.weights[j], 1e-9 * std::max(1.0, u.fit.weights[j]));
			}
			Check(sameweights, "Simulated changes the incident counts and the feeding, not the weights");
		}
		// each spectrum alone : imo alone separates the cascades too ; total alone gives the levels
		{
			const std::string only = "Data: {Name: imo, File: " + f.data + ", Hist: imo, Triangle: lower}\nResponse: {Mode: Files, Files: " + f.glob + "}\nOutput: " + base + "/imo.root\nCompute: {Device: cpu}\n" + fit + Simulated;
			const auto i = Bayesian::RunUnfold(Bayesian::ParseConfig(only, "imo"));
			bool agree = true;
			for (size_t j = 0; j < m; ++j) {
				agree = agree and std::fabs(i.values.incident[j] - u.values.incident[j]) < 0.03 * tsum / m + 5.0 * u.errorsof.incident[j];
			}
			Check(agree, "imo alone agrees with the joint fit");
			const std::string tot = "Data: {Name: total, File: " + f.data + ", Hist: total, Range: [100, 4000]}\nResponse: {Mode: Files, Files: " + f.glob + "}\nOutput: " + base + "/tot.root\nCompute: {Device: cpu}\n" + fit + Simulated;
			const auto t = Bayesian::RunUnfold(Bayesian::ParseConfig(tot, "tot"));
			bool lagree = true;
			for (size_t k = 0; k < t.values.levelfeeding.size(); ++k) {
				lagree = lagree and std::fabs(t.values.levelfeeding[k] - u.values.levelfeeding[k]) < 0.02;
			}
			Check(lagree, "total alone : the feeding per level as the joint fit's (within 0.02)");
		}
		// the triangle : the same weights as the dense cells (the upper triangle is 0) ; counts above it reported
		{
			std::string dense = CascadeConfig(f, base + "/dense.root", fit + Simulated);
			for (const std::string& s : {std::string(", Triangle: lower")}) {
				for (size_t p = dense.find(s); p != std::string::npos; p = dense.find(s)) {
					dense.erase(p, s.size());
				}
			}
			const auto d = Bayesian::RunUnfold(Bayesian::ParseConfig(dense, "dense"));
			bool same = d.fit.weights.size() == m;
			for (size_t j = 0; same and j < m; ++j) {
				same = same and Near(d.fit.weights[j], u.fit.weights[j], 1e-6 * std::max(1.0, u.fit.weights[j]));
			}
			double dw = 0.0;
			for (size_t j = 0; j < m and d.fit.weights.size() == m; ++j) {
				dw = std::max(dw, std::fabs(d.fit.weights[j] - u.fit.weights[j]) / std::max(1.0, u.fit.weights[j]));
			}
			std::cout << "dense : " << d.fit.iterations << " iterations (" << d.fit.stop << "), the triangle " << u.fit.iterations << " ; chi2 " << d.fit.chi2.back() << " against " << u.fit.chi2.back() << ", the weights within " << dw << std::endl;
			Check(same and d.fit.ndf == u.fit.ndf, "Triangle: lower gives the weights, chi2 and ndf of the dense cells (the cells above the diagonal are 0)");
			const auto ab = Bayesian::RunUnfold(Bayesian::ParseConfig(CascadeConfig(f, base + "/above.root", fit + Simulated, f.above), "above"));
			{
				auto c = Bayesian::ParseConfig(CascadeConfig(f, base + "/x.root", fit), "x");
				Bayesian::OverrideData(c, {f.above});
				bool all = c.spectra.size() == 3 and c.dataoverrides.size() == 3;
				for (const auto& s : c.spectra) {
					all = all and s.data.file == f.above;
				}
				Check(all and c.spectra[1].data.hist == "imo" and c.spectra[1].triangle and c.spectra[0].xrange, "-f file over three spectra of one file : all three replaced, their Hists, Range and Triangle kept");
				auto h = Bayesian::ParseConfig(CascadeConfig(f, base + "/x.root", fit), "x");
				Check(Throws([&] { Bayesian::OverrideData(h, {}, {"imo2"}); }, "it would be the histogram of 3 spectra"), "-H histogram over three spectra : refused, the spectra listed");
				auto g = Bayesian::ParseConfig(CascadeConfig(f, base + "/x.root", fit), "x");
				Bayesian::OverrideData(g, {"imo=" + f.above}, {"imo=imo2"});
				Check(g.spectra[1].data.hist == "imo2" and g.spectra[1].data.file == f.above and g.spectra[1].name == "imo" and g.spectra[1].responsehist == "imo" and g.spectra[0].data.hist == "total" and g.spectra[2].data.hist == "c" and g.spectra[0].data.file == f.data and g.dataoverrides.size() == 2, "-f imo=file -H imo=hist : only imo's file and histogram replaced, its Name and ResponseHist kept");
			}
			Check(ab.excludeddata.size() == 3 and Near(ab.excludeddata[1], 500.0, 1e-9) and ab.excludeddata[0] == 0.0, "counts above the diagonal are reported (500 in imo)");
			{
				TFile in((base + "/above.root").c_str(), "READ");
				auto* d = in.Get<TH2D>("data/imo");
				auto* o = in.Get<TH2>("original/imo");
				Check(SameHist(in, "original/imo", f.above, "imo") and SameHist(in, "original/total", f.above, "total") and SameHist(in, "original/c", f.above, "c") and d != nullptr and o != nullptr and Near(o->Integral() - d->Integral(), 500.0, 1e-6), "a TH2 with Triangle : original/imo is the histogram as read (the 500 counts above the diagonal in it, not in data/imo), and the TH1 too");
			}
			bool same2 = true;
			for (size_t j = 0; j < m; ++j) {
				same2 = same2 and Near(ab.fit.weights[j], u.fit.weights[j], 1e-6 * std::max(1.0, u.fit.weights[j]));
			}
			Check(same2, "counts above the diagonal are left out of the fit");
		}
		// List with Hists per spectrum : the same as Files
		{
			std::string list = "Response:\n  Mode: List\n  File: " + f.list + "\n  Hists:\n";
			for (const auto& k : cs) {
				list += "    - {Name: " + k.name + ", Tag: " + std::to_string(k.levels.front()) + ", Hists: {total: " + k.name + "_total, imo: " + k.name + "_imo, c: " + k.name + "_c}}\n";
			}
			const auto l = Bayesian::RunUnfold(Bayesian::ParseConfig(CascadeConfig(f, base + "/clist.root", fit + Simulated, "", list), "clist"));
			bool same = l.fit.weights.size() == m;
			for (size_t j = 0; same and j < m; ++j) {
				same = same and Near(l.fit.weights[j], u.fit.weights[j], 1e-9 * std::max(1.0, u.fit.weights[j])) and Near(l.values.incident[j], u.values.incident[j], 1e-6 * std::max(1.0, u.values.incident[j]));
			}
			Check(same, "Mode List with Hists per spectrum : the weights and incident counts of Mode Files");
		}
		// Normalize, NormalizeOn : the same incident counts whichever spectrum is normalised
		{
			const std::string nfit = "Iterations: {Max: 50000, Tolerance: 1.0e-12}\nNormalize: true\n" + Simulated;
			const auto n1 = Bayesian::RunUnfold(Bayesian::ParseConfig(CascadeConfig(f, base + "/n1.root", nfit), "n1"));
			const auto n2 = Bayesian::RunUnfold(Bayesian::ParseConfig(CascadeConfig(f, base + "/n2.root", nfit + "NormalizeOn: imo\n"), "n2"));
			const auto n0 = Bayesian::RunUnfold(Bayesian::ParseConfig(CascadeConfig(f, base + "/n0.root", "Iterations: {Max: 50000, Tolerance: 1.0e-12}\n" + Simulated), "n0"));
			double worst = 0.0;
			for (size_t j = 0; j < m; ++j) {
				if (cs[j].truth > 0.0) {
					worst = std::max({worst, std::fabs(n1.values.incident[j] - n0.values.incident[j]) / n0.values.incident[j], std::fabs(n2.values.incident[j] - n0.values.incident[j]) / n0.values.incident[j]});
				}
			}
			std::cout << "Normalize on total, on imo, none : the incident counts within " << worst << std::endl;
			Check(worst < 5e-3, "Normalize (NormalizeOn total or imo) : the incident counts of no Normalize, within 0.5 %");
			Check(Throws([&] { Bayesian::ParseConfig(CascadeConfig(f, base + "/x.root", "NormalizeOn: gamma\n"), "x"); }, "NormalizeOn gamma is not a spectrum"), "NormalizeOn an unknown spectrum : an error");
		}
		// mistakes : a missing histogram, a bad name, a 2D binning unlike the data's
		{
			const std::string bad = base + "/bad";
			std::filesystem::create_directories(bad);
			const CShape s = CascadeShape(cs[5]);
			WriteTriple(bad + "/T_3200L_0L.root", s, 1e6, true);
			Check(Throws([&] { Bayesian::RunUnfold(Bayesian::ParseConfig(CascadeConfig(f, base + "/b1.root", "", "", "Response: {Mode: Files, Files: " + bad + "/T_*.root}\n"), "b1")); }, "there is no c in " + bad + "/T_3200L_0L.root"), "a cascade file without a spectrum's histogram : an error naming both");
			const std::string bad2 = base + "/bad2";
			std::filesystem::create_directories(bad2);
			WriteTriple(bad2 + "/T_3200L_0.root", s, 1e6);
			Check(Throws([&] { Bayesian::RunUnfold(Bayesian::ParseConfig(CascadeConfig(f, base + "/b2.root", "", "", "Response: {Mode: Files, Files: " + bad2 + "/T_*.root}\n"), "b2")); }, "is not named as a cascade"), "a file not named as a cascade : an error");
			const std::string bad3 = base + "/bad3";
			std::filesystem::create_directories(bad3);
			WriteTriple(bad3 + "/T_3200L_0L.root", s, 1e6, false, 50);
			Check(Throws([&] { Bayesian::RunUnfold(Bayesian::ParseConfig(CascadeConfig(f, base + "/b3.root", "", "", "Response: {Mode: Files, Files: " + bad3 + "/T_*.root}\n"), "b3")); }, "(y)"), "a TH2 response of another y binning : an error");
			Check(Throws([&] { Bayesian::RunUnfold(Bayesian::ParseConfig(CascadeConfig(f, base + "/b4.root", "", "", "Response: {Mode: Files, Files: " + base + "/none/T_*.root}\n"), "b4")); }, "no file matches"), "a glob matching nothing : an error");
			Check(Throws([&] { Bayesian::ParseConfig("Data:\n  - {File: a, Hist: h}\n  - {File: b, Hist: h}\nResponse: {Mode: Files, Files: x}\n", "x"); }, "two spectra are called h"), "two spectra of one name : an error");
			Check(Throws([&] { Bayesian::ParseConfig("Data:\n  - {File: a, Hist: h}\n  - {File: b, Hist: g}\nResponse: {Mode: Matrix2D, File: m, Hist: m}\n", "x"); }, "Matrix2D unfolds one spectrum"), "Matrix2D with several spectra : an error");
			Check(Throws([&] { Bayesian::RunUnfold(Bayesian::ParseConfig(CascadeConfig(f, f.dir + "/T_800L_0L.root", ""), "b5")); }, "would be overwritten"), "the output as one of the cascade files : refused");
		}
		// WriteResponses : responses/R_N/<spectrum>
		{
			const std::string w = base + "/wr.root";
			Bayesian::RunUnfold(Bayesian::ParseConfig(CascadeConfig(f, w, "Iterations: {Max: 200}\nWriteResponses: true\n"), "wr"));
			TFile in(w.c_str(), "READ");
			Check(in.Get<TH1D>("responses/R_1/total") and in.Get<TH2D>("responses/R_8/imo"), "WriteResponses : responses/R_N/<spectrum>, TH1 or TH2");
		}
		// the GPU against the CPU on the joint fit
		if (not Bayesian::GpuDevices().empty()) {
			const std::string it = "Iterations: {Max: 2000, Tolerance: 0}\n" + Simulated;
			const auto c = Bayesian::RunUnfold(Bayesian::ParseConfig(CascadeConfig(f, base + "/jc.root", it + "Compute: {Device: cpu}\n"), "jc"));
			const auto g = Bayesian::RunUnfold(Bayesian::ParseConfig(CascadeConfig(f, base + "/jg.root", it + "Compute: {Device: gpu}\n"), "jg"));
			double worst = 0.0;
			for (size_t j = 0; j < m; ++j) {
				if (cs[j].truth > 0.0) {
					worst = std::max(worst, std::fabs(g.values.feeding[j] - c.values.feeding[j]) / c.values.feeding[j]);
				}
			}
			std::cout << "three spectra, GPU against CPU after 2000 iterations : the feeding within " << worst << std::endl;
			Check(worst < 1e-4 and std::fabs(g.fit.chi2.back() - c.fit.chi2.back()) < 1e-3 * c.fit.chi2.back(), "three spectra : the GPU gives the CPU's feeding within 1e-4, its chi2 within 1e-3");
		}
	}
	// ---- backgrounds : fixed and free components, groups, priors, resampled replicas ----
	struct BFiles {
		std::string room, daughter, data, data2d, roomlow;
	};

	/// the room background (counts, a long run), a daughter decay (a peak and a shelf), and data with 1.7 room + 0.4
	/// daughter on the truth ; a second spectrum (the same in another binning) for the groups ; a room of few counts
	BFiles MakeBackgrounds(const std::string& dir, const Files& f) {
		BFiles b{dir + "/room.root", dir + "/daughter.root", dir + "/bgdata.root", dir + "/bgdata2.root", dir + "/roomlow.root"};
		std::mt19937_64 rng(99);
		TFile rf(f.resp.c_str(), "READ");
		auto* m = rf.Get<TH2D>("resp");
		TH1D room("room", "", NX, 0, XMAX), roomlow("room", "", NX, 0, XMAX), dau("daughter", "", NX, 0, XMAX), d("data", "", NX, 0, XMAX);
		TH1D room2("room2", "", NX, 0, XMAX), d2("data2", "", NX, 0, XMAX);
		const auto t = Truth();
		for (int i = 1; i <= NX; ++i) {
			const double x = (i - 0.5) * XMAX / NX;
			const double r = 3000.0 * std::exp(-x / 500.0) + 40.0;
			const double r2 = 1500.0 * std::exp(-x / 700.0) + 60.0;
			std::poisson_distribution<long long> pr(r), pr2(r2), pl(0.02 * r);
			room.SetBinContent(i, static_cast<double>(pr(rng)));
			room2.SetBinContent(i, static_cast<double>(pr2(rng)));
			roomlow.SetBinContent(i, static_cast<double>(pl(rng)));
			const double dd = 20000.0 * std::exp(-0.5 * std::pow((x - 1450.0) / 25.0, 2)) + (x < 1200.0 ? 800.0 : 0.0);
			dau.SetBinContent(i, dd);
			double mu = 0.0;
			for (int j = 0; j < NY; ++j) {
				mu += t[j] * m->GetBinContent(i, j + 1) / 1.0e6;
			}
			std::poisson_distribution<long long> pd(mu + 1.7 * r + 0.4 * dd), pd2(0.5 * mu + 1.7 * r2);
			d.SetBinContent(i, static_cast<double>(pd(rng)));
			d2.SetBinContent(i, static_cast<double>(pd2(rng)));
		}
		{
			TFile o(b.room.c_str(), "RECREATE");
			room.Write();
			room2.Write();
		}
		{
			TFile o(b.roomlow.c_str(), "RECREATE");
			roomlow.Write();
		}
		{
			TFile o(b.daughter.c_str(), "RECREATE");
			dau.Write();
		}
		{
			TFile o(b.data.c_str(), "RECREATE");
			d.Write();
		}
		{
			TFile o(b.data2d.c_str(), "RECREATE");
			d2.Write();
		}
		return b;
	}

	std::string BgConfig(const Files& f, const BFiles& b, const std::string& out, const std::string& background, const std::string& extra = "") {
		return "Data: {File: " + b.data + ", Hist: data, Range: [50, 4000]}\nResponse: {Mode: Matrix2D, File: " + f.resp + ", Hist: resp}\nBackground:\n" + background + "Normalize: true\nOutput: " + out + "\nCompute: {Device: cpu}\nIterations: {Max: 40000, Tolerance: 1.0e-11}\n" + extra;
	}

	void TestBackgroundScales(const Files& f) {
		const BFiles b = MakeBackgrounds(f.dir, f);
		const std::string room = "  - {File: " + b.room + ", Hist: room, Scale: free}\n";
		const std::string dau = "  - {File: " + b.daughter + ", Hist: daughter, Scale: free}\n";
		const auto t = Detected();
		// both free
		const auto u = Bayesian::RunUnfold(Bayesian::ParseConfig(BgConfig(f, b, f.dir + "/bg_free.root", room + dau, "Errors: {Replicas: 20, Seed: 3}\n"), "bgfree"));
		CheckTree(f.dir + "/bg_free.root", u, "free background scales");
		Check(u.fit.weights.size() == NY + 2, "two free scales : two more weights after the response functions");
		if (u.fit.weights.size() != NY + 2) {
			return;
		}
		const double sr = u.fit.weights[NY], sd = u.fit.weights[NY + 1], er = u.errors[NY], ed = u.errors[NY + 1];
		std::cout << "free scales : room " << sr << " +- " << er << " (true 1.7), daughter " << sd << " +- " << ed << " (true 0.4) ; ndf " << u.fit.ndf << std::endl;
		Check(std::fabs(sr - 1.7) < 4.0 * er and std::fabs(sd - 0.4) < 4.0 * ed and er > 0.0 and ed > 0.0, "free scales : 1.7 and 0.4 within 4 errors");
		bool near = true;
		for (int j = 0; j < NY; ++j) {
			if (t[j] > 0.0) {
				near = near and std::fabs(u.fit.weights[j] - t[j]) < 0.03 * t[j];
			}
		}
		Check(near, "free scales : the weights within 3 % of the truth");
		// fixed at the fitted values : the same weights
		const std::string fixed = "  - {File: " + b.room + ", Hist: room, Scale: " + fmt::format("{:.17g}", sr) + "}\n  - {File: " + b.daughter + ", Hist: daughter, Scale: " + fmt::format("{:.17g}", sd) + "}\n";
		const auto fx = Bayesian::RunUnfold(Bayesian::ParseConfig(BgConfig(f, b, f.dir + "/bg_fixed.root", fixed), "bgfixed"));
		double worst = 0.0;
		for (int j = 0; j < NY; ++j) {
			if (t[j] > 0.0) {
				worst = std::max(worst, std::fabs(fx.fit.weights[j] - u.fit.weights[j]) / u.fit.weights[j]);
			}
		}
		std::cout << "fixed at the fitted scales : the weights within " << worst << " ; ndf " << fx.fit.ndf << std::endl;
		Check(worst < 2e-3 and fx.fit.weights.size() == NY and fx.fit.ndf == u.fit.ndf + 2, "fixed at the fitted scales : the weights of the free fit (within 0.2 %), ndf 2 more");
		// Start does not matter
		const auto s3 = Bayesian::RunUnfold(Bayesian::ParseConfig(BgConfig(f, b, f.dir + "/bg_start.root", "  - {File: " + b.room + ", Hist: room, Scale: free, Start: 3}\n  - {File: " + b.daughter + ", Hist: daughter, Scale: free, Start: 0.05}\n"), "bgstart"));
		Check(std::fabs(s3.fit.weights[NY] - sr) < 0.1 * er and std::fabs(s3.fit.weights[NY + 1] - sd) < 0.1 * ed, "Start 3 and 0.05 : the same scales (within a tenth of their errors)");
		// the prior : wide = no prior ; narrow = its mean ; between : the formula on one bin
		const auto wide = Bayesian::RunUnfold(Bayesian::ParseConfig(BgConfig(f, b, f.dir + "/bg_wide.root", "  - {File: " + b.room + ", Hist: room, Scale: free, Prior: {Mean: 1.0, Sigma: 1000}}\n" + dau), "bgwide"));
		const auto narrow = Bayesian::RunUnfold(Bayesian::ParseConfig(BgConfig(f, b, f.dir + "/bg_narrow.root", "  - {File: " + b.room + ", Hist: room, Scale: free, Prior: {Mean: 1.6, Sigma: 1.0e-6}}\n" + dau), "bgnarrow"));
		const auto mid = Bayesian::RunUnfold(Bayesian::ParseConfig(BgConfig(f, b, f.dir + "/bg_mid.root", "  - {File: " + b.room + ", Hist: room, Scale: free, Prior: {Mean: 1.6, Sigma: " + fmt::format("{:.6g}", er) + "}}\n" + dau), "bgmid"));
		std::cout << "priors : wide " << wide.fit.weights[NY] << ", narrow " << narrow.fit.weights[NY] << ", sigma = its error " << mid.fit.weights[NY] << " (free " << sr << ", mean 1.6) ; ndf " << wide.fit.ndf << std::endl;
		Check(std::fabs(wide.fit.weights[NY] - sr) < 0.02 * er and wide.fit.ndf == u.fit.ndf + 1, "a wide prior : the free scale ; a scale with a prior is not counted off ndf");
		Check(std::fabs(narrow.fit.weights[NY] - 1.6) < 1e-5, "a narrow prior : held at its mean");
		Check(mid.fit.weights[NY] < sr - 0.2 * (sr - 1.6) and mid.fit.weights[NY] > 1.6 + 0.2 * (sr - 1.6), "a prior as wide as the error : between the free scale and its mean");
		Check(mid.priorchi2 > 0.0, "the priors' share of chi2 is reported");
		// the update with a prior, on one bin : the maximum of z ln s - s B - (s - mu)^2 / 2 sigma^2
		{
			const double w = 1.3, a = 2.0, s = 5.0, mu = 0.4, iv = 1.0 / (0.1 * 0.1);
			const double x = Bayesian::UpdateWeight(w, a, s, mu, iv), z = w * a;
			Check(std::fabs(z / x - s - (x - mu) * iv) < 1e-9 and x > 0.0 and std::fabs(Bayesian::UpdateWeight(w, a, s, mu, 0.0) - w * a / s) < 1e-15, "UpdateWeight : the posterior's maximum, plain Richardson-Lucy without a prior");
		}
		// groups : one shared scale over two spectra, against two of their own
		{
			const std::string two = "Data:\n"
				"  - {Name: a, File: " + b.data2d + ", Hist: data2, Range: [50, 4000], Background: {File: " + b.room + ", Hist: room2, Scale: free, Group: room}}\n"
				"  - {Name: b, File: " + b.data2d + ", Hist: data2, Range: [50, 4000], Background: {File: " + b.room + ", Hist: room2, Scale: free, Group: room}}\n"
				"Response:\n  Mode: List\n  File: " + f.list + "\n  Hists:\n";
			std::string list;
			for (int j = 0; j < NY; ++j) {
				list += "    - {Name: s" + std::to_string(j + 1) + ", Hists: {a: lvl_" + std::to_string(j + 1) + ", b: lvl_" + std::to_string(j + 1) + "}}\n";
			}
			const std::string rest = "Output: " + f.dir + "/bg_group.root\nCompute: {Device: cpu}\nIterations: {Max: 20000, Tolerance: 1.0e-10}\n";
			const auto g = Bayesian::RunUnfold(Bayesian::ParseConfig(two + list + rest, "group"));
			std::string sep = two;
			for (size_t p = sep.find(", Group: room"); p != std::string::npos; p = sep.find(", Group: room")) {
				sep.erase(p, 13);
			}
			std::string rest2 = rest;
			rest2.replace(rest2.find("bg_group.root"), 13, "bg_separate.root");
			const auto s = Bayesian::RunUnfold(Bayesian::ParseConfig(sep + list + rest2, "separate"));
			std::cout << "Group room over two spectra : " << g.fit.weights.size() - NY << " scale " << g.fit.weights.back() << " ; without the group " << s.fit.weights.size() - NY << " scales " << s.fit.weights[NY] << " " << s.fit.weights[NY + 1] << " (true 1.7)" << std::endl;
			Check(g.fit.weights.size() == NY + 1 and s.fit.weights.size() == NY + 2 and std::fabs(g.fit.weights.back() - 1.7) < 0.05 and std::fabs(s.fit.weights[NY] - s.fit.weights[NY + 1]) < 1e-6 * s.fit.weights[NY], "a Group over two spectra : one scale (1.7), without it one each (the same here, the same data)");
			TFile in((f.dir + "/bg_group.root").c_str(), "READ");
			auto* st = in.Get<TTree>("scales");
			Check(st and st->GetEntries() == 1 and in.Get<TParameter<double>>("scale_room") and in.Get<THStack>("scale_history") and in.Get<TH1D>("background/a"), "the output : the scales tree, scale_room, scale_history, background/<spectrum>");
			Check(SameHist(in, "original/a", b.data2d, "data2") and SameHist(in, "original/b", b.data2d, "data2") and SameHist(in, "original_background/a/1_room2", b.room, "room2") and SameHist(in, "original_background/b/1_room2", b.room, "room2"), "two spectra of one histogram : original/a and original/b each the whole histogram, and each its background in original_background/");
		}
		// several components : background_components/ ; the weights tree leaves the scales out
		{
			TFile in((f.dir + "/bg_free.root").c_str(), "READ");
			auto* tr = in.Get<TTree>("weights");
			auto* cov = in.Get<TH2D>("covariance");
			auto* bg = in.Get<TH1D>("background/data");
			auto* c1 = in.Get<TH1D>("background_components/data/1_room");
			auto* c2 = in.Get<TH1D>("background_components/data/2_daughter");
			Check(tr and tr->GetEntries() == NY and cov and cov->GetNbinsX() == NY + 2 and bg and c1 and c2 and std::fabs(bg->Integral() - c1->Integral() - c2->Integral()) < 1e-6 * bg->Integral(), "the weights tree has the response functions only, the covariance the scales too ; background_components sum to background");
			auto* wh = in.Get<THStack>("weights_history");
			Check(wh and wh->GetHists()->GetSize() == NY, "weights_history : the response functions only");
		}
		// a fixed factor : as the histogram scaled by it
		{
			const auto a = Bayesian::RunUnfold(Bayesian::ParseConfig(BgConfig(f, b, f.dir + "/bg_factor.root", "  - {File: " + b.room + ", Hist: room, Scale: 1.7}\n  - {File: " + b.daughter + ", Hist: daughter, Scale: 0.4}\n"), "factor"));
			Check(a.fit.weights.size() == NY and a.fit.ndf == u.fit.ndf + 2, "fixed factors : no scale fitted");
			TFile in((f.dir + "/bg_factor.root").c_str(), "READ"), rf(b.room.c_str(), "READ"), df(b.daughter.c_str(), "READ");
			auto* bg = in.Get<TH1D>("background/data");
			const double want = 1.7 * rf.Get<TH1D>("room")->Integral(6, 400) + 0.4 * df.Get<TH1D>("daughter")->Integral(6, 400);
			Check(bg and std::fabs(bg->Integral() - want) < 1e-9 * want, "Scale: 1.7 and 0.4 : the background is 1.7 room + 0.4 daughter");
		}
		// resampling : a room of few counts gives larger errors resampled
		{
			const std::string low = "  - {File: " + b.roomlow + ", Hist: room, Scale: free}\n" + dau;
			const std::string rep = "Errors: {Replicas: 30, Seed: 8}\nIterations: {Max: 3000, Tolerance: 1.0e-8}\n";
			auto cfg = [&](const std::string& bgs, const std::string& out) {
				std::string s = BgConfig(f, b, out, bgs);
				s.erase(s.find("Iterations: {Max: 40000, Tolerance: 1.0e-11}\n"));
				return s + rep;
			};
			const auto on = Bayesian::RunUnfold(Bayesian::ParseConfig(cfg(low, f.dir + "/bg_rs.root"), "rs"));
			std::string offs = low;
			offs.replace(offs.find("Scale: free}"), 12, "Scale: free, Resample: false}");
			const auto off = Bayesian::RunUnfold(Bayesian::ParseConfig(cfg(offs, f.dir + "/bg_nors.root"), "nors"));
			CheckTree(f.dir + "/bg_rs.root", on, "free scales, the backgrounds resampled");
			CheckTree(f.dir + "/bg_nors.root", off, "free scales, Resample: false");
			std::cout << "a room of few counts : its scale's error " << on.errors[NY] << " resampled, " << off.errors[NY] << " not" << std::endl;
			Check(on.errors[NY] > 1.2 * off.errors[NY], "Resample : the error of a scale of few counts grows when its histogram is resampled");
		}
		// a component like a state : the correlation warning ; mistakes
		{
			const std::string like = "  - {File: " + f.list + ", Hist: lvl_8, Scale: free}\n";
			std::string lc = BgConfig(f, b, f.dir + "/bg_like.root", like, "Errors: {Replicas: 10}\n");
			const std::string longit = "Iterations: {Max: 40000, Tolerance: 1.0e-11}";
			lc.replace(lc.find(longit), longit.size(), "Iterations: {Max: 2000, Tolerance: 1.0e-8}");
			const auto c = Bayesian::RunUnfold(Bayesian::ParseConfig(lc, "like"));
			std::cout << "a background shaped as state 8 : correlated by " << (c.scalecorrelation.empty() ? 0.0 : c.scalecorrelation[0]) << std::endl;
			Check(not c.scalecorrelation.empty() and std::fabs(c.scalecorrelation[0]) > 0.9, "a background shaped as a state : correlated above 0.9 (the log warns)");
			Check(Throws([&] { Bayesian::ParseConfig(BgConfig(f, b, "x", "  - {File: a, Hist: b, Scale: 2, Start: 1}\n"), "x"); }, "is for a free scale"), "Start on a fixed component : an error");
			Check(Throws([&] { Bayesian::ParseConfig(BgConfig(f, b, "x", "  - {File: a, Hist: b, Scale: free, Group: g, Prior: {Mean: 1, Sigma: 0.1}}\n  - {File: a, Hist: c, Scale: free, Group: g, Prior: {Mean: 2, Sigma: 0.1}}\n"), "x"); }, "two Priors"), "two Priors in a group : an error");
			Check(Throws([&] { Bayesian::ParseConfig(BgConfig(f, b, "x", "  - {File: a, Hist: b, Scale: free, Prior: {Mean: 1, Sigma: 0}}\n"), "x"); }, "Sigma must be more than 0"), "Prior Sigma 0 : an error");
			// a free component empty in the ranges
			TH1D e("empty", "", NX, 0, XMAX);
			e.SetBinContent(1, 100.0);
			{
				TFile o((f.dir + "/emptybg.root").c_str(), "RECREATE");
				e.Write();
			}
			Check(Throws([&] { Bayesian::RunUnfold(Bayesian::ParseConfig(BgConfig(f, b, f.dir + "/x2.root", "  - {File: " + f.dir + "/emptybg.root, Hist: empty, Scale: free}\n"), "x2")); }, "has no counts in its ranges"), "a free background with no counts in Range : an error");
		}
		// the GPU against the CPU, with a prior
		if (not Bayesian::GpuDevices().empty()) {
			const std::string bgs = "  - {File: " + b.room + ", Hist: room, Scale: free, Prior: {Mean: 1.65, Sigma: 0.02}}\n" + dau;
			std::string cc = BgConfig(f, b, f.dir + "/bg_cpu.root", bgs);
			cc.erase(cc.find("Iterations: {Max: 40000, Tolerance: 1.0e-11}\n"));
			std::string gc = cc;
			gc.replace(gc.find("Compute: {Device: cpu}"), 22, "Compute: {Device: gpu}");
			gc.replace(gc.find(f.dir + "/bg_cpu.root"), (f.dir + "/bg_cpu.root").size(), f.dir + "/bg_gpu.root");
			const auto c = Bayesian::RunUnfold(Bayesian::ParseConfig(cc + "Iterations: {Max: 3000, Tolerance: 0}\n", "c"));
			const auto g = Bayesian::RunUnfold(Bayesian::ParseConfig(gc + "Iterations: {Max: 3000, Tolerance: 0}\n", "g"));
			double worst = 0.0;
			for (size_t j = 0; j < c.fit.weights.size(); ++j) {
				if (j >= NY or t[j] > 0.0) {
					worst = std::max(worst, std::fabs(g.fit.weights[j] - c.fit.weights[j]) / c.fit.weights[j]);
				}
			}
			std::cout << "free scales with a prior, GPU against CPU after 3000 iterations : within " << worst << std::endl;
			Check(worst < 1e-4, "free scales with a prior : the GPU gives the CPU's weights and scales within 1e-4");
		}
	}
	// ---- batched replicas on the GPU : against one by one (the same copies) ----
	double WorstReplica(const Bayesian::UnfoldResult& a, const Bayesian::UnfoldResult& b, double floor) {
		double worst = 0.0;
		for (size_t k = 0; k < a.replicaweights.size() and k < b.replicaweights.size(); ++k) {
			for (size_t j = 0; j < a.replicaweights[k].size(); ++j) {
				const double x = a.replicaweights[k][j], y = b.replicaweights[k][j];
				if (std::fabs(y) > floor) {
					worst = std::max(worst, std::fabs(x - y) / std::fabs(y));
				}
			}
		}
		return worst;
	}

	void TestBatch(const Files& f, const std::string& base) {
		if (Bayesian::GpuDevices().empty()) {
			std::cout << "no OpenCL GPU : the batch tests are skipped" << std::endl;
			return;
		}
		const std::string common = "Range: [50, 4000]\nNormalize: true\nCompute: {Device: gpu}\nHistory: {Every: 1000}\n";
		// fixed iterations : Batch 16 over 37 replicas (16, 16, 5) against one by one
		{
			const std::string it = "Iterations: {Max: 500, Tolerance: 0}\n";
			const auto a = Bayesian::RunUnfold(Bayesian::ParseConfig(Matrix(f, f.dir + "/ba.root", common + it + "Errors: {Replicas: 37, Seed: 21, Batch: 16}\n"), "ba"));
			const auto b = Bayesian::RunUnfold(Bayesian::ParseConfig(Matrix(f, f.dir + "/bb.root", common + it + "Errors: {Replicas: 37, Seed: 21, Batch: 1}\n"), "bb"));
			const double worst = WorstReplica(a, b, 1000.0);
			double err = 0.0;
			for (size_t j = 0; j < NY; ++j) {
				if (b.errors[j] > 1.0) {
					err = std::max(err, std::fabs(a.errors[j] - b.errors[j]) / b.errors[j]);
				}
			}
			std::cout << "Batch 16 against one by one, 37 replicas x 500 iterations : each replica's weights within " << worst << ", the errors within " << err << std::endl;
			Check(a.replicaweights.size() == 37 and b.replicaweights.size() == 37 and worst < 1e-4 and err < 1e-3, "Batch 16 over 37 replicas (the last batch 5) : each replica as one by one within 1e-4, the errors within 1e-3");
		}
		// a tolerance : each replica stops on its own, at about the iteration it stops at alone
		{
			const std::string it = "Iterations: {Max: 20000, Tolerance: 1.0e-5}\n";
			const auto a = Bayesian::RunUnfold(Bayesian::ParseConfig(Matrix(f, f.dir + "/bta.root", common + it + "Errors: {Replicas: 12, Seed: 4, Batch: 8}\n"), "bta"));
			const auto b = Bayesian::RunUnfold(Bayesian::ParseConfig(Matrix(f, f.dir + "/btb.root", common + it + "Errors: {Replicas: 12, Seed: 4, Batch: 1}\n"), "btb"));
			int lo = 1 << 30, hi = 0, off = 0;
			for (size_t k = 0; k < a.replicaiterations.size() and k < b.replicaiterations.size(); ++k) {
				lo = std::min(lo, a.replicaiterations[k]);
				hi = std::max(hi, a.replicaiterations[k]);
				off = std::max(off, std::abs(a.replicaiterations[k] - b.replicaiterations[k]));
			}
			const double worst = WorstReplica(a, b, 1000.0);
			std::cout << "Tolerance 1e-5, Batch 8 : the replicas stop at " << lo << " to " << hi << " iterations, at most " << off << " from one by one ; the weights within " << worst << std::endl;
			Check(hi > lo and off <= std::max(5, lo / 20) and worst < 2e-3, "a tolerance in a batch : each replica stops on its own (near its iteration alone), the weights within 2e-3");
		}
		// three spectra, the triangle : batched against one by one
		{
			const CFiles cf = MakeCascades(base + "/batch");
			const std::string it = "Iterations: {Max: 400, Tolerance: 0}\nCompute: {Device: gpu}\n" + Simulated;
			const auto a = Bayesian::RunUnfold(Bayesian::ParseConfig(CascadeConfig(cf, base + "/batch/ca.root", it + "Errors: {Replicas: 20, Seed: 6, Batch: 32}\n"), "ca"));
			const auto b = Bayesian::RunUnfold(Bayesian::ParseConfig(CascadeConfig(cf, base + "/batch/cb.root", it + "Errors: {Replicas: 20, Seed: 6, Batch: 1}\n"), "cb"));
			CheckTree(base + "/batch/ca.root", a, "cascades batched on the GPU (Batch 32)");
			CheckTree(base + "/batch/cb.root", b, "cascades one by one on the GPU");
			double lv = 0.0;
			for (size_t k = 0; k < a.errorsof.levelfeeding.size(); ++k) {
				lv = std::max(lv, std::fabs(a.errorsof.levelfeeding[k] - b.errorsof.levelfeeding[k]) / b.errorsof.levelfeeding[k]);
			}
			std::cout << "three spectra, Batch 32 (20 replicas) : each replica within " << WorstReplica(a, b, 1e-3) << ", the level errors within " << lv << std::endl;
			Check(WorstReplica(a, b, 1e-3) < 1e-4 and WorstReplica(a, b, 1e-3) > 0.0 and lv < 1e-3, "three spectra and the triangle in a batch : as one by one");
		}
		// free scales with a prior, resampled backgrounds : batched against one by one
		{
			const BFiles bf = MakeBackgrounds(f.dir, f);
			const std::string bgs = "  - {File: " + bf.roomlow + ", Hist: room, Scale: free, Prior: {Mean: 85, Sigma: 3}}\n  - {File: " + bf.daughter + ", Hist: daughter, Scale: free, Resample: false}\n";
			auto cfg = [&](const std::string& out, int batch) {
				std::string s = BgConfig(f, bf, out, bgs, "Errors: {Replicas: 24, Seed: 9, Batch: " + std::to_string(batch) + "}\n");
				s.replace(s.find("Compute: {Device: cpu}"), 22, "Compute: {Device: gpu}");
				const std::string longit = "Iterations: {Max: 40000, Tolerance: 1.0e-11}";
				s.replace(s.find(longit), longit.size(), "Iterations: {Max: 800, Tolerance: 0}");
				return s;
			};
			const auto a = Bayesian::RunUnfold(Bayesian::ParseConfig(cfg(f.dir + "/bsa.root", 16), "bsa"));
			const auto b = Bayesian::RunUnfold(Bayesian::ParseConfig(cfg(f.dir + "/bsb.root", 1), "bsb"));
			CheckTree(f.dir + "/bsa.root", a, "free scales with a prior, resampled, batched on the GPU (Batch 16)");
			CheckTree(f.dir + "/bsb.root", b, "free scales with a prior, resampled, one by one on the GPU");
			const double worst = WorstReplica(a, b, 1e-3);
			const double es = std::fabs(a.errors[NY] - b.errors[NY]) / b.errors[NY], ed = std::fabs(a.errors[NY + 1] - b.errors[NY + 1]) / b.errors[NY + 1];
			std::cout << "free scales with a prior, resampled, Batch 16 (24 replicas) : each replica within " << worst << ", the scales' errors within " << es << " and " << ed << " (" << a.errors[NY] << ", " << a.errors[NY + 1] << ")" << std::endl;
			Check(worst < 1e-4 and es < 1e-3 and ed < 1e-3, "free scales, a prior, resampled backgrounds in a batch : as one by one");
		}
		// odd batch sizes (rounded up to a multiple of 4 : 10 -> 12, 20), and the tiled back-projection against the
		// per-state one (GENBAYES_BACK=simple) : the same replicas
		{
			const std::string it = "Iterations: {Max: 300, Tolerance: 0}\n";
			const auto one = Bayesian::RunUnfold(Bayesian::ParseConfig(Matrix(f, f.dir + "/bo1.root", common + it + "Errors: {Replicas: 23, Seed: 31, Batch: 1}\n"), "bo1"));
			for (const int bsz : {10, 20, 64}) {
				const auto a = Bayesian::RunUnfold(Bayesian::ParseConfig(Matrix(f, f.dir + "/bo.root", common + it + "Errors: {Replicas: 23, Seed: 31, Batch: " + std::to_string(bsz) + "}\n"), "bo"));
				const double worst = WorstReplica(a, one, 1000.0);
				std::cout << "Batch " << bsz << " (23 replicas) : each replica within " << worst << " of one by one" << std::endl;
				Check(a.replicaweights.size() == 23 and worst < 1e-4, "Batch " + std::to_string(bsz) + " : each replica as one by one within 1e-4");
			}
			setenv("GENBAYES_BACK", "simple", 1);
			const auto simple = Bayesian::RunUnfold(Bayesian::ParseConfig(Matrix(f, f.dir + "/bos.root", common + it + "Errors: {Replicas: 23, Seed: 31, Batch: 20}\n"), "bos"));
			unsetenv("GENBAYES_BACK");
			const auto tiled = Bayesian::RunUnfold(Bayesian::ParseConfig(Matrix(f, f.dir + "/bot.root", common + it + "Errors: {Replicas: 23, Seed: 31, Batch: 20}\n"), "bot"));
			const double worst = WorstReplica(tiled, simple, 1000.0);
			std::cout << "back_tiled against back_batch (Batch 20, 300 iterations) : each replica within " << worst << std::endl;
			Check(worst < 1e-4 and worst > 0.0, "back_tiled and back_batch : the same replicas within 1e-4");
		}
		Check(Throws([&] { Bayesian::ParseConfig("Data: {File: a, Hist: b}\nResponse: {Mode: Matrix2D, File: a, Hist: b}\nErrors: {Replicas: 5, Batch: 0}\n", "x"); }, "Errors.Batch must be"), "Errors.Batch 0 : an error");
		Check(Bayesian::ParseConfig("Data: {File: a, Hist: b}\nResponse: {Mode: Matrix2D, File: a, Hist: b}\n", "x").batch == 64, "Errors.Batch is 64 by default");
	}
}

namespace {
	/// the largest relative difference of the main fit's weights above floor
	double WorstWeights(const Bayesian::UnfoldResult& a, const Bayesian::UnfoldResult& b, double floor) {
		double worst = 0.0;
		const auto& aw = a.fit.weights;
		const auto& bw = b.fit.weights;
		for (size_t j = 0; j < aw.size() and j < bw.size(); ++j) {
			if (std::fabs(bw[j]) > floor) {
				worst = std::max(worst, std::fabs(aw[j] - bw[j]) / std::fabs(bw[j]));
			}
		}
		return aw.size() == bw.size() and not aw.empty() ? worst : 1.0e9;
	}

	/// the responses kept as one run per row (Row), and the GPU's sparse layout against its dense one
	void TestSparse(const Files& f, const std::string& base) {
		// Row : the values back, one run per row (interior zeros kept, a row of none, a run of one bin)
		{
			std::vector<double> d(12, 0.0);
			d[1] = 1.0;
			d[2] = 0.0;
			d[3] = 2.0;
			d[9] = 3.0;
			const std::vector<size_t> starts{0, 5, 8, 12};
			const Bayesian::Row r(d, starts);
			bool same = r.Dense() == d;
			for (size_t i = 0; i < d.size(); ++i) {
				same = same and r.At(i) == d[i];
			}
			size_t each = 0;
			r.Each([&](size_t, double) { ++each; });
			const auto& runs = r.Runs();
			Check(same and runs.size() == 2 and runs[0].row == 0 and runs[0].lo == 1 and runs[0].hi == 4 and runs[1].row == 2 and runs[1].lo == 9 and runs[1].hi == 10 and r.Stored() == 4 and each == 4, "Row : one run per row, from its first to its last value (the 0 inside kept), none for an empty row, a run of one bin");
			const Bayesian::Row z(std::vector<double>(12, 0.0), starts), full(std::vector<double>(12, 1.0), starts);
			Check(z.Stored() == 0 and z.At(11) == 0.0 and full.Stored() == 12 and full.Runs().size() == 3, "Row : nothing for a row of zeros, every bin of a full one");
			Check(Throws([&] { Bayesian::Row(d, std::vector<size_t>{0, 5}); }, "a response of 12 values"), "Row : rows that do not cover the vector, an error");
		}
		// the rows of a set : a TH1 in rows of 256 (one of 44 left), each y row of a TH2, of a triangle
		{
			Bayesian::ResponseSet set;
			std::vector<double> e1, e2;
			for (int i = 0; i <= 300; ++i) {
				e1.push_back(i);
			}
			for (int i = 0; i <= 3; ++i) {
				e2.push_back(i);
			}
			const auto s1 = Bayesian::MakeSegment1D("a", e1);
			const auto full = Bayesian::MakeSegment2D("b", e2, e2, false), tri = Bayesian::MakeSegment2D("c", e2, e2, true);
			set.AddSegment(s1, std::vector<double>(300, 1.0), {});
			set.AddSegment(full, std::vector<double>(9, 1.0), {});
			set.AddSegment(tri, std::vector<double>(6, 1.0), {});
			const std::vector<size_t> want{0, 256, 300, 303, 306, 309, 312, 314, 315};
			Check(set.RowStarts() == want and set.Rows() == 8 and tri.cells[0] == std::make_pair(0, 0) and tri.cells[3] == std::make_pair(1, 1), "the rows : a TH1 by 256 bins, the y rows of a TH2 (3, 3, 3) and of a triangle (3, 2, 1, x from y)");
		}
		// MakeSegment2D (the benchmark's order) is the order LoadResponses flattens a TH2 in
		{
			const CFiles cf = MakeCascades(base + "/order");
			const auto set = Bayesian::LoadResponses(Bayesian::ParseConfig(CascadeConfig(cf, base + "/order/o.root", Simulated), "o"));
			bool same = false;
			for (const auto& s : set.GetSegments()) {
				if (s.dim == 2) {
					same = Bayesian::MakeSegment2D(s.name, s.xedges, s.yedges, s.triangle).cells == s.cells;
					if (not same) {
						break;
					}
				}
			}
			Check(same, "MakeSegment2D : the cells in the order of the loaded TH2 spectra (the triangle too)");
		}
		Check(Bayesian::ParseConfig("Data: {File: a, Hist: b}\nResponse: {Mode: Matrix2D, File: a, Hist: b}\n", "x").compute.storage == "auto", "Compute.Storage auto by default");
		Check(Throws([&] { Bayesian::ParseConfig("Data: {File: a, Hist: b}\nResponse: {Mode: Matrix2D, File: a, Hist: b}\nCompute: {Storage: csr}\n", "x"); }, "Compute.Storage csr is not known"), "Compute.Storage csr : an error");
		// auto : sparse from a quarter of the values outside the runs
		{
			Bayesian::ResponseSet set;
			std::vector<double> edges;
			for (int i = 0; i <= 16; ++i) {
				edges.push_back(i);
			}
			set.AddSegment(Bayesian::MakeSegment1D("s", edges), std::vector<double>(16, 1.0), {});
			std::vector<double> r(16, 1.0);
			Bayesian::State a;
			a.index = 1;
			set.AddState(a, r);
			Bayesian::ComputeOptions o;
			const bool dense = not Bayesian::UseSparse(o, set);
			std::fill(r.begin() + 8, r.end(), 0.0);
			Bayesian::State b;
			b.index = 2;
			set.AddState(b, r);
			o.storage = "auto";
			const bool sparse = Bayesian::UseSparse(o, set) and std::fabs(Bayesian::EmptyFraction(set) - 0.25) < 1e-12;
			o.storage = "dense";
			const bool forced = not Bayesian::UseSparse(o, set);
			Check(dense and sparse and forced, "Compute.Storage auto : dense with every value stored, sparse with a quarter outside the runs ; dense when asked");
		}
		if (Bayesian::GpuDevices().empty()) {
			std::cout << "no OpenCL GPU : the sparse GPU tests are skipped" << std::endl;
			return;
		}
		// the layout really used, and a new response with counts where the stored one has none
		{
			Bayesian::ResponseSet set;
			std::vector<double> edges;
			for (int i = 0; i <= 16; ++i) {
				edges.push_back(i);
			}
			set.AddSegment(Bayesian::MakeSegment1D("s", edges), std::vector<double>(16, 10.0), {});
			std::vector<double> r(16, 0.0);
			for (int i = 0; i < 8; ++i) {
				r[i] = 0.125;
			}
			Bayesian::State a;
			a.index = 1;
			set.AddState(a, r);
			Bayesian::State b;
			b.index = 2;
			std::vector<double> r2(16, 0.0);
			r2[13] = 1.0;
			set.AddState(b, r2);
			Bayesian::ComputeOptions o;
			o.device = "gpu";
			o.storage = "sparse";
			auto gs = Bayesian::MakeBackend(set, o);
			o.storage = "dense";
			auto gd = Bayesian::MakeBackend(set, o);
			Bayesian::RLOptions ro;
			ro.maxiterations = 50;
			ro.tolerance = 0.0;
			ro.historyevery = -1;
			const auto ws = Bayesian::RichardsonLucy(*gs, set, set.GetData(), ro).weights;
			const auto wd = Bayesian::RichardsonLucy(*gd, set, set.GetData(), ro).weights;
			Check(gs->Name().find("by runs of 1 rows") != std::string::npos and gd->Name().find("by runs") == std::string::npos and ws == wd, "Storage sparse and dense : the layout asked for, the same weights");
			std::vector<double> inside = r;
			inside[3] = 0.5;
			std::vector<double> outside = r;
			outside[12] = 0.5;
			const bool ok = not Throws([&] { gs->SetResponse(0, inside, 1.375); }, "");
			Check(ok and Throws([&] { gs->SetResponse(0, outside, 1.5); }, "has counts at bin 12, where the stored one has none"), "a new response within the stored runs is taken ; with counts outside them, an error");
		}
		const std::string common = "Range: [50, 4000]\nNormalize: true\nHistory: {Every: 1000}\nIterations: {Max: 300, Tolerance: 0}\n";
		auto compute = [](const std::string& storage, int) {
			return "Compute: {Device: gpu, Storage: " + storage + "}\n";
		};
		// one spectrum : the main fit, the replicas one by one and batched
		{
			const int piece = 0;
			for (const int batch : {1, 12}) {
				const std::string e = "Errors: {Replicas: 12, Seed: 5, Batch: " + std::to_string(batch) + "}\n";
				const auto d = Bayesian::RunUnfold(Bayesian::ParseConfig(Matrix(f, f.dir + "/spd.root", common + compute("dense", piece) + e), "spd"));
				const auto s = Bayesian::RunUnfold(Bayesian::ParseConfig(Matrix(f, f.dir + "/sps.root", common + compute("sparse", piece) + e), "sps"));
				const double w = WorstWeights(s, d, 1.0), rw = WorstReplica(s, d, 1.0);
				std::cout << "sparse against dense, Batch " << batch << " : the fit within " << w << ", each replica within " << rw << std::endl;
				Check(w < 1e-4 and rw < 1e-4 and s.replicaweights.size() == 12, "sparse against dense (Batch " + std::to_string(batch) + ") : the same fit and replicas within 1e-4");
			}
		}
		// three spectra, the triangle, the cascades : batched
		{
			const CFiles cf = MakeCascades(base + "/sparse");
			auto cfg = [&](const std::string& out, const std::string& storage, int batch) {
				return CascadeConfig(cf, out, "Iterations: {Max: 300, Tolerance: 0}\n" + compute(storage, 64) + Simulated + "Errors: {Replicas: 12, Seed: 8, Batch: " + std::to_string(batch) + "}\n");
			};
			for (const int batch : {1, 12}) {
				const auto d = Bayesian::RunUnfold(Bayesian::ParseConfig(cfg(base + "/sparse/cd.root", "dense", batch), "cd"));
				const auto s = Bayesian::RunUnfold(Bayesian::ParseConfig(cfg(base + "/sparse/cs.root", "sparse", batch), "cs"));
				const double w = WorstWeights(s, d, 1e-3), rw = WorstReplica(s, d, 1e-3);
				std::cout << "three spectra, sparse against dense, Batch " << batch << " : the fit within " << w << ", each replica within " << rw << std::endl;
				Check(w < 1e-4 and rw < 1e-4, "three spectra and the triangle, sparse against dense (Batch " + std::to_string(batch) + ")");
			}
		}
		// free scales with a prior and resampled backgrounds (new rows uploaded into the stored runs) : one by one and
		// batched
		{
			const BFiles bf = MakeBackgrounds(f.dir, f);
			const std::string bgs = "  - {File: " + bf.roomlow + ", Hist: room, Scale: free, Prior: {Mean: 85, Sigma: 3}}\n  - {File: " + bf.daughter + ", Hist: daughter, Scale: free}\n";
			auto cfg = [&](const std::string& out, const std::string& storage, int batch) {
				std::string s = BgConfig(f, bf, out, bgs, "Errors: {Replicas: 10, Seed: 9, Batch: " + std::to_string(batch) + "}\n");
				s.replace(s.find("Compute: {Device: cpu}"), 22, compute(storage, 64).substr(0, compute(storage, 64).size() - 1));
				const std::string longit = "Iterations: {Max: 40000, Tolerance: 1.0e-11}";
				s.replace(s.find(longit), longit.size(), "Iterations: {Max: 600, Tolerance: 0}");
				return s;
			};
			for (const int batch : {1, 8}) {
				const auto d = Bayesian::RunUnfold(Bayesian::ParseConfig(cfg(f.dir + "/sbd.root", "dense", batch), "sbd"));
				const auto s = Bayesian::RunUnfold(Bayesian::ParseConfig(cfg(f.dir + "/sbs.root", "sparse", batch), "sbs"));
				const double w = WorstWeights(s, d, 1e-3), rw = WorstReplica(s, d, 1e-3);
				std::cout << "free scales, resampled backgrounds, sparse against dense, Batch " << batch << " : the fit within " << w << ", each replica within " << rw << std::endl;
				Check(w < 1e-4 and rw < 1e-4, "free scales, a prior, resampled backgrounds, sparse against dense (Batch " + std::to_string(batch) + ")");
			}
		}
	}
}

namespace {
	/// a start given in RLOptions : the flat one gives the same fit bit for bit, another is scaled to its folded sum,
	/// a 0 is refused
	void TestStart(const Files& f) {
		const auto c = Bayesian::ParseConfig(Matrix(f, f.dir + "/start.root", "Iterations: {Max: 50, Tolerance: 0}\n"), "start");
		const auto set = Bayesian::LoadResponses(c);
		const auto& states = set.GetStates();
		Bayesian::RLResult flat;
		Bayesian::StartWeights(set, set.GetData(), flat);
		Bayesian::RLOptions o;
		o.maxiterations = 50;
		o.tolerance = 0.0;
		o.historyevery = 1;
		std::vector<std::string> devices{"cpu"};
		if (not Bayesian::GpuDevices().empty()) {
			devices.push_back("gpu");
		}
		for (const auto& dev : devices) {
			Bayesian::ComputeOptions co;
			co.device = dev;
			auto b1 = Bayesian::MakeBackend(set, co);
			const auto a = Bayesian::RichardsonLucy(*b1, set, set.GetData(), o);
			Bayesian::RLOptions og = o;
			og.start = flat.weights;
			auto b2 = Bayesian::MakeBackend(set, co);
			const auto g = Bayesian::RichardsonLucy(*b2, set, set.GetData(), og);
			Check(a.weights == g.weights and a.chi2 == g.chi2, "the flat start given in RLOptions on the " + dev + " : the same fit bit for bit");
		}
		// twice in the upper half, half below : scaled so the folded sum is the flat start's
		Bayesian::RLOptions ow = o;
		ow.start.resize(states.size());
		for (size_t j = 0; j < states.size(); ++j) {
			ow.start[j] = j >= states.size() / 2 ? 2.0 : 0.5;
		}
		const auto w = Bayesian::RichardsonLucy(set, set.GetData(), ow);
		double fflat = 0.0, fw = 0.0;
		for (size_t j = 0; j < states.size(); ++j) {
			fflat += flat.weights[j] * states[j].sum;
			fw += w.history[0][j] * states[j].sum;
		}
		const size_t last = states.size() - 1;
		Check(Near(fw / fflat, 1.0, 1e-12) and Near(w.history[0][last] / w.history[0][0], 4.0, 1e-12), "a start given in RLOptions : its shape kept (4 to 1), scaled to the flat start's folded sum");
		bool refused = false;
		Bayesian::RLOptions oz = ow;
		oz.start[3] = 0.0;
		try {
			Bayesian::RichardsonLucy(set, set.GetData(), oz);
		} catch (const std::runtime_error&) {
			refused = true;
		}
		Check(refused, "a start with a weight of 0 is refused");
	}

	/// Errors.StartSpread : off gives the same errors, the starts are reproducible, the errors grow where two states
	/// cannot be told apart, batched as one by one on the GPU, bad values refused
	void TestStartSpread(const Files& f) {
		const std::string dir = f.dir;
		const std::string it = "Iterations: {Max: 300, Tolerance: 0}\n";
		auto run = [&](const std::string& name, const std::string& extra, const std::string& resp = "") {
			std::string text = Matrix(f, dir + "/" + name + ".root", it + extra);
			if (not resp.empty()) {
				text.replace(text.find(f.resp), f.resp.size(), resp);
			}
			return Bayesian::RunUnfold(Bayesian::ParseConfig(text, name));
		};
		const auto off = run("ss_off", "Errors: {Replicas: 8, Seed: 3}\n");
		const auto one = run("ss_one", "Errors: {Replicas: 8, Seed: 3, StartSpread: 1}\n");
		Check(off.errors == one.errors, "Errors.StartSpread 1 : the same errors bit for bit as without it");
		const auto s1 = run("ss_a", "Errors: {Replicas: 8, Seed: 3, StartSpread: 2}\n");
		const auto s2 = run("ss_b", "Errors: {Replicas: 8, Seed: 3, StartSpread: 2}\n");
		CheckTree(dir + "/ss_a.root", s1, "StartSpread 2 on the CPU");
		{
			// the factors used, stored : StartFactors of the seed, the response states' ; none with StartSpread 1
			const auto expect = Bayesian::StartFactors(3, 2.0, 8, s1.fit.weights.size());
			const auto got = ReadStarts(dir + "/ss_a.root");
			bool same = got.factors.size() == 8 and s1.replicastarts == expect;
			double mean = 0.0, sq = 0.0, n = 0.0;
			for (size_t k = 0; same and k < 8; ++k) {
				same = got.factors[k].size() == s1.values.feeding.size() and std::equal(got.factors[k].begin(), got.factors[k].end(), expect[k].begin());
				for (double v : got.factors[k]) {
					mean += std::log(v);
					sq += std::log(v) * std::log(v);
					n += 1.0;
				}
			}
			const double sd = n > 1.0 ? std::sqrt((sq - mean * mean / n) / (n - 1.0)) : 0.0;
			mean = n > 0.0 ? mean / n : 0.0;
			std::cout << "the start factors of StartSpread 2 : ln of them, mean " << mean << ", sigma " << sd << " (ln 2 " << std::log(2.0) << ") over " << n << std::endl;
			Check(same and std::fabs(mean) < 0.15 and std::fabs(sd - std::log(2.0)) < 0.12 and not got.alias.empty() and got.alias == got.first, "the tree's start : the factors StartFactors gives for the seed, one per response state, ln of them a gaussian of width ln 2, the alias start_<state> as start[0]");
			Check(ReadStarts(dir + "/ss_off.root").factors.empty() and ReadStarts(dir + "/ss_one.root").factors.empty(), "the tree's start : none without StartSpread or with 1");
		}
		CheckTree(dir + "/ss_off.root", off, "Seed 3 on the CPU");
		Check(s1.errors == s2.errors and s1.errors != off.errors and s1.fit.weights == off.fit.weights, "Errors.StartSpread 2 : the same errors run twice, other than flat starts, the fit itself unchanged");
		// two states of the same response (the 7th, fed, copied into the 8th) : the data fix only their sum
		const std::string twin = dir + "/twin.root";
		{
			TFile in(f.resp.c_str(), "READ");
			std::unique_ptr<TH2D> m(static_cast<TH2D*>(in.Get<TH2D>("resp")->Clone("resp")));
			m->SetDirectory(nullptr);
			for (int i = 1; i <= m->GetNbinsX(); ++i) {
				m->SetBinContent(i, 9, m->GetBinContent(i, 8));
			}
			TFile out(twin.c_str(), "RECREATE");
			m->Write();
		}
		const auto tflat = run("ss_tf", "Errors: {Replicas: 16, Seed: 5}\n", twin);
		const auto tspread = run("ss_ts", "Errors: {Replicas: 16, Seed: 5, StartSpread: 2}\n", twin);
		std::cout << "two states of one response : errors flat " << tflat.errors[7] << ", " << tflat.errors[8] << " ; StartSpread 2 " << tspread.errors[7] << ", " << tspread.errors[8] << " ; a state apart (500 keV) " << tflat.errors[2] << " to " << tspread.errors[2] << std::endl;
		Check(tspread.errors[7] > 3.0 * tflat.errors[7] and tspread.errors[8] > 3.0 * tflat.errors[8] and tspread.errors[2] < 1.5 * tflat.errors[2], "Errors.StartSpread 2 : the errors of two states of one response grow (over 3 times), a state apart's barely");
		bool refused = true;
		for (const std::string bad : {"0.5", "0", ".nan"}) {
			try {
				Bayesian::ParseConfig(Matrix(f, dir + "/ss_bad.root", "Errors: {Replicas: 8, StartSpread: " + bad + "}\n"), "ss_bad");
				refused = false;
			} catch (const std::exception&) {
			}
		}
		Check(refused, "Errors.StartSpread below 1, 0 or not finite : refused");
		if (Bayesian::GpuDevices().empty()) {
			return;
		}
		const auto g1 = run("ss_g1", "Errors: {Replicas: 8, Seed: 3, StartSpread: 2, Batch: 1}\nCompute: {Device: gpu}\n");
		const auto g8 = run("ss_g8", "Errors: {Replicas: 8, Seed: 3, StartSpread: 2, Batch: 8}\nCompute: {Device: gpu}\n");
		CheckTree(dir + "/ss_g1.root", g1, "StartSpread 2 on the GPU one by one");
		CheckTree(dir + "/ss_g8.root", g8, "StartSpread 2 batched on the GPU (Batch 8)");
		{
			const auto expect = Bayesian::StartFactors(3, 2.0, 8, g8.fit.weights.size());
			const auto a = ReadStarts(dir + "/ss_g1.root"), b = ReadStarts(dir + "/ss_g8.root");
			bool same = a.factors.size() == 8 and b.factors.size() == 8 and a.factors == b.factors;
			for (size_t k = 0; same and k < 8; ++k) {
				same = std::equal(b.factors[k].begin(), b.factors[k].end(), expect[k].begin());
			}
			Check(same, "the tree's start on the GPU : the same factors one by one and batched, those of StartFactors");
		}
		double worst = 0.0, top = 0.0;
		for (size_t k = 0; k < g1.replicaweights.size(); ++k) {
			for (size_t j = 0; j < g1.replicaweights[k].size(); ++j) {
				top = std::max(top, g1.replicaweights[k][j]);
				worst = std::max(worst, std::fabs(g1.replicaweights[k][j] - g8.replicaweights[k][j]));
			}
		}
		std::cout << "StartSpread 2 on the GPU : Batch 8 against one by one, each replica's weights within " << worst / top << " of the largest" << std::endl;
		Check(g1.replicaweights.size() == 8 and g8.replicaweights.size() == 8 and worst <= 1e-5 * top, "Errors.StartSpread 2 on the GPU : Batch 8 gives the replicas of one by one (the same starts)");
	}

	/// Sums : the windows' values and errors, the edges of Width, Edges and FWHM, the correlation check, bad configs
	void TestSums(const Files& f) {
		const std::string dir = f.dir;
		const std::string it = "Iterations: {Max: 300, Tolerance: 0}\n";
		auto run = [&](const std::string& name, const std::string& extra, const std::string& resp = "") {
			std::string text = Matrix(f, dir + "/" + name + ".root", it + extra);
			if (not resp.empty()) {
				text.replace(text.find(f.resp), f.resp.size(), resp);
			}
			return Bayesian::RunUnfold(Bayesian::ParseConfig(text, name));
		};
		// Width 400 : the states of 200 keV in pairs
		const auto w = run("sums_w", "Errors: {Replicas: 8, Seed: 3}\nSums: {Width: 400}\n");
		bool pairs = w.sums.size() == 10;
		double total = 0.0, worst = 0.0;
		for (size_t q = 0; pairs and q < w.sums.size(); ++q) {
			const auto& s = w.sums[q];
			pairs = s.levels == 2 and s.lo == 400.0 * q and s.hi == 400.0 * (q + 1);
			worst = std::max(worst, std::fabs(s.feeding - (w.values.feeding[2 * q] + w.values.feeding[2 * q + 1])));
			total += s.feeding;
			// the error : the spread of the replicas' own sums
			std::vector<std::vector<double>> r;
			for (const auto& rw : w.replicaweights) {
				const auto d = Bayesian::Derive(Bayesian::LoadResponses(Bayesian::ParseConfig(Matrix(f, dir + "/sums_w.root", it), "x")), w.levels, rw);
				r.push_back({d.feeding[2 * q] + d.feeding[2 * q + 1]});
				if (q > 0) {
					break;
				}
			}
			if (q == 0) {
				double mean = 0.0, var = 0.0;
				std::vector<double> v;
				for (const auto& rw : w.replicaweights) {
					(void)rw;
				}
				for (size_t k = 0; k < r.size(); ++k) {
					mean += r[k][0] / r.size();
				}
				for (size_t k = 0; k < r.size(); ++k) {
					var += (r[k][0] - mean) * (r[k][0] - mean) / (r.size() - 1.0);
				}
				pairs = pairs and r.size() == 8 and Near(s.feedingerror, std::sqrt(var), 1e-12 * (1.0 + std::sqrt(var)));
			}
		}
		Check(pairs and worst < 1e-15 and Near(total, 1.0, 1e-12), "Sums Width 400 : 10 windows of two levels, each the sum of its two, the error the replicas' spread of the sum, the feedings sum to 1");
		{
			TFile in((dir + "/sums_w.root").c_str(), "READ");
			Check(in.Get<TTree>("sums") != nullptr and in.Get<TTree>("sums")->GetEntries() == 10 and in.Get<TH1D>("unfolded_sums_feeding") != nullptr and in.Get<TH1D>("unfolded_sums") != nullptr, "Sums : the tree sums and the hists unfolded_sums(_feeding) are written");
		}
		// the edges : as given, and from an FWHM table (by hand : 0, 110, 244.2)
		Bayesian::Config::SumsConfig sc;
		sc.edges = {0.0, 1000.0, 5000.0};
		Check(Bayesian::SumEdges(sc, 100.0, 3900.0) == sc.edges, "Sums.Edges : used as given");
		Bayesian::Config::SumsConfig fw;
		fw.fwhm = {{0.0, 100.0}, {1000.0, 300.0}};
		const auto fe = Bayesian::SumEdges(fw, 0.0, 200.0);
		Check(fe.size() == 3 and fe[0] == 0.0 and Near(fe[1], 110.0, 1e-9) and Near(fe[2], 244.2, 1e-9), "Sums.FWHM : the windows 0, 110, 244.2 keV (Factor 1, the FWHM at the middle)");
		// two states of one response (1500 and 1700 keV) : split by an edge at 1600 the check warns, together it does not,
		// and their window's error stays small while each state's grows
		const std::string twin = dir + "/twin.root";
		const auto split = run("sums_split", "Errors: {Replicas: 16, Seed: 5, StartSpread: 2}\nSums: {Width: 400}\n", twin);
		const auto both = run("sums_both", "Errors: {Replicas: 16, Seed: 5, StartSpread: 2}\nSums: {Edges: [0, 1400, 1800, 4000]}\n", twin);
		const auto flat = run("sums_flat", "Errors: {Replicas: 16, Seed: 5}\n", twin);
		CheckTree(dir + "/sums_split.root", split, "Sums and StartSpread 2");
		bool warned = false;
		for (const auto& s : split.sumwarnings) {
			warned = warned or (s.find("1500") != std::string::npos and s.find("1700") != std::string::npos);
		}
		const double pair = both.sums.size() == 3 ? both.sums[1].fractionerror : -1.0;
		const double flatpair = flat.errorsof.fraction[7] + flat.errorsof.fraction[8];
		std::cout << "two states of one response : each state's fraction error " << both.errorsof.fraction[7] << " (flat " << flat.errorsof.fraction[7] << "), their window's " << pair << " (flat " << flatpair << ")" << std::endl;
		Check(warned and both.sumwarnings.empty() and pair > 0.0 and pair < 2.0 * flatpair and both.errorsof.fraction[7] > 20.0 * pair, "Sums : two states of one response split by an edge warned, together not ; their window's error stays near flat while each state's grows");
		auto refused = [&](const std::string& s) {
			try {
				Bayesian::ParseConfig(Matrix(f, dir + "/sums_bad.root", "Sums: " + s + "\n"), "sums_bad");
			} catch (const std::exception&) {
				return true;
			}
			return false;
		};
		Check(refused("{Width: 200, Edges: [0, 100]}") and refused("{}") and refused("{Edges: [0, 500, 400]}") and refused("{Width: 0}") and refused("{FWHM: [[0, 10], [100, -1]]}") and refused("{Width: 200, Factor: 2}"), "Sums : two ways, none, falling edges, Width 0, an FWHM below 0, Factor without FWHM : refused");
	}

	/// the tree replicas : one entry per replica, each its own derived values, their spread the errors, the aliases,
	/// Errors.Tree false and no replicas write none, the chi2 and iterations one by one and batched
	void TestReplicaTree(const Files& f) {
		const std::string dir = f.dir;
		const std::string it = "Iterations: {Max: 300, Tolerance: 0}\n";
		auto run = [&](const std::string& name, const std::string& extra) {
			return Bayesian::RunUnfold(Bayesian::ParseConfig(Matrix(f, dir + "/" + name + ".root", it + extra), name));
		};
		// the spread as the errors are computed
		auto spread = [](const std::vector<std::vector<double>>& values) {
			const size_t m = values.front().size();
			const double n = static_cast<double>(values.size());
			std::vector<double> mean(m, 0.0), var(m, 0.0);
			for (const auto& v : values) {
				for (size_t j = 0; j < m; ++j) {
					mean[j] += v[j] / n;
				}
			}
			for (const auto& v : values) {
				for (size_t j = 0; j < m; ++j) {
					var[j] += (v[j] - mean[j]) * (v[j] - mean[j]) / (n - 1.0);
				}
			}
			for (double& x : var) {
				x = std::sqrt(x);
			}
			return var;
		};
		struct Read {
			long long entries = -1;
			std::vector<int> iterations;
			std::vector<double> chi2;
			std::vector<std::vector<double>> feeding, lfeed, sfeed;
			std::vector<double> alias1500, lfeed1500, aliasstate, feeding0;
			std::string statealias;
		};
		auto read = [](const std::string& path) {
			Read r;
			TFile in(path.c_str(), "READ");
			auto* t = in.Get<TTree>("replicas");
			if (t == nullptr) {
				return r;
			}
			r.entries = t->GetEntries();
			int iterations = 0;
			double chi2 = 0.0;
			std::vector<double>*feeding = nullptr, *lfeed = nullptr, *sfeed = nullptr;
			t->SetBranchAddress("iterations", &iterations);
			t->SetBranchAddress("chi2", &chi2);
			t->SetBranchAddress("feeding", &feeding);
			t->SetBranchAddress("level_feeding", &lfeed);
			const bool sums = t->GetBranch("sum_feeding") != nullptr;
			if (sums) {
				t->SetBranchAddress("sum_feeding", &sfeed);
			}
			for (long long k = 0; k < r.entries; ++k) {
				t->GetEntry(k);
				r.iterations.push_back(iterations);
				r.chi2.push_back(chi2);
				r.feeding.push_back(*feeding);
				r.lfeed.push_back(*lfeed);
				if (sums) {
					r.sfeed.push_back(*sfeed);
				}
			}
			t->ResetBranchAddresses();
			auto draw = [&](const std::string& what) {
				std::vector<double> v;
				const long long n = t->Draw(what.c_str(), "", "goff");
				for (long long k = 0; k < n; ++k) {
					v.push_back(t->GetV1()[k]);
				}
				return v;
			};
			r.alias1500 = draw("level_feeding_1500");
			r.lfeed1500 = draw("level_feeding[7]");
			for (auto* o : *t->GetListOfAliases()) {
				const std::string n = o->GetName();
				if (n.rfind("feeding_", 0) == 0) {
					r.statealias = n;
					break;
				}
			}
			if (not r.statealias.empty()) {
				r.aliasstate = draw(r.statealias);
				r.feeding0 = draw("feeding[0]");
			}
			return r;
		};
		const auto u = run("rt", "Errors: {Replicas: 8, Seed: 3}\nSums: {Width: 400}\n");
		const auto r = read(dir + "/rt.root");
		const auto set = Bayesian::LoadResponses(Bayesian::ParseConfig(Matrix(f, dir + "/rt.root", it), "rt"));
		bool same = r.entries == 8 and r.feeding.size() == 8 and r.sfeed.size() == 8;
		for (size_t k = 0; same and k < 8; ++k) {
			same = r.feeding[k] == Bayesian::Derive(set, u.levels, u.replicaweights[k]).feeding and r.feeding[k].size() == 20 and r.lfeed[k].size() == u.levels.energies.size() and r.sfeed[k].size() == 10 and r.iterations[k] == u.replicaiterations[k] and r.chi2[k] > 0.0;
		}
		Check(same, "the tree replicas : 8 entries, each replica's feedings as Derive of its weights, the vectors' sizes, its iterations and chi2");
		if (same) {
			std::vector<double> sumerr;
			for (const auto& s : u.sums) {
				sumerr.push_back(s.feedingerror);
			}
			Check(spread(r.feeding) == u.errorsof.feeding and spread(r.lfeed) == u.errorsof.levelfeeding and spread(r.sfeed) == sumerr, "the tree replicas : the spread of its values is the errors (feedings, levels, Sums) bit for bit");
		}
		Check(r.alias1500.size() == 8 and r.alias1500 == r.lfeed1500 and not r.statealias.empty() and r.aliasstate == r.feeding0, "the tree replicas : the aliases level_feeding_1500 and " + r.statealias + " draw the values of their indices");
		run("rt_off", "Errors: {Replicas: 8, Seed: 3, Tree: false}\n");
		run("rt_none", "");
		Check(read(dir + "/rt_off.root").entries == -1 and read(dir + "/rt_none.root").entries == -1, "Errors.Tree false, or no replicas : no tree replicas");
		if (Bayesian::GpuDevices().empty()) {
			return;
		}
		const auto g = run("rt_gpu", "Errors: {Replicas: 8, Seed: 3, Batch: 8}\nCompute: {Device: gpu}\n");
		const auto rg = read(dir + "/rt_gpu.root");
		bool filled = rg.entries == 8;
		for (size_t k = 0; filled and k < 8; ++k) {
			filled = rg.iterations[k] == 300 and rg.chi2[k] > 0.0 and rg.chi2[k] == g.replicachi2[k];
		}
		Check(filled, "the tree replicas batched on the GPU : the iterations and chi2 of each replica");
	}

	/// Response States: x : the test matrix transposed gives the fit of States y bit for bit, with ResponseRange,
	/// Normalize, Simulated by name, Levels, Prior, the replicas and the GPU ; the wrong orientation named, bad keys
	void TestStatesX(const Files& f) {
		const std::string dir = f.dir;
		const std::string tr = dir + "/resp_t.root";
		{
			TFile in(f.resp.c_str(), "READ");
			auto* m = in.Get<TH2D>("resp");
			TH2D t("resp", "", NY, 0, XMAX, NX, 0, XMAX);
			for (int i = 1; i <= NX; ++i) {
				for (int j = 1; j <= NY; ++j) {
					t.SetBinContent(j, i, m->GetBinContent(i, j));
				}
			}
			TFile out(tr.c_str(), "RECREATE");
			t.Write();
		}
		auto text = [&](const std::string& name, const std::string& extra, bool x) {
			std::string s = Matrix(f, dir + "/" + name + ".root", extra);
			if (x) {
				s.replace(s.find("File: " + f.resp + ", Hist: resp}"), ("File: " + f.resp + ", Hist: resp}").size(), "File: " + tr + ", Hist: resp, States: x}");
			}
			return s;
		};
		auto pair = [&](const std::string& name, const std::string& extra, const std::string& what, const std::string& simy = "", const std::string& simx = "") {
			const auto y = Bayesian::RunUnfold(Bayesian::ParseConfig(text(name + "_y", extra + simy, false), name));
			const auto x = Bayesian::RunUnfold(Bayesian::ParseConfig(text(name + "_x", extra + simx, true), name));
			const bool same = x.fit.weights == y.fit.weights and x.errors == y.errors and x.values.incident == y.values.incident and x.values.feeding == y.values.feeding and x.fit.chi2 == y.fit.chi2;
			Check(same, "Response States: x, " + what + " : the fit of States y bit for bit");
			return x;
		};
		const std::string it = "Iterations: {Max: 300, Tolerance: 0}\nErrors: {Replicas: 8, Seed: 3}\n";
		pair("sx_plain", it, "the matrix transposed");
		pair("sx_range", it + "ResponseRange: [300, 3700]\nNormalize: true\n", "ResponseRange and Normalize");
		pair("sx_sim", it, "Simulated by name", "Simulated: {Default: 1000000, \"y bin 3 (500)\": 2000000}\n", "Simulated: {Default: 1000000, \"x bin 3 (500)\": 2000000}\n");
		pair("sx_levels", it + "Levels: {Discrete: [500, 1500], Continuum: {From: 2400, Width: 400}}\n", "Levels");
		{
			const std::string pf = dir + "/sx_prior.root";
			{
				TFile out(pf.c_str(), "RECREATE");
				TH1D h("flat", "", 40, 0, XMAX);
				for (int i = 1; i <= 40; ++i) {
					h.SetBinContent(i, 1.0 + i);
				}
				h.Write();
			}
			pair("sx_prior", it + "Prior: {File: " + pf + ", Hist: flat}\n", "Prior");
		}
		if (not Bayesian::GpuDevices().empty()) {
			pair("sx_gpu", "Iterations: {Max: 300, Tolerance: 0}\nErrors: {Replicas: 8, Seed: 3, Batch: 8}\nCompute: {Device: gpu}\n", "on the GPU, batched");
		}
		{
			const auto set = Bayesian::LoadResponses(Bayesian::ParseConfig(text("sx_names", "", true), "sx"));
			const auto& s = set.GetStates()[2];
			Check(s.name == "x bin 3 (500)" and s.tag == 500.0 and s.lo == 400.0 and s.hi == 600.0 and s.hasedges, "Response States: x : the states named by their x bins, tagged by their centre, with their edges");
			TFile in((dir + "/sx_plain_x.root").c_str(), "READ");
			auto* r = in.Get<TH2D>("response/data");
			Check(r != nullptr and r->GetNbinsX() == NX and r->GetNbinsY() == NY and std::string(r->GetTitle()).find("states along x") != std::string::npos, "Response States: x : response/ written as usual (the measured energy along x), its title says how it was read");
		}
		// the wrong way round named
		Check(Throws([&] { Bayesian::LoadResponses(Bayesian::ParseConfig(text("sx_w1", "", false).replace(text("sx_w1", "", false).find(f.resp), f.resp.size(), tr), "sx")); }, "Response States: x reads its states along x"), "Response : a transposed matrix without States: x, the message says States: x");
		Check(Throws([&] { Bayesian::LoadResponses(Bayesian::ParseConfig(text("sx_w2", "", true).replace(text("sx_w2", "", true).find(tr), tr.size(), f.resp), "sx")); }, "States: y (the default)"), "Response : States: x on a matrix the usual way, the message says States: y");
		Check(Throws([&] { Bayesian::ParseConfig(text("sx_b1", "", true).replace(text("sx_b1", "", true).find("States: x"), 9, "States: z"), "sx"); }, "Response.States z is not known"), "Response.States z refused");
		Check(Throws([&] { Bayesian::ParseConfig("Data: {File: a, Hist: b}\nResponse: {Mode: List, States: x, Hists: [{Hist: h, Tag: 1}]}\n", "sx"); }, "Response.States goes with Mode Matrix2D"), "Response.States on Mode List refused");
	}

	/// a fit no longer finite (data reached only by tails of 1e-300) refused with the bins named, on the CPU and the GPU,
	/// Pearson and the deviance, a batch ; tails within range warned of and fitted ; a good fit without the warning
	/// original/ and original_background/ : the histograms as read ; Output: {Originals: false} ; info/ : the config, the
	/// command, the result
	void TestOriginals(const Files& f) {
		const std::string out = f.dir + "/orig.root";
		const std::string text = Matrix(f, out, "Range: [50, 4000]\nBackground: {File: " + f.bkg + ", Hist: bkg}\nIterations: {Max: 200, Tolerance: 0}\n");
		auto c = Bayesian::ParseConfig(text, "orig.yaml");
		c.command = "GenBayesUnfold -c 'orig yaml'";
		const auto u = Bayesian::RunUnfold(c);
		std::string saved = f.dir + "/orig_again.yaml";
		{
			TFile in(out.c_str(), "READ");
			auto* d = in.Get<TH1D>("data/data");
			Check(SameHist(in, "original/data", f.data, "data") and SameHist(in, "original_background/data/1_bkg", f.bkg, "bkg") and d != nullptr and d->GetNbinsX() == 395, "original/data and original_background/data/1_bkg are the histograms as read (every bin, the under- and overflow, the errors) ; data/data is its Range");
			auto* o = in.Get<TH1>("original/data");
			Check(o != nullptr and std::string(o->GetTitle()).find("data of " + f.data + ", as read") != std::string::npos, "original/ names the histogram and the file it came from");
			bool found = false;
			Check(MacroText(in, "info/config", &found) == text + (text.back() == '\n' ? "" : "\n") and found, "info/config : the config text as read, line by line");
			Check(MacroText(in, "info/command") == "GenBayesUnfold -c 'orig yaml'\n", "info/command : the command line");
			const std::string res = MacroText(in, "info/result");
			Check(res.find(" iterations, stopped by ") != std::string::npos and res.find("\n") != res.size() - 1, "info/result : the result, a line per part");
			Check(in.Get<TObject>("config") == nullptr and in.Get<TObject>("result") == nullptr, "no config or result in the top directory");
			auto* m = in.Get<TMacro>("info/config");
			if (m != nullptr) {
				m->SaveSource(saved.c_str());
			}
		}
		// the config SaveSource writes out runs again to the same weights
		{
			std::ifstream again(saved);
			std::stringstream s;
			s << again.rdbuf();
			std::string t2 = s.str();
			t2.replace(t2.find(out), out.size(), f.dir + "/orig_again.root");
			const auto v = Bayesian::RunUnfold(Bayesian::ParseConfig(t2, saved));
			bool same = v.fit.weights.size() == u.fit.weights.size();
			for (size_t j = 0; same and j < v.fit.weights.size(); ++j) {
				same = v.fit.weights[j] == u.fit.weights[j];
			}
			Check(same, "info/config written out by SaveSource runs again to the same weights, bit for bit");
		}
		{
			const std::string off = f.dir + "/orig_off.root";
			std::string t3 = text;
			t3.replace(t3.find("Output: " + out), 8 + out.size(), "Output: {Prefix: " + f.dir + "/orig_off, Originals: false}");
			const auto w = Bayesian::RunUnfold(Bayesian::ParseConfig(t3, "off.yaml"));
			TFile in(off.c_str(), "READ");
			Check(not in.IsZombie() and in.Get<TH1D>("data/data") != nullptr and in.GetDirectory("original") == nullptr and in.GetDirectory("original_background") == nullptr and in.Get<TMacro>("info/config") != nullptr, "Output: {Prefix, Originals: false} : written to the prefix, no original/ or original_background/");
			Check(w.fit.weights == u.fit.weights, "Originals: false does not change the fit");
		}
		Check(Throws([&] { Bayesian::ParseConfig("Data: {File: a, Hist: h}\nResponse: {Mode: Matrix2D, File: m, Hist: m}\nOutput: {Prefix: p, Originals: maybe}\n", "x"); }, "Originals"), "Output.Originals not a bool : an error naming it");
	}

	/// -f/--file : the Data files replaced, the Hists, Ranges and Backgrounds kept
	void TestOverrideData(const Files& f) {
		// two spectra of two files
		const std::string two = "Data:\n  - {Name: a, File: " + f.data + ", Hist: data}\n  - {Name: b, File: " + f.data2 + ", Hist: data, Range: [50, 4000], Background: {File: " + f.data2 + ", Hist: data}}\nResponse: {Mode: Files, Files: x}\nOutput: " + f.dir + "/ov\n";
		auto load = [&]() { return Bayesian::ParseConfig(two, "two.yaml"); };
		{
			auto c = load();
			Check(Throws([&] { Bayesian::OverrideData(c, {f.bkg}); }, "the spectra are read from different files"), "-f file over spectra of two files : refused, the files named");
		}
		{
			auto c = load();
			Bayesian::OverrideData(c, {"b=" + f.bkg});
			Check(c.spectra[0].data.file == f.data and c.spectra[1].data.file == f.bkg and c.spectra[1].data.hist == "data" and c.spectra[1].xrange and c.spectra[1].backgrounds.size() == 1 and c.spectra[1].backgrounds[0].ref.file == f.data2 and c.dataoverrides.size() == 1 and c.dataoverrides[0].from == f.data2, "-f b=file : only b's Data file replaced, its Hist, Range and Background (in the old file) kept");
		}
		{
			auto c = load();
			Bayesian::OverrideData(c, {"a=" + f.bkg, f.list});
			Check(c.spectra[0].data.file == f.bkg and c.spectra[1].data.file == f.list and c.dataoverrides.size() == 2, "-f a=file and a bare file : the bare one for the spectrum not named");
		}
		{
			auto c = load();
			Bayesian::OverrideData(c, {});
			Check(c.spectra[0].data.file == f.data and c.dataoverrides.empty(), "no -f : nothing replaced");
		}
		{
			auto c = load();
			Check(Throws([&] { Bayesian::OverrideData(c, {"z=" + f.bkg}); }, "there is no spectrum z"), "-f z=file of a spectrum not known : refused, the spectra listed");
			Check(Throws([&] { Bayesian::OverrideData(c, {"a=" + f.bkg, "a=" + f.list}); }, "given twice"), "-f a twice : refused");
			Check(Throws([&] { Bayesian::OverrideData(c, {f.bkg, f.list}); }, "only one file without a spectrum name"), "two bare -f : refused");
			Check(Throws([&] { Bayesian::OverrideData(c, {"a=" + f.dir + "/nothere.root"}); }, "does not exist"), "-f of a file that does not exist : refused");
		}
		// the output given as the new data file : refused by the output check
		{
			std::filesystem::copy_file(f.data, f.dir + "/ov.root", std::filesystem::copy_options::overwrite_existing);
			auto c = load();
			Bayesian::OverrideData(c, {"a=" + f.dir + "/ov.root"});
			Check(Throws([&] { Bayesian::CheckOutputs(c); }, "is the Data file of a"), "-f the output file : refused by the output check");
		}
		// a copy of the data in another file : the same weights, info/overrides, original/ names the copy
		{
			const std::string copy = f.dir + "/data_copy.root";
			std::filesystem::copy_file(f.data, copy, std::filesystem::copy_options::overwrite_existing);
			const std::string extra = "Range: [50, 4000]\nIterations: {Max: 200, Tolerance: 0}\n";
			const auto u = Bayesian::RunUnfold(Bayesian::ParseConfig(Matrix(f, f.dir + "/ov_a.root", extra), "ov_a"));
			auto c = Bayesian::ParseConfig(Matrix(f, f.dir + "/ov_b.root", extra, f.dir + "/nothere_in_the_config.root"), "ov_b");
			Bayesian::OverrideData(c, {copy});
			const auto v = Bayesian::RunUnfold(c);
			Check(u.fit.weights == v.fit.weights, "-f a copy of the data : the same weights, bit for bit (the config's own file need not exist)");
			TFile in((f.dir + "/ov_b.root").c_str(), "READ");
			auto* o = in.Get<TH1>("original/data");
			Check(MacroText(in, "info/overrides") == "Data data : " + f.dir + "/nothere_in_the_config.root replaced by " + copy + " (-f)\n" and o != nullptr and std::string(o->GetTitle()).find("data of " + copy) != std::string::npos, "info/overrides lists the replacement, original/ names the file read");
			TFile ina((f.dir + "/ov_a.root").c_str(), "READ");
			Check(ina.Get<TObject>("info/overrides") == nullptr, "without -f : no info/overrides");
		}
		// -H : the data under another name in another file : the same weights, the spectrum still called data
		{
			const std::string renamed = f.dir + "/renamed.root";
			{
				TFile src(f.data.c_str(), "READ");
				std::unique_ptr<TH1> d(static_cast<TH1*>(src.Get<TH1>("data")->Clone("gated")));
				d->SetDirectory(nullptr);
				TFile out(renamed.c_str(), "RECREATE");
				d->Write();
			}
			const std::string extra = "Range: [50, 4000]\nIterations: {Max: 200, Tolerance: 0}\n";
			const auto u = Bayesian::RunUnfold(Bayesian::ParseConfig(Matrix(f, f.dir + "/ov_a.root", extra), "ov_a"));
			auto c = Bayesian::ParseConfig(Matrix(f, f.dir + "/ov_h.root", extra), "ov_h");
			Bayesian::OverrideData(c, {renamed}, {"gated"});
			Check(c.spectra[0].name == "data" and c.spectra[0].data.hist == "gated" and c.spectra[0].responsehist == "data", "-H gated : the spectrum still called data, its ResponseHist data");
			const auto v = Bayesian::RunUnfold(c);
			Check(u.fit.weights == v.fit.weights, "-f -H : the data under another name in another file, the same weights bit for bit");
			TFile in((f.dir + "/ov_h.root").c_str(), "READ");
			auto* o = in.Get<TH1>("original/data");
			Check(in.Get<TH1>("data/data") != nullptr and o != nullptr and std::string(o->GetTitle()).find("gated of " + renamed) != std::string::npos and MacroText(in, "info/overrides") == "Data data : Hist data replaced by gated (-H)\nData data : " + f.data + " replaced by " + renamed + " (-f)\n", "-f -H : the output under the spectrum's name, original/ names gated, info/overrides a line each");
			auto m = Bayesian::ParseConfig(Matrix(f, f.dir + "/ov_m.root", extra), "ov_m");
			Bayesian::OverrideData(m, {}, {"nothere"});
			Check(Throws([&] { Bayesian::RunUnfold(m); }, "there is no nothere in " + f.data), "-H a histogram the file does not have : refused, naming it and the file");
			auto z = Bayesian::ParseConfig(Matrix(f, f.dir + "/ov_m.root", extra), "ov_m");
			Check(Throws([&] { Bayesian::OverrideData(z, {}, {"zz=gated"}); }, "there is no spectrum zz"), "-H zz=hist of a spectrum not known : refused");
			Check(Throws([&] { Bayesian::OverrideData(z, {}, {"data=a", "data=b"}); }, "given twice"), "-H data twice : refused");
			Check(Throws([&] { Bayesian::OverrideData(z, {}, {"a", "b"}); }, "only one histogram without a spectrum name"), "two bare -H : refused");
		}
	}

	void TestNotFinite(const Files& f) {
		const std::string dir = f.dir;
		auto text = [&](const std::string& name, const std::string& extra) {
			return Matrix(f, dir + "/" + name + ".root", "Iterations: {Max: 300, Tolerance: 0}\n" + extra);
		};
		auto run = [&](const std::string& name, const std::string& extra) {
			return Bayesian::RunUnfold(Bayesian::ParseConfig(text(name, extra), name));
		};
		const std::string cut = "ResponseRange: [400, 2000]\n", near = "ResponseRange: [400, 3200]\n";
		std::vector<std::string> devices{"cpu"};
		if (not Bayesian::GpuDevices().empty()) {
			devices.push_back("gpu");
		}
		for (const auto& dev : devices) {
			for (const std::string chi : {"", ", Chi2: deviance"}) {
				const std::string what = dev + (chi.empty() ? ", Pearson" : ", the deviance");
				Check(Throws([&] { Bayesian::RunUnfold(Bayesian::ParseConfig(Matrix(f, dir + "/nf.root", "Iterations: {Max: 300, Tolerance: 0" + chi + "}\n" + cut + "Compute: {Device: " + dev + "}\n"), "nf")); }, "no longer finite at iteration 0"), "data reached only by tails of 1e-300 (" + what + ") : refused");
			}
		}
		Check(Throws([&] { run("nf_msg", cut); }, "below 1e-09 of the counts in 92 bins (12.1 % of the counts) : data at 3015"), "the refusal names the bins the start reached only by tails, their share of the counts");
		const auto w = run("nf_warn", near + "Errors: {Replicas: 4, Seed: 3}\n");
		Check(w.tailwarning.find("14 bins (1.62 % of the counts)") != std::string::npos and std::isfinite(w.fit.chi2.back()), "tails of 1e-18 to 1e-10 : warned of (14 bins), the fit finite");
		Check(run("nf_good", "").tailwarning.empty(), "a fit whose responses cover the data : no tail warning");
		if (devices.size() > 1) {
			const auto set = Bayesian::LoadResponses(Bayesian::ParseConfig(text("nf_b", cut + "Compute: {Device: gpu}\n"), "nf_b"));
			Bayesian::ComputeOptions co;
			co.device = "gpu";
			auto g = Bayesian::MakeBackend(set, co);
			auto* b = Bayesian::MakeBatch(*g, 4);
			Check(b != nullptr, "a batch of 4 on the GPU");
			if (b != nullptr) {
				Bayesian::RLOptions o;
				o.maxiterations = 10;
				o.tolerance = 0.0;
				o.historyevery = -1;
				for (int k = 0; k < 4; ++k) {
					b->SetBatchBackground(k, set.GetBackground());
				}
				const std::vector<std::vector<double>> datas(4, set.GetData());
				Check(Throws([&] { Bayesian::RichardsonLucyBatch(*b, set, datas, o); }, "replica 1 of the batch : the fit is no longer finite"), "a batch no longer finite : refused, the replica named");
			}
		}
	}

	/// Levels : one state per window as no Levels, a set made by the model recovered within its errors, the rules
	/// (a level without a state, two in one, the dropped, a level above From, cascades, Temperature), the GPU, Prior on
	/// pseudo-levels, the outputs, bad configs refused
	void TestLevels(const Files& f, const std::string& base) {
		const std::string dir = f.dir;
		auto run = [&](const std::string& name, const std::string& extra, const std::string& data = "") {
			return Bayesian::RunUnfold(Bayesian::ParseConfig(Matrix(f, dir + "/" + name + ".root", extra, data), name));
		};
		auto load = [&](const std::string& extra) {
			return Bayesian::LoadResponses(Bayesian::ParseConfig(Matrix(f, dir + "/lv_load.root", extra), "lv"));
		};
		const std::string it = "Iterations: {Max: 300, Tolerance: 0}\nErrors: {Replicas: 8, Seed: 3}\n";
		// one state per window : the fit of no Levels
		const auto none = run("lv_none", it);
		const auto one = run("lv_one", it + "Levels: {Continuum: {From: 0, Width: 200}}\n");
		bool same = none.fit.weights.size() == one.fit.weights.size();
		for (size_t j = 0; same and j < none.fit.weights.size(); ++j) {
			same = Near(one.fit.weights[j], none.fit.weights[j], 1e-12 * std::fabs(none.fit.weights[j]) + 1e-300) and Near(one.errors[j], none.errors[j], 1e-10 * none.errors[j] + 1e-300);
		}
		Check(same, "Levels with one state per pseudo-level : the weights and errors of no Levels");
		// a set made by the model : levels at 500 and 1500 keV, the states from 2400 keV fed in equal pairs
		const std::string mdata = dir + "/lv_modeldata.root";
		std::vector<double> truth(NY, 0.0);
		truth[2] = 300000.0;
		truth[7] = 400000.0;
		const double pairs[4] = {60000.0, 30000.0, 90000.0, 20000.0};
		for (int q = 0; q < 4; ++q) {
			truth[12 + 2 * q] = truth[13 + 2 * q] = pairs[q];
		}
		{
			TFile in(f.resp.c_str(), "READ");
			auto* m = in.Get<TH2D>("resp");
			std::mt19937_64 rng(99);
			TH1D d("data", "", NX, 0, XMAX);
			for (int i = 0; i < NX; ++i) {
				double mu = 0.0;
				for (int j = 0; j < NY; ++j) {
					mu += truth[j] * m->GetBinContent(i + 1, j + 1) / 1.0e6;
				}
				std::poisson_distribution<long long> p(mu);
				d.SetBinContent(i + 1, mu > 0.0 ? static_cast<double>(p(rng)) : 0.0);
			}
			TFile out(mdata.c_str(), "RECREATE");
			d.Write();
		}
		const std::string lv = "Levels: {Discrete: [500, 1500], Continuum: {From: 2400, Width: 400}}\n";
		const auto mo = run("lv_model", "Iterations: {Max: 20000, Tolerance: 1.0e-9}\nErrors: {Replicas: 50, Seed: 5}\n" + lv, mdata);
		double tsum = 0.0;
		for (double v : truth) {
			tsum += v;
		}
		const std::vector<double> expect{truth[2] / tsum, truth[7] / tsum, 2 * pairs[0] / tsum, 2 * pairs[1] / tsum, 2 * pairs[2] / tsum, 2 * pairs[3] / tsum};
		bool rec = mo.values.feeding.size() == 6;
		double worst = 0.0;
		for (size_t j = 0; rec and j < 6; ++j) {
			worst = std::max(worst, std::fabs(mo.values.feeding[j] - expect[j]) / mo.errorsof.feeding[j]);
		}
		std::cout << "Levels on a set made by the model : 2 levels and 4 pseudo-levels within " << worst << " sigma, chi2/ndf " << mo.fit.chi2.back() / mo.fit.ndf << std::endl;
		size_t dropped = 0;
		for (const auto& v : Bayesian::LoadResponses(Bayesian::ParseConfig(Matrix(f, dir + "/lv_m2.root", lv, mdata), "lv")).levelsused) {
			dropped += v.what == 1 ? 1 : 0;
		}
		Check(rec and worst < 3.0 and mo.fit.chi2.back() / mo.fit.ndf < 1.3 and dropped == 10, "Levels on a set made by the model : the levels' and pseudo-levels' feeding within 3 sigma, chi2/ndf below 1.3, the 10 states below From not listed dropped");
		{
			TFile in((dir + "/lv_model.root").c_str(), "READ");
			auto* ps = in.Get<TH1D>("pseudo_feeding");
			auto* lu = in.Get<TTree>("levels_used");
			bool hasres = false;
			const std::string restext = MacroText(in, "info/result", &hasres);
			const bool ok = ps != nullptr and lu != nullptr and hasres and Near(ps->Integral(), 1.0, 1e-9) and lu->GetEntries() == NY and Near(ps->GetBinContent(ps->FindBin(2500.0)), 0.5 * mo.values.feeding[2], 1e-12) and restext.find("Levels : 2 discrete levels") != std::string::npos;
			Check(ok, "Levels : pseudo_feeding (a pseudo-level's feeding half on each of its two levels, sum 1), levels_used, the result");
		}
		// the rules
		Check(Throws([&] { load("Levels: {Discrete: [500, 9999]}\n"); }, "no response function is at the level 9999"), "Levels : a listed level without a state refused, the nearest named");
		Check(Throws([&] { load("Levels: {Discrete: [450, 520]}\n"); }, "cannot be fitted apart"), "Levels : two listed levels in one state refused");
		{
			const auto s = load("Levels: {Discrete: [500, 1500, 2500], Continuum: {From: 2400, Width: 400}}\n");
			const auto& st = s.GetStates();
			bool alone = false;
			for (size_t j = 0; j < s.Responses(); ++j) {
				alone = alone or (st[j].members.empty() and st[j].tag == 2500.0);
			}
			Check(alone and s.Responses() == 3 + 4 and st[3].members.size() == 1 and st[3].members[0].first == 2700.0, "Levels : a listed level above From stays its own state, its window's other level a pseudo-level");
		}
		{
			const auto s = load("Levels: {Continuum: {From: 2400, Width: 800}, Density: {Temperature: 400}}\n");
			const auto& mem = s.GetStates()[0].members;
			Check(s.Responses() == 2 and mem.size() == 4 and Near(mem[1].second / mem[0].second, std::exp(200.0 / 400.0), 1e-12) and Near(mem[0].second + mem[1].second + mem[2].second + mem[3].second, 1.0, 1e-12), "Levels Density Temperature : the levels of a pseudo-level as e^(E / T), their shares summing to 1");
		}
		// the cascades : a level's cascades kept together, sharing its part equally
		{
			const CFiles cf = MakeCascades(base + "/levels");
			const auto c0 = Bayesian::ParseConfig(CascadeConfig(cf, base + "/levels/c0.root", ""), "c0");
			const auto s0 = Bayesian::LoadResponses(c0);
			const auto lv0 = Bayesian::FindLevels(s0);
			double many = -1.0;
			int n = 0;
			for (size_t k = 0; k < lv0.energies.size(); ++k) {
				if (lv0.cascades[k] > 1) {
					many = lv0.energies[k];
					n = lv0.cascades[k];
				}
			}
			const auto cd = Bayesian::ParseConfig(CascadeConfig(cf, base + "/levels/cd.root", fmt::format("Levels: {{Discrete: [{:g}], Continuum: {{From: 0, Width: 100000}}}}\n", many)), "cd");
			const auto sd = Bayesian::LoadResponses(cd);
			size_t kept = 0;
			bool shares = true;
			const double levels = static_cast<double>(lv0.energies.size() - 1);
			for (const auto& v : sd.levelsused) {
				kept += v.what == 0 ? 1 : 0;
				if (v.what == 2) {
					size_t k = 0;
					while (lv0.energies[k] != v.tag) {
						++k;
					}
					shares = shares and Near(v.share, 1.0 / (levels * lv0.cascades[k]), 1e-12);
				}
			}
			Check(many > 0.0 and kept == static_cast<size_t>(n) and shares and sd.Responses() == static_cast<size_t>(n) + 1, "Levels with cascades : a listed level's cascades kept, the others' shares 1 / (levels x their cascades)");
			const auto ur = Bayesian::RunUnfold(cd);
			Check(ur.fit.iterations > 0 and ur.values.feeding.size() == static_cast<size_t>(n) + 1, "Levels with cascades : the unfolding runs");
		}
		// Prior on pseudo-levels : summed over their levels
		{
			const std::string pf = dir + "/lv_prior.root";
			{
				TFile out(pf.c_str(), "RECREATE");
				TH1D h("flat", "", 40, 0, XMAX);
				for (int i = 1; i <= 40; ++i) {
					h.SetBinContent(i, 7.0);
				}
				h.Write();
			}
			const auto c = Bayesian::ParseConfig(Matrix(f, dir + "/lv_p.root", lv + "Prior: {File: " + pf + ", Hist: flat}\n"), "lv_p");
			const auto s = Bayesian::LoadResponses(c);
			const auto p = Bayesian::PriorWeights(c, s, Bayesian::FindLevels(s));
			const auto& st = s.GetStates();
			Check(Near(p.weights[0] * st[0].norm * st[0].simulated, 7.0, 1e-12) and Near(p.weights[2] * st[2].norm * st[2].simulated, 14.0, 1e-12) and p.floored == 0, "Prior with pseudo-levels : a pseudo-level's prior the sum over its levels");
		}
		// the GPU, the batch and the tree
		if (not Bayesian::GpuDevices().empty()) {
			const std::string g = "Iterations: {Max: 300, Tolerance: 0}\nCompute: {Device: gpu}\n" + lv;
			const auto g1 = run("lv_g1", g + "Errors: {Replicas: 8, Seed: 3, Batch: 1}\n", mdata);
			const auto g8 = run("lv_g8", g + "Errors: {Replicas: 8, Seed: 3, Batch: 8}\n", mdata);
			const auto c1 = run("lv_c1", "Iterations: {Max: 300, Tolerance: 0}\n" + lv + "Errors: {Replicas: 8, Seed: 3}\n", mdata);
			double we = 0.0, ww = 0.0;
			for (size_t j = 0; j < g1.errors.size(); ++j) {
				we = std::max(we, std::fabs(g1.errors[j] - g8.errors[j]) / g1.errors[j]);
				ww = std::max(ww, std::fabs(g1.fit.weights[j] - c1.fit.weights[j]) / c1.fit.weights[j]);
			}
			std::cout << "Levels on the GPU : weights within " << ww << " of the CPU, Batch 8 errors within " << we << " of one by one" << std::endl;
			Check(ww < 1e-4 and we < 1e-3, "Levels on the GPU : the CPU's weights, batched as one by one");
			CheckTree(dir + "/lv_g8.root", g8, "Levels batched on the GPU");
		}
		// a text file of levels
		{
			const std::string lf = dir + "/levels.txt";
			{
				std::ofstream out(lf);
				out << "# the known levels\n500, 1500   # two\n\n2500\n";
			}
			const auto c = Bayesian::ParseConfig(Matrix(f, dir + "/lv_t.root", "Levels: {Discrete: {File: " + lf + "}}\n"), "lv_t");
			Check(c.levels.discrete == std::vector<double>{500.0, 1500.0, 2500.0}, "Levels.Discrete File : the energies, with comments, commas and blank lines");
			{
				std::ofstream out(dir + "/levels_bad.txt");
				out << "500 1500keV\n";
			}
			Check(Throws([&] { Bayesian::ParseConfig(Matrix(f, dir + "/lv_t2.root", "Levels: {Discrete: {File: " + dir + "/levels_bad.txt}}\n"), "lv_t2"); }, "line 1 : 1500keV is not an energy"), "Levels.Discrete File : a word that is not a number refused, its line named");
			// a levels file named as the output's log
			std::filesystem::copy_file(lf, dir + "/lv_t3.log", std::filesystem::copy_options::overwrite_existing);
			Check(Throws([&] { Bayesian::RunUnfold(Bayesian::ParseConfig(Matrix(f, dir + "/lv_t3", "Levels: {Discrete: {File: " + dir + "/lv_t3.log}}\n"), "lv_t3")); }, "overwritten"), "Levels.Discrete File : an Output that would overwrite it refused");
		}
		// refused
		auto refused = [&](const std::string& levels, const std::string& part, const std::string& what) {
			Check(Throws([&] { load("Levels: " + levels + "\n"); }, part), "Levels : " + what + " refused");
		};
		refused("{Continuum: {Width: 400}}", "needs From", "a Continuum without From");
		refused("{Continuum: {From: 2400, Edges: []}}", "Edges must be 2 or more", "empty Edges");
		refused("{Continuum: {From: 2400, Width: 400}, Density: {Temperature: 0}}", "Temperature must be above 0", "Temperature 0");
		refused("{Continuum: {From: 2400, Width: 400}, Density: bsfg}", "is not known", "an unknown Density");
		refused("{Density: flat}", "needs Discrete", "Levels with neither Discrete nor Continuum");
		refused("{Discrete: [500, 500]}", "listed twice", "a level listed twice");
		refused("{Continuum: {From: 2400, Edges: [2400, 3000]}}", "leave out the response function", "Edges that leave out a state");
	}

	/// Prior : a flat prior as no prior, the truth's shape converging sooner to the same weights, the floor, a level off
	/// its axis, the cascades sharing a level, the replicas from it, the output, bad configs refused
	void TestPrior(const Files& f, const std::string& base) {
		const std::string dir = f.dir;
		// the priors : flat, the truth (16 of 20 levels 0), the truth on half the axis, a TH2
		const std::string pf = dir + "/priors.root";
		{
			TFile out(pf.c_str(), "RECREATE");
			TH1D flat("flat", "", 40, 0, XMAX), truth("truth", "", NY, 0, XMAX), half("half", "", NY / 2, 0, XMAX / 2);
			TH2D two("two", "", NY, 0, XMAX, 2, 0, 1);
			const auto t = Truth();
			for (int i = 1; i <= 40; ++i) {
				flat.SetBinContent(i, 7.0);
			}
			for (int j = 0; j < NY; ++j) {
				truth.SetBinContent(j + 1, t[j]);
				if (j < NY / 2) {
					half.SetBinContent(j + 1, t[j]);
				}
			}
			flat.Write();
			truth.Write();
			half.Write();
			two.Write();
		}
		auto prior = [&](const std::string& hist, const std::string& more = "") {
			return "Prior: {File: " + pf + ", Hist: " + hist + more + "}\n";
		};
		auto run = [&](const std::string& name, const std::string& extra) {
			return Bayesian::RunUnfold(Bayesian::ParseConfig(Matrix(f, dir + "/" + name + ".root", extra), name));
		};
		auto close = [](const std::vector<double>& a, const std::vector<double>& b, double rel) {
			if (a.size() != b.size()) {
				return false;
			}
			for (size_t j = 0; j < a.size(); ++j) {
				if (std::fabs(a[j] - b[j]) > rel * std::max(std::fabs(a[j]), std::fabs(b[j])) + 1e-300) {
					return false;
				}
			}
			return true;
		};
		const std::string it = "Iterations: {Max: 300, Tolerance: 0}\nErrors: {Replicas: 8, Seed: 3}\n";
		const auto none = run("pr_none", it);
		const auto flat = run("pr_flat", it + prior("flat"));
		Check(close(none.fit.weights, flat.fit.weights, 1e-12) and close(none.errors, flat.errors, 1e-10) and flat.priorfloored == 0, "Prior flat (no Normalize) : the fit and errors of no prior, within 1e-12 and 1e-10");
		// the truth's shape : sooner to the same weights
		const std::string tol = "Iterations: {Max: 20000, Tolerance: 1.0e-8}\nErrors: {Replicas: 8, Seed: 3}\n";
		const auto ft = run("pr_tflat", tol);
		const auto tt = run("pr_truth", tol + prior("truth"));
		double worst = 0.0;
		for (size_t j = 0; j < ft.fit.weights.size(); ++j) {
			worst = std::max(worst, std::fabs(tt.fit.weights[j] - ft.fit.weights[j]) / std::max(ft.errors[j], 1e-300));
		}
		double itf = 0.0, itt = 0.0;
		for (size_t k = 0; k < 8; ++k) {
			itf += ft.replicaiterations[k];
			itt += tt.replicaiterations[k];
		}
		std::cout << "Prior truth : " << tt.fit.iterations << " iterations against " << ft.fit.iterations << " flat, replicas " << itt / 8 << " against " << itf / 8 << ", weights within " << worst << " errors" << std::endl;
		Check(tt.priorfloored == 16 and tt.fit.iterations < ft.fit.iterations and itt < itf and worst < 1.0, "Prior truth (16 levels floored) : fewer iterations for the fit and its replicas, the same weights within their errors");
		{
			TFile in((dir + "/pr_truth.root").c_str(), "READ");
			auto* ps = in.Get<TH1D>("prior_start");
			bool hasres = false;
			const std::string restext = MacroText(in, "info/result", &hasres);
			const auto t = Truth();
			bool shape = ps != nullptr;
			double mean = 0.0;
			for (double v : t) {
				mean += v;
			}
			mean /= 4.0;
			for (int j = 0; shape and j < NY; ++j) {
				const double expect = (t[j] > 0.0 ? t[j] : 1.0e-3 * mean) / t[7];
				shape = Near(ps->GetBinContent(j + 1) / ps->GetBinContent(8), expect, 1e-12 * expect);
			}
			Check(shape and hasres and restext.find("started from Prior truth") != std::string::npos and restext.find("16 levels at its floor") != std::string::npos, "Prior : prior_start holds its shape with the floor (1e-3 of the mean), the result names it");
		}
		Check(Throws([&] { run("pr_f0", it + prior("truth", ", Floor: 0")); }, "Prior.Floor above 0"), "Prior Floor 0 with levels at 0 : refused");
		{
			const auto c = Bayesian::ParseConfig(Matrix(f, dir + "/pr_half.root", prior("half")), "pr_half");
			const auto set = Bayesian::LoadResponses(c);
			const auto p = Bayesian::PriorWeights(c, set, Bayesian::FindLevels(set));
			Check(p.outside == static_cast<size_t>(NY / 2) and p.floored == static_cast<size_t>(NY - 2), "Prior on half the axis : the levels off it floored and counted as off it");
		}
		// the cascades : a level's value shared equally, divided by norm x simulated
		{
			const CFiles cf = MakeCascades(base + "/prior");
			const std::string cp = base + "/prior/cprior.root";
			{
				TFile out(cp.c_str(), "RECREATE");
				TH1D h("feed", "", 5000, 0, 5000);
				for (int b = 1; b <= 5000; ++b) {
					h.SetBinContent(b, 1.0 + b);
				}
				h.Write();
			}
			const auto c = Bayesian::ParseConfig(CascadeConfig(cf, base + "/prior/c.root", "Prior: {File: " + cp + ", Hist: feed}\n"), "c");
			const auto set = Bayesian::LoadResponses(c);
			const auto lv = Bayesian::FindLevels(set);
			const auto p = Bayesian::PriorWeights(c, set, lv);
			const auto& st = set.GetStates();
			bool ok = true, shared = false;
			for (size_t j = 0; j < set.Responses(); ++j) {
				const size_t k = lv.of[j];
				const double expect = (1.0 + std::floor(lv.energies[k]) + 1.0) / lv.cascades[k];
				ok = ok and Near(p.weights[j] * st[j].norm * st[j].simulated, expect, 1e-12 * expect);
				shared = shared or lv.cascades[k] > 1;
			}
			Check(ok and shared, "Prior with cascades : each level's value shared equally by its cascades, over norm x simulated");
			const auto u = Bayesian::RunUnfold(c);
			Check(u.fit.iterations > 0, "Prior with cascades : the unfolding runs");
		}
		// the replicas from it with StartSpread, on the GPU batched as one by one
		const auto sp = run("pr_sp", it + "Errors: {Replicas: 8, Seed: 3, StartSpread: 2}\n" + prior("truth"));
		CheckTree(dir + "/pr_sp.root", sp, "Prior with StartSpread on the CPU");
		if (not Bayesian::GpuDevices().empty()) {
			const std::string gt = "Iterations: {Max: 300, Tolerance: 0}\nCompute: {Device: gpu}\n" + prior("truth");
			const auto g1 = run("pr_g1", gt + "Errors: {Replicas: 8, Seed: 3, Batch: 1, StartSpread: 2}\n");
			const auto g8 = run("pr_g8", gt + "Errors: {Replicas: 8, Seed: 3, Batch: 8, StartSpread: 2}\n");
			double we = 0.0;
			for (size_t j = 0; j < g1.errors.size(); ++j) {
				we = std::max(we, std::fabs(g1.errors[j] - g8.errors[j]) / std::max(g1.errors[j], 1e-300));
			}
			std::cout << "Prior with StartSpread on the GPU : Batch 8 against one by one, errors within " << we << std::endl;
			Check(we < 1e-3, "Prior with StartSpread on the GPU : Batch 8 as one by one");
			CheckTree(dir + "/pr_g8.root", g8, "Prior batched on the GPU");
		}
		// refused
		Check(Throws([&] { run("pr_b1", prior("flat").replace(prior("flat").find(pf), pf.size(), dir + "/none.root")); }, "cannot open"), "Prior : a missing file refused");
		Check(Throws([&] { run("pr_b2", prior("nothing")); }, "there is no nothing"), "Prior : a missing histogram refused");
		Check(Throws([&] { run("pr_b3", prior("two")); }, "not a TH1"), "Prior : a TH2 refused");
		Check(Throws([&] { Bayesian::RunUnfold(Bayesian::ParseConfig(Matrix(f, pf, prior("flat")), "pr_b4")); }, "overwritten"), "Prior : an Output that is the prior's file refused");
		Check(Throws([&] { Bayesian::ParseConfig(Matrix(f, dir + "/pr_b5.root", prior("flat", ", Floor: -1")), "pr_b5"); }, "Prior.Floor"), "Prior : a negative Floor refused");
	}

	/// Iterations.Chi2 deviance : the stable term against an integral, the GPU's float against the CPU's double, the
	/// deviance never rising, Pearson unchanged, the stops, the outputs, a bad value
	void TestDeviance(const Files& f) {
		const std::string dir = f.dir;
		// g(x) = (1 + x) ln(1 + x) - x is the integral of ln(1 + t) from 0 to x : Simpson's rule, 2000 intervals
		auto reference = [](double d, double fv) {
			if (d <= 0.0) {
				return 2.0 * fv;
			}
			const double x = (d - fv) / fv;
			const int n = 2000;
			const double h = x / n;
			double s = 0.0;
			for (int i = 0; i <= n; ++i) {
				s += (i == 0 or i == n ? 1.0 : (i % 2 == 1 ? 4.0 : 2.0)) * std::log1p(i * h);
			}
			return 2.0 * fv * s * h / 3.0;
		};
		double worst = 0.0;
		for (double d : {0.0, 1.0, 3.0, 100.0, 1.0e4, 1.0e6, 1.0e8}) {
			for (double delta : {-0.5, -0.06, -0.04, -1.0e-3, 1.0e-6, 1.0e-3, 0.04, 0.06, 1.0, 10.0}) {
				const double fv = d > 0.0 ? d * (1.0 + delta) : 1.0 + delta * delta;
				const double a = Bayesian::DevianceTerm(d, fv), b = reference(d, fv);
				worst = std::max(worst, std::fabs(a - b) / std::max(std::fabs(b), 1e-300));
			}
		}
		std::cout << "the deviance's stable term against the integral : within " << worst << " (relative)" << std::endl;
		Check(worst < 1e-9, "DevianceTerm : within 1e-9 of the integral of ln(1 + t) for d from 0 to 1e8, f near and far from d");
		const std::string it = "Iterations: {Max: 300, Tolerance: 0}\n";
		auto run = [&](const std::string& name, const std::string& extra) {
			return Bayesian::RunUnfold(Bayesian::ParseConfig(Matrix(f, dir + "/" + name + ".root", extra), name));
		};
		// Pearson : no key and pearson alike
		const auto p0 = run("dv_p0", it + "Errors: {Replicas: 8, Seed: 3}\n");
		const auto p1 = run("dv_p1", "Iterations: {Max: 300, Tolerance: 0, Chi2: Pearson}\nErrors: {Replicas: 8, Seed: 3}\n");
		Check(p0.fit.weights == p1.fit.weights and p0.fit.chi2 == p1.fit.chi2 and p0.errors == p1.errors and not p1.deviance, "Iterations.Chi2 pearson : the same fit, chi2 and errors bit for bit as without the key");
		// the deviance : never rising (Richardson-Lucy is EM for the Poisson likelihood)
		const auto dv = run("dv", "Iterations: {Max: 300, Tolerance: 0, Chi2: deviance}\nErrors: {Replicas: 8, Seed: 3}\n");
		bool down = dv.deviance and dv.fit.chi2.size() == 301;
		for (size_t k = 1; down and k < dv.fit.chi2.size(); ++k) {
			down = dv.fit.chi2[k] <= dv.fit.chi2[k - 1] * (1.0 + 1e-12);
		}
		double segs = 0.0;
		for (double v : dv.segmentchi2) {
			segs += v;
		}
		Check(down and dv.fit.weights == p0.fit.weights and Near(segs, dv.poissondeviance, 1e-9 * dv.poissondeviance) and Near(dv.fit.chi2.back(), dv.poissondeviance, 1e-9 * dv.poissondeviance) and Near(p0.pearsonchi2, p0.fit.chi2.back(), 1e-9 * p0.pearsonchi2) and Near(dv.pearsonchi2, p0.pearsonchi2, 1e-12 * p0.pearsonchi2), "Iterations.Chi2 deviance on the CPU : never rising, the same weights (no stop on it), the spectra's deviances sum to it, both statistics at the end");
		{
			TFile in((dir + "/dv.root").c_str(), "READ");
			bool hasres = false;
			const std::string restext = MacroText(in, "info/result", &hasres);
			Check(in.GetDirectory("deviance_bins") != nullptr and in.GetDirectory("chi2_bins") != nullptr and hasres and restext.find("the Poisson deviance") != std::string::npos, "Iterations.Chi2 deviance : deviance_bins and chi2_bins written, the result names the deviance");
		}
		// the stops on the deviance
		const auto tol = run("dv_tol", "Iterations: {Max: 20000, Tolerance: 1.0e-7, Chi2: deviance}\n");
		const auto& tc = tol.fit.chi2;
		Check(tol.fit.stop == "the tolerance" and std::fabs(tc[tc.size() - 1] - tc[tc.size() - 2]) <= 1e-7 * tc[tc.size() - 2], "Iterations.Chi2 deviance : the Tolerance stops on the deviance's change");
		const double target = 1.05 * tol.fit.chi2.back() / tol.fit.ndf;
		const auto tg = run("dv_tg", "Iterations: {Max: 20000, Tolerance: 0, Chi2Target: " + fmt::format("{:.9g}", target) + ", Chi2: deviance}\n");
		Check(tg.fit.stop == "the chi2 target" and tg.fit.chi2.back() / tg.fit.ndf <= target and tg.fit.chi2[tg.fit.chi2.size() - 2] / tg.fit.ndf > target, "Iterations.Chi2 deviance : the Chi2Target stops where deviance / ndf first reaches it");
		Check(Throws([&] { Bayesian::ParseConfig(Matrix(f, dir + "/dv_bad.root", "Iterations: {Chi2: likelihood}\n"), "dv_bad"); }, "pearson"), "Iterations.Chi2 likelihood : refused, the message names pearson and deviance");
		if (Bayesian::GpuDevices().empty()) {
			return;
		}
		// the GPU's float deviance against the CPU's double, on the data and on them times 1000 (bins of 1e7, d near f)
		{
			const auto set = Bayesian::LoadResponses(Bayesian::ParseConfig(Matrix(f, dir + "/dv_x.root", ""), "dv_x"));
			Bayesian::ComputeOptions cg;
			cg.device = "gpu";
			auto g = Bayesian::MakeBackend(set, cg);
			Bayesian::CpuBackend cpu(set);
			double worstg = 0.0;
			for (double scale : {1.0, 1000.0}) {
				std::vector<double> d = set.GetData(), w = dv.fit.weights;
				for (double& v : d) {
					v = std::round(v * scale);
				}
				for (double& v : w) {
					v *= scale;
				}
				for (auto* b : {static_cast<Bayesian::RLBackend*>(g.get()), static_cast<Bayesian::RLBackend*>(&cpu)}) {
					b->SetDeviance(true);
					b->SetData(d);
				}
				const double a = g->SetWeights(w), c = cpu.SetWeights(w);
				worstg = std::max(worstg, std::fabs(a - c) / c);
				std::cout << "the deviance on the GPU (float) against the CPU, data times " << scale << " : " << a << " and " << c << std::endl;
			}
			Check(worstg < 1e-5, "Iterations.Chi2 deviance on the GPU : within 1e-5 of the CPU's double, also with bins of 1e7 counts near the fit");
		}
		const std::string gpu = "Compute: {Device: gpu}\n";
		const auto g1 = run("dv_g1", "Iterations: {Max: 300, Tolerance: 0, Chi2: deviance}\nErrors: {Replicas: 8, Seed: 3, Batch: 1}\n" + gpu);
		const auto g8 = run("dv_g8", "Iterations: {Max: 300, Tolerance: 0, Chi2: deviance}\nErrors: {Replicas: 8, Seed: 3, Batch: 8}\n" + gpu);
		bool same = g1.replicachi2.size() == 8 and g8.replicachi2.size() == 8;
		double wr = 0.0;
		for (size_t k = 0; same and k < 8; ++k) {
			// each replica's chi2 is its deviance : compared with the CPU's double deviance of its own weights is not
			// possible without its data, so batched against one by one
			wr = std::max(wr, std::fabs(g1.replicachi2[k] - g8.replicachi2[k]) / g1.replicachi2[k]);
		}
		std::cout << "the replicas' deviance on the GPU : Batch 8 against one by one within " << wr << std::endl;
		Check(same and wr < 1e-5 and std::fabs(g1.replicachi2[0] - p0.replicachi2[0]) > 1e-3 * p0.replicachi2[0], "Iterations.Chi2 deviance : the replicas' deviance batched as one by one on the GPU, not their Pearson chi2");
		CheckTree(dir + "/dv_g8.root", g8, "the deviance batched on the GPU");
	}

	/// the counts a float cannot hold : bins above 2^24 warned about on the GPU, a TH1F's on any device, float_bins
	void TestFloatBins(const Files& f) {
		const std::string dir = f.dir;
		std::unique_ptr<TH1D> big;
		{
			TFile in(f.data.c_str(), "READ");
			big.reset(static_cast<TH1D*>(in.Get<TH1D>("data")->Clone("data")));
			big->SetDirectory(nullptr);
		}
		// 2^24 exactly (no warning), 2^24 + 1 (rounds by 1), 3e9 (a multiple of 256 : exact in float, no overflow), and
		// six more of 2e7 + an odd count (each rounds by 1) : 8 bins above
		big->SetBinContent(10, 16777216.0);
		big->SetBinContent(11, 16777217.0);
		big->SetBinContent(12, 3.0e9);
		for (int b = 13; b < 19; ++b) {
			big->SetBinContent(b, 2.0e7 + 2 * b + 1);
		}
		const std::string bigd = dir + "/bigdata.root", bigf = dir + "/bigdata_f.root", bigb = dir + "/bigbkg.root";
		{
			TFile out(bigd.c_str(), "RECREATE");
			big->Write();
		}
		{
			TFile out(bigf.c_str(), "RECREATE");
			TH1F hf("data", "", big->GetNbinsX(), big->GetXaxis()->GetXmin(), big->GetXaxis()->GetXmax());
			for (int b = 1; b <= big->GetNbinsX(); ++b) {
				hf.SetBinContent(b, big->GetBinContent(b));
			}
			hf.Write();
		}
		{
			TFile out(bigb.c_str(), "RECREATE");
			TH1D hb("bkg", "", big->GetNbinsX(), big->GetXaxis()->GetXmin(), big->GetXaxis()->GetXmax());
			hb.SetBinContent(40, 25000001.0);
			hb.Write();
		}
		const std::string it = "Iterations: {Max: 20, Tolerance: 0}\n";
		auto has = [](const Bayesian::UnfoldResult& u, const std::string& part) {
			for (const auto& w : u.floatwarnings) {
				if (w.find(part) != std::string::npos) {
					return true;
				}
			}
			return false;
		};
		auto named = [](const std::string& path) {
			TFile in(path.c_str(), "READ");
			return in.Get<TMacro>("info/float_bins") != nullptr;
		};
		// the CPU, a TH1D : nothing to say
		const auto cpu = Bayesian::RunUnfold(Bayesian::ParseConfig(Matrix(f, dir + "/fb_cpu.root", it, bigd), "fb_cpu"));
		Check(cpu.floatwarnings.empty() and not named(dir + "/fb_cpu.root"), "bins above 2^24 in a TH1D on the CPU : no warning, no float_bins");
		// a TH1F : rounded in its file, said on the CPU too
		const auto cpuf = Bayesian::RunUnfold(Bayesian::ParseConfig(Matrix(f, dir + "/fb_cpuf.root", it, bigf), "fb_cpuf"));
		Check(cpuf.floatwarnings.size() == 1 and has(cpuf, "stored as float in the file") and named(dir + "/fb_cpuf.root"), "bins above 2^24 in a TH1F : said on the CPU (rounded in the file), float_bins written");
		// FindFloatBins on a TH2 segment : the bins named by x and y
		{
			Bayesian::ResponseSet set;
			std::vector<double> e{0.0, 10.0, 20.0, 30.0};
			const auto s2 = Bayesian::MakeSegment2D("im", e, e, false);
			std::vector<double> d(9, 1.0);
			d[5] = 16777219.0;
			set.AddSegment(s2, d, {});
			const auto fb = Bayesian::FindFloatBins(set);
			Check(fb.size() == 1 and fb[0].bins == 1 and fb[0].named.size() == 1 and fb[0].named[0] == "(25, 15) 16777219" and fb[0].worstround == 1.0, "a TH2 bin above 2^24 : named by its x and y, rounded by 1 count");
		}
		if (Bayesian::GpuDevices().empty()) {
			std::cout << "no OpenCL GPU : the GPU float warnings are not tested" << std::endl;
			return;
		}
		const std::string gpu = "Compute: {Device: gpu}\n";
		const auto g = Bayesian::RunUnfold(Bayesian::ParseConfig(Matrix(f, dir + "/fb_gpu.root", it + gpu, bigd), "fb_gpu"));
		std::cout << "the GPU's float warning : " << (g.floatwarnings.empty() ? std::string("none") : g.floatwarnings[0]) << std::endl;
		Check(g.floatwarnings.size() == 1 and has(g, "8 bins above 2^24") and has(g, "the largest 3000000000") and has(g, "and 3 more") and has(g, "at most 1 count,") and named(dir + "/fb_gpu.root"), "bins above 2^24 on the GPU : 8 bins (not 2^24 itself), the largest 3e9, five named and 3 more, rounded by at most 1 count, float_bins written");
		// a background component above 2^24 : the component and the fixed background it makes are both named
		std::string cb = Matrix(f, dir + "/fb_bkg.root", it + gpu);
		cb.replace(cb.find(", Hist: data}"), 13, ", Hist: data, Background: {File: " + bigb + ", Hist: bkg}}");
		const auto gb = Bayesian::RunUnfold(Bayesian::ParseConfig(cb, "fb_bkg"));
		Check(gb.floatwarnings.size() == 2 and has(gb, "the background bkg of " + bigb) and has(gb, "the fixed background of") and has(gb, ": 1 bin above"), "a background component above 2^24 on the GPU : it and the fixed background are named");
	}

	/// the folds by the lists of the states per block against over every state (GENBAYES_FOLD=simple) : the same, to the
	/// bit
	void TestLists(const Files& f, const std::string& base) {
		if (Bayesian::GpuDevices().empty()) {
			std::cout << "no OpenCL GPU : the list tests are skipped" << std::endl;
			return;
		}
		auto same = [](const Bayesian::UnfoldResult& a, const Bayesian::UnfoldResult& b) {
			return not a.fit.weights.empty() and a.fit.weights == b.fit.weights and a.replicaweights == b.replicaweights and a.fit.chi2 == b.fit.chi2;
		};
		auto both = [&](const std::function<Bayesian::UnfoldResult()>& run) {
			setenv("GENBAYES_FOLD", "simple", 1);
			const auto simple = run();
			unsetenv("GENBAYES_FOLD");
			const auto lists = run();
			return same(lists, simple);
		};
		// a set of 600 bins (3 blocks of 256, the last 88) : a state only in the first block, one only in the last, so the
		// middle block's list is empty ; a third everywhere
		{
			Bayesian::ResponseSet set;
			std::vector<double> edges;
			for (int i = 0; i <= 600; ++i) {
				edges.push_back(i);
			}
			std::vector<double> data(600, 0.0), r0(600, 0.0), r1(600, 0.0), r2(600, 1.0 / 600);
			for (int i = 0; i < 100; ++i) {
				r0[i] = 0.01;
			}
			for (int i = 520; i < 600; ++i) {
				r1[i] = 1.0 / 80;
			}
			for (int i = 0; i < 600; ++i) {
				data[i] = std::round(500.0 * r0[i] + 300.0 * r1[i] + 900.0 * r2[i]) + 1.0;
			}
			set.AddSegment(Bayesian::MakeSegment1D("s", edges), data, {});
			for (int j = 0; j < 3; ++j) {
				Bayesian::State s;
				s.index = j + 1;
				set.AddState(s, j == 0 ? r0 : j == 1 ? r1 : r2);
			}
			Bayesian::RLOptions ro;
			ro.maxiterations = 200;
			ro.tolerance = 0.0;
			ro.historyevery = -1;
			bool ok = true;
			for (const char* storage : {"dense", "sparse"}) {
				Bayesian::ComputeOptions o;
				o.device = "gpu";
				o.storage = storage;
				setenv("GENBAYES_FOLD", "simple", 1);
				auto gs = Bayesian::MakeBackend(set, o);
				unsetenv("GENBAYES_FOLD");
				auto gl = Bayesian::MakeBackend(set, o);
				const auto a = Bayesian::RichardsonLucy(*gs, set, set.GetData(), ro);
				const auto b = Bayesian::RichardsonLucy(*gl, set, set.GetData(), ro);
				ok = ok and a.weights == b.weights and a.chi2 == b.chi2;
			}
			Check(ok, "the lists, 600 bins (an empty block, a short last one), dense and sparse : the fit as over every state, to the bit");
		}
		const std::string common = "Range: [50, 4000]\nNormalize: true\nHistory: {Every: 1000}\nIterations: {Max: 300, Tolerance: 0}\n";
		for (const char* storage : {"dense", "sparse"}) {
			const std::string cp = std::string("Compute: {Device: gpu, Storage: ") + storage + "}\n";
			for (const int batch : {1, 12}) {
				const std::string e = "Errors: {Replicas: 12, Seed: 5, Batch: " + std::to_string(batch) + "}\n";
				const bool one = both([&] { return Bayesian::RunUnfold(Bayesian::ParseConfig(Matrix(f, f.dir + "/li.root", common + cp + e), "li")); });
				const CFiles cf = MakeCascades(base + "/lists");
				const bool three = both([&] { return Bayesian::RunUnfold(Bayesian::ParseConfig(CascadeConfig(cf, base + "/lists/lc.root", "Iterations: {Max: 300, Tolerance: 0}\n" + cp + Simulated + e), "lc")); });
				const BFiles bf = MakeBackgrounds(f.dir, f);
				const std::string bgs = "  - {File: " + bf.roomlow + ", Hist: room, Scale: free, Prior: {Mean: 85, Sigma: 3}}\n  - {File: " + bf.daughter + ", Hist: daughter, Scale: free}\n";
				const bool scales = both([&] {
					std::string s = BgConfig(f, bf, f.dir + "/lb.root", bgs, e);
					s.replace(s.find("Compute: {Device: cpu}"), 22, cp.substr(0, cp.size() - 1));
					const std::string longit = "Iterations: {Max: 40000, Tolerance: 1.0e-11}";
					s.replace(s.find(longit), longit.size(), "Iterations: {Max: 600, Tolerance: 0}");
					return Bayesian::RunUnfold(Bayesian::ParseConfig(s, "lb"));
				});
				std::cout << "the lists against every state, " << storage << ", Batch " << batch << " : one spectrum " << (one ? "the same" : "DIFFERENT") << ", three spectra " << (three ? "the same" : "DIFFERENT") << ", free scales " << (scales ? "the same" : "DIFFERENT") << std::endl;
				Check(one and three and scales, std::string("the lists (") + storage + ", Batch " + std::to_string(batch) + ") : the fit and every replica as over every state, to the bit");
			}
		}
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
	TestCascades(dir);
	TestBackgroundScales(f);
	TestBatch(f, dir);
	TestSparse(f, dir);
	TestLists(f, dir);
	TestFloatBins(f);
	TestStart(f);
	TestStartSpread(f);
	TestSums(f);
	TestReplicaTree(f);
	TestDeviance(f);
	TestPrior(f, dir);
	TestLevels(f, dir);
	TestStatesX(f);
	TestNotFinite(f);
	TestOriginals(f);
	TestOverrideData(f);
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
