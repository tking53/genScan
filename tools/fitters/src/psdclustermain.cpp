// GenPSDCluster : spectral clustering of the DLS pulse shape variables, without labels (no time of flight needed).
//
//   cluster : GenPSDCluster -i scan.root -o run2cluster --det 0 --light-min 30
//             writes run2cluster.root (label map, sample, plots), run2cluster.pdf and run2cluster.yaml
//   tag     : GenPSDCluster -i scan.root --tag run2cluster.root -o run2tags.root
//             writes the tree cluster, one entry per DeutLS entry, label : one per arr element
//             (-1 other detector or outside the cuts, 0 noise, 1 .. k the clusters; outside the map : the nearest edge bin)
//             DeutLS->AddFriend("cluster", "run2tags.root"); DeutLS->Draw("arr.psd:arr.llr", "cluster.label == 3")
//
// Variables : psd, llr, ratio (energy / tmax) and light (log10 of the energy in keVee).
// Written by Claude.
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <limits>
#include <map>
#include <memory>
#include <numeric>
#include <random>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include <spdlog/spdlog.h>
#include <spdlog/fmt/ostr.h>

#include <boost/program_options.hpp>

#include "TCanvas.h"
#include "TFile.h"
#include "TGraph.h"
#include "TKDTree.h"
#include "TLegend.h"
#include "TNamed.h"
#include "TParameter.h"
#include "TH1.h"
#include "THn.h"
#include "TStyle.h"
#include "TTree.h"
#include "TTreeReader.h"
#include "TTreeReaderValue.h"

#include "DeuteratedLiquidScintStruct.hpp"
#include "SpectralCluster.hpp"

namespace {
	const std::vector<std::string> known_variables = {"psd", "llr", "ratio", "light"};

	std::vector<std::string> SplitVariables(const std::string& list) {
		std::vector<std::string> names;
		std::stringstream stream(list);
		std::string name;
		while (std::getline(stream, name, ',')) {
			if (std::find(known_variables.begin(), known_variables.end(), name) == known_variables.end()) {
				throw std::invalid_argument("unknown variable " + name + ", use psd, llr, ratio and light");
			}
			if (std::find(names.begin(), names.end(), name) != names.end()) {
				throw std::invalid_argument("variable " + name + " given twice");
			}
			names.push_back(name);
		}
		if (names.size() < 2) {
			throw std::invalid_argument("clustering needs at least two variables");
		}
		return names;
	}

	/// the hit is used : the detector, enough light, an llr and a maximum
	bool Usable(const ProcessorStruct::DLS& hit, int det, double light_min) {
		return hit.det == det and hit.energy >= light_min and hit.llr > -999.0 and hit.tmax > 0.0;
	}

	double Variable(const std::string& name, const ProcessorStruct::DLS& hit) {
		if (name == "psd") {
			return hit.psd;
		} else if (name == "llr") {
			return hit.llr;
		} else if (name == "ratio") {
			return hit.energy / hit.tmax;
		}
		return std::log10(hit.energy);
	}

	/// label of the map bin of a point; outside the map the nearest edge bin, so the tails of a variable (bright hits
	/// above the range of light) keep the label of the cluster they run out of instead of becoming noise
	int LabelAt(THnI& map, const std::vector<double>& point) {
		std::vector<int> index(point.size());
		for (size_t dd = 0; dd < point.size(); ++dd) {
			const auto axis = map.GetAxis(static_cast<int>(dd));
			index[dd] = std::max(1, std::min(axis->GetNbins(), axis->FindFixBin(point[dd])));
		}
		return static_cast<int>(map.GetBinContent(index.data()));
	}

	double Quantile(std::vector<double> values, double fraction) {
		const size_t position = static_cast<size_t>(fraction * (values.size() - 1));
		std::nth_element(values.begin(), values.begin() + position, values.end());
		return values[position];
	}

	double Seconds(const std::chrono::steady_clock::time_point& start) {
		return std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
	}

	const std::array<int, 8> colors = {kRed + 1, kBlue + 1, kGreen + 2, kMagenta + 1, kOrange + 7, kCyan + 2, kViolet + 1, kYellow + 3};

	int Cluster(const std::string& inputfile, const std::string& treename, const std::string& prefix, const std::vector<std::string>& names, int det, double light_min, int samples,
			int neighbours, int clusters, double noise, int bins, unsigned int seed, double flatten) {
		const auto start = std::chrono::steady_clock::now();
		const int dims = static_cast<int>(names.size());
		std::unique_ptr<TFile> input(TFile::Open(inputfile.c_str(), "READ"));
		if (not input or input->IsZombie()) {
			spdlog::error("can't open {}", inputfile);
			return EXIT_FAILURE;
		}
		auto tree = input->Get<TTree>(treename.c_str());
		if (not tree) {
			spdlog::error("no tree {} in {}", treename, inputfile);
			return EXIT_FAILURE;
		}

		// reservoir sample of up to 10 x samples usable hits
		const size_t pool_size = 10 * static_cast<size_t>(samples);
		std::vector<std::vector<double>> pool;
		pool.reserve(pool_size);
		std::mt19937_64 generator(seed);
		TTreeReader reader(tree);
		TTreeReaderValue<std::vector<ProcessorStruct::DLS>> arr(reader, "arr");
		size_t usable = 0;
		while (reader.Next()) {
			for (const auto& hit : *arr) {
				if (not Usable(hit, det, light_min)) {
					continue;
				}
				++usable;
				std::vector<double> point(dims);
				for (int dd = 0; dd < dims; ++dd) {
					point[dd] = Variable(names[dd], hit);
				}
				if (pool.size() < pool_size) {
					pool.push_back(point);
				} else {
					std::uniform_int_distribution<size_t> slot(0, usable - 1);
					const size_t chosen = slot(generator);
					if (chosen < pool_size) {
						pool[chosen] = point;
					}
				}
			}
		}
		spdlog::info("{} usable hits of detector {} with light >= {} keVee, {} kept for sampling ({:.1f} s)", usable, det, light_min, pool.size(), Seconds(start));
		if (pool.size() < static_cast<size_t>(neighbours) + 2) {
			spdlog::error("not enough hits to cluster");
			return EXIT_FAILURE;
		}

		// range, median and interquartile range of every variable
		std::vector<double> low(dims), high(dims), median(dims), spread(dims);
		for (int dd = 0; dd < dims; ++dd) {
			std::vector<double> values(pool.size());
			for (size_t ii = 0; ii < pool.size(); ++ii) {
				values[ii] = pool[ii][dd];
			}
			const double q_low = Quantile(values, 0.005);
			const double q_high = Quantile(values, 0.995);
			low[dd] = q_low - 0.05 * (q_high - q_low);
			high[dd] = q_high + 0.05 * (q_high - q_low);
			median[dd] = Quantile(values, 0.5);
			spread[dd] = Quantile(values, 0.75) - Quantile(values, 0.25);
			if (spread[dd] <= 0.0) {
				spread[dd] = 1.0;
			}
		}

		// thin to the sample size with acceptance ~ density^-flatten on a coarse grid (0 : uniform; above 0 small clusters
		// keep more points, but so do the sparse bridges between clusters)
		const int grid = 20;
		auto cell = [&](const std::vector<double>& point) {
			long index = 0;
			for (int dd = 0; dd < dims; ++dd) {
				int bin = static_cast<int>((point[dd] - low[dd]) / (high[dd] - low[dd]) * grid);
				bin = std::max(0, std::min(grid - 1, bin));
				index = index * grid + bin;
			}
			return index;
		};
		std::map<long, int> density;
		for (const auto& point : pool) {
			++density[cell(point)];
		}
		std::vector<double> weight(pool.size());
		for (size_t ii = 0; ii < pool.size(); ++ii) {
			weight[ii] = std::pow(static_cast<double>(density[cell(pool[ii])]), -flatten);
		}
		double scale_low = 0.0;
		double scale_high = 1.0e9;
		auto expected = [&](double scale) {
			double sum = 0.0;
			for (const auto& value : weight) {
				sum += std::min(1.0, scale * value);
			}
			return sum;
		};
		for (int iteration = 0; iteration < 100; ++iteration) {
			const double middle = 0.5 * (scale_low + scale_high);
			(expected(middle) < samples ? scale_low : scale_high) = middle;
		}
		std::uniform_real_distribution<double> uniform(0.0, 1.0);
		std::vector<std::vector<double>> sample;
		for (size_t ii = 0; ii < pool.size(); ++ii) {
			if (uniform(generator) < std::min(1.0, scale_high * weight[ii])) {
				sample.push_back(pool[ii]);
			}
		}
		const int npoints = static_cast<int>(sample.size());
		Eigen::MatrixXd scaled(npoints, dims);
		for (int ii = 0; ii < npoints; ++ii) {
			for (int dd = 0; dd < dims; ++dd) {
				scaled(ii, dd) = (sample[ii][dd] - median[dd]) / spread[dd];
			}
		}
		spdlog::info("{} points to cluster ({:.1f} s)", npoints, Seconds(start));

		const SpectralCluster clustering(neighbours, noise, 10, seed);
		const auto result = clustering.Run(scaled, clusters);
		spdlog::info("{} clusters, noise distance {:.3g} ({:.1f} s)", result.clusters, result.noise_distance, Seconds(start));
		std::string eigen_text;
		for (const auto& value : result.eigenvalues) {
			eigen_text += fmt::format(" {:.5f}", value);
		}
		spdlog::info("eigenvalues :{}", eigen_text);

		// labels ordered by the mean of llr (or of the first variable), highest first : 1 is the most neutron like
		const auto order_variable = std::find(names.begin(), names.end(), "llr") != names.end() ? std::find(names.begin(), names.end(), "llr") - names.begin() : 0;
		std::vector<double> sums(result.clusters + 1, 0.0);
		std::vector<int> counts(result.clusters + 1, 0);
		for (int ii = 0; ii < npoints; ++ii) {
			sums[result.labels[ii]] += sample[ii][order_variable];
			++counts[result.labels[ii]];
		}
		std::vector<int> order(result.clusters);
		std::iota(order.begin(), order.end(), 1);
		std::sort(order.begin(), order.end(), [&](int first, int second) {
			return sums[first] / std::max(1, counts[first]) > sums[second] / std::max(1, counts[second]);
		});
		std::vector<int> relabel(result.clusters + 1, 0);
		for (int ii = 0; ii < result.clusters; ++ii) {
			relabel[order[ii]] = ii + 1;
		}
		std::vector<int> labels(npoints);
		for (int ii = 0; ii < npoints; ++ii) {
			labels[ii] = relabel[result.labels[ii]];
		}

		// label map : majority of the 10 nearest clustered points of every bin center, 0 when the nearest is farther
		// than the noise distance
		if (bins <= 0) {
			bins = dims <= 3 ? 100 : 40;
		}
		std::vector<int> nbins(dims, bins);
		auto map = std::make_unique<THnI>("labels", "cluster of each bin (0 noise)", dims, nbins.data(), low.data(), high.data());
		for (int dd = 0; dd < dims; ++dd) {
			map->GetAxis(dd)->SetName(names[dd].c_str());
			map->GetAxis(dd)->SetTitle(names[dd].c_str());
		}
		std::vector<int> clustered;
		for (int ii = 0; ii < npoints; ++ii) {
			if (labels[ii] > 0) {
				clustered.push_back(ii);
			}
		}
		const int nclustered = static_cast<int>(clustered.size());
		std::vector<std::vector<double>> columns(dims, std::vector<double>(nclustered));
		for (int ii = 0; ii < nclustered; ++ii) {
			for (int dd = 0; dd < dims; ++dd) {
				columns[dd][ii] = scaled(clustered[ii], dd);
			}
		}
		TKDTreeID kdtree(nclustered, dims, 1);
		for (int dd = 0; dd < dims; ++dd) {
			kdtree.SetData(dd, columns[dd].data());
		}
		kdtree.Build();
		const int vote = std::min(10, nclustered);
		std::vector<int> found(vote);
		std::vector<double> found_distance(vote);
		std::vector<int> coordinate(dims, 1);
		std::vector<double> center(dims);
		bool done = false;
		while (not done) {
			for (int dd = 0; dd < dims; ++dd) {
				center[dd] = (map->GetAxis(dd)->GetBinCenter(coordinate[dd]) - median[dd]) / spread[dd];
			}
			kdtree.FindNearestNeighbors(center.data(), vote, found.data(), found_distance.data());
			int label = 0;
			if (found_distance[0] <= result.noise_distance) {
				std::vector<int> votes(result.clusters + 1, 0);
				for (int kk = 0; kk < vote; ++kk) {
					++votes[labels[clustered[found[kk]]]];
				}
				label = static_cast<int>(std::max_element(votes.begin(), votes.end()) - votes.begin());
			}
			map->SetBinContent(coordinate.data(), label);
			int dd = dims - 1;
			while (dd >= 0) {
				if (++coordinate[dd] <= bins) {
					break;
				}
				coordinate[dd] = 1;
				--dd;
			}
			done = dd < 0;
		}
		spdlog::info("label map {} bins per variable ({:.1f} s)", bins, Seconds(start));

		// share of every cluster among the hits kept for sampling, through the map
		std::vector<double> share(result.clusters + 1, 0.0);
		for (const auto& point : pool) {
			share[LabelAt(*map, point)] += 1.0 / pool.size();
		}

		// root file
		TFile output((prefix + ".root").c_str(), "RECREATE");
		map->Write();
		std::string variable_list;
		for (int dd = 0; dd < dims; ++dd) {
			variable_list += (dd > 0 ? "," : "") + names[dd];
		}
		TNamed("variables", variable_list.c_str()).Write();
		TNamed("tree", treename.c_str()).Write();
		TParameter<int>("det", det).Write();
		TParameter<double>("light_min", light_min).Write();
		TParameter<int>("clusters", result.clusters).Write();
		TTree sample_tree("sample", "clustered points");
		std::vector<double> row(dims);
		int row_label = 0;
		for (int dd = 0; dd < dims; ++dd) {
			sample_tree.Branch(names[dd].c_str(), &row[dd]);
		}
		sample_tree.Branch("label", &row_label);
		for (int ii = 0; ii < npoints; ++ii) {
			row = sample[ii];
			row_label = labels[ii];
			sample_tree.Fill();
		}
		sample_tree.Write();
		TGraph eigen_graph;
		eigen_graph.SetName("eigenvalues");
		eigen_graph.SetTitle("largest eigenvalues of the normalised affinity; index; eigenvalue");
		for (size_t ii = 0; ii < result.eigenvalues.size(); ++ii) {
			eigen_graph.SetPoint(static_cast<int>(ii), static_cast<double>(ii + 1), result.eigenvalues[ii]);
		}
		eigen_graph.SetMarkerStyle(20);
		eigen_graph.Write();

		// pdf : eigenvalues, then every pair of variables with the points coloured by cluster
		gStyle->SetOptStat(0);
		const std::string pdf = prefix + ".pdf";
		TCanvas canvas("canvas", "canvas", 1200, 900);
		canvas.Print((pdf + "[").c_str());
		eigen_graph.Draw("APL");
		canvas.Print(pdf.c_str());
		for (int first = 0; first < dims; ++first) {
			for (int second = first + 1; second < dims; ++second) {
				canvas.Clear();
				std::vector<std::unique_ptr<TGraph>> graphs;
				TLegend legend(0.80, 0.70, 0.98, 0.98);
				for (int label = 0; label <= result.clusters; ++label) {
					auto graph = std::make_unique<TGraph>();
					for (int ii = 0; ii < npoints; ++ii) {
						if (labels[ii] == label) {
							graph->SetPoint(graph->GetN(), sample[ii][first], sample[ii][second]);
						}
					}
					graph->SetMarkerStyle(7);
					graph->SetMarkerColor(label == 0 ? kGray : colors[(label - 1) % colors.size()]);
					graph->SetName(("cluster_" + std::to_string(label) + "_" + names[first] + "_" + names[second]).c_str());
					graph->SetTitle((names[second] + " vs " + names[first] + "; " + names[first] + "; " + names[second]).c_str());
					graphs.push_back(std::move(graph));
				}
				bool drawn = false;
				for (int label = 1; label <= result.clusters + 1; ++label) {
					auto& graph = graphs[label % (result.clusters + 1)]; // clusters first, noise last
					if (graph->GetN() == 0) {
						continue;
					}
					graph->Draw(drawn ? "P same" : "AP");
					if (not drawn) {
						graph->GetXaxis()->SetLimits(low[first], high[first]);
						graph->GetHistogram()->SetMinimum(low[second]);
						graph->GetHistogram()->SetMaximum(high[second]);
					}
					drawn = true;
					const int number = label % (result.clusters + 1);
					legend.AddEntry(graph.get(), number == 0 ? "noise" : fmt::format("cluster {} ({:.1f} %)", number, 100.0 * share[number]).c_str(), "p");
				}
				legend.Draw();
				canvas.Print(pdf.c_str());
				output.cd();
				canvas.Write(("pair_" + names[first] + "_" + names[second]).c_str());
			}
		}
		canvas.Print((pdf + "]").c_str());
		output.Close();

		// yaml summary
		std::ofstream yaml(prefix + ".yaml");
		yaml << "input: " << inputfile << "\n";
		yaml << "detector: " << det << "\n";
		yaml << "light_min: " << light_min << "\n";
		yaml << "variables: [" << variable_list << "]\n";
		yaml << "points: " << npoints << "\n";
		yaml << "noise_distance: " << result.noise_distance << " # scaled units\n";
		yaml << "eigenvalues: [";
		for (size_t ii = 0; ii < result.eigenvalues.size(); ++ii) {
			yaml << (ii > 0 ? ", " : "") << result.eigenvalues[ii];
		}
		yaml << "]\n";
		yaml << "clusters: # share : of the usable hits through the label map; mean and rms of the clustered points\n";
		for (int label = 0; label <= result.clusters; ++label) {
			yaml << "  - label: " << label << (label == 0 ? " # noise" : "") << "\n";
			yaml << "    share: " << share[label] << "\n";
			for (int dd = 0; dd < dims; ++dd) {
				double sum = 0.0;
				double square = 0.0;
				int count = 0;
				for (int ii = 0; ii < npoints; ++ii) {
					if (labels[ii] == label) {
						sum += sample[ii][dd];
						square += sample[ii][dd] * sample[ii][dd];
						++count;
					}
				}
				const double mean = count > 0 ? sum / count : 0.0;
				const double rms = count > 0 ? std::sqrt(std::max(0.0, square / count - mean * mean)) : 0.0;
				yaml << "    " << names[dd] << ": {mean: " << mean << ", rms: " << rms << "}\n";
			}
		}
		for (int label = 0; label <= result.clusters; ++label) {
			spdlog::info("{} {:5.1f} % of the hits", label == 0 ? "noise    " : fmt::format("cluster {}", label), 100.0 * share[label]);
		}
		spdlog::info("wrote {}.root, {} and {}.yaml ({:.1f} s)", prefix, pdf, prefix, Seconds(start));
		return EXIT_SUCCESS;
	}

	int Tag(const std::string& inputfile, const std::string& mapfile, const std::string& outputfile) {
		const auto start = std::chrono::steady_clock::now();
		std::unique_ptr<TFile> maps(TFile::Open(mapfile.c_str(), "READ"));
		if (not maps or maps->IsZombie()) {
			spdlog::error("can't open {}", mapfile);
			return EXIT_FAILURE;
		}
		auto map = maps->Get<THnI>("labels");
		auto variables = maps->Get<TNamed>("variables");
		auto tree_name = maps->Get<TNamed>("tree");
		auto det = maps->Get<TParameter<int>>("det");
		auto light_min = maps->Get<TParameter<double>>("light_min");
		auto clusters = maps->Get<TParameter<int>>("clusters");
		if (not map or not variables or not tree_name or not det or not light_min or not clusters) {
			spdlog::error("{} isn't a GenPSDCluster map", mapfile);
			return EXIT_FAILURE;
		}
		const auto names = SplitVariables(variables->GetTitle());
		std::unique_ptr<TFile> input(TFile::Open(inputfile.c_str(), "READ"));
		if (not input or input->IsZombie()) {
			spdlog::error("can't open {}", inputfile);
			return EXIT_FAILURE;
		}
		auto tree = input->Get<TTree>(tree_name->GetTitle());
		if (not tree) {
			spdlog::error("no tree {} in {}", tree_name->GetTitle(), inputfile);
			return EXIT_FAILURE;
		}
		TFile output(outputfile.c_str(), "RECREATE");
		TTree tags("cluster", "GenPSDCluster label of every arr element, friend of the DeutLS tree");
		std::vector<int> label;
		tags.Branch("label", &label);
		std::vector<size_t> counts(clusters->GetVal() + 2, 0); // -1, 0, 1 .. k
		std::vector<double> point(names.size());
		TTreeReader reader(tree);
		TTreeReaderValue<std::vector<ProcessorStruct::DLS>> arr(reader, "arr");
		while (reader.Next()) {
			label.assign(arr->size(), -1);
			for (size_t ii = 0; ii < arr->size(); ++ii) {
				const auto& hit = (*arr)[ii];
				if (Usable(hit, det->GetVal(), light_min->GetVal())) {
					for (size_t dd = 0; dd < names.size(); ++dd) {
						point[dd] = Variable(names[dd], hit);
					}
					label[ii] = LabelAt(*map, point);
				}
				++counts[label[ii] + 1];
			}
			tags.Fill();
		}
		output.cd();
		tags.Write();
		output.Close();
		size_t tagged = 0;
		for (size_t ii = 1; ii < counts.size(); ++ii) {
			tagged += counts[ii];
		}
		spdlog::info("{} entries, {} hits not used (other detector or outside the cuts), {} tagged", tree->GetEntries(), counts[0], tagged);
		for (size_t ii = 1; ii < counts.size(); ++ii) {
			spdlog::info("{} {:5.1f} % of the tagged hits", ii == 1 ? "noise    " : fmt::format("cluster {}", ii - 1), tagged > 0 ? 100.0 * counts[ii] / tagged : 0.0);
		}
		spdlog::info("wrote {} ({:.1f} s)", outputfile, Seconds(start));
		return EXIT_SUCCESS;
	}
}

int main(int argc, char* argv[]) {
	std::string inputfile;
	std::string outputfile;
	std::string mapfile;
	std::string treename;
	std::string variables;
	bool log_light = false;
	int det = 0;
	double light_min = 0.0;
	int samples = 0;
	int neighbours = 0;
	int clusters = 0;
	double noise = 0.0;
	int bins = 0;
	unsigned int seed = 0;
	double flatten = 0.0;

	// clang-format off
	boost::program_options::options_description cmdline_options("Generic Options");
	cmdline_options.add_options()
		("help,h", "produce help message")
		("inputfile,i", boost::program_options::value<std::string>(&inputfile), "root file of a scan with the DeutLS tree")
		("output,o", boost::program_options::value<std::string>(&outputfile), "cluster : prefix of the output files; tag : output root file")
		("tag", boost::program_options::value<std::string>(&mapfile)->default_value(""), "tag every hit of the input with this GenPSDCluster map instead of clustering")
		("tree", boost::program_options::value<std::string>(&treename)->default_value("DeutLS"), "name of the tree")
		("det", boost::program_options::value<int>(&det)->default_value(0), "detector (arr.det)")
		("light-min", boost::program_options::value<double>(&light_min)->default_value(30.0), "lowest light (keVee)")
		("variables", boost::program_options::value<std::string>(&variables)->default_value("psd,llr,ratio"), "comma separated : psd, llr, ratio (energy / tmax), light (log10 of the energy)")
		("log-light", boost::program_options::bool_switch(&log_light), "add light (log10 of the energy) to the variables")
		("samples", boost::program_options::value<int>(&samples)->default_value(30000), "points clustered")
		("neighbours", boost::program_options::value<int>(&neighbours)->default_value(15), "neighbours of every point in the graph")
		("clusters", boost::program_options::value<int>(&clusters)->default_value(0), "number of clusters, 0 : from the largest eigengap")
		("noise", boost::program_options::value<double>(&noise)->default_value(0.05, "0.05"), "share of the points that are noise (sparsest)")
		("bins", boost::program_options::value<int>(&bins)->default_value(0), "bins per variable of the label map, 0 : 100 up to 3 variables, else 40")
		("seed", boost::program_options::value<unsigned int>(&seed)->default_value(1), "random seed (sampling and k-means)")
		("flatten", boost::program_options::value<double>(&flatten)->default_value(0.0, "0"), "sampling acceptance ~ density^-flatten, 0 : uniform, 0.5 : more points in sparse regions");
	// clang-format on

	try {
		boost::program_options::variables_map vm;
		boost::program_options::store(boost::program_options::parse_command_line(argc, argv, cmdline_options), vm);
		boost::program_options::notify(vm);
		if (vm.count("help") or argc <= 1) {
			spdlog::info("\n{}", cmdline_options);
			return EXIT_SUCCESS;
		}
		if (inputfile.empty() or outputfile.empty()) {
			throw std::invalid_argument("give the input (-i) and the output (-o)");
		}
		if (not mapfile.empty()) {
			return Tag(inputfile, mapfile, outputfile);
		}
		auto names = SplitVariables(variables);
		if (log_light and std::find(names.begin(), names.end(), "light") == names.end()) {
			names.push_back("light");
		}
		if (samples < 100 or neighbours < 2 or noise < 0.0 or noise >= 1.0 or clusters < 0) {
			throw std::invalid_argument("needs samples >= 100, neighbours >= 2, 0 <= noise < 1 and clusters >= 0");
		}
		if (flatten < 0.0 or flatten > 1.0) {
			throw std::invalid_argument("flatten must be between 0 and 1");
		}
		return Cluster(inputfile, treename, outputfile, names, det, light_min, samples, neighbours, clusters, noise, bins, seed, flatten);
	} catch (const std::exception& e) {
		spdlog::error(e.what());
		return EXIT_FAILURE;
	}
}
