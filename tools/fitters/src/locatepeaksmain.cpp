#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <memory>
#include <optional>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include <spdlog/common.h>
#include <spdlog/spdlog.h>
#include <spdlog/cfg/env.h>
#include <spdlog/fmt/ostr.h>
#include <spdlog/sinks/basic_file_sink.h>
#include <spdlog/sinks/stdout_color_sinks.h>

#include <boost/program_options.hpp>
#include <boost/regex.hpp>
#include <boost/algorithm/string.hpp>

#include "yaml-cpp/emitter.h"
#include <yaml-cpp/emittermanip.h>
#include <yaml-cpp/node/node.h>
#include <yaml-cpp/yaml.h>

#include "TFile.h"
#include "TH1.h"
#include "TH1D.h"
#include "TH2.h"
#include "TPolyMarker.h"

#include "PeakLocator.hpp"
#include "StringManipFunctions.hpp"

std::vector<std::pair<double, double>> ParseGates(const std::vector<std::string>& values) {
	std::vector<std::pair<double, double>> retvals;
	boost::regex number("^(?!-0(\\.0+)?(e|$))-?(0|[1-9]\\d*)(\\.\\d+)?(e-?(0|[1-9]\\d*))?");
	for (const auto& s : values) {
		std::vector<std::string> strs;
		boost::split(strs, s, boost::is_any_of(":"));
		if (strs.size() == 2) {
			boost::smatch lmatch;
			boost::smatch umatch;
			if (boost::regex_match(strs[0], lmatch, number) and boost::regex_match(strs[1], umatch, number)) {
				retvals.push_back({std::stod(strs[0]), std::stod(strs[1])});
			} else {
				throw std::runtime_error("Invalid bounded pair \"" + s + "\", not two numbers");
			}
		} else {
			throw std::runtime_error("Unable to parse \"" + s + "\", expected low:high");
		}
	}
	return retvals;
}

/// @brief a histogram we own plus the peak locator results for it
struct LocatedHistogram {
	std::unique_ptr<TH1> hist;
	std::unique_ptr<PeakFinding::PeakLocator> locator;

	LocatedHistogram(std::unique_ptr<TH1> h, const PeakFinding::Parameters& params)
		: hist(std::move(h)) {
		std::vector<double> xvals;
		std::vector<double> yvals;
		for (int ii = 1; ii < this->hist->GetNbinsX() + 1; ++ii) {
			xvals.push_back(this->hist->GetBinCenter(ii));
			yvals.push_back(this->hist->GetBinContent(ii));
		}
		this->locator = std::make_unique<PeakFinding::PeakLocator>(xvals, yvals, params);
	}

	void WriteDiagnostics(TFile* file) const {
		file->cd();
		const std::string base = this->hist->GetName();
		auto input = std::unique_ptr<TH1>(static_cast<TH1*>(this->hist->Clone((base + "_input").c_str())));
		input->SetDirectory(nullptr);
		input->Write();

		auto writevec = [this, &base](const std::string& suffix, const std::string& title, const std::vector<double>& vals) {
			if (vals.empty()) {
				return;
			}
			auto h = std::make_unique<TH1D>((base + suffix).c_str(), title.c_str(), this->hist->GetNbinsX(), this->hist->GetXaxis()->GetXmin(), this->hist->GetXaxis()->GetXmax());
			if (this->hist->GetXaxis()->GetXbins()->GetSize() > 0) {
				h->SetBins(this->hist->GetNbinsX(), this->hist->GetXaxis()->GetXbins()->GetArray());
			}
			h->SetDirectory(nullptr);
			for (size_t ii = 0; ii < vals.size(); ++ii) {
				h->SetBinContent(static_cast<int>(ii) + 1, vals[ii]);
			}
			h->Write();
		};
		writevec("_snipbg", "SNIP background", this->locator->background);
		writevec("_clipped", "background subtracted", this->locator->clipped);
		writevec("_cfar", "CFAR response", this->locator->response);
		writevec("_significance", "CFAR significance", this->locator->significance);

		const auto& pks = this->locator->peaks;
		if (not pks.empty()) {
			TPolyMarker marker(static_cast<int>(pks.size()));
			for (size_t ii = 0; ii < pks.size(); ++ii) {
				marker.SetPoint(static_cast<int>(ii), pks[ii].centroid, pks[ii].counts);
			}
			marker.SetMarkerStyle(23);
			marker.SetMarkerColor(2);
			marker.Write((base + "_peaks").c_str());
		}
	}
};

YAML::Emitter& operator<<(YAML::Emitter& out, const LocatedHistogram& lh) {
	const auto& loc = *(lh.locator);
	const auto& p = loc.params;
	out << YAML::BeginMap
	    << YAML::Key << "HisName" << YAML::Value << lh.hist->GetName()
	    << YAML::Key << "Length" << YAML::Value << p.length
	    << YAML::Key << "Sigma" << YAML::Value << p.sigma
	    << YAML::Key << "Guard" << YAML::Value << p.GetGuard()
	    << YAML::Key << "Significance" << YAML::Value << p.significance
	    << YAML::Key << "Threshold" << YAML::Value << p.threshold
	    << YAML::Key << "Status" << YAML::Value << PeakFinding::StatusToString(loc.status);
	out << YAML::Key << "Locations" << YAML::Value << YAML::BeginSeq;
	for (const auto& pk : loc.peaks) {
		out << YAML::BeginMap
		    << YAML::Key << "Energy" << YAML::Value << pk.centroid
		    << YAML::Key << "Counts" << YAML::Value << pk.counts
		    << YAML::Key << "Height" << YAML::Value << pk.height
		    << YAML::Key << "Significance" << YAML::Value << pk.significance
		    << YAML::Key << "FWHM" << YAML::Value << pk.fwhm
		    << YAML::Key << "Area" << YAML::Value << pk.area
		    << YAML::Key << "AreaErr" << YAML::Value << pk.areaerr
		    << YAML::EndMap;
	}
	out << YAML::EndSeq;
	out << YAML::EndMap;
	return out;
}

int main(int argc, char* argv[]) {
	std::string axis;
	std::string hisname;
	std::string inputfile;
	std::string outputfile;
	bool diagnostics = false;
	std::string centroid;
	std::string rangestr;
	std::vector<int> indices;
	int dimensionality;
	std::vector<std::pair<double, double>> gatevalues;
	std::vector<std::string> gates;
	PeakFinding::Parameters params;

	// clang-format off
	boost::program_options::options_description cmdline_options("Generic Options");
	cmdline_options.add_options()
		("axis,a", boost::program_options::value<std::string>(&axis)->default_value("x"), "axis to project onto (x,y,X,Y) if 2D")
		("centroid,c", boost::program_options::value<std::string>(&centroid)->default_value("weighted"), "centroid method (weighted : counts weighted mean of the peak, max : parabolic interpolation of the maximum)")
		("data,d", boost::program_options::value<std::string>(&hisname), "histogram to search")
		("diagnostics,D", boost::program_options::bool_switch(&diagnostics), "also write the input, SNIP background, clipped spectrum, CFAR response/significance and peak markers to <outputfile prefix>.root")
		("gate,g", boost::program_options::value<std::vector<std::string>>(&gates)->multitoken(), "low:high values to gate within in 2d histogram (values along the axis not projected onto)")
		("guard,G", boost::program_options::value<int>(&params.guard)->default_value(-1), "bins between the central and reference CFAR windows (negative -> sigma/2)")
		("help,h", "produce help message")
		("inputfile,i", boost::program_options::value<std::string>(&inputfile), "root file to pull data from")
		("significance,k", boost::program_options::value<double>(&params.significance)->default_value(5.0), "number of noise sigmas the CFAR response must exceed (0 -> any positive response)")
		("length,l", boost::program_options::value<int>(&params.length)->default_value(10), "number of SNIP clipping windows in bins (should be ~ the full width of the peaks)")
		("maxpeaks,m", boost::program_options::value<int>(&params.maxpeaks)->default_value(0), "keep only the N most significant peaks (0 -> all)")
		("mergegap,M", boost::program_options::value<int>(&params.mergegap)->default_value(-1), "merge runs separated by fewer bins than this (negative -> guard)")
		("numdimension,n", boost::program_options::value<int>(&dimensionality)->default_value(1), "dimensionality of histogram (1,2)")
		("outputfile,o", boost::program_options::value<std::string>(&outputfile)->default_value("Peaks.yaml"), "output prefix, the peak list goes to <prefix>.yaml and -D diagnostics to <prefix>.root (a .yaml/.yml suffix is accepted)")
		("projectionindex,p", boost::program_options::value<std::vector<int>>(&indices)->multitoken(), "bin index to project on if 2d histogram")
		("range,r", boost::program_options::value<std::string>(&rangestr)->default_value(""), "low:high only report peaks within this range (x units)")
		("sigma,s", boost::program_options::value<int>(&params.sigma)->default_value(10), "rough sigma of peak in bins, used as the CFAR window width")
		("snipdecreasing", boost::program_options::bool_switch(&params.snipdecreasing), "run the SNIP windows from large to small")
		("threshold,t", boost::program_options::value<double>(&params.threshold)->default_value(0.0), "fraction [0,1] of the tallest peak's height a peak must reach to be kept")
		("minwidth,w", boost::program_options::value<int>(&params.minwidth)->default_value(-1), "minimum width in bins of a peak above threshold (negative -> max(2,sigma/3))");

	boost::program_options::positional_options_description pos;
	// clang-format on

	try {
		boost::program_options::variables_map vm;
		store(boost::program_options::command_line_parser(argc, argv).options(cmdline_options).positional(pos).run(), vm);
		notify(vm);
		if (vm.count("help") or argc <= 2) {
			spdlog::info(cmdline_options);
			exit(EXIT_SUCCESS);
		}

		gatevalues = ParseGates(gates);

		if (dimensionality == 2 and indices.empty() and gatevalues.empty()) {
			spdlog::error("dimensionality is 2, but no projections or gates given");
			exit(EXIT_FAILURE);
		}

		axis = StringManip::tolower(axis);
		if (axis.compare("x") != 0 and axis.compare("y") != 0) {
			spdlog::error("unknown axis projection : {}", axis);
			exit(EXIT_FAILURE);
		}

		centroid = StringManip::tolower(centroid);
		if (centroid.compare("weighted") == 0) {
			params.centroid = PeakFinding::CentroidMethod::WEIGHTED;
		} else if (centroid.compare("max") == 0) {
			params.centroid = PeakFinding::CentroidMethod::MAX;
		} else {
			spdlog::error("unknown centroid method : {}, supported are weighted,max", centroid);
			exit(EXIT_FAILURE);
		}

		if (not rangestr.empty()) {
			params.range = ParseGates({rangestr}).front();
		}

		if (params.sigma < 1 or params.length < 1 or params.significance < 0.0 or params.threshold < 0.0 or params.threshold > 1.0) {
			spdlog::error("invalid parameters, need sigma >= 1, length >= 1, significance >= 0, threshold within [0,1]");
			exit(EXIT_FAILURE);
		}

		if (not vm.count("data")) {
			spdlog::error("Not provided histogram to search");
			exit(EXIT_FAILURE);
		}

		if (not vm.count("inputfile")) {
			spdlog::error("Not provided inputfile containing histogram to search");
			exit(EXIT_FAILURE);
		}

	} catch (std::exception& e) {
		spdlog::error(e.what());
		exit(EXIT_FAILURE);
	}

	std::vector<LocatedHistogram> results;
	try {
		std::unique_ptr<TFile> rfile(TFile::Open(inputfile.c_str(), "READ"));
		if (rfile == nullptr or rfile->IsZombie()) {
			throw std::runtime_error("unable to open " + inputfile);
		}
		auto mainhis = rfile->Get<TH1>(hisname.c_str());
		if (mainhis == nullptr) {
			throw std::runtime_error("histogram " + hisname + " does not exist or is not a TH1/TH2");
		}

		if (auto h2 = dynamic_cast<TH2*>(mainhis); h2 != nullptr) {
			if (indices.empty() and gatevalues.empty()) {
				throw std::runtime_error(hisname + " is 2D, need projection indices (-p) or gates (-g)");
			}
			for (const auto& idx : indices) {
				auto name = std::string(h2->GetName()) + "_proj_" + axis + std::to_string(idx);
				TH1* proj = (axis.compare("x") == 0) ? h2->ProjectionX(name.c_str(), idx, idx) : h2->ProjectionY(name.c_str(), idx, idx);
				proj->SetDirectory(nullptr);
				results.emplace_back(std::unique_ptr<TH1>(proj), params);
			}
			int idx = 0;
			for (const auto& g : gatevalues) {
				auto name = std::string(h2->GetName()) + "_gate_" + axis + std::to_string(idx);
				TH1* proj = nullptr;
				if (axis.compare("x") == 0) {
					// projecting onto x, so the gate is on the y values
					auto minbin = h2->GetYaxis()->FindBin(g.first);
					auto maxbin = h2->GetYaxis()->FindBin(g.second);
					proj = h2->ProjectionX(name.c_str(), minbin, maxbin);
				} else {
					auto minbin = h2->GetXaxis()->FindBin(g.first);
					auto maxbin = h2->GetXaxis()->FindBin(g.second);
					proj = h2->ProjectionY(name.c_str(), minbin, maxbin);
				}
				proj->SetDirectory(nullptr);
				results.emplace_back(std::unique_ptr<TH1>(proj), params);
				++idx;
			}
		} else if (mainhis->GetDimension() == 1) {
			mainhis->SetDirectory(nullptr);
			results.emplace_back(std::unique_ptr<TH1>(mainhis), params);
		} else {
			throw std::runtime_error("not passed a TH1 or TH2 histogram");
		}
	} catch (std::exception& e) {
		spdlog::error(e.what());
		exit(EXIT_FAILURE);
	}

	size_t numok = 0;
	for (const auto& r : results) {
		const auto& loc = *(r.locator);
		if (loc.status == PeakFinding::Status::OK) {
			++numok;
			spdlog::info("{} : found {} peaks", r.hist->GetName(), loc.peaks.size());
		} else if (loc.status == PeakFinding::Status::TOO_SHORT) {
			spdlog::warn("{} : {} bins is too few for sigma {} and guard {}, need at least {}", r.hist->GetName(), loc.y.size(), loc.params.sigma, loc.params.GetGuard(), loc.MinimumBins());
		} else {
			spdlog::warn("{} : {}", r.hist->GetName(), PeakFinding::StatusToString(loc.status));
		}
	}

	YAML::Emitter doc;
	doc << YAML::BeginMap;
	doc << YAML::Key << "InputFile" << YAML::Value << inputfile;
	doc << YAML::Key << "InputHistogram" << YAML::Value << hisname;
	doc << YAML::Key << "Peaks" << YAML::Value << YAML::BeginSeq;
	for (const auto& r : results) {
		doc << r;
	}
	doc << YAML::EndSeq;
	doc << YAML::EndMap;

	// -o may be given with or without a suffix, Peaks, Peaks.yaml and Peaks.yml all write Peaks.yaml(yml) and Peaks.root
	// anything else after a dot is kept as part of the prefix (gain.run10 -> gain.run10.yaml)
	std::filesystem::path prefix(outputfile);
	std::filesystem::path yamlfile(outputfile);
	if (prefix.extension() == ".yaml" or prefix.extension() == ".yml") {
		prefix.replace_extension();
	} else {
		yamlfile += ".yaml";
	}

	std::ofstream out(yamlfile);
	if (not out.is_open()) {
		spdlog::error("unable to open {} for writing", yamlfile.string());
		exit(EXIT_FAILURE);
	}
	out << doc.c_str() << std::endl;
	out.close();

	if (diagnostics) {
		// reuse the prefix of the yaml output, Peaks.yaml -> Peaks.root
		const std::string diagnosticsfile = std::filesystem::path(prefix).concat(".root").string();
		std::unique_ptr<TFile> dfile(TFile::Open(diagnosticsfile.c_str(), "RECREATE"));
		if (dfile == nullptr or dfile->IsZombie()) {
			spdlog::error("unable to open diagnostics file {}", diagnosticsfile);
			exit(EXIT_FAILURE);
		}
		for (const auto& r : results) {
			r.WriteDiagnostics(dfile.get());
		}
		dfile->Close();
	}

	// 0 : at least one histogram has peaks, 2 : nothing found anywhere (yaml still written)
	return numok > 0 ? EXIT_SUCCESS : 2;
}
