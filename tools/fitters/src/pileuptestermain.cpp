#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <functional>
#include <map>
#include <memory>
#include <random>
#include <stdexcept>
#include <string>
#include <tuple>
#include <vector>

#include <spdlog/spdlog.h>
#include <spdlog/fmt/ostr.h>

#include <boost/program_options.hpp>

#include "TClass.h"
#include "TFile.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TSystem.h"
#include "TTree.h"
#include "TTreeReader.h"
#include "TTreeReaderValue.h"

#include "PileupFinder.hpp"
#include "RootDevStruct.hpp"

// Learns the shape of the pulses of one channel for the Pileup node of the WaveformAnalyzer, and tests it.
// Reads the RootDev tree of a scan. Steps : noise of the filter and photon statistics, the shape of the filter after
// the main pulse (and its spread) from clean pulses, the hits with other pulses, and made-up pileup from two clean pulses.

namespace {
	using RootDevVec = std::vector<ProcessorStruct::RootDev>;

	/// baseline subtracted trace with a positive pulse
	struct Clean {
		std::vector<float> x;
		size_t top; ///< used sample with the highest filter value of the main pulse
		size_t start; ///< used sample where that pulse starts
		float height;
	};

	double Median(std::vector<double> v) {
		if (v.empty()) {
			return 0.0;
		}
		std::nth_element(v.begin(), v.begin() + v.size() / 2, v.end());
		return v[v.size() / 2];
	}

	/// standard deviation from the median absolute deviation, not changed much by a few outliers
	double RobustSigma(const std::vector<double>& v, double median) {
		std::vector<double> dev(v.size());
		std::transform(v.begin(), v.end(), dev.begin(), [median](double x) {
			return std::abs(x - median);
		});
		return 1.4826 * Median(dev);
	}

	double Quantile(std::vector<double> v, double q) {
		std::sort(v.begin(), v.end());
		return v.empty() ? 0.0 : v[static_cast<size_t>(q * (v.size() - 1))];
	}
} // namespace

int main(int argc, char* argv[]) {
	std::string inputfile, treename, outputfile, shapefile, testfile, polarityname;
	int crate = 0, module = 0, channel = 0, baseline = 0, step = 0, rise = 0, gap = 0, mainmin = -1, mainmax = -1;
	double k = 0.0, ns = 0.0;
	size_t maxevents = 0, trials = 0;
	unsigned seed = 0;

	// clang-format off
	boost::program_options::options_description cmdline_options("Generic Options");
	cmdline_options.add_options()
		("help,h", "produce help message")
		("inputfile,f", boost::program_options::value<std::string>(&inputfile), "root file of a scan with the RootDevProcessor (trees enabled, the detector type in its included_types)")
		("tree", boost::program_options::value<std::string>(&treename)->default_value("RootDev"), "name of the tree")
		("crate", boost::program_options::value<int>(&crate)->default_value(0), "crate of the channel")
		("module,m", boost::program_options::value<int>(&module), "module of the channel")
		("channel,c", boost::program_options::value<int>(&channel), "channel number in the module")
		("outputfile,o", boost::program_options::value<std::string>(&outputfile)->default_value("PileupTester.root"), "root file for the plots")
		("shape,w", boost::program_options::value<std::string>(&shapefile), "write the learned shape to this file, for the shape attribute of the Pileup node")
		("test-shape", boost::program_options::value<std::string>(&testfile), "use the shape and settings of this file unchanged, to see if they hold for another run")
		("baseline", boost::program_options::value<int>(&baseline)->default_value(0), "samples at the start of the trace whose mean is subtracted, as max of the Baseline node (0 -> up to just before the pulse)")
		("polarity", boost::program_options::value<std::string>(&polarityname)->default_value("auto"), "of the pulses, auto, positive or negative")
		("step", boost::program_options::value<int>(&step)->default_value(0), "use every step-th sample (0 -> 2 when all samples come in equal pairs, otherwise 1)")
		("rise", boost::program_options::value<int>(&rise)->default_value(2), "samples in each of the two means of the filter")
		("gap", boost::program_options::value<int>(&gap)->default_value(2), "samples between the two means")
		("k", boost::program_options::value<double>(&k)->default_value(5.0), "threshold in units of the noise")
		("min", boost::program_options::value<int>(&mainmin)->default_value(-1), "the main pulse starts from this sample on, the noise is measured before it (-1 -> just before the pulse, at least the baseline)")
		("max", boost::program_options::value<int>(&mainmax)->default_value(-1), "the main pulse starts before this sample (-1 -> automatic)")
		("ns", boost::program_options::value<double>(&ns)->default_value(0.0), "ns per sample, to compare the hits with other pulses with the count rate (0 -> no comparison)")
		("max-events", boost::program_options::value<size_t>(&maxevents)->default_value(20000), "clean pulses for the shape and the made-up pileup, evenly spread over the run")
		("trials", boost::program_options::value<size_t>(&trials)->default_value(300), "made-up pulses for each distance and size")
		("seed", boost::program_options::value<unsigned>(&seed)->default_value(1), "for the choice of the made-up pairs");
	// clang-format on

	boost::program_options::variables_map vm;
	int polarity = 0;
	try {
		store(boost::program_options::command_line_parser(argc, argv).options(cmdline_options).run(), vm);
		notify(vm);
		if (vm.count("help") or argc <= 2) {
			spdlog::info(cmdline_options);
			exit(EXIT_SUCCESS);
		}
		if (not vm.count("inputfile") or not vm.count("module") or not vm.count("channel")) {
			throw std::runtime_error("need --inputfile, --module and --channel");
		}
		if (vm.count("shape") and vm.count("test-shape")) {
			throw std::runtime_error("--shape makes a shape and --test-shape uses an existing one, give only one of them");
		}
		if (baseline < 0 or step < 0 or rise < 1 or gap < 0 or not(k > 0.0) or maxevents < 100 or ns < 0.0) {
			throw std::runtime_error("need baseline >= 0, step >= 0, rise >= 1, gap >= 0, k > 0, max-events >= 100 and ns >= 0");
		}
		if (polarityname == "positive") {
			polarity = 1;
		} else if (polarityname == "negative") {
			polarity = -1;
		} else if (polarityname != "auto") {
			throw std::runtime_error("--polarity must be auto, positive or negative");
		}
	} catch (std::exception& e) {
		spdlog::error(e.what());
		exit(EXIT_FAILURE);
	}

	try {
		if (TClass::GetClass("ProcessorStruct::RootDev") == nullptr or not TClass::GetClass("ProcessorStruct::RootDev")->HasDictionary()) {
			gSystem->Load("libRootDevStruct");
		}
		std::unique_ptr<TFile> rfile(TFile::Open(inputfile.c_str(), "READ"));
		if (rfile == nullptr or rfile->IsZombie()) {
			throw std::runtime_error("unable to open " + inputfile);
		}
		auto tree = rfile->Get<TTree>(treename.c_str());
		if (tree == nullptr) {
			throw std::runtime_error("no tree " + treename + " in " + inputfile + ", scan without '-t false' and with the RootDevProcessor in the xml");
		}
		// calls func for every hit of the channel that has a trace, until it returns false
		auto loop = [&](const std::function<bool(const ProcessorStruct::RootDev&)>& func) {
			TTreeReader reader(tree);
			TTreeReaderValue<RootDevVec> hits(reader, "data_vec");
			while (reader.Next()) {
				for (const auto& hit : *hits) {
					if (hit.crateNum == crate and hit.modNum == module and hit.chanNum == channel and not hit.trace.empty()) {
						if (not func(hit)) {
							return;
						}
					}
				}
			}
			if (reader.GetEntryStatus() != TTreeReader::kEntryBeyondEnd) {
				throw std::runtime_error("unable to read the branch data_vec of the tree " + treename);
			}
		};

		// first traces : polarity, pairs of samples, where the pulse is
		std::vector<std::vector<unsigned int>> sample;
		unsigned long long nhits = 0;
		double tfirst = 0.0, tlast = 0.0;
		loop([&](const ProcessorStruct::RootDev& hit) {
			if (not hit.pileup and not hit.saturation and sample.size() < 5000) {
				sample.push_back(hit.trace);
			}
			if (nhits == 0) {
				tfirst = hit.time;
			}
			tlast = hit.time;
			++nhits;
			return true;
		});
		if (sample.size() < 100) {
			throw std::runtime_error(fmt::format("only {} clean traces of channel {}:{}:{} in the tree", sample.size(), crate, module, channel));
		}
		const size_t length = sample.front().size();
		const size_t head = std::max<size_t>(4, length / 20);
		if (polarity == 0) {
			int votes = 0;
			for (const auto& t : sample) {
				double m = 0.0;
				for (size_t ii = 0; ii < head; ++ii) {
					m += t[ii];
				}
				m /= head;
				const auto [lowest, highest] = std::minmax_element(t.begin(), t.end());
				votes += (m - *lowest > *highest - m) ? -1 : 1;
			}
			polarity = votes < 0 ? -1 : 1;
		}
		const bool pairs = std::all_of(sample.begin(), sample.end(), [](const std::vector<unsigned int>& t) {
			for (size_t ii = 0; ii + 1 < t.size(); ii += 2) {
				if (t[ii] != t[ii + 1]) {
					return false;
				}
			}
			return true;
		});
		if (step == 0) {
			step = pairs ? 2 : 1;
		}
		// start of the pulse : first sample above 10% of the highest one
		std::vector<double> starts, peaks;
		for (const auto& t : sample) {
			if (t.size() != length) {
				continue;
			}
			double m = 0.0;
			for (size_t ii = 0; ii < head; ++ii) {
				m += t[ii];
			}
			m /= head;
			size_t ipeak = 0;
			double peak = 0.0;
			for (size_t ii = 0; ii < length; ++ii) {
				const double v = polarity * (t[ii] - m);
				if (v > peak) {
					peak = v;
					ipeak = ii;
				}
			}
			size_t ii = 0;
			while (ii < ipeak and polarity * (t[ii] - m) < 0.1 * peak) {
				++ii;
			}
			starts.push_back(static_cast<double>(ii));
			peaks.push_back(static_cast<double>(ipeak));
		}
		// below the typical start of the pulse, a few traces with an early pulse don't move it
		const double typical = Quantile(starts, 0.5);
		const double margin = std::min(0.5 * typical, std::max(4.0 * step, 3.0 * (typical - Quantile(starts, 0.25))));
		const int quiet = std::max(2 * step, static_cast<int>(std::floor((typical - margin) / step)) * step);
		if (baseline == 0) {
			baseline = quiet;
		}
		if (mainmin < 0) {
			mainmin = std::max(baseline, quiet);
		}
		if (mainmax < 0) {
			mainmax = static_cast<int>(std::min(static_cast<double>(length), Quantile(peaks, 0.99) + 4.0 * step));
		}
		if (mainmax <= mainmin or static_cast<size_t>(baseline) >= length) {
			throw std::runtime_error(fmt::format("the window of the main pulse [{}, {}) or the baseline {} does not fit, set --baseline, --min and --max", mainmin, mainmax, baseline));
		}
		spdlog::info("{} hits, {} samples per trace, polarity {}, step {}, pulse starts at {:.0f} (98% between {:.0f} and {:.0f}), baseline [0, {}), noise [0, {}), main pulse starts in [{}, {})",
			     nhits, length, polarity > 0 ? "positive" : "negative", step, Quantile(starts, 0.5), Quantile(starts, 0.01), Quantile(starts, 0.99), baseline, mainmin, mainmin, mainmax);

		// the same baseline as the Baseline node with min 0 and max baseline
		auto subtract = [&](const std::vector<unsigned int>& t, std::vector<float>& x, double& sigma) {
			double m = 0.0;
			for (int ii = 0; ii < baseline; ++ii) {
				m += t[ii];
			}
			m /= baseline;
			double v = 0.0;
			for (int ii = 0; ii < baseline; ++ii) {
				v += (t[ii] - m) * (t[ii] - m);
			}
			sigma = baseline > 1 ? std::sqrt(v / (baseline - 1)) : 0.0;
			x.resize(t.size());
			for (size_t ii = 0; ii < t.size(); ++ii) {
				x[ii] = static_cast<float>(polarity * (t[ii] - m));
			}
		};

		PileupShape settings;
		bool havefile = not testfile.empty();
		if (havefile) {
			settings = PileupShape::Read(testfile);
			if (static_cast<int>(settings.step) != step) {
				throw std::runtime_error(fmt::format("the shape was made with step {}, this file needs step {}", settings.step, step));
			}
		} else {
			settings.step = static_cast<size_t>(step);
			settings.rise = static_cast<size_t>(rise);
			settings.gap = static_cast<size_t>(gap);
			settings.lo = static_cast<size_t>(mainmin);
			settings.hi = static_cast<size_t>(mainmax);
			settings.k = k;
		}
		std::vector<float> x;
		double sigma = 0.0;
		const size_t used = length / settings.step;

		if (not havefile) {
			// noise of the filter before the main pulse, from the traces themselves. The filter is a difference of two means, the
			// baseline cancels, so all samples before the main pulse are used and not only the ones of the baseline.
			std::vector<double> filtervals;
			PileupShape plain = settings;
			plain.lo = 0;
			plain.hi = length;
			PileupFinder all(plain);
			const size_t first = settings.rise + settings.gap;
			const size_t endnoise = static_cast<size_t>(mainmin) / settings.step;
			for (const auto& t : sample) {
				subtract(t, x, sigma);
				all.Run(x, sigma);
				// every filter value used ends before the main pulse can start
				for (size_t jj = first; jj + settings.rise <= endnoise; ++jj) {
					filtervals.push_back(all.GetFilter()[jj] + 0.0);
				}
			}
			if (filtervals.size() < 100) {
				throw std::runtime_error("too few samples before the main pulse for the noise of the filter, use a larger --min or smaller --rise and --gap");
			}
			settings.noise = RobustSigma(filtervals, Median(filtervals));

			// photon statistics : variance of the second difference of used samples in the tail against the signal
			std::map<int, std::vector<double>> curv;
			for (const auto& t : sample) {
				subtract(t, x, sigma);
				size_t ipeak = 0;
				for (size_t jj = 0; jj < used; ++jj) {
					if (x[jj * settings.step] > x[ipeak * settings.step]) {
						ipeak = jj;
					}
				}
				for (size_t jj = ipeak + 6; jj + 1 < used; ++jj) {
					const double m = x[jj * settings.step];
					if (m < 1.0) {
						continue;
					}
					const double c = x[(jj - 1) * settings.step] - 2.0 * m + x[(jj + 1) * settings.step];
					curv[static_cast<int>(std::floor(2.0 * std::log2(m)))].push_back(c);
				}
			}
			// var(c) / 6 = sample noise^2 + photon * signal, least squares weighted with the number of values
			double sw = 0.0, sx = 0.0, sy = 0.0, sxx = 0.0, sxy = 0.0;
			for (const auto& [bin, vals] : curv) {
				if (vals.size() < 200) {
					continue;
				}
				const double sx0 = std::pow(2.0, (bin + 0.5) / 2.0);
				const double s = RobustSigma(vals, Median(vals));
				const double w = static_cast<double>(vals.size());
				sw += w;
				sx += w * sx0;
				sy += w * s * s / 6.0;
				sxx += w * sx0 * sx0;
				sxy += w * sx0 * s * s / 6.0;
			}
			const double det = sw * sxx - sx * sx;
			settings.photon = det > 0.0 ? std::max(0.0, (sw * sxy - sx * sy) / det) : 0.0;
			spdlog::info("noise of the filter {:.2f} ADC, photon statistics {:.3f} ADC (variance of a sample per ADC of signal)", settings.noise, settings.photon);
		}

		// clean pulses, evenly spread over the run
		std::vector<Clean> clean;
		{
			PileupShape plain = settings;
			plain.mean.clear();
			plain.spread.clear();
			PileupFinder finder(plain);
			const unsigned long long stride = std::max<unsigned long long>(1, nhits / maxevents);
			unsigned long long idx = 0;
			loop([&](const ProcessorStruct::RootDev& hit) {
				if (idx++ % stride != 0 or hit.pileup or hit.saturation or hit.trace.size() != length) {
					return clean.size() < maxevents;
				}
				subtract(hit.trace, x, sigma);
				const auto& res = finder.Run(x, sigma);
				if (res.Found() and res.after == 0 and res.before == 0) {
					clean.push_back(Clean{x, finder.GetMainTop(), static_cast<size_t>(res.crossing) / settings.step, res.height});
				}
				return clean.size() < maxevents;
			});
		}
		if (clean.size() < 100) {
			throw std::runtime_error(fmt::format("only {} clean pulses, check the window of the main pulse", clean.size()));
		}

		std::unique_ptr<TFile> ofile(TFile::Open(outputfile.c_str(), "RECREATE"));
		if (ofile == nullptr or ofile->IsZombie()) {
			throw std::runtime_error("unable to write " + outputfile);
		}

		if (not havefile) {
			// shape of the filter after its highest value, from the larger half of the clean pulses
			std::vector<double> heights;
			for (const auto& c : clean) {
				heights.push_back(c.height);
			}
			const double hmin = Median(heights);
			PileupShape plain = settings;
			PileupFinder finder(plain);
			std::vector<std::vector<double>> values(used);
			for (const auto& c : clean) {
				if (c.height < hmin) {
					continue;
				}
				finder.Run(c.x, 0.0);
				const auto& f = finder.GetFilter();
				for (size_t jj = c.top + 1; jj + settings.rise <= used; ++jj) {
					values[jj - c.top - 1].push_back(f[jj] / c.height);
				}
			}
			for (const auto& v : values) {
				if (v.size() < 50) {
					break;
				}
				const double med = Median(v);
				settings.mean.push_back(static_cast<float>(med));
				settings.spread.push_back(static_cast<float>(RobustSigma(v, med)));
			}
			TH1D hmean("shape", "Filter after the highest value of the main pulse / that value; Used samples after the highest value; Filter / highest value", settings.mean.size(), 0.5, settings.mean.size() + 0.5);
			TH1D hspread("spread", "Pulse to pulse spread of the shape; Used samples after the highest value; Standard deviation / highest value", settings.spread.size(), 0.5, settings.spread.size() + 0.5);
			for (size_t ii = 0; ii < settings.mean.size(); ++ii) {
				hmean.SetBinContent(ii + 1, settings.mean[ii]);
				hspread.SetBinContent(ii + 1, settings.spread[ii]);
			}
			hmean.Write();
			hspread.Write();
			spdlog::info("shape from {} clean pulses with a filter height above {:.0f} ADC, {} used samples long", clean.size() / 2, hmin, settings.mean.size());
		}

		// all hits with the shape
		PileupFinder finder(settings);
		unsigned long long nsaturated = 0, nsearched = 0, nomain = 0, withafter = 0, withbefore = 0, flagged = 0, flaggedfound = 0;
		std::vector<double> tops;
		std::vector<double> nomainenergy;
		TH1D hdist("distance", "Distance of the first pulse after the main one; Samples; Hits", length, 0.0, static_cast<double>(length));
		TH2D hratio("ratio", "Other pulses; Distance (samples); Height / the one of the main pulse", length / settings.step, 0.0, static_cast<double>(length), 200, 0.0, 2.0);
		auto examples = ofile->mkdir("examples");
		int nexamples = 0;
		loop([&](const ProcessorStruct::RootDev& hit) {
			if (hit.saturation) {
				++nsaturated;
				return true;
			}
			subtract(hit.trace, x, sigma);
			const auto& res = finder.Run(x, sigma);
			++nsearched;
			if (not res.Found()) {
				++nomain;
				nomainenergy.push_back(hit.energy);
				return true;
			}
			tops.push_back(static_cast<double>(finder.GetMainTop() * settings.step));
			if (res.after > 0) {
				++withafter;
				hdist.Fill(res.distance[0]);
			}
			if (res.before > 0) {
				++withbefore;
			}
			for (size_t ii = 0; ii < std::min<size_t>(res.after, PileupResult::MaxStored); ++ii) {
				hratio.Fill(res.distance[ii], res.ratio[ii]);
			}
			if (hit.pileup) {
				++flagged;
				if (res.after > 0 or res.before > 0) {
					++flaggedfound;
				}
			}
			if ((res.after > 0 or res.before > 0) and nexamples < 50) {
				examples->cd();
				const auto name = fmt::format("hit{}", nexamples++);
				TH1D ht((name + "_trace").c_str(), fmt::format("Baseline subtracted trace, {} after {} before; Samples; ADC", res.after, res.before).c_str(), length, 0.0, static_cast<double>(length));
				TH1D hf((name + "_filter").c_str(), "Filter (minus the expected shape after the main pulse); Samples; ADC", used, 0.0, static_cast<double>(used * settings.step));
				TH1D hth((name + "_threshold").c_str(), "Threshold; Samples; ADC", used, 0.0, static_cast<double>(used * settings.step));
				for (size_t ii = 0; ii < length; ++ii) {
					ht.SetBinContent(ii + 1, x[ii]);
				}
				const auto thr = finder.GetThreshold();
				for (size_t jj = 0; jj < used; ++jj) {
					hf.SetBinContent(jj + 1, finder.GetFilter()[jj]);
					hth.SetBinContent(jj + 1, thr[jj]);
				}
				ht.Write();
				hf.Write();
				hth.Write();
				ofile->cd();
			}
			return true;
		});
		hdist.Write();
		hratio.Write();
		const double found = nsearched > nomain ? static_cast<double>(nsearched - nomain) : 1.0;
		spdlog::info("{} hits searched, {} saturated not searched, {} without a main pulse ({:.2f}%)", nsearched, nsaturated, nomain, 100.0 * nomain / std::max(1ULL, nsearched));
		if (not nomainenergy.empty()) {
			spdlog::info("energy of the hits without a main pulse : median {:.1f}, 90% below {:.1f}", Quantile(nomainenergy, 0.5), Quantile(nomainenergy, 0.9));
		}
		spdlog::info("with other pulses after the main one : {} ({:.3f}%), before it : {} ({:.3f}%)", withafter, 100.0 * withafter / found, withbefore, 100.0 * withbefore / found);
		spdlog::info("hits with the pileup flag of the digitizer : {}, of these with other pulses found : {}", flagged, flaggedfound);
		if (ns > 0.0 and tlast > tfirst) {
			// pulses after the main one can be found from its top to the end of the trace, before it from the second filter value on
			const double rate = static_cast<double>(nhits) / ((tlast - tfirst) * 1.0e-9);
			const double toppos = Median(tops);
			const double afterns = (static_cast<double>(length) - toppos) * ns;
			const double beforens = toppos * ns;
			spdlog::info("count rate {:.0f} per second : random pulses expected after the main one in {:.3f}% of the hits, before it in {:.3f}% (if the digitizer saw them all)", rate, 100.0 * (1.0 - std::exp(-rate * afterns * 1.0e-9)), 100.0 * (1.0 - std::exp(-rate * beforens * 1.0e-9)));
		}

		// made-up pileup : a second clean pulse added at a known distance and size
		const std::vector<double> ratios = {0.02, 0.05, 0.1, 0.2, 0.5, 1.0};
		std::vector<size_t> distances;
		for (size_t d = 1; d < used; d += (d < 16 ? 1 : 2)) {
			distances.push_back(d);
		}
		TH2D heff("efficiency", "Made-up pileup found; Distance between the highest values (samples); Second pulse / main pulse (bin)", distances.size(), 0.0, static_cast<double>(distances.size()), ratios.size(), 0.0, static_cast<double>(ratios.size()));
		for (size_t ii = 0; ii < distances.size(); ++ii) {
			heff.GetXaxis()->SetBinLabel(ii + 1, std::to_string(distances[ii] * settings.step).c_str());
		}
		for (size_t ii = 0; ii < ratios.size(); ++ii) {
			heff.GetYaxis()->SetBinLabel(ii + 1, fmt::format("{}", ratios[ii]).c_str());
		}
		std::mt19937 gen(seed);
		std::uniform_int_distribution<size_t> pick(0, clean.size() - 1);
		unsigned long long cleanflagged = 0;
		for (const auto& c : clean) {
			const auto& res = finder.Run(c.x, 0.0);
			if (res.Found() and (res.after > 0 or res.before > 0)) {
				++cleanflagged;
			}
		}
		spdlog::info("false alarms on the {} clean pulses (found clean without the shape) : {:.3f}%", clean.size(), 100.0 * cleanflagged / clean.size());
		spdlog::info("made-up pileup found (%), distance between the highest values in samples :");
		std::string header = fmt::format("{:>8}", "ratio");
		std::vector<size_t> shown;
		for (size_t ii = 0; ii < distances.size(); ++ii) {
			const size_t d = distances[ii] * settings.step;
			if (d <= 8 * settings.step or d % (8 * settings.step) == 0) {
				shown.push_back(ii);
				header += fmt::format(" {:>5}", d);
			}
		}
		spdlog::info(header);
		std::vector<float> y;
		for (size_t ir = 0; ir < ratios.size(); ++ir) {
			std::string line = fmt::format("{:>8}", ratios[ir]);
			std::vector<double> eff(distances.size(), 0.0);
			for (size_t id = 0; id < distances.size(); ++id) {
				const size_t d = distances[id];
				unsigned long long ok = 0, tried = 0;
				for (size_t tt = 0; tt < trials; ++tt) {
					const auto& a = clean[pick(gen)];
					const auto& b = clean[pick(gen)];
					if (a.top + d + settings.rise >= used) {
						continue;
					}
					// b moved so that its highest value is d used samples after the one of a
					const long shift = static_cast<long>(a.top + d) - static_cast<long>(b.top);
					const float scale = static_cast<float>(ratios[ir] * a.height / b.height);
					y = a.x;
					for (size_t ii = 0; ii < length; ++ii) {
						const long src = static_cast<long>(ii) - shift * static_cast<long>(settings.step);
						if (src >= 0 and src < static_cast<long>(length)) {
							y[ii] += scale * b.x[src];
						}
					}
					const auto& res = finder.Run(y, 0.0);
					++tried;
					// found when a pulse after the main one starts close to where b starts
					const double expected = static_cast<double>((static_cast<long>(b.start) + shift) * static_cast<long>(settings.step));
					const double tolerance = static_cast<double>((settings.rise + settings.gap + 1) * settings.step);
					for (size_t ii = 0; res.Found() and ii < std::min<size_t>(res.after, PileupResult::MaxStored); ++ii) {
						if (std::abs(res.crossing + res.distance[ii] - expected) <= tolerance) {
							++ok;
							break;
						}
					}
				}
				eff[id] = tried > 0 ? 100.0 * ok / tried : 0.0;
				heff.SetBinContent(id + 1, ir + 1, eff[id] / 100.0);
			}
			for (size_t ii : shown) {
				line += fmt::format(" {:>5.0f}", eff[ii]);
			}
			spdlog::info(line);
		}
		heff.Write();

		if (not shapefile.empty()) {
			settings.Write(shapefile, fmt::format("GenPileupTester : channel {}:{}:{} of {}", crate, module, channel, inputfile));
			spdlog::info("shape written to {}", shapefile);
		}
		const std::string fileattribute = not shapefile.empty() ? shapefile : testfile;
		if (not fileattribute.empty()) {
			spdlog::info("nodes for the settings of the WaveformAnalyzer :\n\t<Baseline min=\"0\" max=\"{}\" polarity=\"{}\" />\n\t<Pileup shape=\"{}\" />", baseline, polarity > 0 ? "positive" : "negative", fileattribute);
		}
		spdlog::info("plots are in {}", outputfile);
	} catch (std::exception& e) {
		spdlog::error(e.what());
		exit(EXIT_FAILURE);
	}
	return EXIT_SUCCESS;
}
