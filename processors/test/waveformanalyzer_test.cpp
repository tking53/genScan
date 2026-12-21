// Test of the WaveformAnalyzer and its components.
// Traces with a known baseline and pulse go through the analyzer with settings from an xml, the values in the hit are
// compared with a direct calculation. Checked as well : the order of the nodes, traces that are too short,
// the shared and the own baseline, wrong xmls, and that all the xmls in configs can be read.

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <filesystem>
#include <memory>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>

#include <pugixml.hpp>

#include <spdlog/sinks/null_sink.h>
#include <spdlog/spdlog.h>

#include "HistogramManager.hpp"
#include "PhysicsData.hpp"
#include "PileupFinder.hpp"
#include "TracePSD.hpp"
#include "WaveformAnalyzer.hpp"

namespace {
	const std::string LogName = "waveformtest";
	int failures = 0;

	void Check(bool ok, const std::string& what) {
		if (not ok) {
			++failures;
			std::printf("FAIL : %s\n", what.c_str());
		}
	}

	bool Near(double a, double b, double tol) { return std::abs(a - b) <= tol; }

	/// analyzer and plots for the content of the Analyzer node
	struct Setup {
		pugi::xml_document xml;
		WaveformAnalyzer analyzer;
		PLOTS::PlotRegistry plots;

		Setup(const std::string& content, const std::string& attributes = "")
			: analyzer(LogName)
			, plots(LogName, "waveformtest", -1) {
			const std::string text = "<Analyzer name=\"WaveformAnalyzer\" included_types=\"dls\" " + attributes + ">" + content + "</Analyzer>";
			if (not this->xml.load_string(text.c_str())) {
				throw std::logic_error("the test has a wrong xml : " + text);
			}
			this->analyzer.Init(this->xml.child("Analyzer"));
			this->analyzer.DeclarePlots(&(this->plots));
		}

		PhysicsData Run(const std::vector<uint16_t>& trace, int channel = 0, bool saturated = false) {
			PhysicsData hit(4, 4, 0, 1, channel, 1, 16 + channel, 100, 1000);
			hit.SetRawTrace(trace);
			hit.SetSaturation(saturated);
			hit.SetTimeStamp(1000.0);
			hit.SetNSPerSample(2.0);
			hit.SetTraceDelayNS(100.0);
			this->analyzer.AnalyzeHit(hit, &(this->plots));
			return hit;
		}
	};

	std::string Settings(const std::string& nodes, const std::string& attributes = "Crate=\"[0]\" Module=\"[1]\" Channel=\"[0]\"") {
		return "<settings " + attributes + ">" + nodes + "</settings>";
	}

	/// message of the error, empty without one
	std::string ErrorOf(const std::string& content, const std::string& attributes = "") {
		try {
			Setup setup(content, attributes);
		} catch (const std::runtime_error& e) {
			return e.what();
		}
		return "";
	}

	void CheckError(const std::string& content, const std::string& expected, const std::string& attributes = "") {
		const auto message = ErrorOf(content, attributes);
		Check(message.find(expected) != std::string::npos, "error with \"" + expected + "\" for " + content + ", got \"" + message + "\"");
	}

	/// baseline 1000 (alternating 999.5 +- 0.5 with noise), edge from 40 to 44, then an exponential tail
	std::vector<uint16_t> Pulse(int polarity, size_t length = 120) {
		std::vector<uint16_t> t(length);
		for (size_t ii = 0; ii < length; ++ii) {
			double v = 1000.0 + (ii % 3 == 0 ? 1.0 : 0.0);
			if (ii >= 40) {
				v += polarity * (ii < 44 ? 200.0 * (ii - 39) : 800.0 * std::exp(-(ii - 43.0) / 10.0));
			}
			t[ii] = static_cast<uint16_t>(std::lround(v));
		}
		return t;
	}

	double Sum(const std::vector<float>& t, size_t begin, size_t end) {
		double s = 0.0;
		for (size_t ii = begin; ii < end; ++ii) {
			s += t[ii];
		}
		return s;
	}

	const std::string BaselinePos = "<Baseline min=\"0\" max=\"30\" polarity=\"positive\" />";
	const std::string BaselineNeg = "<Baseline min=\"0\" max=\"30\" polarity=\"negative\" />";
	const std::string BaselineAuto = "<Baseline min=\"0\" max=\"30\" polarity=\"auto\" />";

	void Values() {
		for (int polarity : {1, -1}) {
			for (const std::string& baseline : {polarity > 0 ? BaselinePos : BaselineNeg, BaselineAuto}) {
				// the nodes are in the wrong order on purpose
				Setup setup(Settings("<FixedPSD begin=\"35\" middle=\"50\" end=\"90\" /><Derivative /><QDC bounds=\"0, 30,60,120\" /><PostBaseline min=\"100\" max=\"120\" />" + baseline));
				const auto trace = Pulse(polarity);
				auto hit = setup.Run(trace);
				double mean = 0.0;
				for (size_t ii = 0; ii < 30; ++ii) {
					mean += trace[ii] / 30.0;
				}
				Check(Near(hit.GetTracePreTriggerBaseline().first, mean, 1.0e-3), "mean of the baseline");
				double post = 0.0;
				for (size_t ii = 100; ii < 120; ++ii) {
					post += trace[ii] / 20.0;
				}
				Check(Near(hit.GetTracePostTriggerBaseline().first, post, 1.0e-3), "mean after the pulse");
				const auto& sub = hit.GetBaselineSubtractedTrace();
				Check(sub.size() == trace.size(), "size of the baseline subtracted trace");
				for (size_t ii = 0; ii < trace.size(); ++ii) {
					if (not Near(sub[ii], polarity * (trace[ii] - mean), 1.0e-3)) {
						Check(false, "baseline subtracted trace");
						break;
					}
				}
				Check(hit.GetTraceMaxInfo().first == 43 and hit.GetTraceMaxInfo().second == trace[43], "largest sample");
				Check(Near(hit.GetBaselineSubtractedMaxValue(), polarity * (trace[43] - mean), 1.0e-3), "largest sample above the baseline");
				Check(hit.GetPSDBoundedTraceMaxInfo().first == 43, "largest sample in the gates");
				Check(hit.GetTraceDerivative().size() == trace.size() and Near(hit.GetTraceDerivative()[41], 200.0 + polarity * (trace[41] % 2 == trace[40] % 2 ? 0 : 1), 1.01), "derivative");
				const auto& qdcs = hit.GetTraceQDCSums();
				Check(qdcs.size() == 3 and Near(qdcs[0], Sum(sub, 0, 30), 1.0e-2) and Near(qdcs[1], Sum(sub, 30, 60), 1.0e-2) and Near(qdcs[2], Sum(sub, 60, 120), 1.0e-2) and qdcs[1] > 5000.0, "QDC sums");
				Check(setup.plots.GetPlot<TH2*>("WAVE_1021")->GetEntries() == 1 and setup.plots.GetPlot<TH2*>("WAVE_1030")->GetEntries() == 1, "plots are filled once");
				const auto [head, tail, psd] = hit.GetTraceFixedPSD();
				Check(Near(head, Sum(sub, 35, 50), 1.0e-2) and Near(tail, Sum(sub, 50, 90), 1.0e-2) and Near(psd, tail / (head + tail), 1.0e-6), "head and tail");
				auto center = [&setup](const std::string& name) { return setup.plots.GetPlot<TH2*>(name)->GetMean(1); };
				Check(Near(center("WAVE_1032"), head + tail, 1.0e-2) and Near(center("WAVE_1033"), tail / (head + tail), 1.0e-5) and Near(center("WAVE_1034"), head / (head + tail), 1.0e-5), "plots of the fixed PSD");
				// the value does not depend on the order of the nodes
				Setup ordered(Settings(baseline + "<FixedPSD begin=\"35\" middle=\"50\" end=\"90\" />"));
				Check(ordered.Run(trace).GetTraceFixedPSD() == hit.GetTraceFixedPSD(), "order of the nodes");
			}
		}
	}

	void MovingBaseline() {
		// the baseline rises slowly, the mean of the first samples is wrong below the pulse
		std::vector<uint16_t> trace = Pulse(1, 200);
		for (size_t ii = 0; ii < trace.size(); ++ii) {
			trace[ii] += static_cast<uint16_t>(ii / 40);
		}
		Setup fixed(Settings(BaselinePos));
		Setup moving(Settings("<CMA halfWidth=\"10\" rejectThreshold=\"3.5\" />" + BaselinePos));
		const double a = fixed.Run(trace).GetBaselineSubtractedTrace()[190];
		const double b = moving.Run(trace).GetBaselineSubtractedTrace()[190];
		Check(a > 3.0 and std::abs(b) < 1.5, "the CMA follows the baseline");
		Check(moving.plots.GetPlot<TH2*>("WAVE_1022")->GetEntries() == 1, "WAVE_1022 with CMA");
		Setup negative(Settings("<CMA halfWidth=\"10\" rejectThreshold=\"3.5\" />" + BaselineNeg));
		Check(negative.Run(Pulse(-1)).GetBaselineSubtractedMaxValue() > 700.0, "negative pulses are positive after the CMA");
	}

	void PSDAndTiming() {
		const std::string gate = " min=\"35\" max=\"60\" begin=\"-5\" tail=\"8\" end=\"50\" ";
		for (int polarity : {1, -1}) {
			const auto trace = Pulse(polarity);
			const std::string baseline = polarity > 0 ? BaselinePos : BaselineNeg;
			Setup shared(Settings(baseline + "<TracePSD" + gate + "/><Timing min=\"35\" max=\"60\" offset=\"7\" />"));
			Setup own(Settings("<TracePSD baseline=\"30\"" + gate + "/><Timing baseline=\"30\" min=\"35\" max=\"60\" offset=\"7\" />"));
			const auto s = shared.Run(trace);
			const auto o = own.Run(trace);
			Check(o.GetTracePSD() > 0.1 and o.GetTracePSD() < 0.9, "PSD from the trace");
			Check(Near(s.GetTracePSD(), o.GetTracePSD(), 1.0e-5), "PSD with the shared and with the own baseline");
			Check(Near(s.GetTimeStamp(), o.GetTimeStamp(), 1.0e-4), "time with the shared and with the own baseline");
			// half height is close to sample 41
			Check(Near(o.GetTimeStamp(), 1000.0 - 100.0 + 2.0 * 41.0 + 7.0, 2.0), "time of the crossing");
			Check(own.plots.PlotExist("PSD_1000") and not own.plots.PlotExist("WAVE_1000"), "only the plots of the loaded components exist");
		}
		// a weight file made with the CMA : the CMA node and the one calculated for the PSD give the same
		for (int polarity : {1, -1}) {
			PSDWeights::FileSettings s;
			s.baseline = 30;
			s.min = 35;
			s.max = 60;
			s.cmahalfwidth = 8;
			s.cmathreshold = 4.5f;
			PSDWeights::Gate(-5.0, 8.0, 50.0).Write("waveformtest_cma.txt", s, "test");
			const std::string file = "<TracePSD weights=\"waveformtest_cma.txt\" />";
			const auto trace = Pulse(polarity);
			const double own = Setup(Settings(file)).Run(trace).GetTracePSD();
			const double shared = Setup(Settings(BaselineAuto + "<CMA halfWidth=\"8\" rejectThreshold=\"4.5\" />" + file)).Run(trace).GetTracePSD();
			const double other = Setup(Settings(BaselineAuto + "<CMA halfWidth=\"12\" rejectThreshold=\"2\" />" + file)).Run(trace).GetTracePSD();
			Check(own > 0.1 and own < 0.9 and own == shared and own == other, "PSD with the CMA of the weight file");
			std::filesystem::remove("waveformtest_cma.txt");
		}
		// saturated hits and hits without a trace are counted by the components
		Setup setup(Settings(BaselinePos + "<TracePSD" + gate + "/><Timing min=\"35\" max=\"60\" />"));
		const auto hit = setup.Run({});
		Check(hit.GetTracePSD() == -999.0 and hit.GetTimeStamp() == 1000.0, "hit without a trace");
		Check(setup.plots.GetPlot<TH2*>("PSD_1002")->GetBinContent(2, 17) == 1 and setup.plots.GetPlot<TH2*>("TIME_1003")->GetBinContent(2, 17) == 1, "reason no trace");
	}

	void LargeSums() {
		// more than 16 bits
		std::vector<uint16_t> trace(120, 100);
		std::fill(trace.begin() + 30, trace.end(), 16000);
		Setup setup(Settings(BaselinePos + "<QDC bounds=\"30,120\" />"));
		Check(setup.Run(trace).GetTraceQDCSums()[0] == 90.0f * 15900.0f, "large QDC sum");
		Setup without(Settings(BaselinePos));
		Check(without.Run(trace).GetTraceQDCSums().empty(), "no QDC sums without the node");
	}

	/// Pulse(1) with a second pulse of the same shape, a reflection of 6% at 25 samples after the edge, and noise
	std::vector<uint16_t> Piled(double second, size_t at, bool reflection, unsigned seed = 1, size_t pulseat = 40, size_t length = 160) {
		std::mt19937 gen(seed);
		std::normal_distribution<double> noise(0.0, 1.0);
		auto shape = [](double t) { return t < 0.0 ? 0.0 : (t < 4.0 ? 200.0 * (t + 1.0) : 800.0 * std::exp(-(t - 3.0) / 10.0)); };
		std::vector<uint16_t> t(length);
		for (size_t ii = 0; ii < length; ++ii) {
			const double tt = static_cast<double>(ii) - static_cast<double>(pulseat);
			double v = 1000.0 + noise(gen) + shape(tt);
			if (reflection) {
				v += 0.06 * shape(tt - 25.0);
			}
			if (second > 0.0) {
				v += second * shape(static_cast<double>(ii) - static_cast<double>(at));
			}
			t[ii] = static_cast<uint16_t>(std::lround(v));
		}
		return t;
	}

	void Pileup() {
		const std::string plain = "<Pileup rise=\"2\" gap=\"1\" k=\"6\" />";
		{
			Setup setup(Settings(BaselinePos + plain));
			const auto& clean = setup.Run(Piled(0.0, 0, false)).GetTracePileup();
			Check(clean.Found() and clean.after == 0 and clean.before == 0 and std::abs(clean.crossing - 39.0f) <= 2.0f, "pileup : clean pulse");
			auto hit = setup.Run(Piled(0.3, 80, false));
			const auto& piled = hit.GetTracePileup();
			Check(piled.after == 1 and std::abs(piled.distance[0] - 40.0f) <= 2.0f and std::abs(piled.ratio[0] - 0.3f) < 0.1f, "pileup : second pulse found at its distance and size");
			// a pulse in the baseline makes its standard deviation large, so the noise is given
			Setup fixednoise(Settings(BaselinePos + "<Pileup rise=\"2\" gap=\"1\" k=\"6\" noise=\"1.5\" />"));
			const auto& early = fixednoise.Run(Piled(0.3, 12, false)).GetTracePileup();
			Check(early.Found() and early.before == 1, "pileup : pulse before the main one");
			Check(not setup.Run(Piled(0.0, 0, false), 0, true).GetTracePileup().Found() and setup.plots.GetPlot<TH2*>("PILE_1000")->GetBinContent(1, 17) == 1, "pileup : saturated hits are not searched");
			Check(setup.Run(Piled(0.0, 0, true)).GetTracePileup().after == 1, "pileup : without a shape the reflection is found");
			int falsealarms = 0;
			for (unsigned seed = 0; seed < 500; ++seed) {
				falsealarms += setup.Run(Piled(0.0, 0, false, seed)).GetTracePileup().after > 0;
			}
			Check(falsealarms <= 2, "pileup : false alarms on noise " + std::to_string(falsealarms));
		}
		{
			// shape learned from pulses with the reflection, as GenPileupTester does it
			PileupShape s;
			s.rise = 2;
			s.gap = 1;
			s.k = 6.0;
			s.lo = 30;
			PileupFinder finder(s);
			std::vector<std::vector<double>> values;
			for (unsigned seed = 0; seed < 200; ++seed) {
				const auto trace = Piled(0.0, 0, true, seed);
				std::vector<float> x(trace.size());
				for (size_t ii = 0; ii < trace.size(); ++ii) {
					x[ii] = static_cast<float>(trace[ii]) - 1000.0f;
				}
				const auto& res = finder.Run(x, 1.0);
				const auto& f = finder.GetFilter();
				for (size_t jj = finder.GetMainTop() + 1, off = 0; jj + s.rise <= f.size(); ++jj, ++off) {
					if (values.size() <= off) {
						values.resize(off + 1);
					}
					values[off].push_back(f[jj] / res.height);
				}
			}
			for (auto& v : values) {
				std::sort(v.begin(), v.end());
				s.mean.push_back(static_cast<float>(v[v.size() / 2]));
				s.spread.push_back(static_cast<float>(std::max(0.002, (v[v.size() * 84 / 100] - v[v.size() * 16 / 100]) / 2.0)));
			}
			s.Write("waveformtest_shape.txt", "test");
			Setup setup(Settings(BaselinePos + "<Pileup shape=\"waveformtest_shape.txt\" />"));
			int reflections = 0;
			int found = 0;
			for (unsigned seed = 1000; seed < 1200; ++seed) {
				reflections += setup.Run(Piled(0.0, 0, true, seed)).GetTracePileup().after > 0;
				found += setup.Run(Piled(0.3, 95, true, seed)).GetTracePileup().after > 0;
			}
			Check(reflections <= 2, "pileup : the reflection is part of the shape, found " + std::to_string(reflections));
			Check(found >= 195, "pileup : second pulse found with the shape " + std::to_string(found));
			CheckError(Settings(BaselinePos + "<Pileup shape=\"waveformtest_shape.txt\" rise=\"3\" />"), "comes from the shape file");
			std::filesystem::remove("waveformtest_shape.txt");
			CheckError(Settings(BaselinePos + "<Pileup shape=\"waveformtest_none.txt\" />"), "unable to open the pileup shape file");
		}
		{
			// pairs of equal samples
			auto trace = Piled(0.3, 80, false);
			for (size_t ii = 0; ii + 1 < trace.size(); ii += 2) {
				trace[ii + 1] = trace[ii];
			}
			Setup setup(Settings(BaselinePos + "<Pileup rise=\"1\" gap=\"1\" k=\"6\" step=\"2\" />"));
			const auto& res = setup.Run(trace).GetTracePileup();
			Check(res.after == 1 and std::abs(res.distance[0] - 40.0f) <= 4.0f, "pileup : step 2");
		}
		{
			Setup mean(Settings(BaselinePos + plain));
			Setup cma(Settings(BaselinePos + "<CMA halfWidth=\"10\" rejectThreshold=\"3.5\" />" + plain));
			const auto a = mean.Run(Piled(0.3, 80, false)).GetTracePileup();
			const auto b = cma.Run(Piled(0.3, 80, false)).GetTracePileup();
			Check(a.after == b.after and a.distance == b.distance and a.ratio == b.ratio and a.height == b.height, "pileup : the mean baseline also with a CMA node");
		}
		Setup without(Settings(BaselinePos));
		Check(not without.Run(Piled(0.3, 80, false)).GetTracePileup().Found(), "pileup : nothing without the node");
		CheckError(Settings("<Pileup />"), "needs a Baseline node");
	}

	void ShortTraces() {
		Setup setup(Settings(BaselinePos + "<QDC bounds=\"0,110\" /><FixedPSD begin=\"35\" middle=\"50\" end=\"90\" />") + Settings("<PostBaseline min=\"0\" max=\"10\" />", "Crate=\"[0]\" Module=\"[1]\" Channel=\"[1]\""));
		setup.Run({});
		Check(setup.plots.GetPlot<TH2*>("WAVE_1001")->GetEntries() == 0, "no trace, no baseline");
		// long enough for the baseline and the gates but not for the QDC
		const auto hit = setup.Run(Pulse(1, 100));
		Check(setup.plots.GetPlot<TH2*>("WAVE_1001")->GetEntries() == 1 and setup.plots.GetPlot<TH2*>("WAVE_1030")->GetEntries() == 1, "only what does not fit is skipped");
		// and the channel still works afterwards
		Check(std::get<0>(setup.Run(Pulse(1)).GetTraceFixedPSD()) == std::get<0>(hit.GetTraceFixedPSD()), "next hit after a short trace");
		// other settings for channel 1, none for channel 2
		Check(setup.Run(Pulse(1), 1).GetBaselineSubtractedTrace().empty(), "settings of channel 1");
		setup.Run(Pulse(1), 2);
		Check(setup.plots.GetPlot<TH2*>("WAVE_1001")->GetEntries() == 2 and setup.plots.GetPlot<TH2*>("WAVE_1011")->GetEntries() == 1, "channel without settings");
	}

	void Histograms() {
		Setup setup(Settings(BaselinePos) + "<Histogram name=\"WAVE_1022\" xhigh=\"65536\" />");
		Check(setup.plots.GetPlot<TH2*>("WAVE_1022")->GetXaxis()->GetXmax() == 65536.0, "range from the Histogram node");
		CheckError(Settings(BaselinePos) + "<Histogram id=\"1022\" xhigh=\"65536\" />", "name of the plot");
		CheckError(Settings(BaselinePos) + "<Histogram name=\"PSD_1000\" xhigh=\"2\" />", "Unknown plot PSD_1000");
	}

	void Errors() {
		// older layout
		CheckError(Settings("<PreTrigger min=\"0\" max=\"10\" />"), "<Baseline");
		CheckError(Settings("<PostTrigger min=\"0\" max=\"10\" />"), "<PostBaseline");
		CheckError(Settings(BaselinePos + "<PSD begin=\"0\" middle=\"10\" end=\"20\" />"), "<FixedPSD");
		CheckError(Settings("<FitSettings name=\"a\" />"), "<Fit ");
		CheckError(Settings("<Parameters baseline=\"10\" />"), "<TracePSD");
		CheckError(Settings(BaselinePos, "Crate=\"[0]\" CalcDerivative=\"true\""), "<Derivative />");
		CheckError(Settings(BaselinePos, "Crate=\"[0]\" InvertTrace=\"true\""), "polarity");
		CheckError(Settings(BaselinePos), "Fit node", "max_save=\"10\"");
		// missing or wrong parts
		CheckError("", "Missing settings");
		CheckError(Settings(""), "empty");
		CheckError(Settings("<Baselin min=\"0\" max=\"10\" />"), "Unknown node Baselin");
		CheckError(Settings(BaselinePos + BaselinePos), "only be one Baseline");
		CheckError(Settings(BaselinePos) + Settings(BaselinePos), "two settings nodes");
		CheckError("<setting />", "Unknown node setting");
		CheckError(Settings("<Baseline min=\"0\" max=\"10\" />"), "polarity");
		CheckError(Settings("<Baseline min=\"0\" max=\"10\" polarity=\"up\" />"), "polarity");
		CheckError(Settings("<Baseline min=\"10\" max=\"10\" polarity=\"auto\" />"), "min < max");
		CheckError(Settings("<Baseline min=\"-5\" max=\"10\" polarity=\"auto\" />"), "min < max");
		CheckError(Settings("<Baseline min=\"0\" max=\"10\" polarity=\"auto\" mean=\"1\" />"), "Unknown attribute mean");
		CheckError(Settings(BaselinePos + "<QDC bounds=\"0,10,10\" />"), "ascending");
		CheckError(Settings(BaselinePos + "<QDC bounds=\"10\" />"), "two bounds");
		CheckError(Settings(BaselinePos + "<QDC bounds=\"0,a\" />"), "sample numbers");
		CheckError(Settings(BaselinePos + "<FixedPSD begin=\"0\" middle=\"20\" end=\"20\" />"), "begin < middle < end");
		CheckError(Settings(BaselinePos + "<CMA halfWidth=\"0\" />"), "halfWidth");
		CheckError(Settings(BaselinePos + "<Fit name=\"a\" min=\"0\" max=\"1\" />"), "Unknown TraceFitting Function");
		// a component without the baseline it needs
		for (const std::string node : {"<CMA />", "<QDC bounds=\"0,10\" />", "<FixedPSD begin=\"0\" middle=\"10\" end=\"20\" />", "<Derivative />", "<Timing min=\"0\" max=\"10\" />", "<TracePSD min=\"0\" max=\"10\" begin=\"0\" tail=\"1\" end=\"2\" />"}) {
			CheckError(Settings(node), "Baseline node");
		}
		const std::string timing = "<Timing min=\"0\" max=\"10\" polarity=\"positive\" />";
		CheckError(Settings(BaselinePos + timing), "polarity is in the Baseline node");
		CheckError(Settings("<Timing baseline=\"5\" min=\"0\" max=\"10\" fraction=\"1.5\" />"), "fraction");
		CheckError(Settings("<TracePSD baseline=\"5\" min=\"0\" max=\"10\" begin=\"0\" tail=\"1\" />"), "Missing attribute end");
	}

	void Configs() {
		int found = 0;
		for (const auto& entry : std::filesystem::recursive_directory_iterator(CONFIG_DIRECTORY)) {
			if (entry.path().extension() != ".xml") {
				continue;
			}
			pugi::xml_document xml;
			if (not xml.load_file(entry.path().c_str())) {
				continue;
			}
			for (const auto& node : xml.child("Configuration").child("DetectorDriver").children("Analyzer")) {
				if (std::string(node.attribute("name").as_string()) != "WaveformAnalyzer") {
					continue;
				}
				++found;
				try {
					WaveformAnalyzer analyzer(LogName);
					analyzer.Init(node);
				} catch (const std::exception& e) {
					Check(false, entry.path().string() + " : " + e.what());
				}
			}
		}
		Check(found >= 10, "found only " + std::to_string(found) + " xmls with a WaveformAnalyzer in configs");
	}
} // namespace

int main() {
	TH1::AddDirectory(false);
	spdlog::register_logger(std::make_shared<spdlog::logger>(LogName, std::make_shared<spdlog::sinks::null_sink_mt>()));
	Values();
	MovingBaseline();
	PSDAndTiming();
	LargeSums();
	Pileup();
	ShortTraces();
	Histograms();
	Errors();
	Configs();
	if (failures == 0) {
		std::printf("PASS\n");
	}
	return failures == 0 ? 0 : 1;
}
