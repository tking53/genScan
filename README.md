# genScan

## Required Dependencies
- fmt
- spdlog
- pugixml
- yaml-cpp
- boost
- ROOT

### ROOT 
CERN's root is required, typically it is best to build this from source yourself
The root dependencies can be found here https://root.cern/install/dependencies/
While the release packages can be found here https://root.cern/install/all_releases/

If the release packages site is down then one can download everything from the public repo found here https://github.com/root-project/root
If you're using the github repo method, the stable releases are all tagged and can be easily retrieved by first cloning the repo
```git clone https://github.com/root-project/root```

cd into the newly created directory
Then checkout the particular tag you want
```git checkout tags/<tag_name>```

Where <tag_name> is the particular version you want (i.e. v6-28-06)

Currently we require a version of root that has RVec and RDataFrame.
RVec is required for compilation of the struct libraries.
RDataFrame is required for scripts shipped.

### spdlog
spdlog needs to be installed externally (usually via package)

MacOS 
```brew install spdlog```

Ubuntu/Debian
``` apt install libspdlog-dev```

If one does not wish to install it externally, we will download a compatible version from https://github.com/gabime/spdlog 
Below is the current compatibility list, if you need a specific one tested let us know.

|version | Compatibility |
|:-------|:-------------:|
|v1.9.2   | Yes | 

### fmt
fmt needs to be installed externally (usually via package)

MacOS 
```brew install fmt```

Ubuntu/Debian
``` apt install libfmt-dev```

If one does not wish to install it externally, we will download a compatible version from https://github.com/fmtlib/fmt
Below is the current compatibility list, if you need a specific one tested let us know.

|version | Compatibility |
|:-------|:-------------:|
|v8.1.1   | Yes | 

### pugixml
pugixml needs to be installed externally (usually via package)

MacOS 
```brew install pugixml```

Ubuntu/Debian
``` apt install libpugixml-dev```

If one does not wish to install it externally, we will download a compatible version from https://github.com/zeux/pugixml
Below is the current compatibility list, if you need a specific one tested let us know.

|version | Compatibility |
|:-------|:-------------:|
|v1.13   | Yes | 

### yaml-cpp
yaml-cpp needs to be installed externally (usually via package)

MacOS 
```brew install yaml-cpp```

Ubuntu/Debian
``` apt install libyaml-cpp-dev```

If one does not wish to install it externally, we will download a compatible version from https://github.com/jbeder/yaml-cpp 
Below is the current compatibility list, if you need a specific one tested let us know.

|version | Compatibility |
|:-------|:-------------:|
|yaml-cpp-0.6.3   | No  | 
|yaml-cpp-0.8.0   | Yes | 

### boost
boost needs to be installed externally (usually via package)

MacOS
```brew install boost```

Ubuntu/Debian 
```apt install libboost-all-dev```

If one does not wish to install it externally, we will download a compatible version from 
Below is the current compatibility list, if you need a specific one tested let us know.

|version | Compatibility |
|:-------|:-------------:|
|libboost-1.89.0   | Yes  | 

## Usage and Generated Executables 
All compiled executables are prefixed with Gen, (i.e. GenScanor, GenPeakFit, etc.)
There are also several scripts in both python and root that are shipped as well.
The python scripts contain no extension and are mostly used for automated calibration and gain matching.
The root scripts do have their extensions (.cxx) when installed.
The root scripts are self contained and use standard C++ and root features.

### Input Files
The `ldf` and `pacman_ldf` formats sort the files of one run by number (PREFIX.ldf, PREFIX-1.ldf, PREFIX-2.ldf, ...), so they can be given in any order.
This is only done when all the files share one prefix, otherwise they are read in the order they are given.
Use `--in-order` to always keep the given order.
The `inputfiles` tree in the root output lists the files in the order they were read.

### Output Files
In addition to the root file output, four more files are created.
A list file containing the names, sizes, titles, and bounds of each histogram.
A log file containing information of all items tagged with [info] and [critical]
A dbg file containing information of all items tagged with [info], [critical], [error], and [debug] 
A err file containing information of all items tagged with [critical] and [error]

Also contained in the dbg file is the parsing information of the channel map, as well
as accumulated pileup, saturation, and hit statistics for each channel as it was decoded.

### Traces
Everything that is done with the traces is in the `WaveformAnalyzer`. Each node inside of `settings` loads one component, only these are calculated and only their plots are made:
```xml
<Analyzer name="WaveformAnalyzer" included_types="dls">
	<settings Crate="[0]" Module="[1]" Channel="[0]">
		<Baseline min="0" max="38" polarity="negative" />
		<FixedPSD begin="10" middle="55" end="125" />
		<Timing min="38" max="62" fraction="0.5" average="2" />
	</settings>
	<Histogram name="WAVE_1022" xhigh="65536" />
</Analyzer>
```

| Node | What it does | Attributes (optional ones in brackets) | Plots |
|---|---|---|---|
| `Baseline` | mean before the pulse, largest sample, subtracts the mean | `min`, `max`, `polarity` (`positive`, `negative`, `auto`) | `WAVE_1000-1002`, `WAVE_1020-1022` |
| `CMA` | subtracts a moving average instead of the mean | [`halfWidth`, `rejectThreshold`] | |
| `PostBaseline` | mean after the pulse | `min`, `max` | `WAVE_1010-1012` |
| `Derivative` | differences between neighbouring samples | | |
| `QDC` | sums of the baseline subtracted trace between the bounds, processors get them with `PhysicsData::GetTraceQDCSums()` | `bounds`, for example `"0,10,20"` | |
| `FixedPSD` | head and tail at fixed samples | `begin`, `middle`, `end` | `WAVE_1030-1035` |
| `TracePSD` | PSD relative to the pulse, neutron likelihood, see [below](#pulse-shape-discrimination) | `min`, `max`, `begin`, `tail`, `end` or `weights` [`baseline`, `polarity`, `step`, `threshold`] | `PSD_1000-1003` |
| `Timing` | replaces the timestamp with the time of a digital CFD, needs the `TraceDelay` in the Map | `min`, `max` [`fraction`, `average`, `offset`, `threshold`, `baseline`, `polarity`] | `TIME_1000-1003` |
| `Pileup` | other pulses in the trace, see [below](#pileup-in-the-trace) | [`shape`, `k`] or [`rise`, `gap`, `step`, `min`, `max`, `noise`, `photon`, `k`] | `PILE_1000-1003` |
| `Fit` | fits the trace with the `FitParam` nodes inside, very slow | `name`, `min`, `max` [`max_save`] | |

- All positions are in trace samples. The order of the nodes doesn't matter.
- The first `settings` node that matches a channel is used, so it needs all nodes for this channel.
- `TracePSD` and `Timing` use the trace from `Baseline` or `CMA`. With their own `baseline` attribute (number of samples at the start of the trace) they don't need these nodes. A weight file only fits the baseline it was made with, `TracePSD` uses that one when it is different.
- `tmax` in the `RootDev` and `DeutLS` trees and the `DLS` plots that use it need the `FixedPSD` node.
- Hits with a trace that is too short for a component are left out, the log has the number of them for each channel.
- To add a component derive a class from `SubAnalyzer` and add it to the list in the constructor of the `WaveformAnalyzer`.

Older xmls stop with an error that shows the new name:

| Old | New |
|---|---|
| `<PreTrigger min="0" max="10" />` | `<Baseline min="0" max="10" polarity="positive" />` |
| `InvertTrace="true"` in `settings` | `polarity="negative"` in `Baseline` |
| `<PostTrigger ... />` | `<PostBaseline ... />` |
| `CalcDerivative="true"` in `settings` | `<Derivative />` |
| `<PSD begin middle end pre post fraction />` | `<FixedPSD begin middle end />` |
| `<FitSettings>` | `<Fit>` |
| `<Histogram id="1022" />` | `<Histogram name="WAVE_1022" />` |
| Analyzer `PSDAnalyzer` with `<Parameters ... />` | `<TracePSD ... />` |
| Analyzer `TimingAnalyzer` with `<Parameters ... />` | `<Timing ... />` |

### Pulse Shape Discrimination
`GenPSDOptimizer` finds the trace gate that separates the two bands of a PSD plot best. It reads the RootDev tree of a scan, so it works for every file format. The scan needs trees (no `-t false`) and the detector type in the `RootDevProcessor`:
```xml
<Processor name="RootDevProcessor" included_types="dls" />
```
```bash
GenPSDOptimizer -f scan.root --crate 0 --module 1 --channel 0 --emin 25 --emax 1800 -o out.root -w weights.txt
```
- The gates are in trace samples from the half height point of each pulse: `begin` is the start of the total, `tail` the start of the tail and `end` the end of both. The PSD is tail / total.
- The figure of merit (FOM) is the distance of the two bands divided by the sum of their FWHM. It is printed for each energy range, next to the PSD of the digitizer (`1 - QDC/Energy`) when there are QDC sums.
- `-w` also makes weights: every part of the pulse counts as much as it helps to separate the bands, depending on the size of the pulse. The bands are then at 0.25 and 0.75 for all energies. A range where the weights are not better keeps the gate.
- The gate and the weights are chosen on every second event and tested on the others, then the other way around. To see if weights hold for another run use `--test-weights weights.txt` on its tree.
- `--cma 30 --cma-threshold 6` uses a moving baseline, the same as `<CMA halfWidth="30" rejectThreshold="6" />`, and not the mean of the `--baseline` samples. This is for baselines that move during the trace. If the threshold is too small or too large for the noise, or the window too short, the average follows the tail of the pulse and the bands get closer, so compare the FOM with a run without it. The weight file remembers these settings, older versions of GenScanor can't read such a file.
- Some digitizer software writes every sample twice, CoMPASS does when a second analog probe is recorded. The tool finds this and uses every second sample (`step`).
- `out.root` has the PSD vs energy plots (`PSDvE_*`, same axes as `DLS_3000_x`), the FOM against energy, the average pulse of each band, and the fitted bands of every energy range in `ranges`. Check there that the fit found the right bands.

The `TracePSD` node of the [WaveformAnalyzer](#traces) calculates the same value in a scan. `GenPSDOptimizer` prints it, one `settings` node is needed for every detector:
```xml
<Analyzer name="WaveformAnalyzer" included_types="dls">
	<settings Crate="[0]" Module="[1]" Channel="[0]">
		<TracePSD baseline="38" min="38" max="62" begin="-6" tail="10" end="80" step="2" weights="weights.txt" />
	</settings>
</Analyzer>
<Processor name="DeuteratedLiquidScintillatorProcessor" number="4" psd_source="trace" />
```
- With `weights=""` the gate is used (tail / total). With a weight file the pulse settings come from that file, the scan warns when the xml has other values. The file is searched in the directory GenScanor is started in.
- A weight file made with `--cma` uses the `CMA` node when its settings are the same, and the `Baseline` node starts at 0 and has the same length. Otherwise the `TracePSD` node calculates the moving baseline of the file itself.
- The `DeuteratedLiquidScintillatorProcessor` reads nothing from the `CMA` node itself. A `CMA` node replaces the baseline-subtracted trace, so it changes the DLS values that come from that trace: `tmax` (with a `FixedPSD` node) and, only in the case above, `psd` and `llr`. The node `GenPSDOptimizer` prints has its own `baseline` attribute, so its `TracePSD` doesn't use the `CMA` node: the weight file decides whether the PSD uses a moving baseline. The energy, the timestamp, the digitizer PSD (`psd_source="digitizer"`) and `tpileup` (the `Pileup` node uses the mean of the `Baseline` node) don't depend on the `CMA` node. Add one only for the other trace values: `tmax`, `QDC` sums, `Timing` and `WAVE_1022`.
- `baseline` is the number of samples at the start of the trace for the baseline. Without it the one of the `Baseline` or `CMA` node is used. The peak is searched from `min` to `max`. `threshold` (minimum peak height) and `polarity` (`auto`, `positive`, `negative`) are optional.
- `psd_source="trace"` puts the value into the `DLS` plots and tree. The default is `digitizer` (`1 - QDC/Energy`). Saturated hits and hits without a usable trace have no trace PSD (-999), they are not in the PSD plots. The log has the number of them, and `PSD_1002` the reason.
- Processors get the value with `PhysicsData::GetTracePSD()`.

### Neutron likelihood
Where the bands overlap a cut on the PSD is a guess. The weight file of `GenPSDOptimizer` also has the two bands of every energy range, from which the `TracePSD` node calculates for each hit

`llr = ln(likelihood of this PSD for a neutron / for a gamma)`

0 is undecided, positive looks like a neutron, negative like a gamma. At 2.2 a neutron is 9 times more likely than a gamma. A run with only a gamma source, taken with the same settings, gives a better gamma band than the fit:
```bash
GenPSDOptimizer -f scan.root --gamma cs137.root --crate 0 --module 1 --channel 0 -o out.root -w weights.txt
```
`llr` is in the `DeutLS` tree (with `psd_source="trace"`), in the plot `PSD_1003`, and processors get it with `PhysicsData::GetTraceLLR()`:
```
DeutLS->Draw("arr.psd:arr.energy", "arr.det==0 && arr.llr>2.2", "colz")
DeutLS->Draw("arr.energy", "(arr.det==0 && arr.llr>-999) / (1 + exp(-arr.llr) / 4)")
```
- The second line is a neutron spectrum where every hit counts with its probability. The number of neutrons per gamma (4 here) is not part of `llr` because it is different in every run and at every energy.
- `llr` is -999 without a PSD, more than 5 sigma away from both bands, with a gate instead of a weight file, and for pulses that are too small. The tool prints which energy ranges are used and why others are not. The limit is on the integral of the pulse, so it is not sharp in energy.
- With `--gamma` the table also has the part of the source gammas that look like neutrons, next to what the bands predict. The neutron band always comes from the fit, only time of flight can test it.
- Weight files with bands can't be read by older versions of GenScanor. Files without bands still work, they give no `llr`.

### Pileup in the trace
A second pulse in the trace changes the PSD and the energy, but the digitizers only flag a part of them. The `Pileup` node of the [WaveformAnalyzer](#traces) looks for other pulses before and after the main pulse. Every pulse has its own reflections, undershoots and slow light, so these are learned first from clean pulses of the channel with `GenPileupTester` (same tree as for `GenPSDOptimizer`):
```bash
GenPileupTester -f scan.root --crate 0 --module 1 --channel 0 --ns 2 -o out.root -w pileup_ch0.txt
```
```xml
<settings Crate="[0]" Module="[1]" Channel="[0]">
	<Baseline min="0" max="40" polarity="negative" />
	<Pileup shape="pileup_ch0.txt" />
</settings>
```
- A difference filter (mean of `rise` samples minus the mean of `rise` samples `gap` samples earlier) is compared with `k` (5) times its noise. The noise is the electronic one plus photon statistics, so the ripple of single photons in the tail of large pulses is not a pulse.
- The highest pulse that starts in [`min`, `max`) is the main pulse. After it the learned shape, scaled to the main pulse, is subtracted and the threshold is raised where the pulses differ from each other (neutrons and gammas, for example). The shape file has all settings, only `k` can be changed in the node.
- The baseline is the mean of the `Baseline` node, also with a `CMA` node, so use the `Baseline` node the tool prints, or give its `max` to the tool with `--baseline`. The noise of the filter does not depend on the baseline (it cancels in the difference), it is measured over all samples before `min`, so a short `Baseline` is fine. Saturated hits are not searched.
- Hits are only flagged. Processors get the result with `PhysicsData::GetTracePileup()`: the number of pulses after (`after`, -1 without a main pulse) and before (`before`) the main one, and for the first four after it the distance in samples and the height relative to the main pulse. The `DeutLS` tree has `tpileup` (all other pulses, -1 without a main pulse) and `tpileupdist` (distance of the first one after it). The `RootDev` tree has these too, and everything else of the result: `tpileupafter`, `tpileupbefore`, `tpileupcross` (start of the main pulse), `tpileupheight` (its filter height) and for the first four pulses after it `tpileupdists` and `tpileupratios`:
```
DeutLS->Draw("arr.psd:arr.energy", "arr.det==0 && arr.tpileup==0", "colz")
```
- `GenPileupTester` prints how many hits have other pulses, how many random pulses the count rate predicts (with `--ns`, the ns per sample), the false alarms on clean pulses, and how often made-up pileup (two clean pulses added at a known distance and size) is found. `out.root` has the shape, the distances, the efficiency map and examples of flagged traces. Use `--test-shape` to check a shape on another run. `root -l 'scripts/drawflagged.cxx("out.root")'` draws the examples in a grid, the trace above the filter and its threshold.
- Pulses at the same distance in many hits are not random pileup. In the DLS of run 150 most of them are 112-160 samples after the main pulse, likely afterpulses of the photomultiplier, outside of the `TracePSD` gate. Cut them with `tpileupdist` if needed.
- Without `shape` the filter is compared with the threshold after the main pulse as well, reflections and undershoots are then found as pulses. `noise` (of the filter, ADC) should be given then, otherwise it comes from the baseline of each trace and a pulse in the baseline hides itself.

### Deuterated liquid scintillator tree
The `DeutLS` tree has every hit of an event in `arr`. `arr.det` is the detector number, the `group` in the xml Map and the same number as in `DLS_3000_x`:
```
DeutLS->Draw("arr.energy", "arr.det==2")
DeutLS->Draw("arr.psd:arr.energy", "arr.det==2 && arr.saturate==0", "colz")
```
- `arr[2]` is the third hit of the event, not detector 2. Detectors without a hit are not in `arr`.
- Select with `arr.det`, a selection with the text `arr.group` gives wrong counts in `Draw`.
- Files from older scans have one slot per detector with only its last hit, and no detector number (`det` is -1).

### Currently supported file formats
- LDF (UTK Pixie16)
- EVT (NSCLDaq Pixie16)
- EVT_TO (Allmond Pixie16)
- CoMPASS binary files (CAEN), see below

### CoMPASS files
The format depends on how CoMPASS saved the list files:

| `-x` | CoMPASS setting | Files |
|---|---|---|
| `caen_bin_single_channel` | one file per channel | `DataR_CH0@DT5730S_14693_run_1.BIN`, ... |
| `caen_bin_time_sorted` | one single file, with time sorting | `SDataR_run_1.BIN` |
| `caen_bin_single_file` | one single file, without time sorting. The whole file is loaded into memory | `DataR_run_1.BIN` |

With one file per channel give all files of the run, in any order:
```bash
GenScanor -x caen_bin_single_channel -c config.xml -o run_1 RAW/*.BIN
```
- The hits of all channels are read in time order, so the events are the same as with one time sorted file.
- With a maximum file size CoMPASS splits a channel into `..._run_1.BIN`, `..._run_1_1.BIN`, `..._run_1_2.BIN` and so on. Give all of them, only the first one has the header that is needed to read the others.
- Only one run can be scanned at a time, and raw and filtered files can't be mixed. The names of the files must not be changed.
- Every channel has to be in time order. The log has an error with the number of hits that are not.
