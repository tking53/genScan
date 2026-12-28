# GenBayesUnfold

Richardson-Lucy (Bayesian) unfolding of measured spectra (TH1 and TH2, together) with a set of response functions, from a yaml config : the weights of the response functions and, for cascades, the β-feeding of each level.

    GenBayesUnfold -c config.yaml [-o prefix] [-f file | -f spectrum=file ...] [-H histogram | -H spectrum=histogram ...]

writes prefix.root (the results) and prefix.log (what the console shows) ; `-o` replaces the config's Output, also a prefix (a .root given is taken off : run7 and run7.root both write run7.root and run7.log). `SPDLOG_LEVEL=debug` logs every iteration. GenBayesUnfold refuses to start when prefix.root or prefix.log is one of its inputs (the data, a response file, the background or the config), compared as files on disk, so links and ./ paths are caught too.

`-f` (`--file`) reads the data from another file, with the Hists, Ranges, Triangle and Backgrounds of the config : one config over many runs (`for r in run*.root; do GenBayesUnfold -c unfold.yaml -f $r -o unfold_$(basename $r .root); done`). A bare file replaces the Data file of every spectrum (refused when the config reads them from different files) ; `-f spectrum=file`, repeatable, replaces that spectrum's, and a bare file beside them the others'. Only the data are replaced : the responses, the backgrounds (also one in the same file as the data, the log says so) and the prior are read from the files the config gives. `-H` (`--histogram`) reads another histogram the same way : `-H spectrum=histogram`, repeatable, or a bare histogram when the config has a single spectrum (or one left unnamed ; over several it is refused). The spectrum keeps its Name (the names in the output, Sums, the Hists of a List) and its ResponseHist, also when they came from the config's Hist by default. With both, `-f run12.root -H E_gated` reads E_gated of run12.root. The log and info/overrides list the replacements ; info/config stays the config as read, so give -f and -H again to run it again.

## The algorithm

Each response function (a *state*) j has a response R_ij in every measured bin i and gets one weight w_j. With the data d_i and an optional fixed background b_i, the folded spectrum is f_i = sum_j R_ij w_j + b_i and each iteration is

    w_j  <-  w_j / (sum_i R_ij)  *  sum_i R_ij d_i / f_i

from a flat start scaled so that the folded sum is the data's. The weights stay positive and, without a background, the folded sum stays the data's. It stops after Iterations.Max, or when chi2 changes by less than Iterations.Tolerance (relative) from one iteration to the next, or when chi2/ndf reaches Iterations.Chi2Target ; the log says which. chi2 is Pearson's, (d - f)^2 / f over the bins with f > 0, and ndf the bins fitted less the number of states. Richardson-Lucy fits the noise more and more as it goes on : watch chi2_iter and weights_history, and stop at chi2/ndf about 1 (Chi2Target) when the weights start to oscillate. With TH2 spectra, whose many cells have few counts, Pearson's chi2/ndf falls below 1 after a few iterations : stop there on Tolerance or Max (the log warns when the target stops it within 50 iterations).

## The config

Commented examples : `configs/Bayesian/matrix2d.yaml` (a 2D matrix), `configs/Bayesian/list.yaml` (a list of TH1) and `configs/Bayesian/cascades.yaml` (three spectra, one file per cascade, the β-feeding) ; the tests read all three.

One spectrum and a matrix :

```yaml
Data: {File: run.root, Hist: total}          # a TH1 (the counts : not background subtracted)
Response:
  Mode: Matrix2D                             # a TH2, each y bin one response function (its x distribution)
  File: resp.root
  Hist: resp
Range: [50, 4000]                            # optional : the measured (x) bins used, by bin centre
ResponseRange: [100, 4000]                   # optional : the response functions used, by their tag
Normalize: true                              # optional (false) : each response scaled to a sum of 1
Iterations: {Max: 5000, Tolerance: 1.0e-6, Chi2Target: 1.0}   # Max 1000 and Tolerance 1e-6 by default ; Chi2: deviance for the Poisson deviance
Background: {File: bkg.root, Hist: room}     # optional : fixed (or Scale: free, ...), added to the folded spectrum
Errors: {Replicas: 50, Seed: 12345, Batch: 64}   # optional : errors from Poisson copies of the data (0 : none)
History: {Every: 10}                         # optional : keep the weights every N iterations
WriteResponses: true                         # optional (false) : responses/, each response times its weight
Compute: {Device: auto, Platform: 0, Index: 0}   # optional : auto (a GPU when there is one), cpu or gpu
                                             # Storage: auto, dense or sparse (the responses on the GPU, by runs)
Output: unfold                               # the prefix : unfold.root and unfold.log ; or {Prefix: unfold, Originals: false}
```

A list of TH1 instead of a matrix, each tagged by a value (a level energy, ...) ; without Tag a response is tagged by its place in the list (from 1) :

```yaml
Response:
  Mode: List
  File: resp.root                            # the file of the entries that give none
  Hists:
    - {Hist: lvl_1000, Tag: 1000}
    - {Hist: lvl_2000, Tag: 2000, File: other.root}
```

### Several spectra, one file per cascade

Several measured spectra (TH1 and TH2) are unfolded together : each state has one response per spectrum and **one weight** shared by all of them.

```yaml
Data:
  - {Name: total, File: run.root, Hist: MTAS_total, Range: [50, 8000]}
  - {Name: imo, File: run.root, Hist: MTAS_3350, Range: [[50, 8000], [50, 8000]], Triangle: lower}
  - {Name: c, File: run.root, Hist: MTAS_3351, Triangle: lower, Background: {File: room.root, Hist: MTAS_3351}}
Response:
  Mode: Files
  Files: sims/Mo105_*.root                   # one file per cascade (* and ? in the file name only)
  Hists: {c: MTAS_3351_sim}                  # optional : the histogram of a spectrum in the files (its Hist by default)
Simulated: {Default: 1000000, Mo105_0L: 10000000}   # the events simulated for each cascade (see below)
NormalizeOn: total                           # with Normalize : the spectrum whose sum is set to 1
```

- **Data** is one map (one spectrum, `Range` and `Background` may be beside it) or a list. Each spectrum has a `Name` (its Hist by default, used in the output and in Hists), its own `Range` (`[lo, hi]` on x, or `[[xlo, xhi], [ylo, yhi]]` for a TH2) and its own `Background`.
- **Triangle: lower** (TH2 only) uses only the cells with y <= x (by bin centre), for the data, the backgrounds and every response. For a matrix like MTAS_3350, whose upper triangle is always 0, it nearly halves the work. Counts found above the diagonal are left out and the log says how many, and in which files.
- **Mode: Files** reads every file of the glob, sorted by name ; each is one cascade named `NUCLEUS_E1L_E2L_..._0L` (`Mo105_3200L_76L_0L` : 3200 → 76 → 0, the levels whole keV). The first level is its **feeding level** (its tag) ; a file not named so is an error naming it. In each file the response for a spectrum is the histogram of the same name as in the data (or `Hists`) ; a file without it is an error.
- **List** takes `Hists: {total: h1, imo: h2, c: h3}` per entry for several spectra (and `Name`).
- **Matrix2D** is for one TH1 spectrum only. `States: x` (`Response: {Mode: Matrix2D, File: ..., Hist: ..., States: x}`) reads a matrix stored the other way round, the states along x and the measured energy along y : the data are checked against its y axis, each x bin is a state ("x bin N (centre)", the names Simulated looks up), and the fit is that of the same matrix transposed, bit for bit. `response/` in the output keeps the usual orientation. When the data match the other axis the error says which States to give ; it never switches by itself (a square matrix would be ambiguous).
- **Simulated** gives the events simulated for each response, by its name, with a `Default` for the others ; `Object: nevents` reads it instead from a TParameter (or the entries of a TTree) of that name in each response file (a name given still wins). Without it all are taken as equal (the log says so).
- Fitting spectra made from the **same events** (the total and a part of MTAS both count every event) counts those events more than once : the weights are sound, but chi2/ndf and the replica errors are optimistic (by about the square root of the number of spectra). The log says so.

### Backgrounds : fixed and free

Each spectrum's `Background` is one component or a list of them, each added to the fit of that spectrum :

```yaml
Background:
  - {File: room.root, Hist: MTAS_total, Scale: free, Start: 0.4, Prior: {Mean: 0.37, Sigma: 0.02}}
  - {File: daughter.root, Hist: MTAS_total, Scale: free, Group: daughter}
  - {File: pileup.root, Hist: MTAS_total, Scale: 0.05, Resample: false}
```

- **Scale** : `free` is fitted ; a number is a fixed factor ; without it the component is fixed at 1.
- A free scale is fitted as one more state : its response is the background, its weight the scale. Richardson-Lucy is the EM algorithm of a Poisson likelihood, so the scale is the likelihood's maximum with the weights, and stays positive. Each free component has its own scale unless several give the same **Group** (one room run cut into several spectra) : they share one. **Start** is where it starts (1, or the prior's mean) ; the response functions start flat over what is left.
- **Prior: {Mean, Sigma}** holds a free scale near a value known otherwise (a live-time ratio) : its update is the maximum of the EM step's posterior with a gaussian on the scale (`UpdateWeight` in Backend.hpp), which stays positive and becomes plain Richardson-Lucy as Sigma grows. chi2 stays the data's ; the priors' share, sum ((s - Mean) / Sigma)^2, is in the log and `result`. A scale without a prior is counted off ndf, one with a prior is not.
- **Resample** (true by default) : the replicas Poisson-sample the component's histogram too, so its own counting noise is in the errors (a short room run adds a lot). It must hold counts : the log warns of cells that are not whole numbers ; `Resample: false` for a component that is not counts (a model, a scaled histogram).
- With replicas the log gives each scale's strongest correlation over them, and warns above 0.9 : a component the data cannot tell from a response function (a β continuum and the room) trades counts with it.
- A free component with no counts in its ranges is an error.

### The keys

- **Tags** : for Matrix2D each state is tagged by its y bin : the index (the ROOT bin number), its centre (the tag) and its edges. For Files, its feeding level.
- **Binning** : every response must have the binning of its data spectrum (all edges of every axis compared) ; otherwise GenBayesUnfold refuses, naming both binnings and the first edge that differs. It does not rebin.
- **Range** cuts the measured bins of the data, the background and every response. **ResponseRange** selects the states by their tag (the feeding level for Files). An empty state, or one with no counts in the ranges, is left out and listed in the log.
- **Normalize** scales each state by one factor so that its response in `NormalizeOn` (the first spectrum by default) sums to 1 over its **whole** range, before Range ; its other spectra are scaled by the same factor, so their relative sizes are kept. A weight is then the counts that state puts in that spectrum over its whole response (incident times its efficiency). Without Normalize the weights are in the units of the responses : for a response from N simulated events, incident / N. The factor is in the tree (norm).
- **Errors** : Richardson-Lucy gives no errors by itself. With Replicas N the data are Poisson sampled N times, each copy unfolded as the data were ; the errors are the spread of each value over the copies, and the covariance of the weights is kept (up to 2000 states). On a GPU, **Batch** replicas (64 by default, rounded up to a multiple of 4) are fitted at once, each read of the response functions used by all of them ; each still stops by its own Tolerance, Chi2Target or Max, and the copies are the same as one by one (`Batch: 1`). The CPU fits them one by one.
- **History** : without Every the weights are kept at every iteration up to about 2 million values (states x iterations), thinned past it (the log says so) ; the first and the last iterations are always kept.
- A key GenBayesUnfold does not know is a warning (a misspelt Normalise is not used) ; a missing or wrong one is an error naming it and the file. The files are read from the current directory when not absolute.

## The β-feeding : incident counts

The weights are reported raw, as fitted. From them each state gets its **incident count**

    incident_j = weight_j x norm_j x simulated_j

(norm the Normalize factor, 1 without ; simulated from Simulated, 1 without), the efficiency and the size of the simulation taken out : a ground state simulated with 10 M events and the others with 1 M comes out right only with Simulated. The **feeding** is incident_j / sum incident. Per **feeding level** the cascades are summed (`unfolded_levels`, `levels`). The fractions w_j / sum w of the raw weights are reported too ; they are the feeding only when every response is per emitted event and Normalize is off.

All the errors come from the replicas : each replica's fractions, incident counts, feedings and level sums are computed from its own weights, so the correlations between the cascades of a level (they share counts, so they are anticorrelated) are in the error of the level.

## The output file

Per spectrum `<name>` (TH1, or TH2 for a TH2 spectrum ; the cells left out by Triangle are 0) :

| name | what |
|---|---|
| data/&lt;name&gt; | the data in Range |
| original/&lt;name&gt; | the data histogram as read, whole : every bin (not cut to Range, nor masked by Triangle), the under- and overflow, the errors, its type and axis titles ; its title names the histogram and the file. Each spectrum has its own, also when several come from one histogram |
| background/&lt;name&gt; | the background as fitted, in Range : the fixed components and the free scales times theirs (with Background) |
| background_components/&lt;name&gt;/&lt;N&gt;_&lt;hist&gt; | each component as fitted (times its factor or its scale), when a spectrum has several |
| original_background/&lt;name&gt;/&lt;N&gt;_&lt;hist&gt; | each background histogram of the spectrum as read, whole, as original/ (N its place in the spectrum's Background) |
| folded/&lt;name&gt; | the response functions times their weights, with the background : the fit of the data |
| chi2_bins/&lt;name&gt; | signed chi2 per bin, sign(d - f) (d - f)^2 / f : positive where the data are above the fit (it underpredicts), negative where below |
| deviance_bins/&lt;name&gt; | signed Poisson deviance per bin, sign(d - f) 2 (f - d + d ln(d / f)) |
| prior_start | with Prior : the weights the fit started from (the prior divided among cascades, over norm x simulated, floored, scaled) |
| pseudo_feeding | with Levels : the feeding per level (1 keV bins), each pseudo-level's spread over its levels by the assumed shares |
| levels_used (TTree) | with Levels : each response function as loaded, what became of it (what, state, share) |
| chi2_iter_spectra/&lt;name&gt; | the chi2 of that spectrum against iteration, at the history points (with several spectra) |
| response/&lt;name&gt; | 1D spectra only : the response functions as used (Range, ResponseRange, Normalize), x the measured axis, y the states (up to 2e7 values, any size with WriteResponses) |
| responses/R_&lt;index&gt;/&lt;name&gt; | with WriteResponses : each response times its weight, its part of the data |

For the states and the fit :

| name | what |
|---|---|
| chi2_iter | chi2 (all the spectra) against iteration (TGraph, iteration 0 is the start) |
| weights_history | the weight of each response function against iteration, one TH1 (W_&lt;index&gt;) per state in a THStack : `weights_history->Draw("nostack l")` |
| unfolded | the weights (raw, as fitted) against the y axis (Matrix2D) or the state number with the names as labels (List, Files), the errors with Replicas |
| unfolded_fraction | the weights as fractions of their sum, w_j / sum w |
| unfolded_incident | the incident counts, weight x norm x simulated |
| unfolded_feeding | the feeding of each state, incident / sum incident (sum 1) |
| unfolded_levels | the incident counts per feeding level (its cascades summed), in 1 keV bins |
| unfolded_levels_feeding | the β-feeding per level (sum 1), in 1 keV bins |
| weights | TTree, one entry per state : index, name, cascade (its levels as text), tag and level (the same), lo, hi, norm, sum and sum_&lt;spectrum&gt; (in the ranges, after Normalize), weight, error, fraction, fraction_error, simulated, incident, incident_error, feeding, feeding_error |
| levels | TTree, one entry per feeding level : level, cascades (how many), incident, incident_error, feeding, feeding_error |
| unfolded_sums, unfolded_sums_feeding | with Sums : the incident counts and the feeding summed over each window, the windows as bins |
| replicas | with Errors.Replicas (unless Errors: {Tree: false}) : TTree, one entry per replica : replica, iterations, chi2, and vectors in the order of weights, levels and sums : weight, fraction, incident, feeding, scale (the free background scales), level_incident, level_feeding, sum_incident, sum_feeding, sum_fraction (with Sums), start (with StartSpread : each replica's start factor per state). Aliases name the values : weight_<state>, feeding_<state>, start_<state>, scale_<scale>, level_feeding_<E>, level_incident_<E>, sum_feeding_<lo>_<hi>, sum_incident_<lo>_<hi> (other characters as _, a . as p, a - as m) |
| sums | with Sums : TTree, one entry per window with levels : lo, hi, levels (how many), incident, incident_error, feeding, feeding_error, fraction, fraction_error |
| scales | TTree, one entry per free background scale : name (its Group), components, start, scale, error, prior_mean, prior_sigma, pull ((scale - mean) / sigma) |
| scale_&lt;name&gt; | each free scale (TParameter&lt;double&gt;) |
| scale_history | the free scales against iteration (THStack of S_&lt;name&gt;) |
| covariance | the covariance of the weights, by state number, the free scales after the response functions, labelled (with Replicas, up to 2000) |
| info/config | the yaml config as it was read, line by line (TMacro) |
| info/command | the command line GenBayesUnfold was started with (TMacro) |
| info/overrides | with -f or -H : the Data files and histograms replaced, one line each (TMacro) |
| info/result | the iterations, why it stopped, chi2 and ndf, the chi2 of each spectrum, the scales, the priors' share of chi2, one line each (TMacro) |
| info/float_bins | the counts a float cannot hold (TMacro, see below ; absent when there are none) |

The texts of info/ are TMacros : double-clicked in a TBrowser, or `info/config->Print()`, they print ; `info/config->SaveSource("again.yaml")` writes the config out as a file that runs again (the same fit, bit for bit, with the same input files). Outputs older than these kept config, result and float_bins as TNamed in the top directory (the text in their title, the result one line with " ; " between the parts).

**Output** is the prefix, or a map : `Output: {Prefix: unfold, Originals: false}`. **Originals** (true by default) writes original/ and original_background/ ; they cost the size of the input histograms (compressed, so little for sparse ones), and the log says the size of any above 100 MB before compression : `Originals: false` leaves them out for a very large TH2.

## Where it runs (Compute)

The iterations run on a backend : the CPU (double, one thread, the reference) or a GPU through OpenCL (float). The host keeps the stop rules, the history and the log, so both give the same output file.

- `Device: auto` (the default) takes the first OpenCL GPU and says which in the log ; without one, or in a build without OpenCL, it uses the CPU and says so. `gpu` makes a missing GPU an error (listing the GPUs there are), `cpu` never uses one. `Platform` (from 0, any without it) and `Index` (the GPU of that platform, or of all of them) choose among several.
- The build finds OpenCL by itself (`find_package(OpenCL)`) ; `-DGENBAYES_OPENCL=OFF` builds the CPU only. The kernels (`bayesian/kernels/rl.cl`) are built into the executable, nothing more is installed. macOS (OpenCL 1.2, deprecated but working) and Linux (any OpenCL 1.2 GPU).
- On the GPU the response functions are float, dense, state by state, in chunks of at most 256 MB (an M1 allows at most 2 GiB in one buffer) ; the data, the weights, the folded spectrum and the ratio stay on the GPU, only chi2 comes back each iteration (summed in double from the work-groups' compensated sums) and the weights when the history keeps them. The replicas share the matrix uploaded once, Batch of them at a time : the data, folds and ratios of a batch are bin-major with the replica fastest, so one read of R feeds every replica's sum : `fold_batch` (a work-item per bin, the weights of 64 states at a time in local memory) and `back_tiled` (a tiled product : a work-group per block of 64 states and slice of the bins, the tiles of R and of the ratios in local memory, each work-item 4 replicas of some states ; `back_update` adds the slices and updates the weights), built with the batch size and the tiles as constants. `GENBAYES_BACK=simple` uses the per-state `back_batch` instead and `GENBAYES_TILE=states,bins,slices,workgroup` overrides the tiles, both for timing. A replica that has stopped keeps its weights while the others go on ; the free background scales of each replica (their histograms resampled) have rows of their own. `GENBAYES_PROFILE=1` logs the time of each stage of a batch, and of the folds' kernels alone (the batch's and the one fit's, by the wall clock with the queue finished around each : OpenCL's own event times are in ticks of 41.67 ns, not nanoseconds, on the M1). GenBayesBench's `GENBAYES_WIDTH` widens the synthetic responses, to sweep the share of the (state, block) pairs the folds' lists hold.
- Float against double : on the test problems the weights agree within 3e-7 after 3000 iterations and the replica errors within 2e-5. A Tolerance of 1e-6 or less is near float rounding : the GPU may stop some % of iterations earlier or later than the CPU (698 against 756 on the tests, the weights within 1.2e-5) and the log warns ; 1e-5 (387 against 390) or Chi2Target is steadier.

## Speed

Each iteration reads the response functions twice (the fold and the back-projection). Measured on the development Mac (an M1, 16 GB), 4000 states, one spectrum of 8192 bins and two of 28672 cells, with `GenBayesBench` :

| | cells per state | per iteration, CPU (double, one thread) | per iteration, M1 GPU (OpenCL, float) | 1000 iterations on the GPU |
|---|---|---|---|---|
| dense | 65536 (1000 MB as float) | 340 ms | 38 ms | 38 s |
| Triangle: lower | 36922 (563 MB) | 193 ms | 22 ms | 22 s |

**The responses by runs.** The measured vector is cut into rows : each y row of a TH2 spectrum (its cells as flattened, x fastest ; with `Triangle: lower` the row of y holds x from y on) and each TH1 spectrum in rows of 256 bins. Each response keeps one run per row, from the row's first to its last value not 0, zeros inside it too : nothing is cut (a Gaussian tail past a level's energy is kept as it is) and the results are those of the dense layout to float rounding (within 1e-6 in the tests ; the GPU adds the values in another order). Below a level a TH2 row holds counts up to about the level and none after, so the runs leave out both the rows above the level and the end of each row below it. The host always keeps the responses so. On the GPU, `Compute.Storage` lays them out by runs too (`sparse` : a table of each state's run in each row, a bin outside the runs is never read) or over the whole vector (`dense`) ; `auto` takes sparse when a quarter or more of the values are outside the runs. The log gives that fraction, the rows and both sizes. At 4000 x 36922 (a TH1 of 8192 bins, two TH2 of 169 x 169), each level's responses 0 above its energy plus 4 sigma (GenBayesBench with GENBAYES_SUPPORT=1, 62 % of the values outside the runs) :

| | dense | fixed pieces of 64 (before) | runs |
|---|---|---|---|
| on the GPU (float), Triangle: lower | 563 MB | 331 MB | 237 MB |
| on the host (double), Triangle: lower | 1127 MB | 662 MB | 428 MB |
| an iteration, one fit, Triangle: lower | 19.5 ms | 15.4 ms | 14.5 ms |
| a replica-iteration, Batch 64, Triangle: lower | 1.11 ms | 1.05 ms | 1.01 ms |
| an iteration, one fit, full TH2 | 31.5 ms | 24.6 ms | 20.6 ms |
| a replica-iteration, Batch 64, full TH2 | 1.84 ms | 1.60 ms | 1.60 ms |

(The sizes are worked out from the values stored, in MB of 2^20 bytes, with the tables ; the times are on the M1.) With responses that have counts in every bin (10 % outside the runs) auto keeps them dense. A free background's resampled copy (Resample) must have its counts inside the runs of the original, as a Poisson copy does ; one that does not is an error that names `Storage: dense`.

**The folds by lists.** For each block of 256 bins the host lists the states with a run there (from the runs, for either layout) ; the folds (`fold_list`, `fold_batch_list`) walk only those, so a state with nothing in a block is never read there. The states left out add only zeros and the others come in the same order : the folded spectrum is the same to the bit (`GENBAYES_FOLD=simple` folds over every state, for timing). At the size above (M1) :

| | over every state | by lists |
|---|---|---|
| one fit, runs, Triangle: lower | 14.3 ms | 13.7 ms |
| Batch 64, runs, Triangle: lower | 1.04 ms | 0.92 ms |
| one fit, runs, full TH2 | 20.7 ms | 18.8 ms |
| Batch 64, runs, full TH2 | 1.61 ms | 1.39 ms |
| Batch 64, dense, Triangle: lower | 1.13 ms | 1.04 ms |
| Batch 64, dense, full TH2 | 1.82 ms | 1.60 ms |

**What the replica errors include.** Each replica is a Poisson copy of the data (and of the background histograms with Resample) fitted with the same start and the same stop : the errors are the data's noise. Where neighbouring states have responses the detector cannot tell apart (level bins narrower than the resolution, a quasi-continuum) the data fix only their sum, and how it is split among them stays near the start, so the single states' errors can be far too small (on a synthetic set of 40 keV states, a weak continuum state 53 sigma from its truth). `Errors: {StartSpread: 2}` starts each replica from the flat start times a random factor per state (within a factor 2 at one sigma), so the errors include the start : they grow where states overlap and barely change where they do not. It does not change the fit itself, the Poisson copies or the errors of separated states, and it is off (1) by default. It cannot include the bias of the stop that all replicas share : on that synthetic set it brought the continuum's states from 35 % to 45 % within one sigma (StartSpread 3). Where states overlap, quote their feedings summed over about the resolution as well (the covariance gives the errors of such sums).

**Every replica's values (the tree replicas).** With replicas the output keeps each replica's own weights, fractions, incident counts, feedings, level sums and Sums windows, so their distributions and correlations can be plotted afterwards ; the spread of each over the tree is its reported error. In ROOT :

```
replicas->Draw("level_feeding_3200")                       // the distribution of a level's feeding
replicas->Draw("level_feeding_3200:level_feeding_3300")    // two levels against each other : the anticorrelation
replicas->Draw("feeding[3]")                               // by index, the order of the tree weights
replicas->Draw("sum_feeding_3000_3200", "chi2 < 1000")     // a window, a cut on the replicas' chi2
replicas->Draw("feeding_<state>:start_<state>")            // with StartSpread : a trend means the data do not fix that state
replicas->Draw("log(start_<state>)")                       // a gaussian of width ln StartSpread
```

With `StartSpread` above 1 the branch `start` holds each replica's start factor per response state (as drawn, before the start is scaled to the flat start's folded sum ; the free scales keep their Start and have none), with the aliases `start_<state>`.

A pull uses the central values from `levels` (or `weights`, `sums`) : `replicas->Draw("(level_feeding_3200 - F) / E")` with that level's feeding F and feeding_error E. Its size is about 8 bytes x replicas x (4 x states + 2 x levels + 3 x windows) before compression ; `Errors: {Tree: false}` leaves it out.

**Feedings summed over the resolution (Sums).** Where levels lie closer than the resolution, their sum is what the data fix. `Sums` gives windows in level energy (the tag : the feeding level, the y bin centre, the Tag), each from lo up to hi (not included), in one of three ways :

```yaml
Sums: {Width: 200}                                     # windows of 200 keV from 0
Sums: {Edges: [0, 500, 1200, 2000, 3000]}              # as given
Sums: {FWHM: [[0, 25], [1000, 50], [4000, 120]], Factor: 1}  # Factor x the FWHM at each window's middle, from 0
```

The FWHM table is (energy, FWHM) in keV, linear between its points and constant beyond. Per window the incident counts, the feedings and the fractions of its levels are summed (`sums`, `unfolded_sums`, `unfolded_sums_feeding`, and a table in the log) ; the errors are the spread of the replicas' own sums, so the anticorrelations of neighbouring levels are in them (no errors without replicas). Levels outside the windows are in no sum (a warning). Two neighbouring levels in different windows that the replicas anticorrelate below -0.5 are warned about : the data barely tell them apart, a wider window or an edge moved keeps them together. On a synthetic set of 40 keV states (FWHM 24 to 118 keV) the windows of 1 FWHM held the truth within one sigma for 93 % of the resolved windows and 38 % of a weak quasi-continuum's (50 % with StartSpread 3, or with 2 FWHM) : summing helps, it does not make an unresolved continuum's errors whole.

**Discrete levels and pseudo-levels (Levels).** Every response function is otherwise a free weight, also between the known levels and state by state through a quasi-continuum the detector cannot resolve ; the fit then spreads a strong level into its empty neighbours and scatters the continuum, and its errors do not cover it. `Levels` fits what the data can tell apart instead :

```yaml
Levels:
  Discrete: [76, 500, 1500, 2260, 3260]          # keV ; or Discrete: {File: levels.txt} (numbers, blanks or commas, # comments)
  Continuum: {From: 3000, FWHM: [[0, 23.55], [4000, 117.75]], Factor: 1}   # or Width: 100, or Edges: [...]
  Density: flat                                   # (the default) or {Temperature: 500} (keV)
```

- Each listed level is fitted as itself : the y bin that holds it (Matrix2D), or the tags within 0.5 keV (List, Files : all of its cascades). A listed level without a response function, or two listed levels in one, is refused. Listed levels above From (a strong level inside the continuum) stay their own states.
- Below From, the response functions not listed are dropped : the level scheme is taken as complete there.
- From From up, the others are summed into pseudo-levels, the windows as `Sums` (Width, Edges, FWHM x Factor). One weight per pseudo-level ; its levels are in a fixed ratio of incident counts, equal (flat) or e^(E / T), a level's cascades sharing its part equally : its response is the sum of share_j (norm x simulated) / (norm_j x simulated_j) r_j, norm and simulated the means of its members', so weight x norm x simulated is its incident counts as for any state.
- The pseudo-levels are states as the others : the replicas, the tree, Sums, Prior (summed over a pseudo-level's levels), the GPU. `levels_used` (a TTree) says what became of every response function as loaded (what 0 discrete, 1 dropped, 2 in a pseudo-level ; state, share) ; `pseudo_feeding` spreads each pseudo-level's feeding over its levels by the assumed shares, on the 1 keV axis of `unfolded_levels_feeding`, to compare with an unfolding without Levels.
- A pseudo-level must not span where the feeding stops (the Q value) : a window holding fed and unfed levels breaks its fixed ratio, and the misfit goes into its neighbours (6 sigma on the hard set below). End the fit there with ResponseRange.

On the hard test set (100 states of 40 keV, FWHM 24 to 118 keV, strong levels at 500, 1500, 2260 and 3260 keV, weak ones every 280 keV, a flat quasi-continuum 3000 to 3800 keV ; ResponseRange [0, 3800], Tolerance 1e-8, 100 replicas ; feeding within one sigma of the truth) :

| | resolved levels | levels in the continuum | continuum windows | continuum RMS (feeding) | strong levels' bias (sigma) | chi2/ndf | states | iterations |
|---|---|---|---|---|---|---|---|---|
| none (Sums on the same windows) | 71 % | 75 % | 57 % (7) | 4.4e-4 | +0.1 to -1.2 | 1.104 | 95 | 6587 |
| Levels, every level listed | 86 % | 100 % | 100 % (6) | 1.4e-4 | +0.0 to +0.8 | 1.021 | 25 | 721 |
| Levels, 3 weak levels in the continuum not listed | 86 % | 0 % (1) | 43 % (7) | 7.0e-4 | +0.0 to +1.2 | 1.199 | 23 | 725 |
| Levels, Factor 0.5 | 86 % | 100 % | 85 % (13) | 5.4e-4 | +0.2 to +0.8 | 1.027 | 31 | 2674 |
| Levels, Factor 2 | 86 % | 100 % | 67 % (3) | 1.9e-4 | +0.4 to +0.8 | 1.014 | 22 | 644 |

The continuum's errors cover it once its model holds, with 3 x less scatter and 9 x fewer iterations. A level missing from the list breaks the model : its window and the neighbours go wrong, and chi2/ndf rising (1.02 to 1.20 here) is the sign. Pseudo-levels of 1 FWHM are the balance ; half of it is near the states' own width.

**Data reached only by the tails of the response functions.** A data bin no response function covers (all 0 there) is left out and counted. A bin covered only by far tails (a smooth response at 10^-300, levels that feed it left out by ResponseRange) is fitted, and the fit pulls the states of those tails up to explain it. At the start, bins where the fit is below 1e-9 of their counts are warned of : how many, their share of the counts, the five furthest below. When data / fit overflows (in double about 1e-300 of the counts, on the GPU in float much sooner : 1e-38 or so), chi2 is no longer finite and the fit or the replica is refused, naming those bins ; it was a fit of weights 0 and NaN with a chi2 of 0 before. Leave such bins out with Range, or keep the response functions that feed them.

**A prior start (Prior).** `Prior: {File: previous.root, Hist: unfolded_levels_feeding, Floor: 1.0e-3}` starts the fit and every replica from the shape of a TH1 in place of the flat start, still scaled to the flat start's folded sum (the shape, not the counts). The TH1 is read as the feeding per level along x (keV, any units) : each level takes the bin of its energy, shared equally by its cascades (Files), and divided by norm x simulated (incident = weight x norm x simulated), so GenBayesUnfold's own `unfolded_levels_feeding` or `unfolded_feeding`, or an earlier measurement, can be given as it is. A weight that starts at 0 stays 0 : levels where the prior is 0, below 0 or off its axis start at Floor (1e-3 by default) times the prior's mean over the others, counted and named in the log ; Floor 0 refuses them. With StartSpread each replica starts from the prior times its factors (the factors are in the tree). `prior_start` holds the start used, and the result names the prior. On the hard test set (100 states, a quasi-continuum) :

| Prior | continuum states within 1 sigma | continuum windows (Sums 1 FWHM) | continuum RMS | iterations (fit, replicas) |
|---|---|---|---|---|
| none (flat) | 30 % | 38 % | 1309 | 1699, 1300 |
| the truth | 85 % | 88 % | 298 | 761, 760 |
| two-pass (the flat fit's unfolded_levels_feeding) | 20 % | 38 % | 1263 | 93, 716 |

A good prior is what the continuum needs ; a two-pass prior is not one : it gives the same answer and replicas that start at it, so their errors are smaller and cover the truth less often. Give it with StartSpread, or use an independent prior.

**Pearson's chi2 or the Poisson deviance (Iterations.Chi2).** By default the fit's statistic is Pearson's chi2, sum of (d - f)^2 / f over the cells with f > 0. `Iterations: {Chi2: deviance}` makes it the Poisson deviance, 2 sum of (f - d + d ln(d / f)) (2 f where d = 0), over the same cells : the statistic each iteration reports, the Tolerance, the Chi2Target, the replicas' stops and their `chi2` in the tree, `chi2_iter` and `chi2_iter_spectra`. Richardson-Lucy is the EM algorithm of the Poisson likelihood and the deviance is -2 times its log (plus a constant), so it never rises from one iteration to the next : a Tolerance on it watches what the iterations improve. Pearson's chi2 has no such rule and spikes where the fit is near 0 (tails, cells of few counts). Whichever drives the fit, both are given at the end (in double, in the result and the log), and each cell's term is written to chi2_bins and deviance_bins. Written directly the deviance's two large parts nearly cancel where d is near f (in float, 12 % of a cell's term for 10^6 counts within 0.1 %) : it is computed as 2 f g(x), x = (d - f) / f, g(x) = (1 + x) ln(1 + x) - x by its series for |x| < 0.05 and log1p beyond, on the CPU and the GPU (within 1e-5 of the CPU's double on the tests, with cells of 10^7 counts).

**Counts a float cannot hold.** The GPU holds the data, the fixed background and the background histograms in float, which holds whole counts exactly only up to 2^24 = 16 777 216 per bin : above that it rounds (to even counts up to 33 554 432, to multiples of 8 near 10^8). There is no double on the GPU (the M1's OpenCL has none, and GenBayesUnfold must run there), so when a bin is above 2^24 on the GPU the log warns, per spectrum or background : how many bins, the largest count, up to five of them by their x (and y), and the largest rounding in counts and as a fraction of that bin's statistical error (the root of its counts : 1 count against about 5000 for 2.5 x 10^7). The replicas' Poisson copies of those bins round the same way. A data or background histogram stored as TH1F / TH2F was rounded in its file already : that is warned on any device, the CPU too. The warnings are also written to the output as the TMacro `info/float_bins`, one line each (absent when there are none). `Compute: {Device: cpu}` keeps such counts exact (double).

**Integers on the GPU.** The kernels hold bins, states, rows and the places of the values in a chunk in an int ; the host checks each fits (with room for a loop's last step) and stops with a message naming `Compute: {Device: cpu}` when one does not, so nothing wraps. Every index that multiplies two of them is computed in 64 bits. At most about 2.1 x 10^9 bins x replicas at once (Batch), far above any spectrum now.

The GPU reads about 53 GB/s there, near what the M1's memory gives : the next gains come from reading less (TODO.md).

The replicas, batched (4000 x 36922 packed, on the M1) :

| replicas at once (Batch) | per iteration, all of them | per replica-iteration | against one by one |
|---|---|---|---|
| 1 (one by one) | 24 ms | 24 ms | 1 x |
| 8 | 41 ms | 5.1 ms | 4.8 x |
| 16 | 41 ms | 2.6 ms | 9.5 x |
| 32 | 53 ms | 1.6 ms | 15 x |
| 64 (the default) | 90 ms | 1.4 ms | 17 x |

So 100 replicas x 1000 iterations take about 2.5 min instead of about 40. At 64 the fold and the back-projection take about the same time (GENBAYES_PROFILE). The host holds the response functions as double (2.4 GB dense at that size, 1.2 GB packed). `make GenBayesBench` builds the benchmark (not installed) : `GenBayesBench [states 4000] [CPU iterations 20] [GPU iterations 1000] [packed] [batch K1,K2,...]`.

## To come

The steps for each extension are in `bayesian/TODO.md` : more response modes, and reading less on the GPU (sparse responses) and a faster batched fold.
