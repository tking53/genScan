# GenBayesUnfold : what is still to do, and how

What the code already allows for, and the steps for each extension. The files are in bayesian/ ; every new key needs
its line in the README, a commented line in configs/Bayesian (the tests read those files) and a test.

## How the pieces fit

- **BayesConfig** (include/BayesConfig.hpp, src/BayesConfig.cpp) : `Config` (set in its constructor) and `ParseConfig`,
  which reads each key and warns on keys it does not know : every `CheckKeys(node, {...})` lists the keys of its level.
  `CheckOutputs` lists the input files the outputs may not overwrite.
- **ResponseSet** (include/ResponseSet.hpp, src/ResponseSet.cpp) : the data, the fixed background and the states on one
  measured vector made of **segments** (`AddSegment`, one per data spectrum) ; each `State` has its response `r`
  over the whole vector (`AddState` finds its non-zero span and its sum). `LoadResponses` reads the ROOT files, checks
  the binnings (`SameBinning`), applies Range (`CutBins`), ResponseRange and Normalize (`MakeState`).
- **RichardsonLucy** (include/RichardsonLucy.hpp, src/RichardsonLucy.cpp) : the host loop (the start, the stop rules,
  the history, the log) ; the work of an iteration is a **backend** (include/Backend.hpp) : `CpuBackend`
  (src/CpuBackend.cpp, double, the reference) or `OpenCLBackend` (src/OpenCLBackend.cpp, float, kernels in
  kernels/rl.cl). Neither knows of ROOT or of segments, only the measured vector.
- **Unfold** (include/Unfold.hpp, src/Unfold.cpp) : `RunUnfold` (load, fit, replicas, write), `Replicas`,
  `WriteOutput`. `Measured()` makes a TH1 of **segment 0 only**, and `StateEdges` the y axis of the states.
- **bayesianmain.cpp** : the options, the logger (console, then prefix.log), `CheckOutputs`, `RunUnfold`.

## 1. States with several histograms (a TH1 and two TH2, ...)

Several measured spectra unfolded together, the weights shared : each state then comes with one response per spectrum.

1. **Config** : `Data` becomes a list of spectra, each a name, a File and Hist and its own Range (a TH2 needs
   `Range` on x and y). Keep the single-map form working (one spectrum) so the configs of today still read.
   The response of a state needs one histogram per spectrum : a `Mode` that names them, e.g. a List entry with
   `Hists: {total: lvl_1279_total, centre_vs_total: lvl_1279_2d}`, or one TH2 / TH3 per spectrum for Matrix2D.
2. **LoadResponses** : one `AddSegment` per spectrum. A TH2 segment is flattened : the cut cells, x fastest, with the
   (ix, iy) of each cell kept in `Segment` (add the y edges and the number of x bins) so the output can rebuild it.
   Each state's `r` is the concatenation of its responses in the order of the segments ; `SameBinning` for every
   axis of every spectrum.
3. **Normalize** : decide over what a state sums to 1 (one chosen spectrum, e.g. the total, is the usual choice :
   a key `NormalizeOn: total`) ; today it is the whole x range of the one spectrum.
4. **RichardsonLucy** : nothing to change (it works on the vector). chi2 and ndf are summed over all segments ;
   log the chi2 of each segment too (pass the segments, or compute it in `RunUnfold`).
5. **WriteOutput** : `Measured()` takes a segment and makes a TH1 or a TH2 of it ; `data`, `folded`, `chi2_bins`,
   `background` and `responses/R_N` become one object per segment (`data_<name>`, a directory per state for
   responses, ...). `response` (x the measured axis, y the states) is per 1D segment only.
6. **CheckOutputs** : the files of every spectrum.
7. **Tests** : two spectra of the same states (a TH1 and a TH2 built from the same shapes) ; the weights of the joint
   fit against each alone, Range per spectrum, the output objects per segment.

## 2. A background with a free scale

Today `Background` is fixed. A free scale s : f = R w + s b.

1. **Config** : `Background: {File, Hist, Scale: fixed | free}` (fixed by default, as now), maybe a start value.
2. **RichardsonLucy** : the simplest is to make the background one more state (its response b, its weight s), so
   Richardson-Lucy updates it with the others and it stays positive. Keep it apart in the result (`backgroundscale`,
   its error from the replicas) and leave it out of `unfolded` and of the tree of the states (or give it its own
   entry with a flag).
3. **WriteOutput / log** : the scale and its error in the log, in `result` and as a TParameter ; `background` is
   the scaled background.
4. **Tests** : data made with a background times 1.7 : s comes out 1.7 within its error, the weights as with the
   right fixed background.

## 3. More response modes

`ResponseMode` and `LoadResponses` : one branch per mode, filling `State` (index, tag, lo, hi, hasedges, r).
Candidates : a TH2 with the states along x (a transposed matrix), a simulation tree (fill the responses from it
with a cut per state), a text file of columns. Each needs its keys in `ParseConfig` (and its `CheckKeys` list),
its files in `CheckOutputs`, an example in configs/Bayesian and a test that it gives the weights of Matrix2D for
the same responses.

## 4. The GPU : reading less

An iteration on the GPU is limited by reading the matrix twice (about 53 GB/s on the M1 at 4000 x 65536).

1. **Packed triangles** : a 2D component whose upper triangle is always 0 (as MTAS_3350 : a part of MTAS never sees
   more than the total) needs only its lower triangle, about half the cells. In `LoadResponses` flatten only the
   cells with y <= x (keep the map from a flattened index to (ix, iy) in `Segment` for the output) ; nothing changes
   in the backends. A key per spectrum, e.g. `Triangle: lower`, and a check that the cells left out are 0.
2. **Batched replicas** : iterate K replicas together, the weights a K x m and the fold a n x K matrix, so each pass
   reads R once for K fits (kernels `fold_chunk` and `back_chunk` with a loop over K) ; `Replicas` hands them to
   the backend K at a time, K from the GPU's memory.
3. **Sparse storage** for responses that are mostly 0 elsewhere (CSR per state : values and bin indices).
4. **Host memory** : `State::r` is double over the whole measured vector ; float, or only the span, would halve it or
   more (2.4 GB at 4000 x 65536).

## 5. Smaller things

- **The start** : flat only ; a prior TH1 (`Prior: {File, Hist}`, with the binning of the states) would replace the
  flat start in `RichardsonLucy` (`r.weights.assign(...)`).
- **chi2 of few counts** : Pearson's (d - f)^2 / f gives spikes where f is near 0 (tails). A Poisson deviance,
  2 (f - d + d ln(d / f)), as an option for `chi2_bins`, `chi2_iter`, the tolerance and the target.
- **Smoothing between iterations** (regularised Richardson-Lucy) for many close states, if the weights oscillate.
- **The CPU** stays single threaded by design : it is the reference and the fallback.
