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
  the binnings (`SameAs`, `SameBinning`), applies the ranges (`CutBins`, `MakeSegment` : a TH2 flattened over its cut
  cells, x fastest, Triangle), ResponseRange, Normalize and Simulated ; `ParseCascade` reads a cascade's name.
- **RichardsonLucy** (include/RichardsonLucy.hpp, src/RichardsonLucy.cpp) : the host loop (the start, the stop rules,
  the history, the log) ; the work of an iteration is a **backend** (include/Backend.hpp) : `CpuBackend`
  (src/CpuBackend.cpp, double, the reference) or `OpenCLBackend` (src/OpenCLBackend.cpp, float, kernels in
  kernels/rl.cl). Neither knows of ROOT or of segments, only the measured vector.
- **Unfold** (include/Unfold.hpp, src/Unfold.cpp) : `RunUnfold` (load, fit, replicas, write), `Replicas`,
  `WriteOutput`, `Derive` (fractions, incident counts, feeding, the level sums), `FindLevels`. `SegmentHist` makes the
  TH1 or TH2 of a segment from the measured vector, `StateEdges` the y axis of the states.
- **bayesianmain.cpp** : the options, the logger (console, then prefix.log), `CheckOutputs`, `RunUnfold`.

## Done

- States with several histograms (a TH1 and two TH2, ...) : `Data` a list of spectra, `Mode: Files` (one file per
  cascade), List `Hists` per spectrum, `NormalizeOn`, `Simulated`, the incident counts and the feeding per level.
- Packed triangles : `Triangle: lower` per TH2 spectrum (22 ms per iteration on the M1 at 4000 x 36922 against 38 ms
  dense).

## 1. A background with a free scale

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

## 2. More response modes

`ResponseMode` and `LoadResponses` : one branch per mode, filling `State` (index, tag, lo, hi, hasedges, r).
Candidates : a TH2 with the states along x (a transposed matrix), a simulation tree (fill the responses from it
with a cut per state), a text file of columns. Each needs its keys in `ParseConfig` (and its `CheckKeys` list),
its files in `CheckOutputs`, an example in configs/Bayesian and a test that it gives the weights of Matrix2D for
the same responses.

## 3. The GPU : reading less

An iteration on the GPU is limited by reading the matrix twice (about 53 GB/s on the M1 at 4000 x 65536 ; Triangle: lower
already halves the 2D parts).

1. **Batched replicas** : iterate K replicas together, the weights a K x m and the fold a n x K matrix, so each pass
   reads R once for K fits (kernels `fold_chunk` and `back_chunk` with a loop over K) ; `Replicas` hands them to
   the backend K at a time, K from the GPU's memory.
2. **Sparse storage** for responses that are mostly 0 elsewhere (CSR per state : values and bin indices).
3. **Host memory** : `State::r` is double over the whole measured vector ; float, or only the span, would halve it or
   more (2.4 GB at 4000 x 65536).

## 4. Smaller things

- **The start** : flat only ; a prior TH1 (`Prior: {File, Hist}`, with the binning of the states) would replace the
  flat start in `RichardsonLucy` (`r.weights.assign(...)`).
- **chi2 of few counts** : Pearson's (d - f)^2 / f gives spikes where f is near 0 (tails). A Poisson deviance,
  2 (f - d + d ln(d / f)), as an option for `chi2_bins`, `chi2_iter`, the tolerance and the target.
- **Smoothing between iterations** (regularised Richardson-Lucy) for many close states, if the weights oscillate.
- **The CPU** stays single threaded by design : it is the reference and the fallback.
