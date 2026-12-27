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
- Backgrounds : a list of components per spectrum, fixed (a factor) or free (fitted as states after the response
  functions, `Group` to share, a gaussian `Prior` in the update), resampled in the replicas.
- Batched replicas on the GPU : `Errors.Batch` (64), with the tiled back-projection `back_tiled` : 17 x at
  4000 x 36922 (1.4 ms per replica-iteration against 24).
- Responses by pieces (`Row` in ResponseSet.hpp) on the host, and on the GPU with `Compute.Storage` (auto, dense,
  sparse) and `Compute.Piece` : the kernels read R through `RV(jl, i)` (kernels/rl.cl, -DPIECE) ; 1.5 x for one fit and
  1.2 x for the batch, 2.5 x less memory, at 62 % of the pieces empty.
- Starts : `Prior: {File, Hist, Floor}` (a feeding per level, its shape), `Errors.StartSpread` ; on 100 states of 40
  keV a start varying state by state is not forgotten in the quasi-continuum (up to 6 sigma) : StartSpread puts it in
  the errors, and a two-pass prior (the fit's own result) makes its errors smaller, not better (README).
- Discrete levels and pseudo-levels : `Levels: {Discrete, Continuum, Density}` (2026-12-27).
- Packed triangles : `Triangle: lower` per TH2 spectrum (22 ms per iteration on the M1 at 4000 x 36922 against 38 ms
  dense).

## 1. More response modes

`ResponseMode` and `LoadResponses` : one branch per mode, filling `State` (index, tag, lo, hi, hasedges, r).
Candidates : a simulation tree (fill the responses from it with a cut per state), a text file of columns. (A TH2
with the states along x is `States: x` of Matrix2D, done.) Each needs its keys in `ParseConfig` (and its `CheckKeys` list),
its files in `CheckOutputs`, an example in configs/Bayesian and a test that it gives the weights of Matrix2D for
the same responses.

## 2. The GPU : reading less

The GPU stores R in float and only the values inside each row's run (Triangle: lower halves the 2D parts). Its
iterations are no longer limited by reading R alone (below) ; R is not to be stored in less than float, and the host
copy stays double (the CPU backend, the double reference, computes with it).

1. **Where the folds' time goes** (measured 2026-12-27, M1, 4000 x 36922, runs, Triangle: lower ; GENBAYES_PROFILE
   gives each fold kernel's time, GenBayesBench with GENBAYES_WIDTH sweeps the share of the pairs listed) :
   - the batch's fold (K 64, 29 ms) : the 64 multiply-adds per value not 0 and their 64 sums per work-item about
     45 %, reading R about 24 %, the walk of the lists and runs about 25 %, loading the weights 6 %. It makes 122 G
     multiply-adds per s, a quarter of the 519 G the M1 reaches, and reads R at 7.6 GB/s of 50 : neither limit, the
     64 sums per work-item leave too few work-items to hide the reads. Its time grows with K (15.7 ms at K 32), so
     per replica it barely changes. The arithmetic alone would take 6.9 ms ; three other shapes of this kernel
     (below) were slower, so a fourth needs a reason first.
   - the one fit's fold (7.6 ms) : reading R about two thirds (28 GB/s of 50). Not to be sped up by storing R in less
     than float : the user ruled out half precision (2026-12-27) ; some unfoldings need double, not only float.
2. **The batched fold** (`fold_batch`) is half of a batch's time (42 of 90 ms per iteration at K 64, 4000 x
   36922 ; about 11, 13, 23, 42 ms at K 8, 16, 32, 64). Tried on the M1 (2026-12-27), none faster :
   - a tiled product (`fold_tiled` : blocks of 64 bins, tiles of 32 states of R and w in local memory, 4 bins x 4
     replicas per work-item) : 52 ms at K 64, much slower at small K. R is used by only K / 4 work-items, so staging
     it through local memory costs more than it saves ;
   - float4 sums and float4 reads of the weights in `fold_batch` : the same time ;
   - the replicas split across work-items (16, 8 or 4 per work-item, fewer registers) : 52, 87 and 185 ms at K 64,
     the extra reads of R are not served from cache.
   - 2 bins per work-item (i and i + the work-group size, coalesced ; each weight read from local memory used for
     both, the lists walked once ; bit for bit the folds of 1, work-groups of at most 128) : the fold's kernel 7.7,
     10.5, 15.8, 29.3 ms at K 8, 16, 32, 64 with 1 bin against 7.6, 11.3, 17.6, 203 ms with 2 (three runs each,
     GENBAYES_SUPPORT=1, packed). 2 % faster at K 8 only, slower above : the 2 x K sums per work-item leave fewer
     work-items in flight (at K 64, 128 floats each, 7 x slower : the registers spill).
   `fold_batch` reads R once, coalesced : what is left is its arithmetic per read of R, and a work-item holding more
   sums than K is slower on the M1.

## 3. Smaller things

- **Smoothing between iterations** : tried and not kept (2026-12-27). A one-step-late penalty (Green 1990) on the
  differences of neighbouring levels' detected counts, U = 1/2 sum c_kl (D_k - D_l)^2 / (D_k + D_l) with c_kl from
  the resolution (within 3 sigma), on the CPU and the GPU, worked as designed (two states of one response started
  16 : 1 ended 1 : 1 ; the GPU within 2e-7 of the CPU) but made every result worse on the synthetic set of 100 states
  of 40 keV (FWHM 24 to 118 keV, strong discrete levels inside the overlapping region) :

  | Strength | continuum states within 1 sigma | continuum windows | continuum RMS | strong levels' bias (sigma) | chi2/ndf |
  |---|---|---|---|---|---|
  | 0 | 35 % | 38 % | 1277 | -0.5 to -2.1 | 1.14 |
  | 0.001 | 15 % | 25 % | 2184 | -0.5 to -4.1 | 1.17 |
  | 0.01 | 30 % | 12 % | 8905 | -0.5 to -22 | 2.41 |
  | 1 | 0 % | 0 % | 44145 | down to -1033 | 359 |

  A strong level beside empty neighbours costs about c D / 2 in chi2 units, so any Strength drains it into them : a
  smoothness penalty works against sharp lines, and log differences, curvature or a Range would meet the same. For
  an unresolved continuum among discrete levels the usual way is to fit the discrete levels as such and only the
  continuum with pseudo-levels. Two lessons kept for any such kernel : in float the penalty's (a + b)^2 underflows
  for weights near 1e-38 (0 / 0, NaN spreading to every weight) ; write it as 1/2 r (1 + 2 q), r = (a - b) / (a + b),
  q = b / (a + b). The weak continuum's under-covered errors are answered by `Levels` (README) : 100 % of its
  pseudo-levels within one sigma when its model holds.
- **The CPU** stays single threaded by design : it is the reference and the fallback.
