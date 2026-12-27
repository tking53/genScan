# GenBayesUnfold

Richardson-Lucy (Bayesian) unfolding of a measured spectrum with a set of response functions, from a yaml config.

    GenBayesUnfold -c config.yaml [-o prefix]

writes prefix.root (the results) and prefix.log (what the console shows) ; `-o` replaces the config's Output, also a prefix (a .root given is taken off : run7 and run7.root both write run7.root and run7.log). `SPDLOG_LEVEL=debug` logs every iteration. GenBayesUnfold refuses to start when prefix.root or prefix.log is one of its inputs (the data, a response file, the background or the config), compared as files on disk, so links and ./ paths are caught too.

## The algorithm

Each response function (a *state*) j has a response R_ij in every measured bin i and gets one weight w_j. With the data d_i and an optional fixed background b_i, the folded spectrum is f_i = sum_j R_ij w_j + b_i and each iteration is

    w_j  <-  w_j / (sum_i R_ij)  *  sum_i R_ij d_i / f_i

from a flat start scaled so that the folded sum is the data's. The weights stay positive and, without a background, the folded sum stays the data's. It stops after Iterations.Max, or when chi2 changes by less than Iterations.Tolerance (relative) from one iteration to the next, or when chi2/ndf reaches Iterations.Chi2Target ; the log says which. chi2 is Pearson's, (d - f)^2 / f over the bins with f > 0, and ndf the bins fitted less the number of states. Richardson-Lucy fits the noise more and more as it goes on : watch chi2_iter and weights_history, and stop at chi2/ndf about 1 (Chi2Target) when the weights start to oscillate.

## The config

Commented examples : `configs/Bayesian/matrix2d.yaml` (a 2D matrix) and `configs/Bayesian/list.yaml` (a list of TH1) ; the tests read both.

```yaml
Data: {File: run.root, Hist: total}          # a TH1 (the counts : not background subtracted)
Response:
  Mode: Matrix2D                             # a TH2, each y bin one response function (its x distribution)
  File: resp.root
  Hist: resp
Range: [50, 4000]                            # optional : the measured (x) bins used, by bin centre
ResponseRange: [100, 4000]                   # optional : the response functions used, by their tag
Normalize: true                              # optional (false) : each response scaled to a sum of 1
Iterations: {Max: 5000, Tolerance: 1.0e-6, Chi2Target: 1.0}   # Max 1000 and Tolerance 1e-6 by default
Background: {File: bkg.root, Hist: room}     # optional : fixed, added to the folded spectrum
Errors: {Replicas: 50, Seed: 12345}          # optional : errors from Poisson copies of the data (0 : none)
History: {Every: 10}                         # optional : keep the weights every N iterations
Output: unfold                               # the prefix : unfold.root and unfold.log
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

- **Tags** : for Matrix2D each state is tagged by its y bin : the index (the ROOT bin number), its centre (the tag) and its edges.
- **Binning** : every response must have the binning of the data (all edges compared) ; otherwise GenBayesUnfold refuses, naming both binnings and the first edge that differs. It does not rebin.
- **Range** cuts the measured bins of the data, the background and every response. **ResponseRange** selects the states by their tag (the y bin centre). An empty state, or one with no counts in Range, is left out and listed in the log.
- **Normalize** scales each response to a sum of 1 over its **whole** x range, before Range. A weight is then the counts that state puts in the data over its whole response (incident times its efficiency) ; the part outside Range is still part of it. Without Normalize the weights are in the units of the response : with a response per emitted (simulated) event, they are the incident counts. The factor is in the tree (norm).
- **Errors** : Richardson-Lucy gives no errors by itself. With Replicas N the data are Poisson sampled N times, each copy unfolded as the data were ; the errors are the spread of the weights and their covariance is kept (up to 2000 states).
- **History** : without Every the weights are kept at every iteration up to about 2 million values (states x iterations), thinned past it (the log says so) ; the first and the last iterations are always kept.
- A key GenBayesUnfold does not know is a warning (a misspelt Normalise is not used) ; a missing or wrong one is an error naming it and the file. The files are read from the current directory when not absolute.

## The output file

| name | what |
|---|---|
| data | the data in Range |
| background | the fixed background in Range (with Background) |
| response | the response functions as used (Range, ResponseRange, Normalize), x the measured axis, y the states |
| responses/R_<index> | each response times its weight : its part of the data |
| folded | their sum (with the background) : the fit of the data |
| chi2_bins | signed chi2 per bin, sign(d - f) (d - f)^2 / f : positive where the data are above the fit (it underpredicts), negative where below |
| chi2_iter | chi2 against iteration (TGraph, iteration 0 is the start) |
| weights_history | the weight of each state against iteration, one TH1 (W_<index>) per state in a THStack : `weights_history->Draw("nostack l")` |
| unfolded | the weights against the y axis (Matrix2D) or the state number with the tags as labels (List), the errors with Replicas |
| weights | TTree, one entry per state : index, tag, lo, hi (the y edges), norm, sum (in Range, after Normalize), weight, error |
| covariance | the covariance of the weights, by state number (with Replicas, up to 2000 states) |
| config | the yaml config as it was read (TNamed) |
| result | the iterations, why it stopped, chi2 and ndf (TNamed) |

## Speed

Single threaded. Each iteration costs about 2 x (bins x states) for the parts of the responses that are not 0 : 3950 bins x 1995 states took about 17 ms per iteration (1000 in 17.5 s) (Release build, measured on the development Mac ; no other machines timed).

## To come

The steps for each extension are in `bayesian/TODO.md`.

The core works on one measured vector made of segments, one per data spectrum, and each state has its response in every segment. Later versions will unfold several spectra together with shared weights (a state given as a TH1 and two TH2, ...), and a background with a free scale.
