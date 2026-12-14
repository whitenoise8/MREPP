# MREPP: Multi-Resolution Ensembles of Predictive Processes

R implementation of

> Bianco, N. and Klein, N. *Scalable and Robust Spatial Prediction via
> Multi-Resolution Ensembles of Predictive Processes.*

Gaussian-process (GP) prediction costs O(n³). Predictive processes (PPs)
reduce this by projecting the GP onto *m* ≪ *n* knots, but they need *m* to
grow with *n* to stay accurate. This package implements:

* **EPP** – an *Ensemble of Predictive Processes*: the domain is split by a
  **support-points-based Voronoi tessellation with overlap (SPVT)**, a PP with
  support-point knots is fitted in every region, and local predictions are
  patched together with localisation-kernel weights.
* **MREPP** – a *Multi-Resolution* ensemble: EPPs on coarse-to-fine partitions
  (from a single global PP to many small local GPs), mixed with resolution
  weights *p(l)* learned on a calibration set. Fine resolutions give
  accuracy, coarse ones give robustness to contaminated training data, and the
  weights choose between them automatically.
* Baselines: full GP and global PP with support points (Song, Dai &
  Genton, 2025).

## Installation

```r
# install.packages("devtools")
devtools::install_github("USERNAME/MREPP")
```

The package depends on [`support`](https://github.com/cran/support) (support
points, Mak & Joseph 2018), which is installed automatically from its GitHub
mirror through the `Remotes:` field. If that fails, install the copy shipped
in `deps/` (it needs a C++ compiler and the packages `Rcpp`, `RcppArmadillo`,
`BH` and `randtoolbox`):

```r
install.packages(c("Rcpp", "RcppArmadillo", "BH", "randtoolbox"))
install.packages("deps/support_0.1.6.tar.gz", repos = NULL, type = "source")
```

From a local clone, `devtools::install("path/to/MREPP")` or open
`MREPP.Rproj` in RStudio and use *Build › Install*. The other dependencies are
`deldir` and `FNN` (both on CRAN); `GpGp` is suggested for parameter
estimation.

## Quick start

```r
library(MREPP)

# Simulated Matérn GP on [-3, 3]^2, 1% of training data contaminated
d <- simulate_gp_data(n = 3000, n_test = 500, outlier_frac = 0.01, seed = 1)

# Covariance parameters theta = c(sigma2, range, tau2, nu)
theta <- d$theta   # for real data: theta_from_gpgp(GpGp::fit_model(...))

# Coarse-to-fine resolutions: K_l = n^alpha_l regions, m_l support points each
res <- default_resolutions(3000, alpha = c(0, 0.2, 0.4, 0.5), mmax = 100)

fit <- mrepp(d$y, d$locs, d$newlocs, theta, K = res$K, m = res$m)
fit                                # weights p(l), runtime
head(as.data.frame(fit))           # mean, sd, lower, upper
score_predictions(d$y_test, fit)   # RMSE, MAE, CRPS, LPS, coverage, ...
```

`test.R` contains a complete simulated example comparing GP, PP, EPP and
MREPP with and without contamination, a comparison of the two patching
kernels and a parallel run (about a minute). On one
replicate with *n* = 3000:

| data          | method | RMSE  | LPS   | 90% coverage | interval score | time (s) |
|---------------|--------|-------|-------|--------------|----------------|----------|
| clean         | GP     | 0.616 | 0.932 | 0.88         | 2.62           | 5.5      |
| clean         | MREPP  | 0.616 | 0.937 | 0.89         | 2.64           | 1.4      |
| 1% outliers   | GP     | 0.754 | 1.215 | 0.84         | 3.55           | 5.6      |
| 1% outliers   | MREPP  | 0.749 | 1.100 | 0.93         | 3.15           | 1.2      |

With contamination, MREPP moves weight to the coarsest resolution
(p = 0.35, 0.02, 0, 0.63 instead of 0, 0, 0.70, 0.30 on clean data).

## Main functions

| function | what it does |
|---|---|
| `mrepp()` | Multi-resolution ensemble of PPs (Definition 3, Algorithm D.2) |
| `epp()` | Ensemble of PPs on one SPVT partition (Definition 1) |
| `spvt()` | Support-points-based Voronoi tessellation with overlap (Algorithm D.1); `plot()` method |
| `pp()` | Global PP with support-point knots |
| `gp_full()` | Exact GP prediction |
| `default_resolutions()` | `K` and `m` sequences used in the paper |
| `score_predictions()` | RMSE, MAE, CRPS, LPS, coverage, width, interval score |
| `simulate_gp_data()` | Simulated data, optionally contaminated |
| `matern_cov()`, `check_theta()`, `theta_from_gpgp()` | Covariance utilities |
| `anom1962` | Precipitation anomalies dataset (Section 5.2) |

All predictors return a `"spatial_prediction"` object with the predictive
`mean`, `sd` (nugget included), interval bounds `lower`/`upper` and the
`runtime` (partitioning, calibration, prediction, total). `mrepp()`
additionally returns the resolution `weights`, the predictive mean of every
resolution (`resolution_mean`), the per-resolution calibration MSE and a
description of the resolutions.

## Tuning

* **`theta = c(sigma2, range, tau2, nu)`** – parameters of a zero-mean Matérn
  GP with nugget, kept fixed by all methods. Centre `y` first. Estimate theta
  e.g. with `GpGp::fit_model(y, locs, NULL, "matern_isotropic")` and convert it
  with `theta_from_gpgp()`.
* **`K`, `m`** – number of regions and support points per region for each
  resolution, coarse to fine. `default_resolutions(n, alpha, mmax)` sets
  `K_l = n^alpha_l` and `m_l = min(mmax, 0.5 n / K_l)`. The paper recommends
  many resolutions (large *L*) for stability and `mmax` small relative to *n*
  for robustness (the real-data examples use 20 for n = 1000–3000, 100 for
  n = 7000 and 200 for n ≥ 150,000).
* **`full_gp_max`** (default 250) – regions with at most this many points use
  a local full GP instead of a PP; with `full_gp_finest = TRUE` the finest
  resolution always does.
* **`overlap`** (default 0.1) – the buffer around each Voronoi cell is
  `0.05 × overlap × diagonal of the bounding box`.
* **`kernel`** – how local predictions are patched within a resolution,
  with weights π_k(s) ∝ K(s, u_k) 1{s ∈ S_k}:
  * `"hard"` (default): K(s, u_k) = exp(−‖s − u_k‖² / (2 eps)), `eps = 10`.
    The truncation to S_k lets the predictive mean **jump** at region
    boundaries (no continuity). This is the kernel used for the paper's
    experiments.
  * `"smooth"`: the kernel of Section 3.1,
    K(s, u_k) = exp(−‖s − u_k‖² / dist(s, ∂S_k)²), which vanishes on the
    region boundary, so the predictive mean is **continuous**. The transition
    happens inside the overlap, so combine it with a larger `overlap`
    (e.g. 1) for gentle transitions.
* **`calib_frac`** (default 0.2) – fraction of the data held out to learn
  *p(l)*.

## Parallel computation

`epp()` and `mrepp()` run in parallel with `cores > 1`:

```r
RNGkind("L'Ecuyer-CMRG"); set.seed(1)   # reproducible parallel random numbers
fit <- mrepp(y, locs, newlocs, theta, K = res$K, m = res$m, cores = 8)
```

The SPVT partitions of all resolutions are built in parallel, then the
support points of every region (of all resolutions together), the
calibration fits and the local predictions are spread over the workers. On
Linux/macOS forked processes are used; on Windows a socket cluster (the
package must be installed, not only loaded with `devtools::load_all()`).
Computing support points dominates the runtime. Note that
`support::sp()` itself uses OpenMP threads on all cores of the machine when
called from a single R process, so `cores = 1` is single-process but not
necessarily single-threaded. Inside parallel workers `sp()` runs
single-threaded to avoid oversubscription. Runs with `cores > 1` differ from
`cores = 1` runs only through the random choice of support points.

## Reproducing the real-data example

```r
file.edit(system.file("scripts", "anomalies_example.R", package = "MREPP"))
```

runs GP, PP, EPP and MREPP on the `anom1962` data (Table 4, Anomalies).

## Implementation notes

* SPVT regions are computed exactly: a location belongs to region *k* when its
  distance to the Voronoi cell of support point *u_k* is at most δ. This gives
  the same regions as buffering the cells with `sf` but without the
  `sf`/GDAL dependency.
* The predictive distribution is summarised by the mean and variance of the
  mixture in Definitions 1 and 3. Intervals are the Gaussian central (HPD)
  intervals with that mean and variance; use `nsim` to also get predictive
  draws.
* Regions whose finest-level knots are all their observations use direct
  kriging (Cholesky of `C + tau2 I`) rather than the Woodbury form, which is
  mathematically identical and numerically better conditioned.

## Repository structure

```
R/                      package functions
man/                    documentation (generated with roxygen2)
data/anom1962.rda       Anomalies dataset
inst/scripts/           real-data example
tests/testthat/         unit tests
test.R                  simulated example
deps/                   source of the 'support' package (fallback install)
```

## Citation

```bibtex
@article{BiancoKlein_MREPP,
  title  = {Scalable and Robust Spatial Prediction via Multi-Resolution
            Ensembles of Predictive Processes},
  author = {Bianco, Nicolas and Klein, Nadja},
  year   = {2026}
}
```

## License

GPL (>= 3).
