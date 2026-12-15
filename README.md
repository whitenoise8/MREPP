# MREPP: Multi-Resolution Ensembles of Predictive Processes

R implementation of

> Bianco, N. and Klein, N. *Scalable and Robust Spatial Prediction via
> Multi-Resolution Ensembles of Predictive Processes.* [arXiv:2603.19977](https://arxiv.org/abs/2603.19977).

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
install.packages("devtools")
devtools::install_github("whitenoise8/MREPP")
```

The package depends on [`support`](https://github.com/cran/support) 


## Issues and contact

Please open an issue on GitHub, or write to *nicolas.bianco@kit.edu*.
