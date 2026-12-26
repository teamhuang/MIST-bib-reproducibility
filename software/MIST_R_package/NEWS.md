# MIST 1.0.0

* Released: 2026-07-10

## Major changes

* Initial public release of the MIST R package.
* Implements the four-stage MIST workflow: NB-Wald estimation, prior
  loading and alignment assessment, adaptive shrinkage via the
  Wasserstein-2 barycenter, and output with the alignment score as a
  usage guideline.
* High-performance C++ kernels (Rcpp + RcppArmadillo) for NB MLE, the
  SPD geometric mean, the Higham nearest-SPD correction, the
  Wasserstein-2 barycenter (fixed-point iteration), and the adaptive
  alpha rule.
* Compatible with R 4.0.0 and later.
