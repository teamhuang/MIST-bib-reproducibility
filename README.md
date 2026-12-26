# MIST reproducibility release

Public repository: https://github.com/teamhuang/MIST-bib-reproducibility

This release accompanies the BIB submission package for MIST, an alignment-guided prior-transfer workflow for effect-size estimation in ultra-low-replicate RNA-seq.

## Locked estimator

The released R implementation and the manuscript use the same shrinkage rule:

`d_g = |theta_hat_g - mu_prior_g| / sqrt(se_g^2 + var_prior_g)`

`w_g = alpha * min(1, (tau / max(d_g, 1e-6))^p)`

`theta_tilde_g = (1 - w_g) * theta_hat_g + w_g * mu_prior_g`

The package reports the mixture-scale quantity `(1-w_g)*se_g^2 + w_g*var_prior_g` for the output standard error. This is not claimed to be a calibrated sampling variance.

## What can be reproduced

- Saved-output summaries for TCGA BRCA, GSE183947, GTEx BLOOD to GSE152418, and the 10-split SEQC archive.
- The figures and tables supplied with the manuscript.
- The R package implementation and its locked formula.

## What cannot be claimed as a complete rerun

The present archive does not contain every original raw-count fitting log, the complete TCGA held-out sample-ID manifest, or a verified 36-LTO/92-spike-in generation record. The saved-output analyses are therefore reproducible reanalyses of frozen outputs, not an end-to-end rerun of every original raw-read pipeline.

## Suggested execution

1. Install R >= 4.0 and the dependencies in `software/MIST_R_package/DESCRIPTION`.
2. Install the package with `R CMD INSTALL software/MIST_R_package`.
3. Run `python reproduce_frozen_results.py` from this release directory to inspect the frozen CSV summaries.
4. Compare generated summaries with `analysis/trial_summary.csv` and `analysis/seqc_recomputed_split_metrics.csv`.

## Public release checklist

The repository URL above is the permanent public release location. Preserve the SHA256 manifest in `checksums.sha256` when creating tagged releases.
