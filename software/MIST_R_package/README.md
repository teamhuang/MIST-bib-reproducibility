# MIST

<!-- badges: start -->
[![R-CMD-check](https://github.com/huang662/MIST/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/huang662/MIST/actions/workflows/R-CMD-check.yaml)
<!-- badges: end -->

Prior-aware effect size estimation for ultra-low-replicate RNA-seq.

MIST is a framework that combines informative-prior shrinkage with a prior
quality assessment step.  The shrinkage component fuses Negative-Binomial
maximum-likelihood estimates from the data with a pre-computed external
expression-atlas prior via a Wasserstein-2 barycenter of the corresponding
Gaussian approximations to $(\log_2\mathrm{FC}, \log\phi)$.  The prior quality
assessment step computes an *alignment score* between the prior and pilot data
that indicates whether prior-informed shrinkage is likely to improve effect-size
estimates.

## Installation

```r
# install.packages("devtools")
devtools::install_github("huang662/MIST")
```

## Quick start

```r
library(MIST)

# Toy data: 1,000 genes × 4 samples (2 vs 2)
set.seed(42)
counts <- matrix(rpois(4000, lambda = 50), nrow = 1000)
design <- c(0L, 0L, 1L, 1L)
gene_ids <- paste0("Gene_", seq_len(1000))

# Optional: load an external prior built from an expression atlas
# prior_path <- "path/to/atlas_prior.csv"
# atlas <- load_atlas_csv(prior_path, gene_ids)

res <- mist(counts, design, gene_names = gene_ids)
head(res)
plot(res)
```

The returned object is a `MISTResults` data frame with columns `baseMean`,
`log2FoldChange`, `lfcSE`, `stat`, `pvalue`, `padj`, `alpha`, `log_phi`.

## Reference

See the accompanying manuscript for full method details and benchmark results.

## License

MIT + file LICENSE
