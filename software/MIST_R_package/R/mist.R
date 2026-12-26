#' Prior-aware effect size estimation for ultra-low-replicate RNA-seq
#'
#' High-level wrapper implementing the four-stage MIST workflow:
#' (1) compute NB-Wald logFC estimates and standard errors from count data;
#' (2) load pre-computed atlas prior parameters and assess prior-target alignment;
#' (3) shrink logFC estimates toward the prior with automatic per-gene down-weighting;
#' (4) output shrunk estimates with the alignment score as a usage guideline.
#'
#' @param counts Integer matrix (G x S) of raw RNA-seq counts.
#' @param design Integer vector of length S, treatment indicator (0 = control, 1 = treatment).
#' @param prior Optional data frame with prior parameters.  See \code{\link{load_atlas_csv}}.
#' @param gene_names Optional character vector of length G, gene identifiers.
#' @param alpha Numeric scalar in (0, 1), prior mixing weight.  If \code{NULL} (default),
#'   an adaptive rule is used: \code{alpha = 0.9} when alignment > 0.7, \code{alpha = 0.5}
#'   otherwise.
#' @param tau Numeric scalar, down-weighting threshold on the standardized
#'   prior-deviation distance d_g (default 2.0).
#' @param p Integer, penalty order for down-weighting: 1 = linear, 2 = quadratic (default 1).
#' @param adjust_method Character, multiple-testing correction passed to
#'   \code{\link[stats]{p.adjust}} (default \code{"BH"}).
#'
#' @return An object of class \code{MISTResults} (a data frame) with the columns
#'   \code{gene}, \code{baseMean}, \code{log2FoldChange}, \code{lfcSE}, \code{stat},
#'   \code{pvalue}, \code{padj}, \code{alpha}, \code{log_phi}, \code{converged},
#'   \code{weight} and an attribute \code{alignment_score}.
#'
#' @examples
#' set.seed(42)
#' counts <- matrix(rpois(4000, lambda = 50), nrow = 1000)
#' design <- c(0L, 0L, 1L, 1L)
#' res <- mist(counts, design, gene_names = paste0("Gene_", 1:1000))
#' head(res)
#'
#' @export
mist <- function(counts,
                 design,
                 prior = NULL,
                 gene_names = NULL,
                 alpha = NULL,
                 tau = 2.0,
                 p = 1L,
                 adjust_method = "BH") {

    counts <- as.matrix(counts)
    storage.mode(counts) <- "double"
    G <- nrow(counts)
    S <- ncol(counts)

    if (length(design) != S) {
        stop("design must have length equal to ncol(counts).")
    }

    if (is.null(gene_names)) {
        gene_names <- paste0("Gene_", seq_len(G))
    }

    # --- Stage 1: NB-Wald estimation ---
    nb_fit <- nb_mle_fisher_rcpp(counts, as.integer(design))

    base_mean <- rowMeans(counts + 0.5)
    log2fc_raw <- nb_fit$beta / log(2)        # convert natural log to log2
    se_log2fc  <- nb_fit$se  / log(2)

    # --- Stage 2: prior quality assessment ---
    if (!is.null(prior)) {
        prior_aligned <- align_prior(prior, gene_names, log2fc_raw, se_log2fc)
        alignment_score <- prior_aligned$alignment_score
        mu_prior     <- prior_aligned$mu_prior
        var_prior    <- prior_aligned$var_prior
    } else {
        alignment_score <- 0.0
        mu_prior  <- rep(0.0, G)
        var_prior <- rep(1.0, G)
    }

    # Adaptive alpha rule
    if (is.null(alpha)) {
        alpha <- if (alignment_score > 0.7) 0.9 else 0.5
    }

    # --- Stage 3: locked MIST shrinkage formula ---
    # d_g = |theta_hat - mu_prior| / sqrt(se^2 + var_prior)
    # w_g = alpha * min{1, (tau / max(d_g, 1e-6))^p}
    # This is the formula used for all reported saved-output analyses.
    d_g <- abs(log2fc_raw - mu_prior) / sqrt(se_log2fc^2 + var_prior)
    w_g <- alpha * pmin(1.0, (tau / pmax(d_g, 1e-6))^p)
    log2fc_shrunk <- (1 - w_g) * log2fc_raw + w_g * mu_prior

    # mixture variance (recommended default for p-values)
    post_var <- (1 - w_g) * se_log2fc^2 + w_g * var_prior
    post_se  <- sqrt(pmax(post_var, 1e-12))

    stat <- log2fc_shrunk / post_se
    pvalue <- 2 * stats::pt(-abs(stat), df = 4)
    pvalue[!nb_fit$converged] <- NA_real_
    padj <- stats::p.adjust(pvalue, method = adjust_method)

    out <- data.frame(
        gene            = gene_names,
        baseMean        = base_mean,
        log2FoldChange  = log2fc_shrunk,
        lfcSE           = post_se,
        stat            = stat,
        pvalue          = pvalue,
        padj            = padj,
        alpha           = rep(alpha, G),
        log_phi         = nb_fit$log_phi,
        converged       = nb_fit$converged,
        weight          = w_g,
        stringsAsFactors = FALSE
    )
    rownames(out) <- gene_names
    attr(out, "alignment_score") <- alignment_score
    attr(out, "alpha")           <- alpha
    class(out) <- c("MISTResults", "data.frame")
    out
}

#' Prior quality assessment (alignment score)
#'
#' Compute the alignment score between a pre-computed external expression
#' atlas prior and pilot NB-Wald estimates.  The score is the Spearman
#' correlation between prior mean and pilot log2FC, weighted by inverse
#' standard error.
#'
#' @param prior Data frame with at least the columns \code{gene},
#'   \code{mu_prior} (mean log2FC in atlas) and \code{var_prior} (variance).
#' @param gene_names Character vector of length G, gene identifiers (pilot data).
#' @param log2fc_raw Numeric vector of length G, pilot NB-Wald log2FC.
#' @param se_log2fc Numeric vector of length G, pilot NB-Wald standard errors.
#'
#' @return A list with elements \code{alignment_score} (scalar) and
#'   \code{mu_prior}, \code{var_prior} (numeric vectors of length G aligned
#'   to \code{gene_names}; missing genes receive zero-mean, unit-variance
#'   defaults).
#'
#' @export
alignment_score <- function(prior, gene_names, log2fc_raw, se_log2fc) {
    align_prior(prior, gene_names, log2fc_raw, se_log2fc)
}

# internal
align_prior <- function(prior, gene_names, log2fc_raw, se_log2fc) {
    required <- c("gene", "mu_prior", "var_prior")
    missing_cols <- setdiff(required, colnames(prior))
    if (length(missing_cols) > 0) {
        stop("prior is missing required columns: ",
             paste(missing_cols, collapse = ", "))
    }
    G <- length(gene_names)

    prior_idx <- match(gene_names, prior$gene)
    mu_prior  <- ifelse(is.na(prior_idx), 0.0, prior$mu_prior[prior_idx])
    var_prior <- ifelse(is.na(prior_idx), 1.0, prior$var_prior[prior_idx])

    w <- 1.0 / pmax(se_log2fc, 1e-3)^2
    common <- is.finite(log2fc_raw) & is.finite(mu_prior) & w > 0
    if (sum(common) < 5) {
        rho <- 0.0
    } else {
        suppressWarnings({
            cor_val <- stats::cor(log2fc_raw[common], mu_prior[common],
                                   method = "spearman", use = "complete.obs")
        })
        rho <- ifelse(is.na(cor_val), 0.0, cor_val)
    }
    list(alignment_score = as.numeric(rho),
         mu_prior  = mu_prior,
         var_prior = var_prior)
}

#' Load atlas prior from a CSV file
#'
#' Read a CSV file containing atlas-derived prior parameters into a
#' data frame suitable for use as the \code{prior} argument of
#' \code{\link{mist}}.
#'
#' @param path Character, file path.  The file must contain the columns
#'   \code{gene}, \code{mu_prior} and \code{var_prior}.
#'
#' @return A data frame.
#'
#' @export
load_atlas_csv <- function(path) {
    df <- read.csv(path, stringsAsFactors = FALSE)
    required <- c("gene", "mu_prior", "var_prior")
    missing_cols <- setdiff(required, colnames(df))
    if (length(missing_cols) > 0) {
        stop("Atlas CSV is missing required columns: ",
             paste(missing_cols, collapse = ", "))
    }
    df
}

#' Print a MISTResults object
#'
#' @param x A \code{MISTResults} object.
#' @param ... Additional arguments (currently unused).
#'
#' @return The input \code{x}, invisibly.
#' @export
print.MISTResults <- function(x, ...) {
    cat("MIST results\n")
    cat("  alignment score :", attr(x, "alignment_score"), "\n")
    cat("  alpha (used)    :", attr(x, "alpha"), "\n")
    cat("  genes           :", nrow(x), "\n")
    cat("  converged       :", sum(x$converged, na.rm = TRUE), "/",
        sum(!is.na(x$converged)), "\n")
    cat("  significant     :", sum(x$padj < 0.05, na.rm = TRUE), "at FDR < 0.05\n")
    invisible(x)
}

#' Summarise a MISTResults object
#'
#' @param object A \code{MISTResults} object.
#' @param ... Additional arguments (currently unused).
#'
#' @return A data frame with one row per gene.
#' @export
summary.MISTResults <- function(object, ...) {
    cat("MIST results summary\n\n")
    cat(sprintf("Alignment score: %.3f\n", attr(object, "alignment_score")))
    cat(sprintf("Alpha used     : %.3f\n", attr(object, "alpha")))
    cat(sprintf("Genes          : %d\n", nrow(object)))
    cat(sprintf("Converged      : %d / %d\n",
                sum(object$converged, na.rm = TRUE),
                sum(!is.na(object$converged))))
    n_sig <- sum(object$padj < 0.05, na.rm = TRUE)
    cat(sprintf("Significant    : %d (FDR < 0.05)\n", n_sig))
    invisible(object)
}

#' Plot a MISTResults object (MA-style scatter)
#'
#' @param x A \code{MISTResults} object.
#' @param ... Additional arguments passed to \code{plot}.
#'
#' @return A plot is drawn on the current device.
#' @export
plot.MISTResults <- function(x, ...) {
    oldpar <- graphics::par(mar = c(4, 4, 2, 1))
    on.exit(graphics::par(oldpar))

    graphics::plot(x$baseMean, x$log2FoldChange,
                   log = "x", pch = 16, cex = 0.4,
                   col = ifelse(x$padj < 0.05, "#E64B35", "#999999"),
                   xlab = "Mean normalized count", ylab = "log2 fold change (MIST)",
                   main = sprintf("MIST (alignment = %.2f, alpha = %.2f)",
                                  attr(x, "alignment_score"), attr(x, "alpha")),
                   ...)
    graphics::abline(h = 0, lty = 2, col = "gray40")
    invisible(NULL)
}
