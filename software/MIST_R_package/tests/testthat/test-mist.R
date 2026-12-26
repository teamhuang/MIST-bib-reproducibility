context("mist workflow")

test_that("mist() returns a valid MISTResults object on toy data", {
    set.seed(42)
    counts <- matrix(rpois(4000, lambda = 50), nrow = 1000)
    design <- c(0L, 0L, 1L, 1L)
    gene_names <- paste0("Gene_", seq_len(1000))
    res <- mist(counts, design, gene_names = gene_names)

    expect_s3_class(res, "MISTResults")
    expect_equal(nrow(res), 1000)
    expect_true(all(c("gene", "baseMean", "log2FoldChange", "lfcSE",
                      "stat", "pvalue", "padj", "alpha", "log_phi",
                      "converged", "weight") %in% colnames(res)))
    expect_true(is.finite(attr(res, "alignment_score")))
    expect_true(is.finite(attr(res, "alpha")))
    expect_true(all(is.finite(res$log2FoldChange[res$converged])))
})

test_that("alignment_score() returns sensible values on random data", {
    set.seed(7)
    G <- 200
    prior <- data.frame(
        gene = paste0("Gene_", 1:G),
        mu_prior = rnorm(G),
        var_prior = runif(G, 0.5, 2)
    )
    log2fc_raw <- prior$mu_prior + rnorm(G, sd = 0.3)
    se_log2fc <- rep(0.1, G)
    out <- alignment_score(prior, prior$gene, log2fc_raw, se_log2fc)
    expect_named(out, c("alignment_score", "mu_prior", "var_prior"))
    expect_gt(out$alignment_score, 0.5)
    expect_lt(out$alignment_score, 1.0)
})

test_that("load_atlas_csv() validates required columns", {
    tmp <- tempfile(fileext = ".csv")
    write.csv(data.frame(
        gene = paste0("Gene_", 1:10),
        mu_prior = rnorm(10),
        var_prior = runif(10, 0.5, 2)
    ), tmp, row.names = FALSE)
    df <- load_atlas_csv(tmp)
    expect_s3_class(df, "data.frame")
    expect_true(all(c("gene", "mu_prior", "var_prior") %in% colnames(df)))
})

test_that("adaptive alpha rule fires correctly", {
    set.seed(1)
    G <- 100
    counts <- matrix(rpois(2 * G, lambda = 50), nrow = G)
    design <- c(0L, 1L)
    res_high <- mist(counts, design,
                     gene_names = paste0("Gene_", 1:G),
                     alpha = 0.9)
    res_low  <- mist(counts, design,
                     gene_names = paste0("Gene_", 1:G),
                     alpha = 0.5)
    expect_equal(unique(res_high$alpha), 0.9)
    expect_equal(unique(res_low$alpha),  0.5)
})
