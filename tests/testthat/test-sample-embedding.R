## Sample-level embedding from Milo neighbourhood counts.
##
## The pure layer (residuals -> coordinates) is tested on synthetic matrices so
## it does not need miloR; the wrapper is tested against a real, small Milo
## object.

test_that("sample residuals keep shape and dimnames", {
    counts <- matrix(
        c(10, 12, 8, 11, 9, 10,
          20, 18, 22, 19, 21, 20,
          5, 4, 6, 5, 7, 6),
        nrow = 3, byrow = TRUE,
        dimnames = list(paste0("n", 1:3), paste0("s", 1:6))
    )

    for (norm in c("chi_square", "log_cpm")) {
        res <- sclet_sample_residuals(counts, normalization = norm)
        expect_equal(dim(res), dim(counts))
        expect_identical(rownames(res), rownames(counts))
        expect_identical(colnames(res), colnames(counts))
        expect_false(anyNA(res))
        expect_identical(attr(res, "normalization"), norm)
        # The guard against a non-finite residual poisoning the whole
        # embedding reports how many rows it dropped, so a silent NaN cannot
        # hide behind a finite-looking PCA.
        expect_identical(attr(res, "n_dropped_nonfinite"), 0L)
    }
})

test_that("log_cpm residual is centred per neighbourhood", {
    counts <- matrix(
        c(10, 12, 8, 11, 9, 10,
          20, 18, 22, 19, 21, 20),
        nrow = 2, byrow = TRUE,
        dimnames = list(paste0("n", 1:2), paste0("s", 1:6))
    )
    res <- sclet_sample_residuals(counts, normalization = "log_cpm")
    expect_equal(unname(rowMeans(res)), c(0, 0), tolerance = 1e-10)
})

test_that("empty neighbourhoods are dropped and counted", {
    counts <- matrix(
        c(0, 0, 0, 0, 0, 0,
          10, 12, 8, 11, 9, 10,
          20, 18, 22, 19, 21, 20),
        nrow = 3, byrow = TRUE,
        dimnames = list(paste0("n", 1:3), paste0("s", 1:6))
    )
    res <- sclet_sample_residuals(counts, normalization = "chi_square")
    expect_equal(nrow(res), 2L)
    expect_identical(attr(res, "n_dropped_empty"), 1L)
    expect_false("n1" %in% rownames(res))
})

test_that("nb residual needs edgeR and signals the alternative", {
    skip_if_not_installed("edgeR")
    counts <- matrix(
        c(10, 11, 9, 10, 12, 10,
          30, 32, 28, 30, 31, 29,
          4, 5, 3, 4, 5, 4),
        nrow = 3, byrow = TRUE,
        dimnames = list(paste0("n", 1:3), paste0("s", 1:6))
    )
    res <- sclet_sample_residuals(counts, normalization = "nb_residual")
    expect_equal(dim(res), dim(counts))
    expect_false(anyNA(res))
    expect_true(all(is.finite(res)))
})

test_that("nb residual does not turn a pure depth difference into structure", {
    skip_if_not_installed("edgeR")
    # Same composition in every sample; sample 6 simply has twice the cells.
    base <- matrix(
        c(10, 12, 8, 11, 9, 20,
          20, 18, 22, 19, 21, 40,
          6, 5, 7, 6, 8, 12),
        nrow = 3, byrow = TRUE,
        dimnames = list(paste0("n", 1:3), paste0("s", 1:6))
    )
    res <- sclet_sample_residuals(base, normalization = "nb_residual")
    expect_lt(max(abs(res)), 1.5)
})

test_that("residuals reject bad input", {
    counts <- matrix(1:6, nrow = 2,
        dimnames = list(paste0("n", 1:2), paste0("s", 1:3)))
    expect_error(sclet_sample_residuals(counts, normalization = "nope"),
        "Unknown `normalization`")
    expect_error(sclet_sample_residuals(counts[, 1:2, drop = FALSE]),
        "at least 3 samples")
    expect_error(sclet_sample_residuals(counts * -1),
        "non-negative")
})

test_that("adjust regresses a sample-level covariate out", {
    counts <- matrix(
        c(10, 12, 8, 11, 9, 10,
          20, 18, 22, 19, 21, 20,
          5, 4, 6, 5, 7, 6),
        nrow = 3, byrow = TRUE,
        dimnames = list(paste0("n", 1:3), paste0("s", 1:6))
    )
    res <- sclet_sample_residuals(counts, normalization = "log_cpm")
    # A covariate that reproduces one row exactly must remove that row.
    adjust <- data.frame(depth = res[1, ])
    out <- sclet_adjust_sample_residuals(res, adjust)
    expect_equal(unname(out[1, ]), rep(0, 6), tolerance = 1e-8)
    expect_equal(dim(out), dim(res))
    expect_identical(colnames(out), colnames(res))

    expect_identical(sclet_adjust_sample_residuals(res, NULL), res)
    expect_error(sclet_adjust_sample_residuals(res, data.frame(x = 1:3)),
        "one row per sample")
})

test_that("coordinates are named and capped at n_samples - 1", {
    res <- matrix(rnorm(30), nrow = 5, dimnames = list(
        paste0("n", 1:5), paste0("s", 1:6)
    ))
    out <- sclet_sample_coordinates(res, method = "pca", ncomponents = 10L)
    expect_equal(nrow(out$coordinates), 6L)
    expect_equal(ncol(out$coordinates), 5L)
    expect_identical(colnames(out$coordinates), paste0("PC", 1:5))
    expect_lte(sum(out$variance_explained), 1 + 1e-8)
    expect_error(sclet_sample_coordinates(res, method = "nope"),
        "Unknown `method`")
})

test_that("RunSampleEmbedding records the embedding and the design", {
    skip_if_not_installed("miloR")
    skip_if_not_installed("edgeR")

    set.seed(42)
    n_per <- 60L
    samples <- paste0("s", 1:6)
    sce <- scuttle::mockSCE(ncells = n_per * length(samples), ngenes = 200)
    SummarizedExperiment::colData(sce)$sample <- rep(samples, each = n_per)
    SummarizedExperiment::colData(sce)$condition <-
        rep(c("a", "b"), each = n_per * 3)
    sce <- scater::logNormCounts(sce)
    sce <- scater::runPCA(sce, ncomponents = 10)

    milo <- miloR::Milo(sce)
    milo <- miloR::buildGraph(milo, k = 10, d = 10)
    milo <- miloR::makeNhoods(milo, prop = 0.3, k = 10, d = 10)
    milo <- miloR::countCells(milo,
        meta.data = data.frame(SummarizedExperiment::colData(milo)),
        samples = "sample")
    counts <- miloR::nhoodCounts(milo)

    out <- RunSampleEmbedding(sce, milo = milo, sample_col = "sample")

    expect_true(has_sample_embedding(out))
    record <- get_sample_embedding(out)
    expect_identical(record$method, "miloR::nhoodCounts/pca")

    embedding <- record$artifacts$embedding
    expect_equal(nrow(embedding), ncol(counts))
    expect_identical(embedding$sample, colnames(counts))
    expect_identical(rownames(record$artifacts$sample_design), colnames(counts))
    expect_equal(record$summary$n_samples, ncol(counts))
    expect_equal(record$summary$n_components,
        ncol(embedding) - 1L)
    expect_identical(record$params$normalization, "nb_residual")

    expect_identical(
        get_sample_embedding(out, element = "artifacts")$embedding,
        embedding
    )
})

test_that("RunSampleEmbedding compares normalisations on one matrix", {
    skip_if_not_installed("miloR")
    skip_if_not_installed("edgeR")

    set.seed(7)
    n_per <- 50L
    samples <- paste0("s", 1:5)
    sce <- scuttle::mockSCE(ncells = n_per * length(samples), ngenes = 150)
    SummarizedExperiment::colData(sce)$sample <- rep(samples, each = n_per)
    sce <- scater::logNormCounts(sce)
    sce <- scater::runPCA(sce, ncomponents = 8)

    milo <- miloR::Milo(sce)
    milo <- miloR::buildGraph(milo, k = 8, d = 8)
    milo <- miloR::makeNhoods(milo, prop = 0.3, k = 8, d = 8)
    milo <- miloR::countCells(milo,
        meta.data = data.frame(SummarizedExperiment::colData(milo)),
        samples = "sample")

    for (norm in c("nb_residual", "log_cpm", "chi_square")) {
        out <- RunSampleEmbedding(sce, milo = milo, sample_col = "sample",
            normalization = norm)
        embedding <- get_sample_embedding(out)$artifacts$embedding
        expect_equal(nrow(embedding), 5L)
        expect_identical(
            get_sample_embedding(out)$params$normalization, norm
        )
    }
})

test_that("RunSampleEmbedding refuses what it cannot honour", {
    sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
    expect_error(RunSampleEmbedding(sce, milo = NULL),
        "No neighbourhood counts available")
    expect_error(RunSampleEmbedding(list(), milo = NULL),
        "must be a SingleCellExperiment")
})

test_that("neighbourhood counts stored by RunMilo are enough", {
    # The AI layer and any caller holding only the SCE take this path, so the
    # read side is pinned without a Milo object in hand.
    sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
    samples <- paste0("s", 1:4)
    SummarizedExperiment::colData(sce)$sample <- rep(samples, each = 5)
    counts <- matrix(
        c(10, 12, 8, 11,
          20, 18, 22, 19,
          5, 4, 6, 5),
        nrow = 3, byrow = TRUE,
        dimnames = list(paste0("n", 1:3), samples)
    )
    sce <- sclet_set_analysis_state(
        object = sce, type = "milo", id = "milo",
        method = "miloR",
        inputs = list(sample_col = "sample"),
        artifacts = list(nhood_counts = counts)
    )
    out <- RunSampleEmbedding(sce)
    expect_true(has_sample_embedding(out))
    expect_equal(nrow(get_sample_embedding(out)$artifacts$embedding), 4L)
})

## --- stability ---------------------------------------------------------

# A tiny Milo object, built once per file where a test needs one.
test_milo_fixture <- function(seed = 42, n_per = 60L, n_samples = 6L) {
    set.seed(seed)
    samples <- paste0("s", seq_len(n_samples))
    sce <- scuttle::mockSCE(ncells = n_per * n_samples, ngenes = 200)
    SummarizedExperiment::colData(sce)$sample <- rep(samples, each = n_per)
    SummarizedExperiment::colData(sce)$condition <-
        rep(rep(c("a", "b"), length.out = n_samples), each = n_per)
    sce <- scater::logNormCounts(sce)
    sce <- scater::runPCA(sce, ncomponents = 10)

    milo <- miloR::Milo(sce)
    milo <- miloR::buildGraph(milo, k = 10, d = 10)
    milo <- miloR::makeNhoods(milo, prop = 0.3, k = 10, d = 10)
    milo <- miloR::countCells(milo,
        meta.data = data.frame(SummarizedExperiment::colData(milo)),
        samples = "sample")
    list(sce = sce, milo = milo)
}

test_that("distance correlation is rotation invariant and bounded", {
    set.seed(1)
    a <- matrix(rnorm(24), nrow = 6)
    b <- a[, c(3, 1, 2, 4)]  # same geometry, permuted axes
    expect_equal(sclet_embedding_distance_correlation(a, b), 1, tolerance = 1e-10)

    scaled <- a * 3 + 5
    expect_equal(sclet_embedding_distance_correlation(a, scaled), 1,
        tolerance = 1e-10)

    unrelated <- matrix(rnorm(24), nrow = 6)
    expect_lt(abs(sclet_embedding_distance_correlation(a, unrelated)), 0.9)

    expect_true(is.na(sclet_embedding_distance_correlation(
        matrix(1:2, nrow = 2), matrix(3:4, nrow = 2)
    )))
})

test_that("RunSampleEmbeddingStability records one row per run", {
    skip_if_not_installed("miloR")
    skip_if_not_installed("edgeR")

    fx <- test_milo_fixture()
    out <- RunSampleEmbeddingStability(fx$sce, milo = fx$milo,
        sample_col = "sample", seeds = c(11, 22, 33))

    expect_true(has_sample_embedding_stability(out))
    record <- get_sample_embedding_stability(out)
    runs <- record$artifacts$runs

    expect_equal(nrow(runs), 3L)
    expect_identical(runs$seed, c(11L, 22L, 33L))
    expect_identical(runs$n_significant, rep(NA_integer_, 3L))
    expect_true(all(runs$distance_correlation <= 1 + 1e-8))
    # The first run is the reference, so it correlates with itself.
    expect_equal(runs$distance_correlation[[1L]], 1, tolerance = 1e-8)
    expect_equal(record$summary$median_distance_correlation,
        stats::median(runs$distance_correlation))
    expect_identical(record$params$tested, FALSE)
})

test_that("RunSampleEmbeddingStability is deterministic for fixed seeds", {
    skip_if_not_installed("miloR")
    skip_if_not_installed("edgeR")

    fx <- test_milo_fixture()
    a <- RunSampleEmbeddingStability(fx$sce, milo = fx$milo,
        sample_col = "sample", seeds = c(5, 6))
    b <- RunSampleEmbeddingStability(fx$sce, milo = fx$milo,
        sample_col = "sample", seeds = c(5, 6))

    expect_identical(
        get_sample_embedding_stability(a)$artifacts$runs$distance_correlation,
        get_sample_embedding_stability(b)$artifacts$runs$distance_correlation
    )
})

test_that("RunSampleEmbeddingStability sweeps prop and k", {
    skip_if_not_installed("miloR")
    skip_if_not_installed("edgeR")

    fx <- test_milo_fixture()
    out <- RunSampleEmbeddingStability(fx$sce, milo = fx$milo,
        sample_col = "sample", seeds = c(1, 2), prop = c(0.2, 0.4), k = 8L)
    runs <- get_sample_embedding_stability(out)$artifacts$runs

    expect_equal(nrow(runs), 4L)
    expect_setequal(unique(runs$prop), c(0.2, 0.4))
    expect_true(all(runs$k == 8L))
})

test_that("RunSampleEmbeddingStability refuses a single seed", {
    # This test used to pass `milo = NULL` and assert "must be a Milo object",
    # so it never exercised the seed check its title names. The seed check now
    # runs before the Milo check, and the Milo check has its own assertion.
    sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
    expect_error(
        RunSampleEmbeddingStability(sce, milo = NULL, seeds = 1),
        "at least two values"
    )
    expect_error(
        RunSampleEmbeddingStability(sce, milo = NULL, seeds = 1:2),
        "must be a Milo object"
    )
})

test_that("an element can be read without knowing the record layout", {
    # The demo code in the article should read like a question, not like a
    # walk through the record's internals.
    sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
    embedding <- data.frame(sample = paste0("s", 1:4), PC1 = 1:4)
    sce <- sclet_set_analysis_state(
        object = sce, type = "sample_embedding", id = "se",
        method = "miloR::nhoodCounts/pca",
        artifacts = list(embedding = embedding),
        summary = list(n_samples = 4L)
    )
    expect_identical(
        get_sample_embedding(sce, element = "embedding"), embedding
    )
    expect_identical(get_sample_embedding(sce, element = "n_samples"), 4L)
    # A name that is nowhere in the record is an error that names what IS
    # there (extract_analysis_element() no longer answers a typo with NULL).
    err <- expect_error(get_sample_embedding(sce, element = "nope"),
        class = "sclet_element_not_found")
    expect_match(conditionMessage(err), "not found in this record")
})
