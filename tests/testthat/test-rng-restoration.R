# A package call must not move the caller's random stream (2026-12-10).
# RunMilo/refit_milo/RunSlingshot used set.seed() without restoring it.

test_that("the RNG save/restore helpers round-trip the caller's stream", {
    set.seed(42)
    before <- .Random.seed
    saved <- sclet:::sclet_save_rng()
    set.seed(1)
    sclet:::sclet_restore_rng(saved)
    expect_identical(.Random.seed, before)
})

test_that("RunSlingshot restores the RNG even when the backend fails", {
    set.seed(7)
    sce <- scuttle::mockSCE(ncells = 30, ngenes = 40)
    sce <- sclet::NormalizeData(sce)
    sce <- sclet::RunPCA(sce, n_pcs = 3)
    SummarizedExperiment::colData(sce)$group <- rep(c("a", "b"), 15)
    before <- .Random.seed
    expect_error(
        testthat::with_mocked_bindings(
            RunSlingshot(sce, group = "group", reduction = "PCA", seed = 99),
            slingshot = function(...) stop("sentinel_slingshot"),
            .package = "slingshot"
        ),
        "sentinel_slingshot")
    expect_identical(.Random.seed, before)
})
