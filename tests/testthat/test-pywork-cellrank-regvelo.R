# pywork backend routing for RunCellRank / RunCellFate / RunRegVelo.

test_that("RunCellRank validates velocity before running", {
    skip_if_not_installed("SingleCellExperiment")
    sce <- SingleCellExperiment::SingleCellExperiment(
        assays = list(counts = matrix(rpois(100, 3), nrow = 20,
                                      dimnames = list(paste0("g", 1:20),
                                                      paste0("c", 1:5)))))
    expect_error(
        RunCellRank(sce, reduction = "PCA", cluster_key = "clusters"),
        "No velocity results found")
})

test_that("RunRegVelo has no backend switch", {
    skip_if_not_installed("SingleCellExperiment")
    sce <- SingleCellExperiment::SingleCellExperiment(
        assays = list(spliced = matrix(rpois(60, 3), nrow = 20,
                                       dimnames = list(paste0("g", 1:20),
                                                       paste0("c", 1:3))),
                      unspliced = matrix(rpois(60, 1), nrow = 20,
                                         dimnames = list(paste0("g", 1:20),
                                                         paste0("c", 1:3)))))
    grn <- matrix(0, nrow = 20, ncol = 2,
                  dimnames = list(rownames(sce), c("g1", "g2")))
    grn[3:20, ] <- 1
    expect_false("backend" %in% names(formals(RunRegVelo)))
})
