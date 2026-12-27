# pywork engine routing for RunInSilicoPerturbation.
# Heavy end-to-end runs are gated behind SCLET_PYWORK_LIVE=1.

test_that("RunInSilicoPerturbation validates engine before running", {
    skip_if_not_installed("SingleCellExperiment")
    sce <- SingleCellExperiment::SingleCellExperiment(
        assays = list(counts = matrix(rpois(100, 3), nrow = 20,
                                      dimnames = list(paste0("g", 1:20),
                                                      paste0("c", 1:5)))))
    grn <- tempfile(fileext = ".csv"); writeLines("a,b", grn)
    expect_error(
        RunInSilicoPerturbation(sce, target_gene = "g1",
                                base_grn_path = grn, engine = "bogus"),
        "should be \"pywork\"")
})

test_that("RunInSilicoPerturbation stores the pywork shift and records engine", {
    skip_if_not_installed("SingleCellExperiment")
    skip_if_not(identical(Sys.getenv("SCLET_PYWORK_LIVE"), "1"),
                "set SCLET_PYWORK_LIVE=1 for the live run")
    skip_on_cran()
    set.seed(1)
    counts <- matrix(rpois(30 * 80, 10), nrow = 30)
    dimnames(counts) <- list(paste0("g", 1:30), paste0("c", 1:80))
    sce <- SingleCellExperiment::SingleCellExperiment(assays = list(counts = counts))
    SummarizedExperiment::colData(sce)$cluster <- rep(c("A", "B", "C", "D"), 20)
    SingleCellExperiment::reducedDim(sce, "PCA") <- matrix(rnorm(160), ncol = 2,
        dimnames = list(colnames(sce), c("PC1", "PC2")))
    grn <- tempfile(fileext = ".csv")
    M <- matrix(0, nrow = 5, ncol = 30,
                dimnames = list(paste0("g", 1:5), rownames(sce)))
    M[, 6:15] <- 1
    M <- as.data.frame(M); M$peak_id <- paste0("p", 1:5)
    M$gene_short_name <- rownames(M)
    utils::write.csv(M, grn, row.names = FALSE)
    out <- RunInSilicoPerturbation(sce, target_gene = "g6",
                                   base_grn_path = grn, cluster_key = "cluster",
                                   engine = "pywork")
    shift <- SingleCellExperiment::reducedDim(out, "co_shift_g6")
    expect_equal(nrow(shift), 80L)
    expect_true(all(is.finite(shift)))
    rec <- get_perturbation(out, id = "celloracle_g6")
    expect_identical(rec$params$engine, "pywork")
})
