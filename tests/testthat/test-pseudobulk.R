test_that("AggregateExpression works", {
    library(SingleCellExperiment)
    sce <- SingleCellExperiment(assays = list(counts = matrix(rpois(100, 5), ncol=10)))
    colnames(sce) <- paste0("Cell", 1:10)
    colData(sce)$cluster <- rep(c("A", "B"), each=5)
    colData(sce)$sample <- rep(c("S1", "S2"), 5)
    
    # Test aggregation
    pb <- sclet::AggregateExpression(sce, group_by = c("cluster", "sample"))
    
    expect_s4_class(pb, "SummarizedExperiment")
    expect_equal(ncol(pb), 4) # 2 clusters * 2 samples
    expect_true(all(c("cluster", "sample") %in% colnames(colData(pb))))
})

pseudobulk_mock <- function() {
    set.seed(7)
    sce <- scuttle::mockSCE(ncells = 240, ngenes = 300)
    SingleCellExperiment::altExps(sce) <- list()
    sce <- suppressWarnings(scuttle::logNormCounts(sce))
    sce$sample <- rep(paste0("s", 1:6), each = 40)
    sce$condition <- rep(c("ctrl", "treat"), each = 120)
    # plant a real effect: the first 15 genes are 6x higher in treated samples
    counts <- SummarizedExperiment::assay(sce, "counts")
    treated <- sce$condition == "treat"
    counts[1:15, treated] <- counts[1:15, treated] * 6
    SummarizedExperiment::assay(sce, "counts") <- counts
    sce
}

test_that("AggregateExpression sums counts, keeps one column per group and drops per-cell size factors", {
    sce <- pseudobulk_mock()
    expect_true("sizeFactor" %in% colnames(SummarizedExperiment::colData(sce)))

    pb <- sclet::AggregateExpression(sce, group_by = c("sample", "condition"))
    cd <- SummarizedExperiment::colData(pb)

    expect_identical(SummarizedExperiment::assayNames(pb)[[1]], "counts")
    expect_identical(ncol(pb), 6L)
    expect_false("sizeFactor" %in% colnames(cd))
    expect_false(anyDuplicated(colnames(cd)) > 0)
    expect_false(any(startsWith(colnames(cd), "factor.")))
    expect_true(all(c("sample", "condition", "ncells") %in% colnames(cd)))
    expect_equal(as.integer(cd$ncells), rep(40L, 6))

    # summed values are the per-sample sums of the cell counts
    s1 <- cd$sample == "s1"
    expect_equal(
        as.numeric(as.matrix(SummarizedExperiment::assay(pb, "counts"))[, s1]),
        as.numeric(Matrix::rowSums(SummarizedExperiment::assay(sce, "counts")[, sce$sample == "s1"]))
    )
})

test_that("the scuttle fallback of AggregateExpression has the same shape", {
    sce <- pseudobulk_mock()
    pb <- testthat::with_mocked_bindings(
        sclet::AggregateExpression(sce, group_by = c("sample", "condition")),
        requireNamespace = function(...) FALSE,
        .package = "base"
    )
    cd <- SummarizedExperiment::colData(pb)
    expect_identical(SummarizedExperiment::assayNames(pb)[[1]], "counts")
    expect_false("sizeFactor" %in% colnames(cd))
    expect_false(anyDuplicated(colnames(cd)) > 0)
    expect_true(all(c("sample", "condition", "ncells") %in% colnames(cd)))
})

test_that("AggregateExpression -> FindMarkers_pseudobulk runs on a logNormCounts object (DESeq2)", {
    skip_if_not_installed("DESeq2")
    sce <- pseudobulk_mock()
    pb <- sclet::AggregateExpression(sce, group_by = c("sample", "condition"))
    pb$condition <- factor(pb$condition, levels = c("ctrl", "treat"))

    res <- suppressMessages(FindMarkers_pseudobulk(
        pb, design = ~ condition, contrast = c("condition", "treat", "ctrl")
    ))

    expect_s3_class(res, "data.frame")
    expect_identical(nrow(res), nrow(sce))
    expect_true(all(c("baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj") %in% colnames(res)))
    planted <- rownames(sce)[1:15]
    expect_true(all(res[planted, "log2FoldChange"] > 1.5))
    expect_true(all(res[planted, "padj"] < 0.05))
})

test_that("FindMarkers_pseudobulk ignores an NA sizeFactor column from another aggregator", {
    skip_if_not_installed("DESeq2")
    sce <- pseudobulk_mock()
    pb <- sclet::AggregateExpression(sce, group_by = c("sample", "condition"))
    SummarizedExperiment::colData(pb)$sizeFactor <- NA_real_
    pb$condition <- factor(pb$condition, levels = c("ctrl", "treat"))
    res <- suppressMessages(FindMarkers_pseudobulk(
        pb, design = ~ condition, contrast = c("condition", "treat", "ctrl")
    ))
    expect_identical(nrow(res), nrow(sce))
    expect_true(all(res[rownames(sce)[1:15], "padj"] < 0.05))
})
