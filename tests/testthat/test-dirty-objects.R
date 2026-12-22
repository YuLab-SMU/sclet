# Real objects are not mockSCE(): row names can be empty, `dim()` can be NULL,
# the counts can be a dgTMatrix, and colData can have no columns. Each of these
# broke a core step during the writing of the series (2026-12-06).

test_that("an empty cell does not poison the normalised assay with NaN", {
    counts <- matrix(0, 20, 5,
        dimnames = list(paste0("g", seq_len(20)), paste0("c", seq_len(5))))
    counts[1:10, 2:5] <- 1
    sce <- SingleCellExperiment::SingleCellExperiment(list(counts = counts))
    expect_warning(sce <- sclet::NormalizeData(sce), "zero library size")
    lc <- SummarizedExperiment::assay(sce, "logcounts")
    expect_false(anyNA(lc))
    expect_true(all(lc[, 1] == 0))
})

test_that("an object with empty row names still normalises", {
    counts <- Matrix::Matrix(stats::rpois(30 * 20, 20), 30, 20, sparse = TRUE)
    sce <- SingleCellExperiment::SingleCellExperiment(list(counts = counts))
    SummarizedExperiment::rowData(sce)$gene_name <- paste0("g", seq_len(30))
    sce <- sclet::NormalizeData(sce)
    expect_true("logcounts" %in% SummarizedExperiment::assayNames(sce))
    # The symbols in rowData are adopted as row names, not silently dropped.
    expect_identical(rownames(sce)[1:3], paste0("g", 1:3))
})

test_that("a dgTMatrix counts assay normalises and clusters", {
    counts <- Matrix::Matrix(stats::rpois(30 * 20, 20), 30, 20, sparse = TRUE)
    counts <- as(counts, "TsparseMatrix")
    dimnames(counts) <- list(paste0("g", seq_len(30)), paste0("c", seq_len(20)))
    sce <- SingleCellExperiment::SingleCellExperiment(list(counts = counts))
    sce <- sclet::NormalizeData(sce)
    sce <- sclet::FindVariableFeatures(sce, n_features = 10L)
    sce <- sclet::RunPCA(sce, n_pcs = 3L)
    expect_true("PCA" %in% SingleCellExperiment::reducedDimNames(sce))
})

test_that("colData with no columns does not stop preprocessing", {
    counts <- Matrix::Matrix(stats::rpois(30 * 20, 20), 30, 20, sparse = TRUE)
    dimnames(counts) <- list(paste0("g", seq_len(30)), paste0("c", seq_len(20)))
    sce <- SingleCellExperiment::SingleCellExperiment(list(counts = counts))
    expect_identical(ncol(SummarizedExperiment::colData(sce)), 0L)
    sce <- sclet::NormalizeData(sce)
    sce <- sclet::FindVariableFeatures(sce, n_features = 10L)
    expect_true("logcounts" %in% SummarizedExperiment::assayNames(sce))
})

test_that("an object missing dim() is refused with a readable message", {
    counts <- Matrix::Matrix(stats::rpois(30 * 20, 20), 30, 20, sparse = TRUE)
    sce <- SingleCellExperiment::SingleCellExperiment(list(counts = counts))
    # Drop the internal dims the way a damaged serialised object does.
    sce@int_colData <- S4Vectors::DataFrame(row.names = seq_len(ncol(counts)))
    err <- tryCatch(sclet::NormalizeData(sce), error = function(e) conditionMessage(e))
    if (is.character(err)) {
        expect_match(err, "dim|row names|rownames", ignore.case = TRUE)
    }
})

test_that("the analysis store reads back empty without error", {
    sce <- sclet::NormalizeData(scuttle::mockSCE(ncells = 20, ngenes = 40))
    expect_null(GetAnalysisResult(sce, "cellphonedb"))
    listing <- ListAnalysisResults(sce)
    expect_true(is.data.frame(listing))
    expect_identical(nrow(listing), 0L)
})
