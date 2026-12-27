# pywork engine routing for RunSpatialDeconvolution / RunIntegration.
# Heavy end-to-end runs are gated behind SCLET_PYWORK_LIVE=1; the default
# suite only checks argument routing and guards.

test_that("pywork is the default engine for the migrated methods", {
    expect_identical(eval(formals(RunIntegration)$engine),
                     c("pywork", "basilisk"))
    expect_identical(eval(formals(RunSpatialDeconvolution)$engine),
                     c("pywork", "basilisk"))
    expect_identical(eval(formals(RunCellPhoneDB)$engine),
                     c("pywork", "basilisk"))
})

test_that("default engine does not break pure-R integration methods", {
    skip_if_not_installed("harmony")
    sce <- scuttle::mockSCE(ncells = 30, ngenes = 20)
    SummarizedExperiment::colData(sce)$batch <- rep(c("a", "b"), 15)
    res <- RunIntegration(sce, method = "Harmony", batch = "batch")
    expect_true("HARMONY" %in% SingleCellExperiment::reducedDimNames(res))
    expect_true("HARMONY" %in% SingleCellExperiment::reducedDimNames(res))
})

test_that("engine arg is validated", {
    sce <- scuttle::mockSCE(ncells = 10, ngenes = 20)
    SummarizedExperiment::colData(sce)$batch <- rep(c("a", "b"), 5)
    expect_error(
        RunIntegration(sce, method = "Harmony", batch = "batch",
                       engine = "pywork"),
        "only supported for method = \"scVI\"")
    expect_error(
        RunIntegration(sce, method = "fastMNN", batch = "batch",
                       engine = "pywork"),
        "only supported")
})

test_that("pywork engine requires the pywork package", {
    skip_if(requireNamespace("pywork", quietly = TRUE),
            "pywork installed; guard not exercised")
    sce <- scuttle::mockSCE(ncells = 10, ngenes = 20)
    SummarizedExperiment::colData(sce)$batch <- rep(c("a", "b"), 5)
    expect_error(
        RunIntegration(sce, method = "scVI", batch = "batch",
                       engine = "pywork"),
        "pywork")
})

test_that("cell2location pywork engine produces contract-conformant output", {
    skip_if_not(identical(Sys.getenv("SCLET_PYWORK_LIVE"), "1"),
                "set SCLET_PYWORK_LIVE=1 for the live c2l run")
    skip_on_cran()
    set.seed(0)
    mk <- function(ncells, nfeat, prefix) {
        counts <- Matrix::rsparsematrix(nfeat, ncells, density = 0.08)
        counts@x <- as.numeric(stats::rpois(length(counts@x), 0.4) + 1L)
        sce <- SingleCellExperiment::SingleCellExperiment(list(counts = counts))
        rownames(sce) <- paste0(prefix, "g", seq_len(nfeat))
        colnames(sce) <- paste0(prefix, seq_len(ncells))
        sce
    }
    ng <- 100L
    ref <- mk(80L, ng, "g")
    SummarizedExperiment::colData(ref)$cell_type <-
        rep(c("Tcell", "Bcell"), each = 40L)
    sp <- mk(30L, ng, "g")

    # default engine must now be pywork
    res <- RunSpatialDeconvolution(sp, sce_ref = ref,
                                   ref_group_key = "cell_type",
                                   max_epochs = 1L)
    cn <- grep("^c2l_", colnames(SummarizedExperiment::colData(res)),
               value = TRUE)
    expect_length(cn, 2)
    expect_true(all(is.finite(as.matrix(
        SummarizedExperiment::colData(res)[, cn, drop = FALSE]))))
    rec <- sclet_get_state_record(res, "spatial", "spatial_deconv")
    expect_identical(rec$params$engine, "pywork")
})

test_that("cellphonedb pywork engine produces contract-conformant output", {
    skip_if_not(identical(Sys.getenv("SCLET_PYWORK_LIVE"), "1"),
                "set SCLET_PYWORK_LIVE=1 for the live cpidb run")
    skip_on_cran()
    skip_if(!requireNamespace("Matrix", quietly = TRUE), "Matrix needed")
    # real human symbols incl. at least one curated LR pair (HGF/MET)
    genes <- c("HGF", "MET", "CCL5", "CXCL12", "TNF", "IL6", "EGFR",
               "ERBB2", "JAK1", "STAT3", "TLR4", "LYZ", "VEGFA", "APOE")
    ng <- length(genes); ncells <- 40L
    counts <- Matrix::rsparsematrix(ng, ncells, density = 0.6)
    counts@x <- as.numeric(stats::rpois(length(counts@x), 3) + 1L)
    sce <- SingleCellExperiment::SingleCellExperiment(list(counts = counts))
    rownames(sce) <- genes
    colnames(sce) <- paste0("cell", seq_len(ncells))
    SummarizedExperiment::colData(sce)$cell_type <-
        rep(c("Tcell", "Myeloid"), each = ncells / 2)

    # default engine must now be pywork
    res <- RunCellPhoneDB(sce, group = "cell_type", iterations = 50L,
                          threads = 2L)
    rec <- sclet_get_state_record(res, "communication", "cellphonedb")
    expect_identical(rec$params$engine, "pywork")
    # outputs are ID-less tables (ligand-receptor x cell-type pairs);
    # interactions may legitimately be empty on tiny synthetic data
    ints <- rec$artifacts$interactions
    expect_true(is.null(ints) || is.data.frame(ints))
})
