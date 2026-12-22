# Plot(sce) is the first plotting choice for newcomers.

test_that("Plot dispatches by task without new plotting machinery", {
    sce <- RunBasicWorkflow(scuttle::mockSCE(ncells = 20, ngenes = 30),
        n_features = 20L, n_pcs = 3L, verbose = FALSE)
    expect_true(inherits(Plot(sce), "ggplot") ||
        identical(class(Plot(sce))[[1L]], "ggsc"))
    expect_true(inherits(Plot(sce, what = "reduction"), "ggplot"))
    expect_true(inherits(Plot(sce, what = "group"), "ggplot"))
    expect_true(inherits(Plot(sce, what = "feature",
        features = rownames(sce)[[1L]]), "ggplot"))
    expect_error(Plot(sce, what = "feature"), "`features` is required")
})

test_that("Plot(marker) reads genes from FindMarkers row names", {
    sce <- RunBasicWorkflow(scuttle::mockSCE(ncells = 40, ngenes = 40),
        n_features = 30L, n_pcs = 4L, verbose = FALSE)
    colData(sce)$grp <- rep(c("A", "B"), length.out = ncol(sce))
    sclet::ActiveIdent(sce) <- "grp"
    sce <- sclet::RunDEtest(sce, ident.1 = "A", ident.2 = "B")
    result <- get_detest(sce)$artifacts$result
    expect_false("gene" %in% colnames(result))
    expect_true(length(rownames(result)) > 0L)
    expect_true(inherits(Plot(sce, what = "marker"), "ggplot"))
})

test_that("Plot refuses before a reduction exists", {
    sce <- scuttle::mockSCE(ncells = 20, ngenes = 30)
    expect_error(Plot(sce), "No reduction is active")
})

test_that("features written as symbols are resolved through rowData", {
    ## An object read with Ensembl row names keeps symbols in rowData, so
    ## Plot(sce, "feature", features = "CD3D") found nothing and ggsc returned
    ## NULL, surfacing as "'data' must be of a vector type, was 'NULL'" -- an
    ## error naming neither the gene nor the object. Measured 2026-12-15.
    genes <- c("ENSG00000001", "ENSG00000002", "ENSG00000003")
    counts <- matrix(rpois(3L * 20L, 4), nrow = 3L,
        dimnames = list(genes, paste0("c", seq_len(20L))))
    sce <- SingleCellExperiment::SingleCellExperiment(assays = list(counts = counts))
    SummarizedExperiment::rowData(sce)$Symbol <- c("CD3D", "MS4A1", "LYZ")

    resolved <- getFromNamespace("sclet_resolve_features", "sclet")(
        sce, c("CD3D", "LYZ"))
    expect_identical(resolved, c("ENSG00000001", "ENSG00000003"))

    ## a row name passes straight through
    expect_identical(
        getFromNamespace("sclet_resolve_features", "sclet")(sce, "ENSG00000002"),
        "ENSG00000002")

    ## an unknown gene names what was searched
    expect_error(
        getFromNamespace("sclet_resolve_features", "sclet")(sce, "NOTAGENE"),
        "NOTAGENE.*rowData column")

    ## an object with no symbol column says to use the row names
    plain <- SingleCellExperiment::SingleCellExperiment(
        assays = list(counts = counts))
    expect_error(
        getFromNamespace("sclet_resolve_features", "sclet")(plain, "CD3D"),
        "nas a symbol column|no symbol column")

})
