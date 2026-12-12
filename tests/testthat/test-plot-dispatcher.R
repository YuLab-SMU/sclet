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
    ActiveIdent(sce) <- "grp"
    sce <- RunDEtest(sce, ident.1 = "A", ident.2 = "B")
    result <- get_detest(sce)$artifacts$result
    expect_false("gene" %in% colnames(result))
    expect_true(length(rownames(result)) > 0L)
    expect_true(inherits(Plot(sce, what = "marker"), "ggplot"))
})

test_that("Plot refuses before a reduction exists", {
    sce <- scuttle::mockSCE(ncells = 20, ngenes = 30)
    expect_error(Plot(sce), "No reduction is active")
})
