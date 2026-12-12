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

test_that("Plot refuses before a reduction exists", {
    sce <- scuttle::mockSCE(ncells = 20, ngenes = 30)
    expect_error(Plot(sce), "No reduction is active")
})
