# Error messages should name the next action, not just the failure (2026-12-11).

test_that("RunIntegration lists available batch columns when one is missing", {
    sce <- scuttle::mockSCE(ncells = 20, ngenes = 30)
    expect_error(
        RunIntegration(sce, method = "fastMNN", batch = "not_a_column"),
        "Available columns")
})

test_that("unknown reduction and graph errors list the available names", {
    sce <- scuttle::mockSCE(ncells = 20, ngenes = 30)
    expect_error(`DefaultReduction<-`(sce, "UMAP"), "Available reductions")
    expect_error(`DefaultGraph<-`(sce, "not_a_graph"), "Available graphs")
})
