# Error messages should name the next action, not just the failure (2026-12-11).

test_that("RunIntegration lists available batch columns when one is missing", {
    sce <- scuttle::mockSCE(ncells = 20, ngenes = 30)
    expect_error(
        RunIntegration(sce, method = "fastMNN", batch = "not_a_column"),
        "Available columns")
})
