# The two actions that need user-supplied inputs were hidden from the planner.
# A plan that cannot name a step cannot ask the user for what it needs, so they
# are visible now and still refuse to run without their parameters (2026-12-06).

test_that("SCENIC and in-silico perturbation are in the planning catalog", {
    sce <- scuttle::mockSCE(ncells = 20, ngenes = 40)
    reg <- AIDefaultExecutionRegistry(sce, include = "all")
    visible <- names(Filter(function(a) isTRUE(a$planner_visible), reg))
    expect_true("run_scenic" %in% visible)
    expect_true("run_in_silico_perturbation" %in% visible)
})

test_that("run_scenic without its three files refuses, before any Python starts", {
    sce <- NormalizeData(scuttle::mockSCE(ncells = 20, ngenes = 40))
    reg <- AIDefaultExecutionRegistry(sce, include = "all")
    expect_error(reg$run_scenic$handler(sce, list()), "tfs_path|argument|missing")
})
