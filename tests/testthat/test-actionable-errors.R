# Error messages should name the next action, not just the failure (2026-12-11).

test_that("RunIntegration lists available batch columns when one is missing", {
    sce <- scuttle::mockSCE(ncells = 20, ngenes = 30)
    expect_error(
        sclet::RunIntegration(sce, method = "fastMNN", batch = "not_a_column"),
        "Available columns")
})

test_that("unknown reduction and graph errors list the available names", {
    sce <- scuttle::mockSCE(ncells = 20, ngenes = 30)
    expect_error(sclet::`DefaultReduction<-`(sce, "UMAP"), "Available reductions")
    expect_error(sclet::`DefaultGraph<-`(sce, "not_a_graph"), "Available graphs")
})

test_that("state and evidence conflicts speak plainly", {
    sce <- scuttle::mockSCE(ncells = 10, ngenes = 20)
    sce <- sclet:::sclet_set_state_record(sce, "detest",
        list(method = "a"), id = "x")
    # A re-run under the same id is a revision, not a warning (stage 3): the
    # record carries the new revision and the previous one is kept once.
    sce <- sclet:::sclet_set_state_record(sce, "detest", list(method = "b"), id = "x")
    state <- sclet:::sclet_get_state(sce)
    expect_identical(state$states$records$detest$x$revision, 2L)
    expect_identical(state$states$previous$detest$x$method, "a")
    expect_error(
        sclet:::sclet_set_state_record(sce, "detest", list(method = "c"), id = "x",
            replace = FALSE),
        "already exists with different values")
    ev <- list(id = "ev:x", values = list(n = 1),
        kind = "deterministic_summary", claim_level = "observed", label = "x")
    sce <- sclet:::sclet_ai_record_evidence_for_run(sce, ev, source = "x")
    ev$values$n <- 2
    expect_error(
        sclet:::sclet_ai_record_evidence_for_run(sce, ev,
            source = "x", replace = FALSE),
        "already exists with different values")
})
