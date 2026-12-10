# Overwriting a record by id used to destroy the earlier result while the
# command log still pointed at that id (2026-12-10).

test_that("replacing a state record warns and keeps the earlier version", {
    sce <- scuttle::mockSCE(ncells = 10, ngenes = 20)
    sce <- sclet:::sclet_set_state_record(sce, "detest",
        list(method = "first"), id = "same_id")
    expect_warning(
        sce <- sclet:::sclet_set_state_record(sce, "detest",
            list(method = "second"), id = "same_id"),
        "was replaced")
    state <- sclet:::sclet_get_state(sce)
    expect_identical(state$states$records$detest$same_id$method, "second")
    expect_identical(state$states$superseded$detest$same_id[[1L]]$method, "first")
    expect_error(
        sclet:::sclet_set_state_record(sce, "detest",
            list(method = "third"), id = "same_id", replace = FALSE),
        "already exists")
})

test_that("replacing an analysis warns and keeps the earlier value", {
    sce <- scuttle::mockSCE(ncells = 10, ngenes = 20)
    sce <- sclet:::sclet_set_analysis(sce, "velocity", list(seed = 1))
    expect_warning(
        sce <- sclet:::sclet_set_analysis(sce, "velocity", list(seed = 2)),
        "was replaced")
    state <- sclet:::sclet_get_state(sce)
    expect_identical(state$analyses$velocity$seed, 2)
    expect_identical(state$superseded_analyses$velocity[[1L]]$seed, 1)
})
