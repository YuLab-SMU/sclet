# Re-running an analysis under the same record id.
#
# 2026-12 redesign, stage 3. The old contract copied every replaced record into
# `states$superseded` and warned, so a session that refit a model twenty times
# carried twenty full copies of the result. The contract now: the current record
# carries a `revision`, exactly one previous version is kept, and a re-run is
# not an event worth warning about. `replace = FALSE` still refuses.

test_that("re-running an id revises the record and keeps one previous version", {
    sce <- scuttle::mockSCE(ncells = 10, ngenes = 20)
    sce <- sclet:::sclet_set_state_record(sce, "detest",
        list(method = "first"), id = "same_id")
    expect_identical(sclet:::sclet_get_state(sce)$states$records$detest$same_id$revision, 1L)

    expect_silent(
        sce <- sclet:::sclet_set_state_record(sce, "detest",
            list(method = "second"), id = "same_id")
    )

    state <- sclet:::sclet_get_state(sce)
    expect_identical(state$states$records$detest$same_id$method, "second")
    expect_identical(state$states$records$detest$same_id$revision, 2L)
    expect_identical(state$states$previous$detest$same_id$method, "first")
    expect_s3_class(state$states$previous$detest$same_id, "ScletRecord")
})

test_that("the previous-version store does not grow with the number of runs", {
    sce <- scuttle::mockSCE(ncells = 10, ngenes = 20)
    for (i in 1:5) {
        sce <- sclet:::sclet_set_state_record(sce, "detest",
            list(method = paste0("run", i)), id = "same_id")
    }
    state <- sclet:::sclet_get_state(sce)
    expect_identical(state$states$records$detest$same_id$revision, 5L)
    # exactly one previous record, never a list of them
    expect_identical(state$states$previous$detest$same_id$method, "run4")
    expect_s3_class(state$states$previous$detest$same_id, "ScletRecord")
})

test_that("an identical re-run is not a revision", {
    sce <- scuttle::mockSCE(ncells = 10, ngenes = 20)
    sce <- sclet:::sclet_set_state_record(sce, "detest", list(method = "same"), id = "x")
    sce <- sclet:::sclet_set_state_record(sce, "detest", list(method = "same"), id = "x")
    state <- sclet:::sclet_get_state(sce)
    expect_identical(state$states$records$detest$x$revision, 1L)
    expect_null(state$states$previous$detest$x)
})

test_that("created_at and field order do not create a spurious revision", {
    sce <- scuttle::mockSCE(ncells = 10, ngenes = 20)
    # The real writer stamps created_at = Sys.time() on every call.
    sce <- sclet:::sclet_set_analysis_state(sce, "detest", id = "x",
        method = "wilcox", params = list(seed = 1))
    first <- sclet:::sclet_get_state_records(sce, "detest")$x
    expect_true(inherits(first$created_at, "POSIXct"))
    expect_identical(first$revision, 1L)

    # Same content, different created_at and different field order.
    sce <- sclet:::sclet_set_state_record(sce, "detest", id = "x",
        value = list(created_at = first$created_at + 1,
            summary = list(), params = list(seed = 1), artifacts = list(),
            inputs = list(), method = "wilcox"))
    state <- sclet:::sclet_get_state(sce)
    expect_identical(state$states$records$detest$x$revision, 1L)
    expect_null(state$states$previous$detest$x)
    expect_true(inherits(state$states$records$detest$x$created_at, "POSIXct"))
})

test_that("replace = FALSE still refuses a different value", {
    sce <- scuttle::mockSCE(ncells = 10, ngenes = 20)
    sce <- sclet:::sclet_set_state_record(sce, "detest", list(method = "first"), id = "same_id")
    expect_error(
        sclet:::sclet_set_state_record(sce, "detest",
            list(method = "third"), id = "same_id", replace = FALSE),
        "already exists")
})

test_that("a record written over an older release's copy drops the old history", {
    sce <- scuttle::mockSCE(ncells = 10, ngenes = 20)
    state <- sclet:::sclet_get_state(sclet:::sclet_init_state(sce))
    state$states$superseded <- list(detest = list(x = list(list(method = "old"))))
    S4Vectors::metadata(sce)$sclet <- state
    sce <- sclet:::sclet_set_state_record(sce, "detest", list(method = "new"), id = "x")
    expect_null(sclet:::sclet_get_state(sce)$states$superseded)
})

test_that("the flat table keeps one previous value and does not warn", {
    sce <- scuttle::mockSCE(ncells = 10, ngenes = 20)
    sce <- sclet:::sclet_cache_put(sce, "velocity", list(seed = 1))
    expect_silent(sce <- sclet:::sclet_cache_put(sce, "velocity", list(seed = 2)))
    state <- sclet:::sclet_get_state(sce)
    expect_identical(state$cache$velocity$seed, 2)
    expect_identical(state$previous_cache$velocity$seed, 1)
    expect_null(state$superseded_cache)
})
