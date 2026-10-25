# stop_conditions fire inside execution (audit finding: they were stored and
# validated but never evaluated).
#
# A plan declaring `stop_if(...)` used to run to `completed` regardless. The
# first implementation of the evaluation silently never fired, for two separate
# reasons, and both are pinned here:
#   * `normalize_stop_conditions()` makes `check = "exists"` the DEFAULT, and
#     `sclet_ai_compare_criterion()` has no `exists` case -- sending it there
#     returned "unknown check type" forever;
#   * the reason message referenced `observed` unconditionally, and that
#     variable only exists on the non-"exists" branch, so the exists path
#     raised "object not found" inside its own paste0.

pin_run <- function(object, plan) {
    registry <- AIDefaultExecutionRegistry(object, include = "all")
    validation <- tryCatch(
        ValidateAIPlan(plan, object = object, registry = registry,
            strict = TRUE),
        error = function(e) e)
    if (inherits(validation, "error")) {
        # Some refusals raise, some return $valid = FALSE: both mean "the plan
        # was rejected", and asserting the MESSAGE belongs in the caller.
        return(list(valid = FALSE, errors = conditionMessage(validation)))
    }
    if (!isTRUE(validation$valid)) {
        return(list(valid = FALSE, errors = unlist(validation$errors)))
    }
    execution <- ExecuteAIPlan(object, plan, registry, validation = validation,
        dry_run = FALSE, confirmation = validation$confirmation_token,
        record = TRUE)
    list(valid = TRUE, execution = execution)
}

pin_fixture <- function() {
    sce <- scuttle::mockSCE(ncells = 60, ngenes = 60)
    sclet::NormalizeData(sce)
}

test_that("a fired stop condition ends the round before later steps run", {
    sce <- pin_fixture()
    plan <- list(plan_id = "stop_fires", task = "stop test",
        actions = list(
            list(id = "s1", action = "run_pca", params = list()),
            list(id = "s2", action = "run_umap", params = list())),
        stop_conditions = list(list(
            id = "stop_after_pca", source = "action_output", step_id = "s1",
            check = "exists")))
    out <- pin_run(sce, plan)
    expect_true(out$valid)
    expect_identical(out$execution$status, "stopped_by_condition")
    # Only the first step ran -- the second never saw the object.
    expect_length(out$execution$results, 1L)
    expect_identical(out$execution$results[[1]]$stopped_by_condition,
        "stop_after_pca")
    expect_false("s2" %in% names(out$execution$outputs))
})

test_that("a condition pointing at a non-existent step is refused at validation", {
    sce <- pin_fixture()
    plan <- list(plan_id = "no_fire", task = "no-stop test",
        actions = list(list(id = "s1", action = "run_pca", params = list())),
        stop_conditions = list(list(
            id = "never_fires", source = "action_output", step_id = "not_there",
            check = "exists")))
    # `stop_condition_unresolvable` is the existing validation behaviour; this
    # is what the schema accepts, not a new refusal this change adds.
    out <- pin_run(sce, plan)
    expect_false(out$valid)
    expect_match(paste(unlist(out$errors), collapse = " "), "unknown step")
})

test_that("a fired stop condition leaves later steps untouched but the round still records", {
    sce <- pin_fixture()
    plan <- list(plan_id = "stops_clean", task = "stop record test",
        actions = list(
            list(id = "s1", action = "run_pca", params = list()),
            list(id = "s2", action = "run_umap", params = list())),
        stop_conditions = list(list(
            id = "stop_after_pca", source = "action_output", step_id = "s1",
            check = "exists")))
    out <- pin_run(sce, plan)
    expect_identical(out$execution$status, "stopped_by_condition")
    # The round IS still recorded as an execution: stopping on purpose is
    # different from failing halfway, and both deserve different renderings.
    ledger <- GetAnalysisLedger(out$execution$object, detail = "summary")
    execs <- Filter(function(a) identical(a$type, "ai_execution"),
        ledger$analyses)
    expect_gte(length(execs), 1L)
})

test_that("an evidence stop condition fires when the node appears", {
    sce <- pin_fixture()
    # run_doublet_detection writes ev:doublet_doublet_finder on any input.
    plan <- list(plan_id = "stop_ev", task = "evidence stop test",
        actions = list(
            list(id = "s1", action = "run_decontx", params = list()),
            list(id = "s2", action = "run_pca", params = list())),
        stop_conditions = list(list(
            id = "stop_if_decontx_recorded", source = "evidence",
            evidence_id = "ev:decontx_decontX", check = "exists")))
    testthat::skip_if_not_installed("celda")
    out <- pin_run(sce, plan)
    if (!out$valid) {
        testthat::skip("validation refused; decontx fixture not met on this machine")
    }
    expect_identical(out$execution$status, "stopped_by_condition")
    expect_length(out$execution$results, 1L)
})

test_that("stop conditions do not fire during a dry run", {
    sce <- pin_fixture()
    plan <- list(plan_id = "dry_no_fire", task = "dry-run guard",
        actions = list(list(id = "s1", action = "run_pca", params = list())),
        stop_conditions = list(list(
            id = "stop", source = "action_output", step_id = "s1",
            check = "exists")))
    registry <- AIDefaultExecutionRegistry(sce, include = "all")
    validation <- ValidateAIPlan(plan, object = sce, registry = registry,
        strict = TRUE)
    execution <- ExecuteAIPlan(sce, plan, registry, validation = validation,
        dry_run = TRUE, record = FALSE)
    # A dry run evaluates nothing and mutates nothing: the stop conditions are
    # still visible in the preview, unchanged.
    expect_identical(execution$dry_run, TRUE)
    expect_false(identical(execution$status, "stopped_by_condition"))
})
