## R2.6 (audit F8): `report$verification_passed` / `continue_blocked` came only
## from the REPORT self-check, so a round whose EXECUTION failed could still
## return verification_passed = TRUE. The execution is now checked on its own.
##
## The execution objects below use the real `sclet_ai_execution` keys
## (`status`, `results[[i]]$id/action/status`, `execution_id`, ...); a mock with
## invented keys would be ignored by the reader and assert the bug.

testthat::skip_if_not_installed("sclet.ai")
vx_exec <- function(status, step_status, ids = paste0("s", seq_along(step_status))) {
    list(
        status = status,
        results = lapply(seq_along(step_status), function(i) list(
            id = ids[[i]], action = "inspect_status", status = step_status[[i]])),
        execution_id = "exec_fixture"
    )
}

test_that("sclet_ai_execution_problem grades each way an execution can be unclean", {
    problem <- sclet.ai:::sclet_ai_execution_problem
    expect_null(problem(vx_exec("completed", c("completed", "completed"))))

    p <- problem(vx_exec("completed_with_errors", c("completed", "failed")))
    expect_match(p, "completed_with_errors", fixed = TRUE)
    expect_match(p, "s2", fixed = TRUE)

    expect_match(problem(vx_exec("failed", "failed")), "'failed'", fixed = TRUE)
    expect_match(problem(vx_exec("stopped_by_condition", "completed")),
        "stopped_by_condition", fixed = TRUE)
    # status says completed but a step did not
    expect_match(problem(vx_exec("completed", c("completed", "failed"))),
        "steps not completed: s2", fixed = TRUE)
    # zero executed actions: an empty execution can report "completed"
    expect_match(problem(list(status = "completed", results = list())),
        "no action was executed", fixed = TRUE)
    expect_match(problem(list(results = list())), "missing", fixed = TRUE)
})

## One-step plan through sclet.ai::RunAIAnalysis(), with the ExecuteAIPlan() boundary
## mocked: the dry run returns the preview, the real run returns `real`.
vx_run <- function(real, verify_before_continue = TRUE) {
    sce <- scuttle::mockSCE(ncells = 20, ngenes = 30)
    old <- options(sclet.ai.call = function(task, context, ...) {
        list(answer = "inspect",
            proposed_actions = list(list(id = "s1", action = "inspect_status", params = list())))
    })
    on.exit(options(old), add = TRUE)
    real_execute <- sclet.ai::ExecuteAIPlan
    testthat::with_mocked_bindings(
        sclet.ai::RunAIAnalysis(sce, goal = "Help me understand the current object.",
            confirm = "yes", verify_before_continue = verify_before_continue),
        ExecuteAIPlan = function(object, plan, registry, validation = NULL,
                                 dry_run = TRUE, ...) {
            if (isTRUE(dry_run)) {
                return(real_execute(object, plan, registry, validation = validation,
                    dry_run = TRUE, ...))
            }
            real$object <- object
            real$plan <- plan
            structure(real, class = c("sclet_ai_execution", "list"))
        },
        .package = "sclet.ai")
}

test_that("a failed execution cannot yield verification_passed = TRUE", {
    out <- vx_run(vx_exec("failed", "failed", ids = "s1"))
    r <- out$report
    expect_false(r$verification_passed)
    expect_false(r$execution_ok)
    expect_match(r$execution_problem, "'failed'", fixed = TRUE)
    expect_false(is.null(r$continue_blocked))
    expect_match(r$continue_blocked, "execution did not complete cleanly", fixed = TRUE)
    # the report's own self-check is a separate fact and is still reported
    expect_true(r$verification_status %in% c("passed", "not_recorded", "disabled", "failed", "not_rendered"))
})

test_that("a completed_with_errors execution blocks continuing", {
    r <- vx_run(vx_exec("completed_with_errors", c("completed", "failed"),
        ids = c("s1", "s2")))$report
    expect_false(r$verification_passed)
    expect_match(r$continue_blocked, "completed_with_errors", fixed = TRUE)
})

test_that("status 'completed' with zero executed actions is not verified", {
    r <- vx_run(list(status = "completed", results = list(), execution_id = "e"))$report
    expect_false(r$verification_passed)
    expect_false(r$execution_ok)
    expect_match(r$continue_blocked, "no action was executed", fixed = TRUE)
})

test_that("a clean execution is unchanged: verification follows the report, nothing blocked by execution", {
    out <- vx_run(vx_exec("completed", "completed", ids = "s1"))
    r <- out$report
    expect_true(r$execution_ok)
    expect_null(r$execution_problem)
    expect_identical(r$verification_passed,
        r$verification_status %in% c("passed", "not_recorded", "disabled"))
    if (isTRUE(r$verification_passed)) expect_null(r$continue_blocked)
})

test_that("verify_before_continue = FALSE does not hide the failed verdict", {
    r <- vx_run(vx_exec("failed", "failed", ids = "s1"), verify_before_continue = FALSE)$report
    expect_false(r$verification_passed)
    expect_null(r$continue_blocked)
})

test_that("a real step failure (handler errors) blocks the round end to end", {
    sce <- scuttle::mockSCE(ncells = 20, ngenes = 30)
    registry <- AIExecutionRegistry(list(
        boom = sclet.ai::AIAction(name = "boom", returns = "value",
            handler = function(object, params) stop("handler exploded"))
    ))
    old <- options(sclet.ai.call = function(task, context, ...) {
        list(answer = "run boom",
            proposed_actions = list(list(id = "s1", action = "boom", params = list())))
    })
    on.exit(options(old), add = TRUE)
    out <- sclet.ai::RunAIAnalysis(sce, goal = "Run the boom action", registry = registry,
        confirm = "yes")
    expect_false(identical(out$status, "completed"))
    expect_false(out$report$verification_passed)
    expect_false(is.null(out$report$continue_blocked))
})
