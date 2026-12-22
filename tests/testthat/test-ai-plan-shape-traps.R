# Two traps a real model fell into on 2026-11-27, writing plans for
# "cluster the cells and find markers" on pbmc3k (three samples). Each plan
# validated; each ran; each was wrong in a way nothing reported.
#
#   1. find_neighbors(dims = [1, 30]): the numeric pair was taken literally, so
#      the graph was built on PC 1 and PC 30. (2 of 3 plans.)
#   2. stop_conditions written with a success criterion's polarity ("halt if the
#      state is NOT X" encoded as `equals state X`): they fired on the step that
#      worked and the round ended before the marker step. (2 of 3 plans.)

testthat::skip_if_not_installed("sclet.ai")
trap_fixture <- function() {
    sce <- scuttle::mockSCE(ncells = 80, ngenes = 80)
    sce <- sclet::NormalizeData(sce)
    sclet::RunPCA(sce, n_pcs = 10)
}

trap_validate <- function(object, actions, ...) {
    registry <- sclet.ai::AIDefaultExecutionRegistry(object, include = "all")
    plan <- list(plan_id = "trap", task = "trap", actions = actions, ...)
    list(plan = plan, registry = registry,
        validation = sclet.ai::ValidateAIPlan(plan, object = object, registry = registry,
            strict = FALSE))
}

run_stop_plan <- function(sce, plan) {
    registry <- sclet.ai::AIDefaultExecutionRegistry(sce, include = "all")
    v <- sclet.ai::ValidateAIPlan(plan, object = sce, registry = registry, strict = TRUE)
    ExecuteAIPlan(sce, plan, registry, validation = v, dry_run = FALSE,
        record = TRUE, confirmation = v$confirmation_token)
}

# -- 1. dims ------------------------------------------------------------------

test_that("find_neighbors refuses dims written as a range's endpoints, and says how to fix it", {
    sce <- trap_fixture()
    v <- trap_validate(sce, list(list(id = "n", action = "find_neighbors",
        params = list(dims = c(1L, 10L), reduction = "PCA"))))
    expect_false(isTRUE(v$validation$valid))
    errs <- paste(unlist(v$validation$errors), collapse = " ")
    expect_match(errs, "dims_range_ambiguous: dims = [1, 10] is two dimensions (1 and 10)",
        fixed = TRUE)
    expect_match(errs, "\"1:10\"", fixed = TRUE)
})

test_that("find_neighbors accepts every honest way to write its dims, and builds on all of them", {
    sce <- trap_fixture()
    for (dims in list("1:5", 1:5, c(1L, 2L, 3L, 4L, 5L), c(1L, 2L))) {
        v <- trap_validate(sce, list(list(id = "n", action = "find_neighbors",
            params = list(dims = dims, reduction = "PCA"))))
        expect_true(isTRUE(v$validation$valid), info = paste(format(dims), collapse = ","))
    }
    # ...and the recorded graph really uses the dimensions that were asked for.
    plan <- list(plan_id = "trap_run", task = "trap", actions = list(list(
        id = "n", action = "find_neighbors",
        params = list(dims = "1:5", reduction = "PCA"))))
    ex <- run_stop_plan(sce, plan)
    expect_identical(ex$status, "completed")
    expect_identical(as.integer(get_graph(ex$object)$params$dims), 1:5)
})

test_that("run_umap gives the same refusal for the same shape", {
    sce <- trap_fixture()
    v <- trap_validate(sce, list(list(id = "u", action = "run_umap",
        params = list(dims = c(1L, 10L), reduction = "PCA"))))
    expect_false(isTRUE(v$validation$valid))
    expect_match(paste(unlist(v$validation$errors), collapse = " "),
        "not the range 1:10", fixed = TRUE)
})

# -- 2. stop_condition polarity -----------------------------------------------

stop_plan <- function(check, field, value) {
    list(plan_id = "stop_polarity", task = "stop polarity",
        actions = list(
            list(id = "s1", action = "find_neighbors",
                params = list(dims = "1:5", reduction = "PCA")),
            list(id = "s2", action = "find_clusters", params = list(resolution = 0.5),
                depends_on = "s1")),
        stop_conditions = list(list(id = "halt", source = "action_output",
            step_id = "s1", check = check, field = field, value = value,
            description = "test")))
}

test_that("a stop condition fires when its check is TRUE -- so one copied from a success criterion halts a working plan", {
    sce <- trap_fixture()
    # What the model wrote: "halt if the graph is not knn_graph", encoded as the
    # success check. The graph IS knn_graph, so it fires and step 2 never runs.
    wrong <- run_stop_plan(sce, stop_plan("equals", "active_graph", "knn_graph"))
    expect_identical(wrong$status, "stopped_by_condition")
    expect_length(wrong$results, 1L)
    # The failure written as a failure: the graph is something else. It does not
    # fire, and the plan completes.
    right <- run_stop_plan(sce, stop_plan("equals", "active_graph", "no_such_graph"))
    expect_identical(right$status, "completed")
    expect_length(right$results, 2L)
})

test_that("an `exists` stop condition fires on a step that produced the thing", {
    sce <- trap_fixture()
    ex <- run_stop_plan(sce, stop_plan("exists", NULL, NULL))
    expect_identical(ex$status, "stopped_by_condition")
})

test_that("the instruction the model is given states the polarity and the missing negation", {
    text <- sclet:::sclet_ai_criterion_instruction()
    expect_match(text, "FIRES", fixed = TRUE)
    expect_match(text, "when its check is TRUE", fixed = TRUE)
    expect_match(text, "no negation", fixed = TRUE)
    expect_match(text, "halts every plan that works", fixed = TRUE)
})

# -- 3. a malformed model response ---------------------------------------------

test_that("a response that breaks the result schema is repaired or refused, not thrown", {
    # Measured 2026-11-27: one of four real scletAI() runs died with "Invalid
    # sclet AI result: findings[[5]] has invalid claim_level" -- an exception out
    # of the entry point, before any plan existed to repair.
    sce <- trap_fixture()
    calls <- 0L
    seen_repair <- character()
    old <- options(sclet.ai.call = function(task, context, ...) {
        calls <<- calls + 1L
        list(answer = "Cluster the cells.",
            proposed_actions = if (calls == 1L) list() else list(
                list(id = "p", action = "run_pca", params = list(ncomponents = 5L))),
            findings = if (calls == 1L) list(list(
                title = "bad", claim_level = "definitely_true")) else list())
    })
    on.exit(options(old), add = TRUE)
    plan <- sclet.ai::AIPlanAnalysis(sce, goal = "reduce dimensions",
        registry = sclet.ai::AIDefaultExecutionRegistry(sce, include = c("read", "dimred")),
        max_repair_rounds = 2L)
    # No exception; the second round's valid answer was used.
    expect_gte(calls, 2L)
    expect_true(isTRUE(plan$validation$valid))
    expect_identical(vapply(plan$actions, function(a) a$action, ""), "run_pca")
    expect_identical(plan$metadata$repair_rounds_used, 1L)
})

test_that("when every round is malformed the plan is invalid and says why", {
    sce <- trap_fixture()
    old <- options(sclet.ai.call = function(task, context, ...) {
        list(answer = "x", proposed_actions = list(),
            findings = list(list(title = "bad", claim_level = "definitely_true")))
    })
    on.exit(options(old), add = TRUE)
    plan <- sclet.ai::AIPlanAnalysis(sce, goal = "reduce dimensions",
        registry = sclet.ai::AIDefaultExecutionRegistry(sce, include = c("read", "dimred")),
        max_repair_rounds = 1L)
    expect_false(isTRUE(plan$validation$valid))
    errs <- paste(unlist(plan$validation$errors), collapse = " ")
    expect_match(errs, "model_output_invalid", fixed = TRUE)
    expect_match(errs, "findings[[1]] has invalid claim_level", fixed = TRUE)
    expect_match(errs, "hypothesis", fixed = TRUE)
})

test_that("a provider failure is still an error, not a plan problem", {
    sce <- trap_fixture()
    old <- options(sclet.ai.call = function(task, context, ...) stop("network down"))
    on.exit(options(old), add = TRUE)
    expect_error(
        sclet.ai::AIPlanAnalysis(sce, goal = "x",
            registry = sclet.ai::AIDefaultExecutionRegistry(sce, include = c("read", "dimred"))),
        "network down"
    )
})
