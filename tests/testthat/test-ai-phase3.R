testthat::skip_if_not_installed("sclet.ai")
test_that("default execution registry exposes only safe read-only actions", {
    sce <- SingleCellExperiment::SingleCellExperiment(
        list(counts = matrix(1, nrow = 3, ncol = 2))
    )
    registry <- sclet.ai::AIDefaultExecutionRegistry(sce)
    expect_s3_class(registry, "sclet_ai_execution_registry")
    expect_equal(names(registry), c("inspect_status", "inspect_ledger", "check_qc"))
    expect_true(all(!vapply(registry, function(x) isTRUE(x$mutates_object), logical(1))))
    expect_true(all(!vapply(registry, function(x) isTRUE(x$requires_confirmation), logical(1))))

    plan <- new_sclet_ai_plan(
        task = "read_only_plan",
        context_fingerprint = GetAnalysisLedger(sce)$fingerprint,
        actions = list(
            list(id = "status", action = "inspect_status"),
            list(id = "qc", action = "check_qc", depends_on = "status")
        )
    )
    validation <- sclet.ai::ValidateAIPlan(plan, object = sce, registry = registry)
    expect_true(isTRUE(validation$valid))
    result <- ExecuteAIPlan(sce, plan, registry, validation = validation, dry_run = FALSE,
        confirmation = validation$confirmation_token)
    expect_equal(result$status, "completed")
    expect_true(isTRUE(result$recorded))
    expect_equal(nrow(result$object), nrow(sce))
    expect_equal(ncol(result$object), ncol(sce))
})

test_that("action input schemas reject unknown and invalid parameters", {
    sce <- SingleCellExperiment::SingleCellExperiment(
        list(counts = matrix(1, nrow = 3, ncol = 2))
    )
    registry <- sclet.ai::AIDefaultExecutionRegistry(sce)
    plan <- new_sclet_ai_plan(
        task = "bad_params",
        context_fingerprint = GetAnalysisLedger(sce)$fingerprint,
        actions = list(list(
            id = "ledger",
            action = "inspect_ledger",
            params = list(detail = "not-a-detail", unexpected = TRUE)
        ))
    )
    validation <- sclet.ai::ValidateAIPlan(plan, object = sce, registry = registry)
    expect_false(isTRUE(validation$valid))
    expect_true(any(grepl("unknown parameter", validation$errors, fixed = TRUE)))
    expect_true(any(grepl("must be one of", validation$errors, fixed = TRUE)))
})
test_that("AIPlanAnalysis creates a non-executing structured plan", {
    sce <- SingleCellExperiment::SingleCellExperiment(
        list(counts = matrix(1, nrow = 4, ncol = 3))
    )
    old <- options(sclet.ai.call = function(task, context, ...) {
        list(
            answer = "Run the registered marker action after checking counts.",
            proposed_actions = list(list(
                id = "markers",
                action = "mark_cells",
                params = list(label = "review"),
                depends_on = character(),
                expected_outputs = list(column = "ai_plan_marker")
            ))
        )
    })
    on.exit(options(old), add = TRUE)

    plan <- sclet.ai::AIPlanAnalysis(sce)
    expect_s3_class(plan, "sclet_ai_plan")
    expect_length(plan$actions, 1)
    expect_equal(plan$actions[[1]]$action, "mark_cells")
    expect_true(isTRUE(plan$requires_confirmation))
})

test_that("validated plans execute only registered actions after confirmation", {
    sce <- SingleCellExperiment::SingleCellExperiment(
        list(counts = matrix(1, nrow = 4, ncol = 3))
    )
    registry <- AIExecutionRegistry(list(
        mark_cells = sclet.ai::AIAction(
            "mark_cells",
            function(object, params) {
                cd <- SummarizedExperiment::colData(object)
                cd$ai_plan_marker <- rep(params$label, ncol(object))
                SummarizedExperiment::colData(object) <- cd
                object
            },
            prerequisites = function(object, params) {
                "counts" %in% SummarizedExperiment::assayNames(object)
            }
        )
    ))
    plan <- new_sclet_ai_plan(
        task = "test_plan",
        context_fingerprint = GetAnalysisLedger(sce)$fingerprint,
        actions = list(list(
            id = "markers",
            action = "mark_cells",
            params = list(label = "review")
        ))
    )
    validation <- sclet.ai::ValidateAIPlan(plan, object = sce, registry = registry)
    expect_true(isTRUE(validation$valid))
    expect_true(nzchar(validation$confirmation_token))

    dry <- ExecuteAIPlan(sce, plan, registry, validation = validation, dry_run = TRUE)
    expect_equal(dry$status, "dry_run")
    expect_false("ai_plan_marker" %in% colnames(SummarizedExperiment::colData(dry$object)))

    expect_error(
        ExecuteAIPlan(sce, plan, registry, validation = validation, dry_run = FALSE),
        class = "sclet_ai_confirmation_required"
    )

    executed <- ExecuteAIPlan(
        sce,
        plan,
        registry,
        validation = validation,
        dry_run = FALSE,
        confirmation = validation$confirmation_token
    )
    expect_equal(executed$status, "completed")
    expect_true("ai_plan_marker" %in% colnames(SummarizedExperiment::colData(executed$object)))
    expect_true(isTRUE(executed$recorded))
    expect_true(grepl("^ai_execution_", executed$execution_id))
    expect_true(!is.null(sclet_cache_get(executed$object, executed$execution_id)))
    expect_true(length(sclet_get_commands(executed$object)) >= 1)
})

test_that("failed actions are recorded and stop subsequent execution", {
    sce <- SingleCellExperiment::SingleCellExperiment(
        list(counts = matrix(1, nrow = 2, ncol = 2))
    )
    calls <- 0L
    registry <- AIExecutionRegistry(list(
        fail_action = sclet.ai::AIAction(
            "fail_action",
            function(object, params) {
                calls <<- calls + 1L
                stop("intentional action failure")
            }
        ),
        never_action = sclet.ai::AIAction(
            "never_action",
            function(object, params) {
                calls <<- calls + 1L
                object
            }
        )
    ))
    plan <- new_sclet_ai_plan(
        task = "failure_plan",
        context_fingerprint = GetAnalysisLedger(sce)$fingerprint,
        actions = list(
            list(id = "fail", action = "fail_action"),
            list(id = "never", action = "never_action", depends_on = "fail")
        )
    )
    validation <- sclet.ai::ValidateAIPlan(plan, object = sce, registry = registry)
    result <- ExecuteAIPlan(
        sce, plan, registry, validation = validation, dry_run = FALSE,
        confirmation = validation$confirmation_token
    )
    expect_equal(result$status, "failed")
    expect_equal(calls, 1L)
    expect_equal(result$results[[1]]$status, "failed")
    expect_true(grepl("intentional action failure", result$results[[1]]$error, fixed = TRUE))
    expect_true(isTRUE(result$recorded))
    execution <- sclet_cache_get(result$object, result$execution_id)
    expect_equal(execution$summary$status, "failed")
})

test_that("validation rejects a stale plan fingerprint", {
    sce <- SingleCellExperiment::SingleCellExperiment(
        list(counts = matrix(1, nrow = 2, ncol = 2))
    )
    registry <- AIExecutionRegistry(list(
        no_op = sclet.ai::AIAction("no_op", function(object, params) object)
    ))
    plan <- new_sclet_ai_plan(
        task = "stale_plan",
        context_fingerprint = "not-the-current-fingerprint",
        actions = list(list(id = "step", action = "no_op"))
    )
    validation <- sclet.ai::ValidateAIPlan(plan, object = sce, registry = registry)
    expect_false(isTRUE(validation$valid))
    expect_true(any(grepl("fingerprint", validation$errors, fixed = TRUE)))
    expect_error(
        sclet.ai::ValidateAIPlan(plan, object = sce, registry = registry, strict = TRUE),
        class = "sclet_ai_invalid_plan"
    )
})
test_that("validation rejects unregistered actions and unmet prerequisites", {
    sce <- SingleCellExperiment::SingleCellExperiment(
        list(logcounts = matrix(1, nrow = 2, ncol = 2))
    )
    registry <- AIExecutionRegistry(list(
        needs_counts = sclet.ai::AIAction(
            "needs_counts",
            function(object, params) object,
            prerequisites = function(object, params) {
                if (!"counts" %in% SummarizedExperiment::assayNames(object)) {
                    return("counts assay is required")
                }
                TRUE
            }
        )
    ))
    plan <- new_sclet_ai_plan(
        task = "invalid_plan",
        context_fingerprint = GetAnalysisLedger(sce)$fingerprint,
        actions = list(
            list(id = "missing", action = "not_registered"),
            list(id = "needs", action = "needs_counts")
        )
    )
    validation <- sclet.ai::ValidateAIPlan(plan, object = sce, registry = registry)
    expect_false(isTRUE(validation$valid))
    expect_true(any(grepl("not registered", validation$errors, fixed = TRUE)))
    expect_true(any(grepl("counts assay is required", validation$errors, fixed = TRUE)))
    expect_error(
        ExecuteAIPlan(sce, plan, registry, dry_run = FALSE),
        class = "sclet_ai_invalid_plan"
    )
})

test_that("built-in native analysis actions validate and execute sequential prerequisites", {
    set.seed(1)
    counts <- matrix(rpois(20 * 12, lambda = 5), nrow = 20, ncol = 12)
    rownames(counts) <- paste0("g", seq_len(nrow(counts)))
    colnames(counts) <- paste0("c", seq_len(ncol(counts)))
    sce <- SingleCellExperiment::SingleCellExperiment(list(counts = counts))
    registry <- sclet.ai::AIDefaultExecutionRegistry(sce, include = c("read", "preprocess", "dimred", "graph", "cluster"))
    expect_true(all(c("normalize_data", "find_variable_features", "scale_data", "run_pca", "run_umap", "find_neighbors", "find_clusters") %in% names(registry)))
    plan <- new_sclet_ai_plan(
        task = "native_chain",
        context_fingerprint = GetAnalysisLedger(sce)$fingerprint,
        actions = list(
            list(id = "norm", action = "normalize_data", params = list(scale.factor = 10000)),
            list(id = "hvg", action = "find_variable_features", params = list(nfeatures = 10), depends_on = "norm"),
            list(id = "scale", action = "scale_data", params = list(features = rownames(sce)), depends_on = "hvg"),
            list(id = "pca", action = "run_pca", params = list(ncomponents = 5), depends_on = "scale"),
            list(id = "knn", action = "find_neighbors", params = list(dims = 1:5, k = 5), depends_on = "pca"),
            list(id = "cluster", action = "find_clusters", depends_on = "knn")
        )
    )
    validation <- sclet.ai::ValidateAIPlan(plan, object = sce, registry = registry)
    expect_true(isTRUE(validation$valid), paste(validation$errors, collapse = "; "))
    executed <- ExecuteAIPlan(sce, plan, registry, validation = validation, dry_run = FALSE, confirmation = validation$confirmation_token)
    expect_equal(executed$status, "completed")
    expect_true(all(c("counts", "logcounts", "scaled") %in% SummarizedExperiment::assayNames(executed$object)))
    expect_true("PCA" %in% SingleCellExperiment::reducedDimNames(executed$object))
    expect_true(!is.null(sclet_get_graph(executed$object, "knn_graph")))
    expect_true(!is.null(SingleCellExperiment::colLabels(executed$object)))
})

test_that("dependent actions can bind bounded outputs from prior steps", {
    sce <- SingleCellExperiment::SingleCellExperiment(list(counts = matrix(1, nrow = 3, ncol = 2)))
    received <- NULL
    registry <- AIExecutionRegistry(list(
        produce = sclet.ai::AIAction("produce", function(object, params) object, returns = "sce", mutates_object = FALSE, requires_confirmation = FALSE, output_schema = list(reduction = "PCA")),
        consume = sclet.ai::AIAction("consume", function(object, params) { received <<- params$reduction; TRUE }, returns = "value", mutates_object = FALSE, requires_confirmation = FALSE, input_schema = list(reduction = "character"))
    ))
    plan <- new_sclet_ai_plan(
        task = "output_binding",
        context_fingerprint = GetAnalysisLedger(sce)$fingerprint,
        actions = list(
            list(id = "first", action = "produce"),
            list(id = "second", action = "consume", params = list(reduction = "${first.output.reduction}"), depends_on = "first")
        )
    )
    validation <- sclet.ai::ValidateAIPlan(plan, object = sce, registry = registry)
    expect_true(isTRUE(validation$valid), paste(validation$errors, collapse = "; "))
    executed <- ExecuteAIPlan(sce, plan, registry, validation = validation, dry_run = FALSE)
    expect_equal(executed$status, "completed")
    expect_equal(received, "PCA")
})



test_that("RunAIPlan provides the validate-and-dry-run workflow", {
    sce <- SingleCellExperiment::SingleCellExperiment(list(counts = matrix(1, nrow = 2, ncol = 2)))
    registry <- sclet.ai::AIDefaultExecutionRegistry(sce)
    plan <- new_sclet_ai_plan(task = "workflow", context_fingerprint = GetAnalysisLedger(sce)$fingerprint, actions = list(list(id = "status", action = "inspect_status")))
    result <- sclet.ai::RunAIPlan(sce, plan, registry)
    expect_equal(result$status, "dry_run")
    expect_true(isTRUE(result$dry_run))
})


test_that("compatible raw plan lists are normalized before execution", {
    sce <- SingleCellExperiment::SingleCellExperiment(list(counts = matrix(1, nrow = 2, ncol = 2)))
    registry <- sclet.ai::AIDefaultExecutionRegistry(sce)
    plan <- list(
        plan_id = "raw_compatible_plan",
        task = "raw_compatible_plan",
        context_fingerprint = GetAnalysisLedger(sce)$fingerprint,
        actions = list(list(id = "status", action = "inspect_status"))
    )
    validation <- sclet.ai::ValidateAIPlan(plan, object = sce, registry = registry)
    expect_true(isTRUE(validation$valid))
    executed <- ExecuteAIPlan(sce, plan, registry, validation = validation, dry_run = FALSE)
    expect_equal(executed$status, "completed")
})

test_that("idempotent actions support bounded retry and continue-on-error isolation", {
    sce <- SingleCellExperiment::SingleCellExperiment(list(counts = matrix(1, nrow = 2, ncol = 2)))
    attempts <- 0L
    continued <- FALSE
    registry <- AIExecutionRegistry(list(
        flaky = sclet.ai::AIAction(
            "flaky",
            function(object, params) {
                attempts <<- attempts + 1L
                if (attempts < 2L) stop("retry me")
                object
            },
            returns = "sce",
            requires_confirmation = FALSE,
            mutates_object = FALSE,
            idempotent = TRUE
        ),
        after_failure = sclet.ai::AIAction(
            "after_failure",
            function(object, params) {
                continued <<- TRUE
                TRUE
            },
            returns = "value",
            requires_confirmation = FALSE,
            mutates_object = FALSE
        )
    ))
    plan <- new_sclet_ai_plan(
        task = "retry",
        context_fingerprint = GetAnalysisLedger(sce)$fingerprint,
        actions = list(
            list(id = "flaky", action = "flaky", max_retries = 1),
            list(id = "after", action = "after_failure", depends_on = "flaky")
        )
    )
    validation <- sclet.ai::ValidateAIPlan(plan, object = sce, registry = registry)
    expect_true(isTRUE(validation$valid), paste(validation$errors, collapse = "; "))
    executed <- ExecuteAIPlan(sce, plan, registry, validation = validation, dry_run = FALSE)
    expect_equal(executed$status, "completed")
    expect_equal(attempts, 2L)
    expect_true(continued)

    always_fail <- sclet.ai::AIAction(
        "always_fail",
        function(object, params) stop("expected failure"),
        returns = "value",
        requires_confirmation = FALSE,
        mutates_object = FALSE,
        idempotent = TRUE
    )
    registry <- AIExecutionRegistry(list(always_fail = always_fail, after_failure = registry$after_failure))
    plan <- new_sclet_ai_plan(
        task = "isolation",
        context_fingerprint = GetAnalysisLedger(sce)$fingerprint,
        actions = list(
            list(id = "bad", action = "always_fail", continue_on_error = TRUE),
            list(id = "after", action = "after_failure")
        )
    )
    validation <- sclet.ai::ValidateAIPlan(plan, object = sce, registry = registry)
    expect_true(isTRUE(validation$valid), paste(validation$errors, collapse = "; "))
    executed <- ExecuteAIPlan(sce, plan, registry, validation = validation, dry_run = FALSE)
    expect_equal(executed$status, "completed_with_errors")
    expect_equal(executed$results[[1]]$attempts, 1L)
})
