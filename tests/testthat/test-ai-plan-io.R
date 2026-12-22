# A plan can travel as JSON, which is what an external agent is good at writing.
# The round trip must keep everything sclet.ai::ValidateAIPlan() judges on -- action names,
# params (including "${step.output.field}" references, which are strings),
# depends_on and the context fingerprint -- and a plan read from a file must go
# on to validate and execute against a real object.

testthat::skip_if_not_installed("sclet.ai")
io_object <- function() scuttle::mockSCE(ncells = 60, ngenes = 80)

io_plan <- function(sce) {
    new_sclet_ai_plan(
        task = "json_round_trip",
        context_fingerprint = GetAnalysisLedger(sce)$fingerprint,
        actions = list(
            list(id = "s1", action = "normalize_data"),
            list(id = "s2", action = "find_variable_features",
                params = list(nfeatures = 30L, method = "scran"), depends_on = "s1"),
            list(id = "s3", action = "run_pca", params = list(ncomponents = 5L),
                depends_on = "s2"),
            list(id = "s4", action = "find_neighbors",
                params = list(dims = 1:3, reduction = "${s3.output.reduction}"),
                depends_on = "s3")
        ),
        success_criteria = list(list(id = "c1", source = "action_output",
            step_id = "s3", check = "exists", description = "a PCA reduction"))
    )
}

test_that("a plan survives the JSON round trip with its params intact", {
    sce <- io_object()
    plan <- io_plan(sce)
    json <- sclet.ai::WriteAIPlan(plan)
    expect_type(json, "character")
    expect_match(json, "normalize_data", fixed = TRUE)
    back <- ReadAIPlan(json)
    expect_s3_class(back, "sclet_ai_plan")
    expect_identical(vapply(back$actions, function(a) a$id, ""),
        vapply(plan$actions, function(a) a$id, ""))
    expect_identical(vapply(back$actions, function(a) a$action, ""),
        vapply(plan$actions, function(a) a$action, ""))
    # The reference stays a string (it is resolved at execution, not now), the
    # integer stays an integer, and the dims vector arrives as a list, which the
    # schema accepts.
    expect_identical(back$actions[[4]]$params$reduction,
        "${s3.output.reduction}")
    expect_identical(back$actions[[2]]$params$n_features, 30L)
    expect_identical(as.integer(unlist(back$actions[[4]]$params$dims)), 1:3)
    expect_identical(back$context_fingerprint, plan$context_fingerprint)
    expect_length(back$success_criteria, 1L)
})

test_that("a plan read from a file validates and executes on the object", {
    sce <- io_object()
    path <- file.path(withr::local_tempdir(), "plan.json")
    expect_invisible(sclet.ai::WriteAIPlan(io_plan(sce), path))
    expect_true(file.exists(path))
    plan <- ReadAIPlan(path)
    registry <- sclet.ai::AIDefaultExecutionRegistry(sce, include = "all")
    validation <- sclet.ai::ValidateAIPlan(plan, object = sce, registry = registry,
        strict = TRUE)
    expect_true(isTRUE(validation$valid), info = paste(unlist(validation$errors), collapse = "; "))
    executed <- ExecuteAIPlan(sce, plan, registry, validation = validation,
        dry_run = FALSE, confirmation = validation$confirmation_token)
    expect_identical(executed$status, "completed")
    expect_true("PCA" %in% SingleCellExperiment::reducedDimNames(executed$object))
})

test_that("JSON an agent wrote by hand reads as a plan", {
    # The shape an agent produces: no R-specific types, a string reference, and
    # only the fields it cares about.
    json <- '{
      "task": "agent_written",
      "context_fingerprint": "sclet-ai-0000000000000000",
      "actions": [
        {"id": "s1", "action": "normalize_data"},
        {"id": "s2", "action": "run_pca", "params": {"ncomponents": 5},
         "depends_on": "s1"}
      ]
    }'
    plan <- ReadAIPlan(json)
    expect_identical(plan$task, "agent_written")
    expect_length(plan$actions, 2L)
    expect_identical(plan$actions[[2]]$depends_on, "s1")
})

test_that("a plan that cannot be read says why", {
    expect_error(ReadAIPlan("no_such_file_anywhere.json"), "No such plan file",
        class = "sclet_ai_plan_unreadable")
    expect_error(ReadAIPlan("{not json"), "not valid JSON",
        class = "sclet_ai_plan_unreadable")
    expect_error(ReadAIPlan('{"task": "x", "actions": []}'), "no `actions`",
        class = "sclet_ai_plan_unreadable")
    expect_error(sclet.ai::WriteAIPlan(list(task = "x", actions = list())),
        "at least one action", class = "sclet_ai_plan_unwritable")
})

test_that("WriteAIPlan does not write derived fields back out", {
    sce <- io_object()
    plan <- io_plan(sce)
    registry <- sclet.ai::AIDefaultExecutionRegistry(sce, include = "all")
    plan$validation <- sclet.ai::ValidateAIPlan(plan, object = sce, registry = registry,
        strict = FALSE)
    json <- sclet.ai::WriteAIPlan(plan)
    expect_false(grepl("confirmation_token", json, fixed = TRUE))
    expect_false(grepl("\"validation\"", json))
})
