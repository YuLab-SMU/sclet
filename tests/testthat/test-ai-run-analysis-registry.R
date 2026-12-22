## `sclet.ai::RunAIAnalysis()` must plan against the registry it will execute against.
##
## It builds that registry from `include`, passes it to `sclet.ai::ValidateAIPlan()` and
## to `ExecuteAIPlan()` -- and used to omit it from the `sclet.ai::AIPlanAnalysis()` call
## in between. `sclet.ai::AIPlanAnalysis()` then defaulted to `include = "all"` (39
## actions), the planner legitimately proposed an action from a group outside
## `include`, and validation against the narrower registry refused it.
##
## Measured 2026-10-21 with the book's own example: goal "find markers that
## distinguish the clusters", default `include`. The planner proposed
## `run_de_test` -- which IS a registry action, in the `annotation` group -- and
## the result was `invalid_plan`, "action is not registered: run_de_test". The
## planner had been told the action existed. The failure looked like a model
## problem and was a wiring problem.
##
## `sclet_ai_call()` is mocked through `options(sclet.ai.call = ...)`, so no
## model is contacted.

# `run_de_test` lives in the annotation group; this asserts the premise both
# tests below depend on, and fails loudly if the groups are ever reorganised.
testthat::skip_if_not_installed("sclet.ai")
test_that("run_de_test is in the annotation group, which the default include now carries", {
    sce <- SingleCellExperiment::SingleCellExperiment(
        list(counts = matrix(1, nrow = 4, ncol = 3))
    )
    spine <- c("read", "preprocess", "dimred", "graph", "cluster")
    # The premise: marker finding is NOT part of the clustering spine...
    expect_false("run_de_test" %in%
        names(sclet.ai::AIDefaultExecutionRegistry(sce, include = spine)))
    expect_true("run_de_test" %in%
        names(sclet.ai::AIDefaultExecutionRegistry(sce, include = "annotation")))
    # ...so the default must name the annotation group, or the documented
    # example goal cannot be planned (measured 2026-11-27: 1 of 12 real
    # scletAI("cluster the cells and find markers") runs completed; every
    # refusal was "action is not registered: run_de_test").
    default_include <- eval(formals(RunAIAnalysis)$include)
    expect_true("annotation" %in% default_include)
    expect_true("run_de_test" %in%
        names(sclet.ai::AIDefaultExecutionRegistry(sce, include = default_include)))
})

test_that("the default catalog validates the plan the documented example needs", {
    # README, ?scletAI and the quickstart chapter all use "cluster the cells and
    # find markers". Its natural plan -- the one nine real model plans agreed on --
    # must validate against what scletAI() offers by default.
    sce <- scuttle::mockSCE(ncells = 60, ngenes = 60)
    default_include <- eval(formals(RunAIAnalysis)$include)
    registry <- sclet.ai::AIDefaultExecutionRegistry(sce, include = default_include)
    plan <- list(plan_id = "doc_example", task = "cluster the cells and find markers",
        actions = list(
            list(id = "s1", action = "normalize_data"),
            list(id = "s2", action = "find_variable_features",
                params = list(nfeatures = 30L, method = "scran"), depends_on = "s1"),
            list(id = "s3", action = "scale_data",
                params = list(features = "${s2.output.variable_features}"),
                depends_on = "s2"),
            list(id = "s4", action = "run_pca", params = list(ncomponents = 10L),
                depends_on = "s3"),
            list(id = "s5", action = "find_neighbors",
                params = list(dims = "1:5", reduction = "${s4.output.reduction}"),
                depends_on = "s4"),
            list(id = "s6", action = "find_clusters", params = list(resolution = 0.5),
                depends_on = "s5"),
            list(id = "s7", action = "run_de_test", params = list(name = "markers"),
                depends_on = "s6")))
    validation <- sclet.ai::ValidateAIPlan(plan, object = sce, registry = registry,
        strict = FALSE)
    expect_true(isTRUE(validation$valid), info = paste(unlist(validation$errors), collapse = "; "))
    # And the same plan against only the spine is refused, naming the group to add.
    narrow <- sclet.ai::AIDefaultExecutionRegistry(sce,
        include = c("read", "preprocess", "dimred", "graph", "cluster"))
    refused <- sclet.ai::ValidateAIPlan(plan, object = sce, registry = narrow, strict = FALSE)
    expect_false(isTRUE(refused$valid))
    expect_match(paste(unlist(refused$errors), collapse = " "),
        "'annotation' registry group", fixed = TRUE)
})

test_that("the planning prompt does not advertise an action the planner was not given", {
    # The instruction's own example used to be "run_de_test". With a catalog that
    # omits it, the prompt named the very action the validator then refused.
    # (The mock adapter never receives `system_prompt`, so the shared wrapper is
    # wrapped, not the adapter: capture the prompt, then delegate.)
    sce <- scuttle::mockSCE(ncells = 30, ngenes = 40)
    real_call <- sclet:::sclet_ai_call
    seen <- character()
    testthat::local_mocked_bindings(
        sclet_ai_call = function(..., system_prompt = NULL) {
            seen <<- c(seen, as.character(system_prompt))
            real_call(..., system_prompt = system_prompt)
        },
        # `.package` is required: without it testthat looks for a pkgload-loaded
        # package and errors "No packages loaded with pkgload" under R CMD check.
        .package = "sclet"
    )
    old <- options(sclet.ai.call = function(task, context, ...) {
        list(answer = "ok", proposed_actions = list())
    })
    on.exit(options(old), add = TRUE)
    sclet.ai::AIPlanAnalysis(sce, goal = "find markers",
        registry = sclet.ai::AIDefaultExecutionRegistry(sce,
            include = c("read", "preprocess", "dimred", "graph", "cluster")))
    text <- paste(seen, collapse = " ")
    # Non-vacuous: the captured text IS the planning prompt.
    expect_match(text, "Propose a conservative analysis plan", fixed = TRUE)
    flat <- gsub("\\s+", " ", text)
    # The instruction's example is an action every catalog has, not the one this
    # catalog withholds. (The injected skills still describe the full action set,
    # and say so in 50-odd places -- which is why the sentence below exists.)
    expect_match(flat, "verbatim key from `context$available_actions` (e.g. \"run_pca\")",
        fixed = TRUE)
    expect_false(grepl("`context$available_actions` (e.g. \"run_de_test\")", flat,
        fixed = TRUE))
    expect_match(flat, "is NOT available unless it is a key of", fixed = TRUE)
})

test_that("a plan naming an included action validates and runs", {
    sce <- SingleCellExperiment::SingleCellExperiment(
        list(counts = matrix(rpois(30 * 20, 5), nrow = 30, ncol = 20,
            dimnames = list(paste0("g", 1:30), NULL)))
    )
    SummarizedExperiment::colData(sce)$batch <- rep(c("a", "b"), each = 10)
    sce <- sclet::NormalizeData(sce)

    # The planner proposes an action from the annotation group. With
    # `include` naming that group, planning and execution see the same
    # catalog, so the plan is accepted.
    old <- options(sclet.ai.call = function(task, context, ...) {
        list(
            answer = "Inspect the recorded quality checks.",
            proposed_actions = list(list(
                id = "qc",
                action = "check_qc",
                params = list()
            ))
        )
    })
    on.exit(options(old), add = TRUE)

    result <- sclet.ai::RunAIAnalysis(
        sce,
        goal = "check QC",
        include = c("read", "preprocess", "dimred", "graph", "cluster", "annotation"),
        confirm = TRUE
    )
    expect_s3_class(result, "sclet_ai_analysis")
    expect_false(identical(result$status, "invalid_plan"))
    # The registry the planner saw and the registry that executed are one object.
    expect_identical(result$registry, {
        sclet.ai::AIDefaultExecutionRegistry(
            sce,
            include = c("read", "preprocess", "dimred", "graph", "cluster", "annotation")
        )
    })
})

test_that("planning sees only the groups it will execute against", {
    # The inverse of the bug: if the planner is NOT given a group, its context
    # must not advertise that group's actions, so it cannot propose them and be
    # refused later. This asserts the catalog the planner is shown.
    sce <- SingleCellExperiment::SingleCellExperiment(
        list(counts = matrix(1, nrow = 4, ncol = 3))
    )
    seen <- NULL
    old <- options(sclet.ai.call = function(task, context, ...) {
        seen <<- vapply(context$available_actions %||% list(),
            function(a) a$name %||% "", character(1))
        list(answer = "ok", proposed_actions = list())
    })
    on.exit(options(old), add = TRUE)

    sclet.ai::RunAIAnalysis(
        sce,
        goal = "check QC",
        include = c("read", "preprocess", "dimred", "graph", "cluster"),
        confirm = FALSE
    )
    expect_true("check_qc" %in% seen)
    expect_false("run_de_test" %in% seen)
})
