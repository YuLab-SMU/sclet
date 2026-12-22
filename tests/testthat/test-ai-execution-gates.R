## Execution-time gates (plan R0.2, R1.4, R2.4, R3.4; probes 6 and 8 of the
## 2026-11-27 review).
##
## sclet.ai::ValidateAIPlan() ran every prerequisite once, crediting promises ("an earlier
## step will confirm the design"), and ExecuteAIPlan() never asked again. These
## tests pin what the engine does with the live object, the shared design gate,
## the token / validation contract, and the registry fingerprint. Every case
## runs the real functions on a real fixture; the assertions read the object
## and the result, not the wording of a message.

testthat::skip_if_not_installed("sclet.ai")
gate_fixture <- function() {
    set.seed(3)
    sce <- scuttle::mockSCE(ncells = 200)
    sce$donor <- rep(paste0("d", 1:8), length.out = ncol(sce))
    sce <- sclet::NormalizeData(sce)
    sce <- sclet::FindVariableFeatures(sce)
    sclet::RunPCA(sce)
}

gate_plan <- function(sce, id, actions) {
    list(plan_id = id, task = "t",
        context_fingerprint = GetAnalysisLedger(sce)$fingerprint,
        actions = actions)
}

## A registry whose run_integration gate is as lenient as the OLD validator was:
## it credits any promise, and only looks at the object when none is offered.
## Its handler counts calls instead of integrating. This is the shape of "a
## deferred promise that nobody kept": validation passes, and only the engine's
## live re-check can stop the step.
lenient_integration_registry <- function(sce, ran) {
    reg <- sclet.ai::AIDefaultExecutionRegistry(sce, include = "all")
    real <- reg[["run_integration"]]
    reg[["run_integration"]] <- sclet.ai::AIAction(
        name = "run_integration",
        description = real$description,
        input_schema = real$input_schema,
        output_schema = real$output_schema,
        allowed_state_types = real$allowed_state_types,
        handler = function(object, params) {
            ran$n <- ran$n + 1L
            object
        },
        prerequisites = function(object, params, planned = NULL) {
            if (!is.null(planned)) {
                return(TRUE)
            }
            real$prerequisites(object, params)
        }
    )
    reg
}

# -- the design gate: role AND column --------------------------------------

test_that("probe6: confirming another role on another column does not clear the integration gate", {
    sce <- gate_fixture()
    reg <- sclet.ai::AIDefaultExecutionRegistry(sce, include = "all")
    p1 <- gate_plan(sce, "p6_wrong_pair", list(
        list(id = "s1", action = "confirm_design",
            params = list(condition = "Cell_Cycle")),
        list(id = "s2", action = "run_integration",
            params = list(batch = "Treatment", method = "fastMNN"))))
    v1 <- sclet.ai::ValidateAIPlan(p1, object = sce, registry = reg)
    expect_false(v1$valid)
    expect_null(v1$confirmation_token)
    expect_error(sclet.ai::ValidateAIPlan(p1, object = sce, registry = reg, strict = TRUE),
        class = "sclet_ai_invalid_plan")

    ## Same column, wrong role: condition = "Treatment" is not batch = "Treatment".
    p2 <- gate_plan(sce, "p6_wrong_role", list(
        list(id = "s1", action = "confirm_design",
            params = list(condition = "Treatment")),
        list(id = "s2", action = "run_integration",
            params = list(batch = "Treatment", method = "fastMNN"))))
    expect_false(sclet.ai::ValidateAIPlan(p2, object = sce, registry = reg)$valid)

    ## Same role, wrong column.
    p3 <- gate_plan(sce, "p6_wrong_column", list(
        list(id = "s1", action = "confirm_design",
            params = list(batch = "Cell_Cycle")),
        list(id = "s2", action = "run_integration",
            params = list(batch = "Treatment", method = "fastMNN"))))
    expect_false(sclet.ai::ValidateAIPlan(p3, object = sce, registry = reg)$valid)
})

test_that("sclet_ai_design_confirmed matches role and column, from the object or the plan", {
    sce <- gate_fixture()
    promise <- function(...) list(design_confirmations = list(list(...)))

    expect_false(sclet_ai_design_confirmed(sce, list(batch = "Treatment")))
    expect_true(sclet_ai_design_confirmed(sce, list(batch = "Treatment"),
        promise(batch = "Treatment")))
    expect_false(sclet_ai_design_confirmed(sce, list(batch = "Treatment"),
        promise(condition = "Treatment")))
    expect_false(sclet_ai_design_confirmed(sce, list(batch = "Treatment"),
        promise(batch = "Cell_Cycle")))
    ## Every wanted pair must be covered by ONE confirmation, as on the object.
    both <- list(sample = "donor", condition = "Treatment")
    expect_false(sclet_ai_design_confirmed(sce, both, promise(sample = "donor")))
    expect_false(sclet_ai_design_confirmed(sce, both,
        promise(sample = "Treatment", condition = "donor")))
    expect_true(sclet_ai_design_confirmed(sce, both,
        promise(condition = "Treatment", sample = "donor", batch = "Cell_Cycle")))
    ## An unusable request is never confirmed.
    expect_false(sclet_ai_design_confirmed(sce, list(sample = NULL, condition = "Treatment"),
        promise(condition = "Treatment")))
    expect_false(sclet_ai_design_confirmed(sce, list(), promise(batch = "Treatment")))

    ## A confirmation already on the object counts, with the same pair rule.
    confirmed <- ConfirmAIDesignSemantics(sce, design = list(batch = "Treatment"))
    expect_true(sclet_ai_design_confirmed(confirmed, list(batch = "Treatment")))
    expect_false(sclet_ai_design_confirmed(confirmed, list(batch = "Cell_Cycle")))
    expect_false(sclet_ai_design_confirmed(confirmed, list(condition = "Treatment")))
})

test_that("run_milo's gate uses the same pairs: sample AND condition must both be confirmed", {
    skip_if_not_installed("miloR")
    skip_if_not_installed("edgeR")
    set.seed(1)
    sce <- scuttle::mockSCE(ncells = 120, ngenes = 400)
    sce <- sclet::NormalizeData(sce)
    cd <- SummarizedExperiment::colData(sce)
    cd$donor <- rep(paste0("d", 1:3), each = 40)
    cd$condition <- rep(c("ctrl", "ctrl", "stim"), each = 40)
    SummarizedExperiment::colData(sce) <- cd
    ## At least run_milo's default d (30), or the PCA-width gate answers first.
    sce <- sclet::RunPCA(sce, n_pcs = 30)
    reg <- sclet.ai::AIDefaultExecutionRegistry(sce, include = "all")
    milo_plan <- function(id, design_params) {
        gate_plan(sce, id, list(
            list(id = "s1", action = "confirm_design", params = design_params),
            list(id = "s2", action = "run_milo",
                params = list(sample_col = "donor", condition_col = "condition",
                    contrasts = "stim - ctrl", name = id),
                depends_on = "s1")))
    }
    expect_true(sclet.ai::ValidateAIPlan(milo_plan("milo_ok",
        list(specimen = "donor", condition = "condition")),
        object = sce, registry = reg)$valid)
    ## Only one of the two roles.
    expect_false(sclet.ai::ValidateAIPlan(milo_plan("milo_half",
        list(condition = "condition")), object = sce, registry = reg)$valid)
    ## Both roles, but the sampling unit was declared on another column.
    expect_false(sclet.ai::ValidateAIPlan(milo_plan("milo_wrong_col",
        list(specimen = "condition", condition = "condition")),
        object = sce, registry = reg)$valid)
    ## A batch declaration is not a sample declaration.
    expect_false(sclet.ai::ValidateAIPlan(milo_plan("milo_wrong_role",
        list(batch = "donor", condition = "condition")),
        object = sce, registry = reg)$valid)
})

# -- the engine re-checks the live object ----------------------------------

test_that("probe6: a promise nobody kept is refused at the step and the step never runs", {
    sce <- gate_fixture()
    ran <- new.env()
    ran$n <- 0L
    reg <- lenient_integration_registry(sce, ran)
    plan <- gate_plan(sce, "p6_exec", list(
        list(id = "s1", action = "confirm_design",
            params = list(condition = "Cell_Cycle")),
        list(id = "s2", action = "run_integration",
            params = list(batch = "Treatment", method = "fastMNN"))))
    ## The lenient gate credits the promise, so validation passes ...
    v <- sclet.ai::ValidateAIPlan(plan, object = sce, registry = reg)
    expect_true(v$valid)
    ## ... and only the engine's live re-check stops the step.
    x <- ExecuteAIPlan(sce, plan, reg, validation = v, dry_run = FALSE,
        confirmation = v$confirmation_token)
    expect_equal(x$status, "failed")
    expect_equal(vapply(x$results, `[[`, "", "status"), c("completed", "failed"))
    expect_equal(x$results[[2]]$error_class, "sclet_ai_prerequisite_not_met")
    expect_equal(x$results[[2]]$gate, "design_semantics_not_confirmed")
    expect_equal(ran$n, 0L)
    ## The first step really ran; the second left nothing behind.
    expect_false(is.null(sclet:::sclet_ai_find_design_confirmation(x$object,
        design = list(condition = "Cell_Cycle"))))
    expect_true(is.null(sclet:::sclet_ai_find_design_confirmation(x$object,
        design = list(batch = "Treatment"))))
    expect_false("corrected" %in% SingleCellExperiment::reducedDimNames(x$object))
})

test_that("a step is gated even when it is the first step and the promise is absent", {
    sce <- gate_fixture()
    ran <- new.env()
    ran$n <- 0L
    reg <- lenient_integration_registry(sce, ran)
    plan <- gate_plan(sce, "p6_first", list(
        list(id = "s1", action = "run_integration",
            params = list(batch = "Treatment", method = "fastMNN"))))
    v <- sclet.ai::ValidateAIPlan(plan, object = sce, registry = reg)
    ## planned is non-NULL during validation, so the lenient gate passes it.
    expect_true(v$valid)
    x <- ExecuteAIPlan(sce, plan, reg, validation = v, dry_run = FALSE,
        confirmation = v$confirmation_token)
    expect_equal(x$status, "failed")
    expect_equal(ran$n, 0L)
})

test_that("dry run does not execute steps and keeps using validation-time promises", {
    sce <- gate_fixture()
    ran <- new.env()
    ran$n <- 0L
    reg <- lenient_integration_registry(sce, ran)
    plan <- gate_plan(sce, "p6_dry", list(
        list(id = "s1", action = "confirm_design",
            params = list(batch = "Treatment")),
        list(id = "s2", action = "run_integration",
            params = list(batch = "Treatment", method = "fastMNN"))))
    v <- sclet.ai::ValidateAIPlan(plan, object = sce, registry = reg)
    dry <- ExecuteAIPlan(sce, plan, reg, validation = v)
    expect_equal(dry$status, "dry_run")
    expect_equal(vapply(dry$results, `[[`, "", "status"), c("planned", "planned"))
    expect_equal(ran$n, 0L)
    expect_true(is.null(sclet:::sclet_ai_find_design_confirmation(dry$object,
        design = list(batch = "Treatment"))))
})

test_that("a legitimate confirm_design -> run_integration chain validates and runs to completion", {
    skip_if_not_installed("batchelor")
    sce <- gate_fixture()
    reg <- sclet.ai::AIDefaultExecutionRegistry(sce, include = "all")
    plan <- gate_plan(sce, "chain_ok", list(
        list(id = "s1", action = "confirm_design",
            params = list(batch = "Treatment")),
        list(id = "s2", action = "run_integration",
            params = list(batch = "Treatment", method = "fastMNN"))))
    v <- sclet.ai::ValidateAIPlan(plan, object = sce, registry = reg, strict = TRUE)
    expect_true(v$valid)
    x <- suppressWarnings(suppressMessages(
        ExecuteAIPlan(sce, plan, reg, validation = v, dry_run = FALSE,
            confirmation = v$confirmation_token)))
    expect_equal(x$status, "completed")
    expect_equal(vapply(x$results, `[[`, "", "status"), c("completed", "completed"))
    expect_true("corrected" %in% SingleCellExperiment::reducedDimNames(x$object))
    expect_false(is.null(sclet:::sclet_ai_find_design_confirmation(x$object,
        batch = "Treatment")))
})

test_that("chains whose prerequisite an earlier step satisfies still run (pca -> neighbors)", {
    set.seed(3)
    sce <- scuttle::mockSCE(ncells = 120)
    sce <- sclet::NormalizeData(sce)
    sce <- sclet::FindVariableFeatures(sce)
    reg <- sclet.ai::AIDefaultExecutionRegistry(sce, include = "all")
    plan <- gate_plan(sce, "chain_pca", list(
        list(id = "s1", action = "run_pca", params = list(ncomponents = 10)),
        list(id = "s2", action = "find_neighbors", params = list(dims = 1:5))))
    v <- sclet.ai::ValidateAIPlan(plan, object = sce, registry = reg, strict = TRUE)
    x <- suppressWarnings(suppressMessages(
        ExecuteAIPlan(sce, plan, reg, validation = v, dry_run = FALSE,
            confirmation = v$confirmation_token)))
    expect_equal(x$status, "completed")
    expect_true("PCA" %in% SingleCellExperiment::reducedDimNames(x$object))
    expect_true(length(sclet:::sclet_get_state(x$object)$graphs) > 0L)
})

# -- a validation made without an object is not executable -----------------

test_that("probe8: validating with object = NULL yields no token and refuses to execute", {
    sce <- gate_fixture()
    reg <- sclet.ai::AIDefaultExecutionRegistry(sce, include = "all")
    ## A plan that real validation refuses (batch never confirmed) ...
    plan <- gate_plan(sce, "p8", list(
        list(id = "s1", action = "run_integration",
            params = list(batch = "Treatment", method = "fastMNN"))))
    expect_false(sclet.ai::ValidateAIPlan(plan, object = sce, registry = reg)$valid)
    ## ... validates when nothing looks at an object, but is marked as a review.
    v <- sclet.ai::ValidateAIPlan(plan, object = NULL, registry = reg)
    expect_false(v$object_bound)
    expect_null(v$confirmation_token)
    for (token in list(NULL, "sclet-confirm-guess")) {
        x <- tryCatch(
            ExecuteAIPlan(sce, plan, reg, validation = v, dry_run = FALSE,
                confirmation = token),
            error = function(e) e)
        expect_s3_class(x, "sclet_ai_validation_not_object_bound")
        expect_s3_class(x, "sclet_ai_error")
    }
})

test_that("a read-only plan validated with object = NULL is not executable either", {
    ## No token is needed for a read-only plan, so only the object binding stands
    ## between an unlooked-at plan and an object it was never checked against.
    sce <- gate_fixture()
    reg <- sclet.ai::AIDefaultExecutionRegistry(sce, include = "all")
    plan <- gate_plan(sce, "p8_read_only", list(
        list(id = "s1", action = "check_qc", params = list())))
    v <- sclet.ai::ValidateAIPlan(plan, object = NULL, registry = reg)
    expect_false(v$requires_confirmation)
    expect_error(ExecuteAIPlan(sce, plan, reg, validation = v, dry_run = FALSE),
        class = "sclet_ai_validation_not_object_bound")
    ## The same plan validated against the object runs.
    v2 <- sclet.ai::ValidateAIPlan(plan, object = sce, registry = reg)
    expect_true(v2$object_bound)
    expect_equal(ExecuteAIPlan(sce, plan, reg, validation = v2, dry_run = FALSE)$status,
        "completed")
})

test_that("a hand-built validation is not object-bound", {
    sce <- gate_fixture()
    reg <- sclet.ai::AIDefaultExecutionRegistry(sce, include = "all")
    plan <- gate_plan(sce, "hand_built", list(
        list(id = "s1", action = "check_qc", params = list())))
    v <- sclet.ai::ValidateAIPlan(plan, object = sce, registry = reg)
    v$object_bound <- NULL
    expect_error(ExecuteAIPlan(sce, plan, reg, validation = v, dry_run = FALSE),
        class = "sclet_ai_validation_not_object_bound")
})

# -- the token trap --------------------------------------------------------

test_that("a confirmation token without its validation raises a dedicated error", {
    sce <- gate_fixture()
    reg <- sclet.ai::AIDefaultExecutionRegistry(sce, include = "all")
    plan <- gate_plan(sce, "p_trap", list(
        list(id = "s1", action = "normalize_data", params = list())))
    v <- sclet.ai::ValidateAIPlan(plan, object = sce, registry = reg, strict = TRUE)
    expect_false(is.null(v$confirmation_token))
    for (dry in c(TRUE, FALSE)) {
        x <- tryCatch(
            ExecuteAIPlan(sce, plan, reg, validation = NULL, dry_run = dry,
                confirmation = v$confirmation_token),
            error = function(e) e)
        expect_s3_class(x, "sclet_ai_confirmation_without_validation")
        expect_s3_class(x, "sclet_ai_error")
    }
    ## It is not the stale-token / no-object diagnosis.
    expect_false(inherits(x, "sclet_ai_confirmation_required"))
    expect_false(inherits(x, "sclet_ai_validation_not_object_bound"))
    ## Passing both from ONE validation works.
    ok <- ExecuteAIPlan(sce, plan, reg, validation = v, dry_run = FALSE,
        confirmation = v$confirmation_token)
    expect_equal(ok$status, "completed")
    ## No validation and no token: the engine validates itself, and a plan that
    ## needs confirmation is then refused for the token, not for a missing object.
    y <- tryCatch(ExecuteAIPlan(sce, plan, reg, dry_run = FALSE), error = function(e) e)
    expect_s3_class(y, "sclet_ai_confirmation_required")
})

# -- registry fingerprint --------------------------------------------------

test_that("the registry fingerprint is identical across two loads of the same registry", {
    sce <- gate_fixture()
    a <- sclet.ai:::sclet_ai_registry_fingerprint(sclet.ai::AIDefaultExecutionRegistry(sce, include = "all"))
    b <- sclet.ai:::sclet_ai_registry_fingerprint(sclet.ai::AIDefaultExecutionRegistry(sce, include = "all"))
    expect_identical(a, b)
    ## A prerequisite parsed with and without srcrefs digests identically.
    code <- "function(object, params, planned = NULL) {\n  # a comment\n  TRUE\n}"
    with_src <- eval(parse(text = code, keep.source = TRUE))
    without_src <- eval(parse(text = code, keep.source = FALSE))
    expect_identical(sclet.ai:::sclet_ai_function_digest_text(with_src),
        sclet.ai:::sclet_ai_function_digest_text(without_src))
})

test_that("the registry fingerprint moves with prerequisites, output_schema and allowed_state_types", {
    sce <- gate_fixture()
    reg <- sclet.ai::AIDefaultExecutionRegistry(sce, include = "all")
    base <- sclet.ai:::sclet_ai_registry_fingerprint(reg)
    real <- reg[["run_integration"]]
    variant <- function(...) {
        args <- list(
            name = "run_integration", description = real$description,
            input_schema = real$input_schema, handler = real$handler,
            prerequisites = real$prerequisites,
            output_schema = real$output_schema,
            allowed_state_types = real$allowed_state_types)
        args[names(list(...))] <- list(...)
        out <- reg
        out[["run_integration"]] <- do.call(AIAction, args)
        sclet.ai:::sclet_ai_registry_fingerprint(out)
    }
    ## Rebuilding the action unchanged is the control.
    expect_identical(variant(), base)
    ## Removing the gate (a prerequisite that always passes).
    expect_false(identical(base,
        variant(prerequisites = function(object, params, planned = NULL) TRUE)))
    ## Weakening the gate body.
    expect_false(identical(base, variant(prerequisites = function(object, params, planned = NULL) {
        if (is.null(params$batch)) return("missing batch")
        TRUE
    })))
    expect_false(identical(base,
        variant(allowed_state_types = c(real$allowed_state_types, "milo"))))
    expect_false(identical(base,
        variant(allowed_state_types = character())))
    expect_false(identical(base,
        variant(output_schema = list(allowed_reductions = "corrected"))))
})

test_that("an execution against a registry with a weakened gate is refused as stale", {
    sce <- gate_fixture()
    reg <- sclet.ai::AIDefaultExecutionRegistry(sce, include = "all")
    plan <- gate_plan(sce, "p_weak", list(
        list(id = "s1", action = "normalize_data", params = list())))
    v <- sclet.ai::ValidateAIPlan(plan, object = sce, registry = reg, strict = TRUE)
    real <- reg[["normalize_data"]]
    weak <- reg
    weak[["normalize_data"]] <- sclet.ai::AIAction(
        name = "normalize_data", description = real$description,
        input_schema = real$input_schema, handler = real$handler,
        output_schema = real$output_schema,
        allowed_state_types = real$allowed_state_types,
        prerequisites = function(object, params, planned = NULL) TRUE)
    expect_error(
        ExecuteAIPlan(sce, plan, weak, validation = v, dry_run = FALSE,
            confirmation = v$confirmation_token),
        class = "sclet_ai_stale_registry")
})

test_that("a validation with no registry fingerprint is refused, not waved through", {
    sce <- gate_fixture()
    reg <- sclet.ai::AIDefaultExecutionRegistry(sce, include = "all")
    plan <- gate_plan(sce, "p_no_fp", list(
        list(id = "s1", action = "normalize_data", params = list())))
    v <- sclet.ai::ValidateAIPlan(plan, object = sce, registry = reg, strict = TRUE)
    stripped <- v
    stripped$registry_fingerprint <- NULL
    for (dry in c(TRUE, FALSE)) {
        expect_error(
            ExecuteAIPlan(sce, plan, reg, validation = stripped, dry_run = dry,
                confirmation = v$confirmation_token),
            class = "sclet_ai_missing_registry_fingerprint")
    }
    na_fp <- v
    na_fp$registry_fingerprint <- NA_character_
    expect_error(
        ExecuteAIPlan(sce, plan, reg, validation = na_fp, dry_run = TRUE),
        class = "sclet_ai_missing_registry_fingerprint")
})

# -- confirm_design: the promised id is the written id ----------------------

test_that("confirm_design promises exactly the record id it really writes", {
    sce <- gate_fixture()
    reg <- sclet.ai::AIDefaultExecutionRegistry(sce, include = "all")
    cases <- list(
        list(batch = "Treatment"),
        list(condition = "Cell_Cycle"),
        list(individual = "donor"),
        list(specimen = "donor"),
        list(individual = "donor", batch = "Treatment"),
        list(specimen = "donor", condition = "Cell_Cycle", batch = "Treatment"),
        list(specimen = "donor", individual = "Mutation_Status",
            condition = "Cell_Cycle", batch = "Treatment")
    )
    for (i in seq_along(cases)) {
        params <- cases[[i]]
        promised <- sclet.ai:::sclet_ai_planned_state_records(reg$confirm_design, params)
        plan <- gate_plan(sce, paste0("p_id_", i), list(
            list(id = "s1", action = "confirm_design", params = params)))
        v <- sclet.ai::ValidateAIPlan(plan, object = sce, registry = reg, strict = TRUE)
        x <- ExecuteAIPlan(sce, plan, reg, validation = v, dry_run = FALSE,
            confirmation = v$confirmation_token)
        expect_equal(x$status, "completed")
        written <- names(sclet:::sclet_get_state_records(x$object, "ai_design_confirmation"))
        expect_equal(unname(unlist(promised$ai_design_confirmation)), written,
            info = paste(names(params), collapse = "+"))
        ## And the record the planner promised really carries the roles asked for.
        rec <- sclet:::sclet_get_state_records(x$object, "ai_design_confirmation")[[1L]]
        expect_setequal(names(rec$summary$design),
            names(sclet:::sclet_ai_design_roles_from_params(params)))
    }
    ## No role named, nothing promised (not the old `design;=`).
    expect_length(sclet.ai:::sclet_ai_planned_state_records(reg$confirm_design, list()), 0L)
})
