## Gate gaps the 2026-11-27 offline execution sweep found: a plan VALIDATED and
## then the step died with an opaque error, i.e. the validation-time gate (an
## action's `prerequisites`) was weaker than what its handler needs.
##
##   run_milo                      a PCA narrower than Milo's `d` (default 30)
##   run_integration (fastMNN)     no scran HVG statistics to pick genes from
##   summarize_multimodal_evidence did not credit a planned
##                                 run_multimodal_registration like its siblings
##
## Every case runs the real registry on a real (small) object. The refusal is
## asserted by the gate's NAME -- the machine-readable prefix the engine itself
## reports as `gate` -- never by message text; the legitimate plans are asserted
## by the object they leave behind.

testthat::skip_if_not_installed("sclet.ai")
gap_gate <- function(verdict) {
    if (isTRUE(verdict)) return(NA_character_)
    sub(":.*$", "", paste(verdict, collapse = "; "))
}

gap_plan <- function(sce, id, actions) {
    list(plan_id = id, task = "t",
        context_fingerprint = GetAnalysisLedger(sce)$fingerprint,
        actions = actions)
}

gap_execute <- function(sce, plan, reg) {
    v <- sclet.ai::ValidateAIPlan(plan, object = sce, registry = reg)
    expect_true(v$valid, info = paste(v$errors, collapse = " | "))
    ExecuteAIPlan(sce, plan, reg, validation = v, dry_run = FALSE,
        confirmation = v$confirmation_token)
}

## The planned view after a plan's earlier steps, as validation builds it.
gap_planned <- function(sce, reg, steps) {
    planned <- sclet.ai:::sclet_ai_plan_capabilities(sce)
    for (step in steps) {
        planned <- sclet.ai:::sclet_ai_apply_planned_output(
            planned, reg[[step$action]], step$params)
    }
    planned
}

# -- run_milo: the PCA must be as wide as the d Milo will use ---------------

gap_milo_fixture <- function(ncomponents) {
    set.seed(1)
    sce <- sclet::NormalizeData(scuttle::mockSCE(600, 300))
    sce$sample <- paste0("s", rep(1:8, length.out = ncol(sce)))
    sce$condition <- ifelse(sce$sample %in% paste0("s", 1:4), "a", "b")
    sclet::RunPCA(sce, n_pcs = ncomponents)
}

gap_milo_params <- function(...) {
    c(list(sample_col = "sample", condition_col = "condition",
        contrasts = "b - a"), list(...))
}

gap_milo_plan <- function(sce, id, run_milo_params, before = list()) {
    gap_plan(sce, id, c(before, list(
        list(id = "s_design", action = "confirm_design",
            params = list(specimen = "sample", condition = "condition")),
        list(id = "s_milo", action = "run_milo", params = run_milo_params,
            depends_on = "s_design"))))
}

test_that("run_milo refuses a PCA narrower than the resolved d, with a named gate", {
    skip_if_not_installed("miloR")
    skip_if_not_installed("edgeR")
    sce <- gap_milo_fixture(10)
    reg <- sclet.ai::AIDefaultExecutionRegistry(sce, include = "all")
    milo <- reg[["run_milo"]]
    confirmed <- ConfirmAIDesignSemantics(sce,
        design = list(sample = "sample", condition = "condition"))

    ## The default d (30) is the resolved value: a 10-component PCA is too narrow.
    expect_equal(gap_gate(milo$prerequisites(confirmed, gap_milo_params())),
        "pca_too_few_components")
    ## ... and so is any ONE of d1/d2/d3 that exceeds it.
    expect_equal(gap_gate(milo$prerequisites(confirmed,
        gap_milo_params(d1 = 10, d2 = 10, d3 = 11))), "pca_too_few_components")
    ## Execution-time re-gate (planned = NULL) names the same gate.
    expect_equal(sclet.ai:::sclet_ai_execution_gate_problem(milo, confirmed,
        gap_milo_params())$gate, "pca_too_few_components")

    ## At validation: the plan is refused, strictly as an invalid plan.
    plan <- gap_milo_plan(sce, "gap_milo_narrow", gap_milo_params())
    v <- sclet.ai::ValidateAIPlan(plan, object = sce, registry = reg)
    expect_false(v$valid)
    expect_null(v$confirmation_token)
    expect_error(sclet.ai::ValidateAIPlan(plan, object = sce, registry = reg, strict = TRUE),
        class = "sclet_ai_invalid_plan")

    ## A width that is only PROMISED by an earlier run_pca step counts too: the
    ## planned width (10), not the width of whatever PCA is on the object now.
    wide <- gap_milo_fixture(40)
    planned <- gap_planned(wide, reg, list(
        list(action = "run_pca", params = list(ncomponents = 10))))
    expect_equal(planned$reduction_dims$PCA, 10L)
    expect_equal(gap_gate(milo$prerequisites(
        ConfirmAIDesignSemantics(wide,
            design = list(sample = "sample", condition = "condition")),
        gap_milo_params(), planned)), "pca_too_few_components")
})

test_that("run_milo exposes exactly RunMilo's own dimension arguments, and they reach it", {
    skip_if_not_installed("miloR")
    reg <- sclet.ai::AIDefaultExecutionRegistry(gap_milo_fixture(10), include = "all")
    schema <- reg[["run_milo"]]$input_schema
    for (arg in c("d1", "d2", "d3")) {
        expect_true(arg %in% names(schema))
        expect_true(arg %in% names(formals(RunMilo)))
    }
    ## The default the gate assumes is RunMilo's own.
    expect_equal(unname(sclet.ai:::sclet_ai_milo_dims(list())),
        unname(unlist(lapply(formals(RunMilo)[c("d1", "d2", "d3")], eval))))
    expect_equal(unname(sclet.ai:::sclet_ai_milo_dims(list(d1 = 10, d3 = 5))),
        c(10L, 30L, 5L))
})

test_that("run_milo executes on a PCA wide enough for the d it was given", {
    skip_if_not_installed("miloR")
    skip_if_not_installed("edgeR")
    sce <- gap_milo_fixture(10)
    reg <- sclet.ai::AIDefaultExecutionRegistry(sce, include = "all")
    ## d = 10 on a 10-component PCA: the legitimate plan validates ...
    plan <- gap_milo_plan(sce, "gap_milo_ok",
        gap_milo_params(d1 = 10, d2 = 10, d3 = 10, name = "gapmilo"))
    out <- suppressWarnings(suppressMessages(gap_execute(sce, plan, reg)))
    ## ... and really runs: every step completed, and the Milo record exists.
    expect_equal(out$status, "completed")
    expect_equal(vapply(out$results, `[[`, "", "status"),
        c("completed", "completed"))
    expect_true("gapmilo" %in% names(
        sclet:::sclet_get_state_records(out$object, "milo")))
    expect_equal(ncol(out$object), ncol(sce))

    ## A PCA as wide as the default d validates with the default d.
    wide <- gap_milo_fixture(40)
    wide_reg <- sclet.ai::AIDefaultExecutionRegistry(wide, include = "all")
    expect_true(sclet.ai::ValidateAIPlan(
        gap_milo_plan(wide, "gap_milo_wide", gap_milo_params()),
        object = wide, registry = wide_reg)$valid)
    ## ... and so does a plan whose OWN run_pca step provides the width.
    plan_wide <- gap_milo_plan(sce, "gap_milo_promised", gap_milo_params(),
        before = list(list(id = "s_pca", action = "run_pca",
            params = list(ncomponents = 40))))
    plan_wide$actions[[2]]$depends_on <- "s_pca"
    expect_true(sclet.ai::ValidateAIPlan(plan_wide, object = sce, registry = reg)$valid)
})

# -- run_integration(fastMNN): the gene source must exist -------------------

gap_batch_fixture <- function() {
    set.seed(11)
    sce <- sclet::NormalizeData(scuttle::mockSCE(ncells = 160, ngenes = 300))
    sce$batch <- rep(c("b1", "b2"), each = 80)
    sclet::RunPCA(sce, n_pcs = 10)
}

test_that("fastMNN without scran HVG statistics is refused at validation, with a named gate", {
    skip_if_not_installed("batchelor")
    sce <- gap_batch_fixture()
    reg <- sclet.ai::AIDefaultExecutionRegistry(sce, include = "all")
    integ <- reg[["run_integration"]]
    confirmed <- ConfirmAIDesignSemantics(sce, design = list(batch = "batch"))
    params <- list(method = "fastMNN", batch = "batch")

    expect_equal(gap_gate(integ$prerequisites(confirmed, params)),
        "hvg_statistics_missing")
    expect_equal(sclet.ai:::sclet_ai_execution_gate_problem(integ, confirmed,
        params)$gate, "hvg_statistics_missing")
    ## Other methods do not read HVG statistics.
    expect_false(identical(gap_gate(integ$prerequisites(confirmed,
        list(method = "Harmony", batch = "batch"))), "hvg_statistics_missing"))

    plan <- gap_plan(sce, "gap_fmnn_nohvg", list(
        list(id = "s1", action = "confirm_design",
            params = list(batch = "batch")),
        list(id = "s2", action = "run_integration", params = params,
            depends_on = "s1")))
    v <- sclet.ai::ValidateAIPlan(plan, object = sce, registry = reg)
    expect_false(v$valid)
    expect_error(sclet.ai::ValidateAIPlan(plan, object = sce, registry = reg, strict = TRUE),
        class = "sclet_ai_invalid_plan")

    ## A promised seurat run does not leave what BatchRemover reads.
    planned <- gap_planned(sce, reg, list(list(
        action = "find_variable_features", params = list(method = "seurat"))))
    expect_equal(gap_gate(integ$prerequisites(confirmed, params, planned)),
        "hvg_statistics_missing")
    ## A scran promise does.
    planned <- gap_planned(sce, reg, list(list(
        action = "find_variable_features", params = list(method = "scran"))))
    expect_true(isTRUE(integ$prerequisites(confirmed, params, planned)))
})

test_that("fastMNN is accepted when statistics are on the object or genes are supplied", {
    skip_if_not_installed("batchelor")
    sce <- gap_batch_fixture()
    reg <- sclet.ai::AIDefaultExecutionRegistry(sce, include = "all")
    integ <- reg[["run_integration"]]
    confirmed <- ConfirmAIDesignSemantics(sce, design = list(batch = "batch"))
    params <- list(method = "fastMNN", batch = "batch")

    with_hvg <- sclet::FindVariableFeatures(confirmed, method = "scran", n_features = 50)
    expect_true(isTRUE(integ$prerequisites(with_hvg, params)))
    expect_true(isTRUE(integ$prerequisites(confirmed,
        c(params, list(features = rownames(sce)[1:50])))))
})

test_that("fastMNN runs after a planned find_variable_features(scran), crediting the promise", {
    skip_if_not_installed("batchelor")
    sce <- gap_batch_fixture()
    reg <- sclet.ai::AIDefaultExecutionRegistry(sce, include = "all")
    plan <- gap_plan(sce, "gap_fmnn_ok", list(
        list(id = "s0", action = "find_variable_features",
            params = list(method = "scran", nfeatures = 100L)),
        list(id = "s1", action = "confirm_design",
            params = list(batch = "batch"), depends_on = "s0"),
        list(id = "s2", action = "run_integration",
            params = list(method = "fastMNN", batch = "batch"),
            depends_on = "s1")))
    ## Validation credits the promise; the execution-time re-gate (planned =
    ## NULL) passes because the step really ran.
    out <- suppressWarnings(suppressMessages(gap_execute(sce, plan, reg)))
    expect_equal(out$status, "completed")
    expect_equal(vapply(out$results, `[[`, "", "status"), rep("completed", 3L))
    expect_true("corrected" %in% SingleCellExperiment::reducedDimNames(out$object))
    expect_true(any(c("bio", "total") %in%
        colnames(SummarizedExperiment::rowData(out$object))))
})

# -- summarize_multimodal_evidence: credit the planned registration ---------

gap_multimodal_fixture <- function(n_cells = 30L, n_genes = 40L) {
    set.seed(7)
    sce <- scuttle::mockSCE(ncells = n_cells, ngenes = n_genes)
    SingleCellExperiment::altExp(sce, "ADT") <-
        SingleCellExperiment::SingleCellExperiment(assays = list(counts = matrix(
            stats::rpois(8L * n_cells, lambda = 4), nrow = 8L, ncol = n_cells,
            dimnames = list(paste0("ADT", 1:8), colnames(sce)))))
    sce
}

test_that("summarize_multimodal_evidence credits a planned registration like its siblings", {
    sce <- gap_multimodal_fixture()
    reg <- sclet.ai::AIDefaultExecutionRegistry(sce, include = "all")
    registration <- list(id = "s1", action = "run_multimodal_registration",
        params = list(register_atac = FALSE))
    siblings <- c("check_multimodal_readiness", "summarize_multimodal_evidence",
        "compare_multimodal_evidence")

    ## On the bare object all three refuse with the same gate ...
    for (action in siblings) {
        expect_equal(gap_gate(reg[[action]]$prerequisites(sce, list())),
            "no_multimodal_record", info = action)
    }
    ## ... and all three credit the same promise.
    planned <- gap_planned(sce, reg, list(registration))
    for (action in siblings) {
        expect_true(isTRUE(reg[[action]]$prerequisites(sce, list(), planned)),
            info = action)
    }
    ## A registration that registers nothing (both modalities off) promises
    ## nothing, so every sibling still refuses.
    nothing <- gap_planned(sce, reg, list(list(action = "run_multimodal_registration",
        params = list(register_adt = FALSE, register_atac = FALSE))))
    for (action in siblings) {
        expect_equal(gap_gate(reg[[action]]$prerequisites(sce, list(), nothing)),
            "no_multimodal_record", info = action)
    }
    ## A named summary must name a record that exists or is promised.
    expect_true(isTRUE(reg[["summarize_multimodal_evidence"]]$prerequisites(
        sce, list(name = "multimodal_ADT"), planned)))
    expect_equal(gap_gate(reg[["summarize_multimodal_evidence"]]$prerequisites(
        sce, list(name = "multimodal_ATAC"), planned)), "analysis_not_available")

    ## Without the registration step the plan is still refused at validation.
    lone <- gap_plan(sce, "gap_mm_lone", list(
        list(id = "s1", action = "summarize_multimodal_evidence", params = list())))
    expect_false(sclet.ai::ValidateAIPlan(lone, object = sce, registry = reg)$valid)
})

test_that("[run_multimodal_registration, summarize_multimodal_evidence] validates and completes", {
    sce <- gap_multimodal_fixture()
    reg <- sclet.ai::AIDefaultExecutionRegistry(sce, include = "all")
    plan <- gap_plan(sce, "gap_mm_ok", list(
        list(id = "s1", action = "run_multimodal_registration",
            params = list(register_atac = FALSE)),
        list(id = "s2", action = "summarize_multimodal_evidence",
            params = list(), depends_on = "s1")))
    out <- suppressWarnings(suppressMessages(gap_execute(sce, plan, reg)))
    expect_equal(out$status, "completed")
    expect_equal(vapply(out$results, `[[`, "", "status"), c("completed", "completed"))
    expect_true("multimodal_ADT" %in%
        names(sclet:::sclet_get_state_records(out$object, "multimodal")))
    ## The read-only step ran on the record its predecessor wrote: the same
    ## summary computed on the resulting object is a real one, not a stub.
    expect_equal(summarize_multimodal_evidence(out$object)$status, "available")
    expect_gt(out$results[[2]]$output$length, 0L)
})
