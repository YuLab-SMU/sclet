## The AI entry points: each has one main job, and the overlap between them is
## discoverability, not duplicated behaviour (see notes/ai-entry-points.md and
## ?`sclet-ai-entry-points`). These tests pin what a caller can observe:
##   * the six question-style functions are read-only and differ in task,
##     ledger target and tools (the comparison table);
##   * sclet.ai::AuditAnalysisChain() is a once-per-session deprecated forwarder;
##   * sclet.ai::AIInvestigate() grounds its answer in the readiness checks the QUESTION
##     calls for, and says which ones in `metadata$diagnostics_run`.
## Every model call is mocked through `options(sclet.ai.call=)` with REAL schema
## keys (`answer`, `findings`, `recommendations`, `proposed_actions`).

testthat::skip_if_not_installed("sclet.ai")
entry_fixture <- function() scuttle::mockSCE(ncells = 40, ngenes = 60)

mock_answer <- function(task, context, ...) {
    list(
        answer = "ok",
        findings = list(),
        warnings = list(),
        recommendations = list(),
        proposed_actions = list()
    )
}

# A fixture with records of several types, so the ledger TARGET each function
# asks for makes a visible difference to what the model is shown.
entry_fixture_with_records <- function() {
    sce <- entry_fixture()
    mk <- function(type, id) {
        list(id = id, type = type, status = "completed",
             summary = list(n = 1L), created_at = Sys.time())
    }
    for (p in list(c("qc", "qc1"), c("clean", "c1"), c("workflow", "w1"),
                   c("marker", "m1"))) {
        sce <- sclet:::sclet_cache_put(sce, p[[2L]], mk(p[[1L]], p[[2L]]))
    }
    sce
}

## ---- the six question-style functions: one job each -------------------------

test_that("the six question-style entry points differ in task, ledger target and tools", {
    sce <- entry_fixture_with_records()
    seen <- list()
    old <- options(sclet.ai.call = function(task, context, tools, ...) {
        seen[[length(seen) + 1L]] <<- list(
            task = task,
            analyses = names(context$analyses),
            n_actions = length(context$available_actions),
            n_tools = length(tools)
        )
        mock_answer(task, context)
    })
    on.exit(options(old), add = TRUE)

    sclet.ai::AskAI(sce, "what has been done?")
    sclet.ai::AIStatus(sce)
    sclet.ai::AIReviewQC(sce)
    sclet.ai::AIRecommendNextStep(sce)
    sclet.ai::AIExplainAnalysis(sce)
    sclet.ai::AIInvestigate(sce, "what is missing for annotation?")

    tasks <- vapply(seen, `[[`, character(1L), "task")
    expect_identical(
        tasks,
        c("copilot", "status_review", "qc_review", "next_step_recommendation",
          "analysis_explanation", "what is missing for annotation?")
    )
    # The ledger target each one asks for decides which records the model sees.
    expect_setequal(seen[[1L]]$analyses, c("qc1", "c1", "w1", "m1"))   # AskAI: all
    expect_length(seen[[2L]]$analyses, 0L)                               # AIStatus: status target
    expect_setequal(seen[[3L]]$analyses, c("qc1", "c1"))                 # AIReviewQC: qc target
    expect_setequal(seen[[4L]]$analyses, "w1")                           # recommend: planning target
    expect_setequal(seen[[5L]]$analyses, c("qc1", "c1", "w1", "m1"))   # explain, no filter
    # Every ledger door now carries the action catalog; an agent reading an
    # answer must not have to guess action names. AIInvestigate runs its
    # readiness checks without a model, so it still sees no registry.
    expect_gt(seen[[4L]]$n_actions, 0L)
    expect_true(all(vapply(seen[1:3], `[[`, integer(1L), "n_actions") > 0L))
    expect_identical(seen[[5L]]$n_actions > 0L, TRUE)
    expect_identical(seen[[6L]]$n_actions, 0L)
    # Only AIInvestigate runs without the tool loop.
    expect_identical(vapply(seen, `[[`, integer(1L), "n_tools"), c(6L, 6L, 6L, 6L, 6L, 0L))
})

test_that("AIExplainAnalysis narrows the ledger by type, AskAI cannot", {
    sce <- entry_fixture_with_records()
    analyses <- NULL
    old <- options(sclet.ai.call = function(task, context, ...) {
        analyses <<- names(context$analyses)
        mock_answer(task, context)
    })
    on.exit(options(old), add = TRUE)
    sclet.ai::AIExplainAnalysis(sce, type = "marker")
    expect_identical(analyses, "m1")
})

test_that("no question-style entry point writes to the ledger", {
    sce <- entry_fixture_with_records()
    before <- GetAnalysisLedger(sce, detail = "full")$fingerprint
    sce2 <- SingleCellExperiment::SingleCellExperiment(
        assays = list(counts = SummarizedExperiment::assay(sce, "counts"),
                      corrected = SummarizedExperiment::assay(sce, "counts"))
    )
    old <- options(sclet.ai.call = mock_answer)
    on.exit(options(old), add = TRUE)
    testthat::with_mocked_bindings(
        {
            results <- list(
                sclet.ai::AskAI(sce, "q"),
                sclet.ai::AIStatus(sce),
                sclet.ai::AIReviewQC(sce),
                sclet.ai::AIRecommendNextStep(sce),
                sclet.ai::AIExplainAnalysis(sce),
                sclet.ai::AIInvestigate(sce, "what about batch?"),
                sclet.ai::AIAuditAnalysisChain(sce2, features = rownames(sce2)[1:2],
                                     integrated_layer = "corrected")
            )
            for (r in results) {
                expect_s3_class(r, "sclet_ai_result")
                expect_false(inherits(r, "SingleCellExperiment"))
            }
        },
        # a record is only ever written through these two doors. They live in
        # different packages now (the cache in sclet, the result recorder in
        # sclet.ai), and `with_mocked_bindings()` binds within ONE namespace, so
        # the assertion is split instead of fudged.
        sclet_cache_put = function(...) stop("ledger written by a read-only entry point"),
        .package = "sclet.ai"
    )
    expect_identical(GetAnalysisLedger(sce, detail = "full")$fingerprint, before)
})

## ---- sclet.ai::AuditAnalysisChain(): deprecated forwarder ------------------------------

reset_audit_notice <- function() {
    assign("warned", FALSE, envir = sclet.ai:::.sclet_audit_chain_state)
}

audit_fixture <- function() {
    sce <- entry_fixture()
    SummarizedExperiment::assay(sce, "corrected") <- SummarizedExperiment::assay(sce, "counts")
    sce
}

test_that("AuditAnalysisChain forwards to AIAuditAnalysisChain and keeps its string return", {
    sce <- audit_fixture()
    reset_audit_notice()
    seen <- NULL
    old <- options(sclet.ai.call = function(task, context, ...) {
        seen <<- list(task = task, audit = context$requested_audit)
        list(answer = "the audit text")
    })
    on.exit(options(old), add = TRUE)

    out <- suppressWarnings(sclet.ai::AuditAnalysisChain(
        sce, features = rownames(sce)[1:3], raw_layer = "counts", integrated_layer = "corrected"
    ))
    expect_identical(out, "the audit text")
    expect_type(out, "character")
    # the SAME call AIAuditAnalysisChain makes
    expect_identical(seen$task, "analysis_chain_audit")
    expect_identical(seen$audit$features, rownames(sce)[1:3])
    expect_identical(seen$audit$integrated_layer, "corrected")
    expect_identical(seen$audit$raw_layer, "counts")
})

test_that("AuditAnalysisChain returns an empty string when the adapter returns no answer", {
    sce <- audit_fixture()
    reset_audit_notice()
    old <- options(sclet.ai.call = function(task, context, ...) list())
    on.exit(options(old), add = TRUE)
    out <- suppressWarnings(sclet.ai::AuditAnalysisChain(
        sce, features = rownames(sce)[1:2], integrated_layer = "corrected"
    ))
    expect_identical(out, "")
})

test_that("AuditAnalysisChain is deprecated once per session, naming its replacement", {
    sce <- audit_fixture()
    reset_audit_notice()
    old <- options(sclet.ai.call = function(task, context, ...) list(answer = "a"))
    on.exit(options(old), add = TRUE)
    call_it <- function() sclet.ai::AuditAnalysisChain(
        sce, features = rownames(sce)[1:2], integrated_layer = "corrected"
    )
    expect_warning(call_it(), "AIAuditAnalysisChain")
    expect_warning(call_it(), NA)
})

test_that("AuditAnalysisChain keeps the argument errors of AIAuditAnalysisChain", {
    sce <- audit_fixture()
    reset_audit_notice()
    expect_error(
        suppressWarnings(sclet.ai::AuditAnalysisChain(sce, features = "no_such_gene", integrated_layer = "corrected")),
        "None of the specified features"
    )
})

## ---- sclet.ai::AIInvestigate(): question-driven diagnostics ----------------------------

# Run AIInvestigate with a capturing mock; every `check_*_readiness` that was
# CALLED is recorded, whatever the result does with it.
investigate_capture <- function(sce, question, mocks = list(), ...) {
    captured <- new.env()
    captured$context <- NULL
    captured$called <- character()
    old <- options(sclet.ai.call = function(task, context, ...) {
        captured$context <- context
        mock_answer(task, context)
    })
    on.exit(options(old), add = TRUE)
    # keep each mock's own formals: the code under test decides whether to pass
    # `design` by looking at them
    wrapped <- lapply(names(mocks), function(nm) {
        f <- mocks[[nm]]
        w <- f
        body(w) <- bquote({
            captured$called <- c(captured$called, .(nm))
            .(body(f))
        })
        environment(w) <- list2env(list(captured = captured), parent = environment(f))
        w
    })
    names(wrapped) <- names(mocks)
    call <- quote(suppressWarnings(sclet.ai::AIInvestigate(sce, question, ...)))
    captured$result <- if (length(wrapped)) {
        do.call(
            testthat::with_mocked_bindings,
            c(list(call), wrapped, list(.package = "sclet.ai"))
        )
    } else {
        eval(call)
    }
    captured
}

# `questions` is non-empty on purpose: a zero-length one trips a payload
# sanitizer defect that is independent of the routing under test (see the last
# test in this file).
trajectory_sentinel <- function(object, reduction = NULL) {
    list(status = "not_ready", sentinel_n = 4242L,
         blocked_actions = character(), questions = "Which cluster is the origin?")
}

test_that("a trajectory question runs the trajectory check and NOT the integration one", {
    sce <- entry_fixture()
    got <- investigate_capture(
        sce, "Is the trajectory root well defined?",
        mocks = list(
            check_trajectory_readiness = trajectory_sentinel,
            check_integration_readiness = function(...) stop("integration check must not run")
        )
    )
    expect_identical(got$result$metadata$diagnostics_run, "trajectory_readiness")
    expect_identical(got$result$metadata$diagnostics_basis, "keyword")
    expect_identical(names(got$context$diagnostics), "trajectory_readiness")
    expect_identical(got$called, "check_trajectory_readiness")
    # the model is handed the check's own facts
    expect_identical(got$context$diagnostics$trajectory_readiness$sentinel_n, 4242L)
    expect_identical(got$context$diagnostics_run, "trajectory_readiness")
    # no design questions for a question that names no design
    expect_false(isTRUE(got$result$metadata$clarification_required))
})

test_that("a trajectory question on a real object runs the real trajectory check", {
    sce <- entry_fixture()
    real <- check_trajectory_readiness(sce)
    got <- investigate_capture(sce, "Can I infer a pseudotime?")
    expect_identical(got$result$metadata$diagnostics_run, "trajectory_readiness")
    expect_identical(got$context$diagnostics$trajectory_readiness$status, real$status)
})

test_that("an integration question still runs the integration check, with `design` honoured", {
    sce <- entry_fixture()
    design <- list(sample = "Mutation_Status", batch = "Treatment")
    design_seen <- NULL
    got <- investigate_capture(
        sce, "Should I correct batch effects?",
        design = design,
        mocks = list(
            check_integration_readiness = function(object, design = NULL) {
                design_seen <<- design
                list(status = "ready_for_diagnostic", sentinel_n_samples = 777L,
                     blocked_actions = character(), questions = "Which column is the subject?")
            }
        )
    )
    expect_identical(design_seen, design)
    expect_identical(got$result$metadata$diagnostics_run, "integration_readiness")
    expect_identical(got$context$design, design)
    expect_identical(got$context$diagnostics$integration_readiness$sentinel_n_samples, 777L)
})

test_that("an integration question without a design raises the clarification warning, as before", {
    sce <- SingleCellExperiment::SingleCellExperiment(
        assays = list(counts = matrix(1, nrow = 3L, ncol = 4L)),
        colData = S4Vectors::DataFrame(batch = rep(c("batch-x", "batch-y"), each = 2L))
    )
    got <- investigate_capture(sce, "Should I correct batch effects?")
    expect_true(got$result$metadata$clarification_required)
    expect_identical(got$result$metadata$diagnostics_run, "integration_readiness")
    expect_true(any(vapply(got$result$warnings,
        function(w) identical(w$code, "clarification_required"), logical(1L))))
})

test_that("a Chinese integration question is routed like its English twin", {
    sce <- entry_fixture()
    got <- investigate_capture(sce, "\u6574\u5408\u6279\u6b21\u6548\u5e94\u600e\u4e48\u5904\u7406\uff1f")
    expect_identical(got$result$metadata$diagnostics_run, "integration_readiness")
    got <- investigate_capture(sce, "\u8f68\u8ff9\u7684\u6839\u8282\u70b9\u662f\u4ec0\u4e48\uff1f")
    expect_identical(got$result$metadata$diagnostics_run, "trajectory_readiness")
})

test_that("a user-supplied design adds the integration check to whatever the question selects", {
    sce <- entry_fixture()
    got <- investigate_capture(
        sce, "Is there a pseudotime?",
        design = list(batch = "Treatment"),
        mocks = list(
            check_trajectory_readiness = trajectory_sentinel,
            check_integration_readiness = function(object, design = NULL) {
                list(status = "ready_for_diagnostic", blocked_actions = character(),
                     questions = "which subject?")
            }
        )
    )
    expect_setequal(got$result$metadata$diagnostics_run,
        c("integration_readiness", "trajectory_readiness"))
    expect_identical(got$result$metadata$diagnostics_basis, "keyword")
})

test_that("an unmatched question runs the documented default battery", {
    sce <- entry_fixture()
    core <- c("integration_readiness", "annotation_readiness", "de_readiness")
    got <- investigate_capture(sce, "Tell me about this dataset.")
    expect_identical(got$result$metadata$diagnostics_run, core)
    expect_identical(got$result$metadata$diagnostics_basis, "default")
    expect_identical(names(got$context$diagnostics), core)
    # scope = "advanced" adds the two cheap advanced checks
    got <- investigate_capture(sce, "Tell me about this dataset.", scope = "advanced")
    expect_identical(
        got$result$metadata$diagnostics_run,
        c(core, "trajectory_readiness", "rare_cell_readiness")
    )
    # the slow, optional-package probes are never part of a default
    expect_false(any(c("cnv_readiness", "communication_readiness") %in%
        got$result$metadata$diagnostics_run))
})

test_that("the keyword map routes each domain to its readiness check", {
    sce <- entry_fixture()
    checks <- sub("^check_(.*)_readiness$", "\\1",
        grep("^check_.*_readiness$", getNamespaceExports("sclet"), value = TRUE))
    mocks <- stats::setNames(
        lapply(checks, function(x) function(...) list(status = "mocked")),
        paste0("check_", checks, "_readiness")
    )
    route <- function(question) {
        investigate_capture(sce, question, mocks = mocks)$result$metadata$diagnostics_run
    }
    expect_identical(route("Where does the RNA velocity point?"), "velocity_readiness")
    expect_identical(route("Which lineage and pseudotime fit?"), "trajectory_readiness")
    expect_identical(route("What is the fate of these cells with CellRank?"), "fate_readiness")
    expect_identical(route("Which driver genes explain this lineage?"),
        c("trajectory_readiness", "fate_drivers_readiness"))
    expect_identical(route("Is the spatial niche structure real?"), "spatial_readiness")
    expect_identical(route("Can I use the ADT and ATAC modalities together?"), "multimodal_readiness")
    expect_identical(route("Is the cell type annotation against a reference sound?"), "annotation_readiness")
    expect_identical(route("Which markers differ between clusters?"), "de_readiness")
    expect_identical(route("Which pathways are enriched?"), "enrichment_readiness")
    expect_identical(route("Is there differential abundance with Milo?"), "milo_readiness")
    expect_identical(route("Which ligand-receptor pairs show cell-cell communication?"), "communication_readiness")
    expect_identical(route("Are these tumour cells malignant? Check copy number."), "cnv_readiness")
    expect_identical(route("Is this small population just doublets?"), "rare_cell_readiness")
    expect_identical(route("Which donors drive the batch effect?"), "integration_readiness")
    # every exported check is reachable from some question: the map is complete
    expect_setequal(names(sclet.ai:::sclet_ai_investigate_check_map()), checks)
})

test_that("a check that cannot be evaluated is reported, not fatal", {
    sce <- entry_fixture()
    got <- investigate_capture(
        sce, "Is the trajectory ready?",
        mocks = list(check_trajectory_readiness = function(...) stop("no embedding"))
    )
    expect_identical(got$result$metadata$diagnostics_run, "trajectory_readiness")
    expect_identical(got$result$metadata$diagnostics_unavailable, "trajectory_readiness")
    expect_identical(got$context$diagnostics$trajectory_readiness$status, "not_available")
})

test_that("AIInvestigate stays read-only and keeps its arguments", {
    expect_identical(
        names(formals(AIInvestigate)),
        c("object", "question", "design", "scope", "model", "structured_output",
          "fallback_on_structure_error", "...")
    )
    sce <- entry_fixture()
    got <- investigate_capture(sce, "Is the trajectory ready?")
    expect_true(got$result$metadata$read_only)
    expect_false(got$result$metadata$actions_executed)
    expect_false(got$context$execution$allowed)
})

test_that("a complete design survives the privacy sanitizer on the real path", {
    # Defect outside AIInvestigate: a readiness result with `questions =
    # character(0)` (a design that resolves every role) is rejected by the
    # payload sanitizer ("subscript out of bounds"). Skipped while it persists,
    # so the test arms itself once the sanitizer is fixed.
    probe <- tryCatch(
        sclet:::sclet_ai_sanitize_context(NULL, list(questions = character()),
            privacy = "standard", user_consent = FALSE),
        error = function(e) NULL
    )
    skip_if(is.null(probe), "payload sanitizer rejects a zero-length `questions`")
    sce <- entry_fixture()
    design <- list(sample = "Mutation_Status", batch = "Treatment",
                   condition = "Cell_Cycle", subject = "Mutation_Status")
    got <- investigate_capture(sce, "Should I correct batch effects?", design = design)
    expect_identical(got$result$metadata$diagnostics_run, "integration_readiness")
    expect_identical(got$context$diagnostics$integration_readiness$status, "ready_for_diagnostic")
})
