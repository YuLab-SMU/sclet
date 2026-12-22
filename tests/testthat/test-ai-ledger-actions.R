# The public ledger door must show the real action catalog (2026-12-11).

testthat::skip_if_not_installed("sclet.ai")
test_that("GetAnalysisLedger exposes available actions", {
    sce <- scuttle::mockSCE(ncells = 20, ngenes = 30)
    ledger <- GetAnalysisLedger(sce)
    expect_gt(length(ledger$available_actions), 0L)
    expect_true(any(vapply(ledger$available_actions,
        function(a) identical(a$action %||% a$name %||% "", "run_de_test"),
        logical(1L))))
})

test_that("populating the catalog does not change the object fingerprint", {
    sce <- scuttle::mockSCE(ncells = 20, ngenes = 30)
    with_registry <- sclet:::sclet_ai_build_context(sce,
        registry = sclet.ai::AIDefaultExecutionRegistry(sce, include = "all"))
    without <- sclet:::sclet_ai_build_context(sce,
        registry = AIExecutionRegistry(list()))
    expect_identical(with_registry$fingerprint, without$fingerprint)
})

test_that("claim vocabularies are exported as data", {
    levels <- AIClaimLevels()
    expect_true("associated" %in% levels$evidence)
    expect_true("hypothesis" %in% levels$finding)
})

test_that("previous_round carries the answer and citations", {
    sce <- scuttle::mockSCE(ncells = 20, ngenes = 30)
    sce <- sclet:::sclet_set_state_record(sce, "detest", list(method = "a"), id = "x")
    ev <- list(id = "ev:x", values = list(n = 1), kind = "deterministic_summary",
        claim_level = "observed", label = "demo")
    sce <- sclet:::sclet_ai_record_evidence_for_run(sce, ev, source = "x")
    result <- structure(list(task = "report", answer = "The previous answer.",
        findings = list(list(statement = "A finding", claim_level = "observed",
            evidence_refs = "ev:x")),
        evidence = list(), warnings = list(), recommendations = list(),
        proposed_actions = list(), success_criteria = list(),
        stop_conditions = list(),
        context = list(fingerprint = GetAnalysisLedger(sce)$fingerprint),
        metadata = list(source = "test", round_status = "completed",
            execution_id = "exec:1")), class = c("sclet_ai_result", "list"))
    sce <- sclet.ai::RecordAIResult(sce, result, id = "ai_report_test")
    prev <- sclet.ai::GetAIAgentPayload(sce, what = "previous_round")$payload$previous_round
    expect_identical(prev$status, "completed")
    expect_match(prev$answer, "previous answer")
    expect_true("ev:x" %in% prev$evidence_refs)
    expect_identical(prev$findings[[1L]]$claim_level, "observed")
})

test_that("the registry payload carries full action contracts", {
    sce <- scuttle::mockSCE(ncells = 20, ngenes = 30)
    p <- sclet.ai::GetAIAgentPayload(sce, what = "registry")$payload
    de <- Filter(function(a) identical(a$action, "run_de_test"), p$actions)[[1L]]
    expect_true(is.list(de$input_schema))
    expect_gt(length(de$input_schema), 0L)
    expect_true("requires_confirmation" %in% names(de))
    expect_true("planner_visible" %in% names(de))
    expect_false(is.null(de$description))
})
