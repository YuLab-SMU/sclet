# A round must leave the two records the next round reads. ExecuteAIPlan() writes
# the execution; CloseAIRound() writes the report with the id the engine looks
# for. Without it an external agent sees first_round for ever (measured
# 2026-11-28 while writing the external-agent loop).

testthat::skip_if_not_installed("sclet.ai")
round_sce <- function() {
    set.seed(3)
    scuttle::mockSCE(ncells = 80, ngenes = 200)
}

round_plan <- function(sce) {
    ReadAIPlan(sprintf('{
      "task": "close_round",
      "context_fingerprint": "%s",
      "actions": [
        {"id": "s1", "action": "normalize_data"},
        {"id": "s2", "action": "run_pca", "params": {"ncomponents": 5}, "depends_on": "s1"}
      ]
    }', GetAnalysisLedger(sce)$fingerprint))
}

round_execute <- function(sce, plan) {
    registry <- sclet.ai::AIDefaultExecutionRegistry(sce, include = "all")
    validation <- sclet.ai::ValidateAIPlan(plan, object = sce, registry = registry, strict = TRUE)
    ExecuteAIPlan(sce, plan, registry, validation = validation, dry_run = FALSE,
        confirmation = validation$confirmation_token)
}

test_that("closing a round makes the next round see it", {
    sce <- round_sce()
    plan <- round_plan(sce)
    executed <- round_execute(sce, plan)
    expect_identical(executed$status, "completed")
    # Before closing, the engine is honest: there is no report to read.
    before <- sclet.ai::GetAIAgentPayload(executed$object, what = "previous_round")$payload
    expect_identical(before$status, "first_round")

    closed <- CloseAIRound(executed$object, plan, executed,
        answer = "normalised and reduced")
    after <- sclet.ai::GetAIAgentPayload(closed$object, what = "previous_round")$payload
    expect_identical(after$status, "completed")
    expect_identical(after$previous_round$report_id, closed$report_id)
    # The two records of the round are paired by the engine, not by the agent.
    expect_true(nzchar(after$previous_round$execution_id))
    expect_identical(after$previous_round$report_id, paste0("ai_report_", plan$plan_id))
})

test_that("the round's report is rendered and its self-check runs", {
    sce <- round_sce()
    plan <- round_plan(sce)
    executed <- round_execute(sce, plan)
    closed <- CloseAIRound(executed$object, plan, executed, answer = "done")
    expect_type(closed$report, "character")
    expect_true(any(grepl("verification|Verification", closed$report)))
    expect_true(any(grepl(closed$report_id, closed$report, fixed = TRUE)))
})

test_that("a second close of the same plan gets its own record, not a collision", {
    sce <- round_sce()
    plan <- round_plan(sce)
    executed <- round_execute(sce, plan)
    first <- CloseAIRound(executed$object, plan, executed, answer = "one")
    second <- CloseAIRound(first$object, plan, executed, answer = "two")
    expect_false(identical(first$report_id, second$report_id))
    # The second close reports the SECOND round's report.
    after <- sclet.ai::GetAIAgentPayload(second$object, what = "previous_round")$payload
    expect_identical(after$previous_round$report_id, second$report_id)
})

test_that("a round that did not run is refused", {
    sce <- round_sce()
    plan <- round_plan(sce)
    executed <- round_execute(sce, plan)
    failed <- executed
    failed$status <- "failed"
    expect_error(CloseAIRound(failed$object, plan, failed),
        "did not run", class = "sclet_ai_round_unclosable")
    expect_error(CloseAIRound(executed$object, list(plan_id = "x"), list()),
        "ExecuteAIPlan", class = "sclet_ai_round_unclosable")
})
