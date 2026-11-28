#' Close a round: record what it established, then render the report
#'
#' A round is not finished when [ExecuteAIPlan()] returns. Execution writes an
#' `ai_execution` record, but the round's own record -- the `ai_report` the next
#' round reads -- is a second write, and an external agent that skips it sees
#' `first_round` for ever: [GetAIAgentPayload()] with
#' `what = "previous_round"` looks for the `ai_report` record, and
#' [RenderAIReport()] has nothing to render. Measured 2026-11-28 while writing
#' the external-agent loop; the skill said "render the report" without saying
#' how the record comes to exist.
#'
#' `CloseAIRound()` does both, with the id the next round looks for
#' (`ai_report_<plan_id>`). Pass what the round established in `answer` and
#' `findings`, at the claim level the recorded evidence supports; the result is
#' validated by [RecordAIResult()], and the report's self-check re-derives every
#' claim from the evidence afterwards.
#'
#' @param object The object returned by [ExecuteAIPlan()] (or the plan's own
#'   object if the round produced no change).
#' @param plan The plan that was executed.
#' @param executed The value [ExecuteAIPlan()] returned.
#' @param answer One or two sentences: what this round established.
#' @param findings A list of finding records (`id`, `statement`, `claim_level`,
#'   `evidence_ids`), as [RecordAIResult()] validates them.
#' @param warnings,recommendations Lists, as [RecordAIResult()] validates them.
#' @param render Render the report and its self-check (default `TRUE`).
#' @return A list with `object`, `report_id` and (when `render = TRUE`) `report`.
#' @seealso [RecordAIResult()], [RenderAIReport()], [GetAIAgentPayload()],
#'   [ExecuteAIPlan()]
#' @family AI entry points
#' @examples
#' \dontrun{
#' out <- CloseAIRound(executed$object, plan, executed,
#'     answer = "clustered into two groups and tested markers")
#' GetAIAgentPayload(out$object, what = "previous_round")$payload$status
#' }
#' @export
CloseAIRound <- function(object, plan, executed, answer = NULL,
    findings = list(), warnings = list(), recommendations = list(),
    render = TRUE) {
    if (is.null(executed$status) || is.null(executed$object)) {
        sclet_ai_error("sclet_ai_round_unclosable",
            paste0("`executed` must be the value of ExecuteAIPlan(): it has no ",
                "`status`/`object`. A round is recorded from what execution ",
                "returned, not from the plan."))
    }
    status <- as.character(executed$status)[[1L]]
    if (!status %in% c("completed", "completed_with_errors")) {
        sclet_ai_error("sclet_ai_round_unclosable",
            paste0("Refusing to record a round that did not run: execution ",
                "status was ", shQuote(status), ". A failed round is recorded ",
                "by recording its errors, not by a report that says it ",
                "succeeded."))
    }
    plan_id <- plan$plan_id %||% executed$plan_id %||% NULL
    if (is.null(plan_id) || !nzchar(as.character(plan_id)[[1L]])) {
        sclet_ai_error("sclet_ai_round_unclosable",
            "`plan` has no `plan_id`; the report id is derived from it.")
    }
    plan_id <- as.character(plan_id)[[1L]]
    base_id <- paste0("ai_report_", plan_id)
    # The object passed in carries what earlier closes wrote: reading
    # executed$object would hand a second close the same id.
    existing <- names(sclet_get_state(object)$analyses %||% list())
    id <- base_id
    if (id %in% existing) {
        n <- 2L
        while (paste0(base_id, "_", n) %in% existing) n <- n + 1L
        id <- paste0(base_id, "_", n)
    }
    result <- list(
        task = as.character(plan$task %||% "analysis_round")[[1L]],
        answer = if (is.null(answer)) "" else as.character(answer)[[1L]],
        findings = findings,
        evidence = list(),
        warnings = warnings,
        recommendations = recommendations,
        proposed_actions = list(),
        success_criteria = list(),
        stop_conditions = list(),
        context = list(
            plan_id = plan_id,
            fingerprint = GetAnalysisLedger(executed$object)$fingerprint
        ),
        # `params` in the record is this metadata, and the next round reads the
        # round status from it: without it the report says status "unknown".
        # `round_status` is the key the next round reads (params$round_status);
        # `status` alone left it reporting "unknown".
        # `round_status` is the key the next round reads (params$round_status);
        # `execution_id` is how it pairs this report with the execution record --
        # without it the next round says "completed" but names no execution.
        metadata = list(source = "CloseAIRound", round_status = status,
            plan_id = plan_id,
            execution_id = as.character(executed$execution_id %||% NA_character_)[[1L]])
    )
    class(result) <- c("sclet_ai_result", "list")
    object <- RecordAIResult(executed$object, result, id = id)
    report <- if (isTRUE(render)) {
        RenderAIReport(object, id = id)
    } else {
        NULL
    }
    list(object = object, report_id = id, report = report)
}
