#' Build the outbound payload an external agent may send to a model
#'
#' `GetAIAgentPayload()` is the one public door for model-bound data. It builds
#' a surface with the existing getters -- [GetAnalysisLedger()],
#' [GetAIProfile()], or [RenderAIReport()] -- and runs it through the privacy
#' layer, so a caller cannot forget to sanitize before handing it to a provider.
#'
#' A ledger or profile comes back as a bounded, allowlisted structure with the
#' sanitizer's `policy` alongside it; redactions are listed in
#' `policy$redacted_fields` and `policy$requires_user_consent` says whether the
#' caller must ask the user first. The sanitizer also sees the object: any
#' string that equals a *result label* of it -- a level of the active identity,
#' of a column the identity determines, or of a column sclet recorded as an
#' analysis output -- is replaced by a placeholder, whatever field it sits in
#' (exact whole-string match; levels of design columns are exempt), and the
#' redaction names the path and the rule `result_label`, never the label. A report is different: it is free-form prose
#' built from recorded findings, so it is not bounded or truncated here, and
#' `policy$requires_user_consent` is always `TRUE` -- review it before sending
#' it anywhere.
#'
#' @param object A `SingleCellExperiment` object.
#' @param what Which surface to build: `"ledger"`, `"profile"`, or `"report"`.
#' @param privacy Privacy level for the ledger and profile surfaces: `"strict"`
#'   refuses unknown fields, `"standard"` redacts them, `"local"` tolerates
#'   them. Ignored for reports, which are never bounded.
#' @param detail Ledger detail level: `"summary"` or `"full"`.
#' @param include_artifacts Include bounded artifact references (and recorded
#'   findings) in ledger records. Defaults to `FALSE`.
#' @param include_data Include bounded metadata previews in the ledger.
#'   Complete expression matrices are never included. Defaults to `FALSE`.
#' @param target Optional ledger context target(s), such as `"status"`,
#'   `"qc"`, `"planning"`, or `"markers"`.
#' @param record_id Report to render. `NULL` renders the newest recorded AI
#'   result.
#' @param user_consent Whether the user has already agreed to send fields the
#'   sanitizer cannot classify (values that would otherwise be redacted in
#'   `"standard"` mode). Defaults to `FALSE`; check
#'   `policy$requires_user_consent` before sending.
#' @return A list with `what`, the sanitized `payload`, and the privacy
#'   `policy`.
#' @examples
#' sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
#' out <- GetAIAgentPayload(sce, what = "profile")
#' out$payload$design$condition$column
#' out$policy$requires_user_consent
#' @export
GetAIAgentPayload <- function(
    object,
    what = c("ledger", "report", "profile"),
    privacy = c("strict", "standard", "local"),
    detail = c("summary", "full"),
    include_artifacts = FALSE,
    include_data = FALSE,
    target = NULL,
    record_id = NULL,
    user_consent = FALSE
) {
    what <- match.arg(what)
    privacy <- match.arg(privacy)
    detail <- match.arg(detail)
    if (identical(what, "report")) {
        text <- paste(RenderAIReport(object, id = record_id), collapse = "\n")
        # A report is prose, not a bounded structure: the scan does not apply,
        # and nothing is truncated, so consent is mandatory rather than derived.
        policy <- sclet_ai_payload_policy_from_scan(list(
            payload = list(report = text),
            allowed_fields = "report",
            redacted_fields = character(),
            warnings = paste(
                "report is free-form text derived from recorded findings;",
                "review it before it is sent to a provider"
            ),
            requires_user_consent = TRUE
        ))
        return(list(what = what, payload = list(report = text), policy = policy))
    }
    surface <- if (identical(what, "profile")) {
        GetAIProfile(object)
    } else {
        GetAnalysisLedger(
            object,
            detail = detail,
            target = target,
            include_artifacts = isTRUE(include_artifacts),
            include_data = isTRUE(include_data)
        )
    }
    # The object goes in so the scanner can also redact strings that are result
    # labels of it (rule 'result_label'), not only judge field names.
    sanitized <- sclet_ai_sanitize_context(object, surface, privacy, user_consent)
    list(what = what, payload = sanitized$payload, policy = sanitized$policy)
}
