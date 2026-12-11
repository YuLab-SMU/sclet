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
    what = c("ledger", "report", "profile", "previous_round", "registry"),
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
    if (identical(what, "previous_round")) {
        # The previous round is TWO records (an ai_execution record and an
        # ai_report record); finding and pairing them is the engine's job, not
        # the agent's. An agent that resumes a round should not have to know
        # which key holds which half.
        previous <- tryCatch(
            sclet_ai_previous_round_summary(sclet_get_state(object)),
            error = function(e) NULL)
        # One shape either way: `previous_round` holds the summary or NULL, and
        # `status` says which case this is, so a caller never has to guess from
        # the absence of a key.
        surface <- list(previous_round = previous,
            status = if (is.null(previous)) "first_round"
                     else as.character(previous$status %||% "unknown"))
        if (is.null(previous)) {
            # `status` (not `note`: `note` is on the privacy deny list).
        }
    } else if (identical(what, "registry")) {
        # The agent needs the full contract, not a clipped catalog: types,
        # enums, output schema and side-effect flags decide which action it may
        # call and which parameters it must supply (2026-12-11).
        registry <- AIDefaultExecutionRegistry(object, include = "all")
        surface <- list(
            fingerprint = GetAnalysisLedger(object)$fingerprint,
            n_actions = length(registry),
            actions = unname(lapply(names(registry), function(name) {
                descriptor <- registry[[name]]
                list(
                    action = name,
                    description = as.character(descriptor$description %||% "")[[1L]],
                    input_schema = descriptor$input_schema %||% list(),
                    output_schema = descriptor$output_schema %||% list(),
                    returns = as.character(descriptor$returns %||% NA_character_)[[1L]],
                    requires_confirmation = isTRUE(descriptor$requires_confirmation),
                    mutates_object = isTRUE(descriptor$mutates_object),
                    estimated_cost = descriptor$estimated_cost %||% NA_character_,
                    idempotent = isTRUE(descriptor$idempotent),
                    replaces_object = isTRUE(descriptor$replaces_object),
                    planner_visible = isTRUE(descriptor$planner_visible),
                    has_prerequisites = is.function(descriptor$prerequisites)
                )
            }))
        )
    } else if (identical(what, "profile")) {
        surface <- GetAIProfile(object)
    } else {
        surface <- GetAnalysisLedger(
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
