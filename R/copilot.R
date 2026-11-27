#' Summarize the AI-facing analysis ledger for an LLM
#'
#' This compatibility formatter uses the same bounded ledger as the newer
#' R-native AI functions. New code should prefer `GetAnalysisLedger()`.
#'
#' @param sce A `SingleCellExperiment` object.
#' @return A character string containing the structured ledger.
#' @export
#' @examples
#' sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
#' ledger <- SummarizeContextForLLM(sce)
#' cat(substr(ledger, 1, 60), "\n")
SummarizeContextForLLM <- function(sce) {
    ledger <- GetAnalysisLedger(sce, detail = "full", include_artifacts = FALSE)
    paste(
        paste(
            "You are sclet_copilot, an expert single-cell analysis assistant.",
            "Use only ledger facts; label uncertainty and do not invent causality.",
            sep = "\n"
        ),
        "=== SCLET AI LEDGER ===",
        paste(utils::capture.output(dput(ledger)), collapse = "\n"),
        sep = "\n\n"
    )
}

# Once-per-session flag for the sclet_copilot() deprecation message.
.sclet_copilot_state <- new.env(parent = emptyenv())

#' sclet AI Copilot compatibility facade (deprecated)
#'
#' `sclet_copilot()` is the earlier spelling of [AskAI()] and is deprecated.
#' It forwards to `AskAI(sce, question, ...)` and returns the answer text, so
#' the question reaches the model exactly as it does through `AskAI()`. (Before
#' this forwarding the old implementation built its own prompt and never
#' included `question` in the model call.) The deprecation warning is raised once
#' per R session, not on every call.
#'
#' @param sce A `SingleCellExperiment` object.
#' @param question Character string containing the user task.
#' @param model Optional aisdk model identifier or model object.
#' @param structured_output Logical. Use the tool-loop plus structured-output
#'   summary stage. Defaults to `TRUE`.
#' @param ... Additional arguments passed to [AskAI()].
#' @return A character response (the `answer` of the [AskAI()] result; `""` when
#'   the adapter returns no answer).
#' @seealso [AskAI()]
#' @export
#' @examples
#' sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
#' \dontrun{
#' # needs a provider API key; prefer AskAI() in new code
#' sclet_copilot(sce, "What has been analysed so far?")
#' }
sclet_copilot <- function(sce, question, model = NULL, structured_output = TRUE, ...) {
    if (!isTRUE(.sclet_copilot_state$warned)) {
        .sclet_copilot_state$warned <- TRUE
        .Deprecated(
            new = "AskAI",
            package = "sclet",
            msg = paste(
                "`sclet_copilot()` is deprecated; use `AskAI(sce, question)`,",
                "which it now forwards to. This message is shown once per session."
            )
        )
    }
    result <- AskAI(
        sce,
        question,
        model = model,
        structured_output = structured_output,
        ...
    )
    result$answer %||% ""
}

#' Audit an analysis chain through the R-native AI layer
#'
#' @param sce A `SingleCellExperiment` object.
#' @param features Candidate features to audit.
#' @param raw_layer Raw assay name.
#' @param integrated_layer Corrected/integrated assay name. If `NULL`, infer it
#'   from the integration state when possible.
#' @param ... Additional arguments passed to `AIAuditAnalysisChain()`.
#' @return A character report for backward compatibility.
#' @export
#' @examples
#' sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
#' SummarizedExperiment::assay(sce, "corrected") <- SummarizedExperiment::assay(sce, "counts")
#' \dontrun{
#' # needs the aisdk package and a configured provider
#' AuditAnalysisChain(sce, features = rownames(sce)[1:3], integrated_layer = "corrected")
#' }
AuditAnalysisChain <- function(
    sce,
    features,
    raw_layer = "counts",
    integrated_layer = NULL,
    ...
) {
    result <- AIAuditAnalysisChain(
        sce = sce,
        features = features,
        raw_layer = raw_layer,
        integrated_layer = integrated_layer,
        ...
    )
    result$answer %||% ""
}
