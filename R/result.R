# Missing-result objects keep task orientation honest (2026-12-12).
# A NULL used to look like a wrong task name; now the console says what to run.

sclet_result_labels <- c(
    de = "differential expression", markers = "differential expression",
    enrichment = "enrichment", integration = "integration",
    annotation = "annotation", mapping = "reference mapping",
    communication = "cell-cell communication", cci = "cell-cell communication",
    cnv = "CNV", malignancy = "CNV", milo = "Milo", velocity = "RNA velocity",
    trajectory = "trajectory", fate = "cell fate", spatial = "spatial analysis",
    rare = "rare-cell detection", multimodal = "multimodal analysis"
)
sclet_result_hints <- c(
    de = "RunDEtest(sce)", markers = "RunDEtest(sce)",
    enrichment = "RunEnrichment(sce)", integration = "RunIntegration(sce)",
    annotation = "RunSingleR(sce)", mapping = "RunReferenceMapping(sce)",
    communication = "RunCCI(sce)", cci = "RunCCI(sce)",
    cnv = "RunCNVInference(sce)", malignancy = "RunCNVInference(sce)",
    milo = "RunMilo(sce)", velocity = "RunVelocity(sce)",
    trajectory = "RunSlingshot_trajectory(sce)", fate = "RunCellRank(sce)",
    spatial = "RunSpatialWorkflow(sce)",
    rare = "RunRareCellDetection(sce)", multimodal = "register the ADT altExp",
    evidence = "RecordAIEvidence(sce)", ledger = "the object is its own ledger",
    commands = "CommandLog(sce)"
)

sclet_missing_result <- function(task, id = NULL) {
    label <- as.character(sclet_result_labels[task] %||% task)[[1L]]
    hint <- as.character(sclet_result_hints[task] %||% "the matching Run* function")[[1L]]
    structure(list(
        task = task, label = label, id = id, status = "not_run", found = FALSE,
        message = paste0("No ", label, " result yet. Run ", hint, " first.")
    ), class = c("sclet_missing_result", "list"))
}

#' @export
print.sclet_missing_result <- function(x, ...) {
    cat(x$message, "\n", sep = "")
    cat("More: str(x) or ?sclet-api for the full map.\n")
    invisible(x)
}

## Probe the typed getters once to see which tasks actually hold a result.
## Every getter is wrapped: a getter that errors on an incomplete object means
## "not run" for display purposes, never a failure of Result() itself.
sclet_result_list_probe <- function(object) {
    getter_map <- c(
        de = "get_detest", markers = "get_detest",
        enrichment = "get_enrichment", integration = "get_integration",
        annotation = "get_annotation", mapping = "get_mapping",
        communication = "get_cci", cci = "get_cci",
        cnv = "get_malignancy", malignancy = "get_malignancy",
        milo = "get_milo", velocity = "get_velocity",
        trajectory = "get_trajectory", fate = "get_cellrank",
        spatial = "get_spatial", rare = "get_rare_cells"
    )
    out <- list()
    for (task in names(getter_map)) {
        found <- tryCatch({
            fn <- get(getter_map[[task]], envir = asNamespace("sclet"))
            value <- fn(object)
            !is.null(value)
        }, error = function(e) FALSE)
        out[[task]] <- found
    }
    ## metadata tasks are answered from the ledger / command log, which exist
    ## on every SCE; evidence only counts when nodes were actually recorded.
    out[["ledger"]] <- TRUE
    out[["commands"]] <- {
        log <- tryCatch(CommandLog(object), error = function(e) NULL)
        !is.null(log) && nrow(log) > 0L
    }
    ev <- tryCatch({
        ledger <- GetAnalysisLedger(object)
        recs <- ledger$state_records %||% list()
        recs$ai_evidence %||% list()
    }, error = function(e) NULL)
    out[["evidence"]] <- length(ev) > 0L
    ## multimodal lives on the altExp, not a plain getter
    out[["multimodal"]] <- tryCatch({
        !is.null(SummarizedExperiment::altExp(object, "ADT", withDimnames = FALSE))
    }, error = function(e) FALSE)
    out
}

#' @export
print.sclet_result_list <- function(x, ...) {
    object <- attr(x, "sclet_object", exact = TRUE)
    if (is.null(object)) {
        ## No object attached (e.g. a saved/serialised vector): fall back to
        ## the plain list so the value never disappears.
        print(unclass(x))
        return(invisible(x))
    }
    probe <- sclet_result_list_probe(object)
    n_found <- sum(vapply(x, function(t) isTRUE(probe[[t]]), logical(1)))
    cat("sclet results:", n_found, "of", length(x), "tasks have a result\n")
    for (task in x) {
        found <- isTRUE(probe[[task]])
        mark <- if (found) "\u2713" else "\u00b7"
        detail <- if (found) {
            "result recorded"
        } else {
            hint <- as.character(sclet_result_hints[task] %||% "")[[1L]]
            if (nzchar(hint)) paste0("not run \u2014 ", hint) else "not run"
        }
        cat(sprintf("  %s %-14s %s\n", mark, task, detail))
    }
    cat("More: Result(sce, \"<task>\") to read one; str(Result(sce)) for raw names.\n")
    invisible(x)
}

#' Task-oriented result accessor
#'
#' `Result(sce, "de")` answers the newcomer's question "where is the result?"
#' without requiring knowledge of state-record internals or engine keys. It is
#' a thin dispatcher over the existing typed getters; no data are copied. When
#' no result is recorded, the console gets a plain-language "not run" object
#' instead of a silent `NULL`.
#'
#' @param object A `SingleCellExperiment`.
#' @param what A task name. `NULL` lists supported names.
#' @param id Optional record id (passed to the typed getter as its typed
#'   selector where applicable).
#' @param ... Ignored; reserved for future task-specific options.
#' @return The stored result, a `sclet_missing_result` when no result exists,
#'   a ledger, or a character vector of task names. With `what = NULL` the
#'   names carry a `sclet_result_list` class so printing marks which tasks
#'   already have a result; the underlying value is still a plain character
#'   vector, so `match.arg` and `%in%` keep working.
#' @export
#' @examples
#' sce <- scuttle::mockSCE(ncells = 20, ngenes = 30)
#' Result(sce, "ledger")$schema_version
#' Result(sce)  # prints a checked list of supported tasks
Result <- function(object, what = NULL, id = NULL, ...) {
    supported <- c("de", "markers", "enrichment", "integration", "annotation",
        "mapping", "communication", "cci", "cnv", "malignancy", "milo",
        "velocity", "trajectory", "fate", "spatial", "rare", "multimodal",
        "evidence", "ledger", "commands")
    if (is.null(what)) {
        return(structure(supported, class = c("sclet_result_list", "character"),
            sclet_object = object))
    }
    what <- match.arg(as.character(what)[[1L]], supported)
    call0 <- function(fn) get(fn, envir = asNamespace("sclet"))(object)
    call_id <- function(fn) {
        getter <- get(fn, envir = asNamespace("sclet"))
        if (is.null(id)) getter(object) else getter(object, id = id)
    }
    call_typed <- function(fn, arg) {
        getter <- get(fn, envir = asNamespace("sclet"))
        if (is.null(id)) getter(object) else do.call(getter,
            c(list(object), stats::setNames(list(id), arg)))
    }
    found <- function(value) {
        if (is.null(value)) sclet_missing_result(what, id) else value
    }
    switch(what,
        de = found(if (is.null(id)) get_detest(object) else get_detest(object, detest_id = id)),
        markers = found(if (is.null(id)) get_detest(object) else get_detest(object, detest_id = id)),
        enrichment = found(call_typed("get_enrichment", "enrichment_id")),
        integration = found(call_id("get_integration")),
        annotation = found(call_id("get_annotation")),
        mapping = found(call_id("get_mapping")),
        communication = found(call_id("get_cci")),
        cci = found(call_id("get_cci")),
        cnv = found(call_id("get_malignancy")),
        malignancy = found(call_id("get_malignancy")),
        milo = found(call_typed("get_milo", "milo_id")),
        velocity = found(call_id("get_velocity")),
        trajectory = found(call_id("get_trajectory")),
        fate = found(call_id("get_cellrank")),
        spatial = found(call_id("get_spatial")),
        rare = found(call0("get_rare_cells")),
        multimodal = found(GetAnalysisResult(object, "multimodal", id = id)),
        evidence = {
            ledger <- GetAnalysisLedger(object)
            recs <- ledger$state_records %||% list()
            recs$ai_evidence %||% list()
        },
        ledger = GetAnalysisLedger(object),
        commands = CommandLog(object)
    )
}
