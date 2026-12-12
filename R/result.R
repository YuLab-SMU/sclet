#' Task-oriented result accessor
#'
#' `Result(sce, "de")` answers the newcomer's question "where is the result?"
#' without requiring knowledge of state-record internals or engine keys. It is
#' a thin dispatcher over the existing typed getters; no data are copied.
#'
#' @param object A `SingleCellExperiment`.
#' @param what A task name. `NULL` lists supported names.
#' @param id Optional record id (passed to the typed getter as its typed
#'   selector where applicable).
#' @param ... Ignored; reserved for future task-specific options.
#' @return The stored result, a ledger, or a character vector of task names.
#' @export
#' @examples
#' sce <- scuttle::mockSCE(ncells = 20, ngenes = 30)
#' Result(sce, "ledger")$schema_version
Result <- function(object, what = NULL, id = NULL, ...) {
    supported <- c("de", "markers", "enrichment", "integration", "annotation",
        "mapping", "communication", "cci", "cnv", "malignancy", "milo",
        "velocity", "trajectory", "fate", "spatial", "rare", "multimodal",
        "evidence", "ledger", "commands")
    if (is.null(what)) return(supported)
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
    switch(what,
        de = if (is.null(id)) get_detest(object) else get_detest(object, detest_id = id),
        markers = if (is.null(id)) get_detest(object) else get_detest(object, detest_id = id),
        enrichment = call_typed("get_enrichment", "enrichment_id"),
        integration = call_id("get_integration"),
        annotation = call_id("get_annotation"),
        mapping = call_id("get_mapping"),
        communication = call_id("get_cci"),
        cci = call_id("get_cci"),
        cnv = call_id("get_malignancy"),
        malignancy = call_id("get_malignancy"),
        milo = call_typed("get_milo", "milo_id"),
        velocity = call_id("get_velocity"),
        trajectory = call_id("get_trajectory"),
        fate = call_id("get_cellrank"),
        spatial = call_id("get_spatial"),
        rare = call0("get_rare_cells"),
        multimodal = GetAnalysisResult(object, "multimodal", id = id),
        evidence = {
            ledger <- GetAnalysisLedger(object)
            recs <- ledger$state_records %||% list()
            recs$ai_evidence %||% list()
        },
        ledger = GetAnalysisLedger(object),
        commands = CommandLog(object)
    )
}
