# One read path for every accessor.
#
# WHY (2026-12 redesign, stage 2)
#
# Before this file, a record could be read four different ways, and different
# accessors used different ones:
#
#   1. the typed store      states$records[[type]][[id]]  (sclet_get_state_record)
#   2. the flat table       analyses[["engine::id"]]      (sclet_get_analysis)
#   3. legacy metadata      md$slingshot_info, md$milo_results, ...
#   4. nothing at all       a synthesised record built from colData
#
# `get_rare_cells()` read path 2 while `RunRareCellDetection()` wrote path 1 and
# 2; `get_annotation()` read path 4; `get_trajectory()` read all three. Which
# answer a getter gave therefore depended on which author wrote it, and "does
# this object have a trajectory?" had four possible answers.
#
# They are one function now. The order is fixed and written down here once:
#
#   typed record  ->  fallback (derive or legacy)  ->  display wrapper
#
# Stage 6 removes the middle step: every derive/legacy branch becomes a
# `upgrade_state()` migration that writes a real record, and this file keeps only
# the typed read. Until then each branch is visible in exactly one place
# (`sclet_record_fallback()`), which is the point of doing this first.

#' Read a state record
#'
#' @param object a SingleCellExperiment
#' @param type record type, a key of `sclet_analysis_registry()`
#' @param id record id; defaults to the type's active record
#' @param element optional element (or `section$name` path) to return instead of
#'   the whole record
#' @param method when given, accept only a record whose `method` matches
#' @param engine when given, accept only a record whose
#'   `artifacts$analysis_key` matches
#' @param fallback consult the derive/legacy branches when no typed record
#'   matches. Tests turn it off to assert what is actually recorded.
#' @return the record (classed `sclet_analysis_record`), a selected element, or
#'   `NULL`
#' @keywords internal
#' @noRd
sclet_record_get <- function(object, type, id = NULL, element = NULL,
                             method = NULL, engine = NULL,
                             match = c("all", "any")) {
    match <- match.arg(match)
    requested_id <- id
    if (is.null(id)) {
        id <- sclet_get_active_state(object, type)
    }

    record <- NULL
    if (!is.null(id)) {
        candidate <- sclet_get_state_record(object, type, id = id)
        if (sclet_record_accepts(candidate, method, engine, match)) {
            record <- candidate
        }
    }

    # A filtered read with no id asks "the result of this engine", not "the
    # active record, if it happens to be this engine". Without this step
    # get_cellchat() answered from the legacy table whenever the active
    # communication record was some other engine -- the typed record it wanted
    # was on the object the whole time.
    if (is.null(record) && is.null(requested_id) &&
        (!is.null(method) || !is.null(engine))) {
        record <- sclet_newest_matching_record(object, type, method, engine, match)
    }

    extract_analysis_element(sclet_analysis_record(record, type), element)
}

#' The newest record of a type that satisfies a method / engine filter
#'
#' @keywords internal
#' @noRd
sclet_newest_matching_record <- function(object, type, method = NULL,
                                         engine = NULL,
                                         match = c("all", "any")) {
    records <- sclet_get_state_records(object, type)
    if (!length(records)) {
        return(NULL)
    }
    for (record in rev(records)) {
        if (sclet_record_accepts(record, method, engine, match)) {
            return(record)
        }
    }
    NULL
}

#' Does a record satisfy the method / engine filter?
#'
#' A record with neither `method` nor `analysis_key` is accepted by a filterless
#' read and refused by a filtered one: a caller that names an engine is asking a
#' question about that engine, and silence is not an answer.
#'
#' @keywords internal
#' @noRd
sclet_record_accepts <- function(record, method = NULL, engine = NULL,
                                 match = c("all", "any")) {
    match <- match.arg(match)
    if (is.null(record)) {
        return(FALSE)
    }
    tests <- logical()
    if (!is.null(method)) {
        tests <- c(tests, identical(record$method, method))
    }
    if (!is.null(engine)) {
        tests <- c(tests, identical(record$artifacts$analysis_key, engine))
    }
    if (!length(tests)) {
        return(TRUE)
    }
    if (identical(match, "any")) any(tests) else all(tests)
}
