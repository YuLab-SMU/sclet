# The analysis record: one shape for everything a `Run*()` writes down.
#
# WHY A CLASS AND NOT A NAMED LIST (2026-12 redesign, stage 1)
#
# Every record used to be a bare list assembled at its call site -- 82 sites
# built `artifacts = list(...)` by hand. Nothing checked the shape, so a record
# written as `list(analysi_key = ...)` was accepted and then read back as NULL
# by every consumer, which is the failure this package recorded three separate
# times ("a handler that reads the wrong field returns NA or 0, not an error").
#
# A record now passes through one constructor. It is still a list -- `$` and
# `identical()` keep working, and an object saved before this change loads
# unchanged -- but it carries a class, a schema number to migrate from, and a
# complete set of fields.
#
# WHAT THE CLASS DOES NOT DO: it does not rewrite the 82 call sites. They keep
# building the list they always built; `sclet_set_state_record()` completes it.
# One gate, every writer.

#' The record schema written by this version of the package
#'
#' Bump it when a field changes meaning, and add the corresponding step to
#' `upgrade_state()`; never bump it for a field that is merely added, because
#' an added field is filled by `sclet_complete_record()` on read.
#'
#' @keywords internal
#' @noRd
sclet_record_schema <- function() 2L

#' The fields every record has, with the value an absent one takes
#'
#' `artifacts` is the computed result, `summary` the bounded numbers a report
#' may cite, `params` / `inputs` what the run was given. They are separate
#' because the privacy layer and the claim audit read them differently: a
#' `summary` value may be cited, a whole artifact may not.
#'
#' @keywords internal
#' @noRd
sclet_record_defaults <- function() {
    list(
        method = NULL,
        inputs = list(),
        artifacts = list(),
        params = list(),
        summary = list(),
        status = "completed"
    )
}

#' Complete a record: validate the type, fill absent fields, attach the class
#'
#' Idempotent, so it is safe to call on a record that was already completed --
#' which is what lets a re-run compare its new record against the one on the
#' object without a spurious "replaced" warning.
#'
#' @keywords internal
#' @noRd
sclet_complete_record <- function(record) {
    if (!is.list(record)) {
        stop("A state record must be a list, not ", class(record)[[1L]], ".",
            call. = FALSE)
    }
    type <- record$type
    if (is.null(type)) {
        stop("A state record must carry a `type`.", call. = FALSE)
    }
    sclet_registry_row(type)                      # unknown type -> error
    class(record) <- setdiff(class(record), "ScletRecord")

    defaults <- sclet_record_defaults()
    for (field in names(defaults)) {
        if (is.null(record[[field]])) {
            record[[field]] <- defaults[[field]]
        }
    }
    for (field in c("inputs", "artifacts", "params", "summary")) {
        if (!is.list(record[[field]])) {
            stop("Record field `", field, "` of a '", type,
                "' record must be a list, not ", class(record[[field]])[[1L]], ".",
                call. = FALSE)
        }
    }
    for (field in c("id", "type", "method", "status")) {
        value <- record[[field]]
        if (!is.null(value) && (!is.character(value) || length(value) != 1L ||
            is.na(value))) {
            stop("Record field `", field, "` of a '", type,
                "' record must be a single string.", call. = FALSE)
        }
    }
    if (!is.null(record$artifacts) && length(record$artifacts) &&
        (is.null(names(record$artifacts)) || any(!nzchar(names(record$artifacts))))) {
        stop("Record artifacts of a '", type,
            "' record must be named.", call. = FALSE)
    }
    if (is.null(record$schema)) {
        record$schema <- sclet_record_schema()
    }
    structure(record, class = c("ScletRecord", "list"))
}

#' Build a record from parts
#'
#' The readable constructor. `sclet_set_state_record()` uses it for the write
#' path; a caller that wants a record without an object (a document, a test, a
#' migration) can use it directly.
#'
#' @keywords internal
#' @noRd
sclet_new_record <- function(type, id = NULL, method = NULL, inputs = list(),
                             artifacts = list(), params = list(),
                             summary = list(), status = "completed", ...) {
    extra <- list(...)
    record <- c(
        list(
            schema = sclet_record_schema(),
            type = type,
            id = id,
            method = method,
            inputs = inputs,
            artifacts = artifacts,
            params = params,
            summary = summary,
            status = status
        ),
        extra
    )
    sclet_complete_record(record)
}

#' Is this object a completed record?
#' @keywords internal
#' @noRd
is_sclet_record <- function(x) inherits(x, "ScletRecord")

#' Artifact names a record actually carries
#' @keywords internal
#' @noRd
sclet_record_artifacts <- function(record) {
    if (!is.list(record)) {
        return(character())
    }
    names(record$artifacts) %||% character()
}

#' The record as a plain list, for callers that serialise it
#' @keywords internal
#' @noRd
as_plain_record <- function(record) {
    unclass(record)
}

#' @export
print.ScletRecord <- function(x, ...) {
    cat("<ScletRecord> ", x$type %||% "?", " / ", x$id %||% "?", "\n", sep = "")
    if (!is.null(x$method)) {
        cat("  method:  ", x$method, "\n", sep = "")
    }
    cat("  status:  ", x$status %||% "completed", "\n", sep = "")
    artifacts <- sclet_record_artifacts(x)
    if (length(artifacts)) {
        cat("  artifacts: ", paste(artifacts, collapse = ", "), "\n", sep = "")
    }
    if (length(x$summary)) {
        cat("  summary: ", paste(names(x$summary), collapse = ", "), "\n", sep = "")
    }
    invisible(x)
}
