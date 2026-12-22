# Conditions shared by every layer.
#
# WHY THIS FILE EXISTS (stage 5 of the 2026-12 redesign)
#
# `sclet_ai_error()` was defined in the AI layer but called from `basilisk.R`
# and from the Python-backed `Run*` functions, and `sclet_ai_device()` was
# defined in `basilisk.R` but is about which torch device to use -- neither is
# an AI concept. While everything lives in one package that is only untidy; the
# moment `sclet.backends` becomes its own package it becomes a dependency cycle
# (backends -> ai, ai -> core, core -> backends).
#
# Both are ordinary utilities, so they live here, in core, under names that say
# what they are. The old names stay as aliases for one release because several
# dozen call sites use them and a rename is not worth a migration of its own;
# the alias is the thing to delete when the AI layer moves out.

#' Raise a classed sclet error
#'
#' @param class condition class, e.g. `"sclet_ai_invalid_device"`
#' @param message the sentence the user reads
#' @param parent an optional parent condition
#' @keywords internal
#' @noRd
sclet_error <- function(class, message, parent = NULL) {
    condition <- structure(
        list(message = message, call = NULL, parent = parent),
        class = c(class, "sclet_error", "sclet_ai_error", "error", "condition")
    )
    stop(condition)
}

# Transitional alias: the name predates the split and is used throughout the AI
# layer. Delete it when that layer becomes its own package.
sclet_ai_error <- sclet_error

# Transitional alias, for the same reason as `sclet_ai_error` above.
sclet_ai_device <- function(device = NULL) sclet_python_device(device)

#' Which Python device to use
#'
#' `"auto"` means "a usable card wins, otherwise CPU". Asking costs one torch
#' import in a built environment, cached per session.
#'
#' @keywords internal
#' @noRd
sclet_python_device <- function(device = NULL) {
    if (is.null(device) || !length(device) || is.na(device)) {
        device <- getOption("sclet.python.device",
            Sys.getenv("SCLET_PYTHON_DEVICE", "auto"))
    }
    # An empty environment variable means "unset" in shell convention, and must
    # not reach the check as a value of its own.
    if (is.null(device) || !length(device) || is.na(device) || !nzchar(device)) {
        device <- "auto"
    }
    device <- tolower(as.character(device)[[1L]])
    if (!device %in% c("auto", "cpu", "cuda")) {
        sclet_error(
            "sclet_ai_invalid_device",
            paste0("`device` must be one of \"auto\", \"cpu\" or \"cuda\"; got \"", device, "\".")
        )
    }
    if (identical(device, "auto")) {
        return(if (sclet_gpu_scan()$usable) "cuda" else "cpu")
    }
    device
}
