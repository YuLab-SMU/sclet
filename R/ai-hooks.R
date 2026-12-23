# Hooks the core package offers to the AI layer.
#
# WHY THIS FILE EXISTS (stage 5 of the 2026-12 redesign)
#
# The ledger -- `GetAnalysisLedger()`, defined in `ai-context.R` and used by
# `Result()`, `state.R` and the reader-facing surface -- reports a
# `capabilities` section, and that section is derived from the **action
# catalogue** (`AIDefaultExecutionRegistry()`, 54 actions). The catalogue lives
# in the executor's file, so the ledger depended on the engine, and transitively
# on 38 of the 50 `ai-*.R` files.
#
# That is backwards: "what this object could be analysed for" is a property of
# the object and the catalogue, not of the code that runs a plan. So the ledger
# asks a hook. `sclet.ai` calls `sclet_ai_catalogue_register()` in its `.onLoad`;
# core keeps a defensive fallback to `AIDefaultExecutionRegistry()` only if that
# function is still present in this namespace.
#
# The documented consequence of the split, stated here so it is not a surprise
# later: **with `sclet.ai` not installed, `capabilities` is empty.** The ledger
# still reports dataset facts, records, evidence and the fingerprint.

#' The registry behind the AI layer's action catalogue
#'
#' @keywords internal
#' @noRd
sclet_ai_catalogue_hook <- new.env(parent = emptyenv())

#' Register the action catalogue used by the ledger's capabilities
#'
#' Called by `sclet.ai` in its `.onLoad`, and by nothing else. Passing `NULL`
#' unregisters. Exporting it is the price of the split: the satellite package has
#' to be able to tell the ledger what it knows.
#'
#' @param fn `function(object, include)` returning the action registry rows, or
#'   `NULL` to unregister
#' @return `fn`, invisibly
#' @export
#' @examples
#' sclet_ai_catalogue_register(NULL)
#' sclet_ai_catalogue_register(function(object, include = "all") list())
sclet_ai_catalogue_register <- function(fn = NULL) {
    if (!is.null(fn) && !is.function(fn)) {
        stop("`fn` must be a function or NULL.", call. = FALSE)
    }
    sclet_ai_catalogue_hook$fn <- fn
    invisible(fn)
}

#' Unregister the action catalogue, if it is still the given one
#'
#' Called by `sclet.ai` in its `.onUnload`. Clearing only when the hook still
#' holds `fn` avoids clobbering a catalogue registered by a later load of the
#' AI layer.
#'
#' @param fn The function previously passed to [sclet_ai_catalogue_register()].
#' @return Invisibly, `TRUE` if the hook was cleared, `FALSE` otherwise.
#' @export
#' @examples
#' f <- function(object, include = "all") list()
#' sclet_ai_catalogue_register(f)
#' sclet_ai_catalogue_unregister(f)
sclet_ai_catalogue_unregister <- function(fn) {
    if (identical(sclet_ai_catalogue_hook$fn, fn)) {
        sclet_ai_catalogue_hook$fn <- NULL
        return(invisible(TRUE))
    }
    invisible(FALSE)
}

#' The action catalogue, or an empty list when no AI layer is installed
#'
#' Uses the catalogue registered by `sclet.ai`, falling back to
#' `AIDefaultExecutionRegistry()` only while that function is still present in
#' core's namespace. With the split in place and `sclet.ai` absent, this
#' returns an empty list.
#'
#' @keywords internal
#' @noRd
sclet_ai_catalogue <- function(object, include = "all") {
    fn <- sclet_ai_catalogue_hook$fn
    if (is.null(fn)) {
        ns <- asNamespace("sclet")
        if (exists("AIDefaultExecutionRegistry", envir = ns, inherits = FALSE)) {
            fn <- get("AIDefaultExecutionRegistry", envir = ns, inherits = FALSE)
        }
    }
    if (is.null(fn)) {
        return(list())
    }
    # A broken AI layer must degrade to an empty capabilities list, not break
    # GetAnalysisLedger() and the readers that call it.
    tryCatch(
        fn(object, include = include),
        error = function(e) {
            result <- list()
            attr(result, "catalogue_error") <- conditionMessage(e)
            result
        }
    )
}
