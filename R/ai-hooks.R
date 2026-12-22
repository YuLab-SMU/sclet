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
# asks a hook. While everything is one package the hook falls back to the
# catalogue directly, and nothing changes; when `sclet.ai` moves out, its
# `.onLoad` calls `sclet_ai_catalogue_register()` and the fallback stops being
# reachable because the catalogue is no longer in this namespace.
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

#' The action catalogue, or an empty list when no AI layer is installed
#'
#' The fallback to `AIDefaultExecutionRegistry()` is what makes this a no-op
#' today: the function is still in this namespace, so it is used. It disappears
#' the moment the catalogue moves out, which is exactly when the hook starts
#' doing its job.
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
    fn(object, include = include)
}
