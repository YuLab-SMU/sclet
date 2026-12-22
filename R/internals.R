# The hatch a satellite package uses to reach the state contract.
#
# WHY THIS FILE EXISTS (stage 5 of the 2026-12 redesign)
#
# `sclet.ai` and `sclet.backends` are separate packages, and both need to read
# and write the analysis state -- `sclet_get_state()`, `sclet_cache_put()`,
# `sclet_log_command()`, `sclet_readiness_result()` and about two dozen more.
# The AI layer alone calls 29 functions that `sclet` does not export.
#
# Three ways to let another package reach them, and why this is the one:
#
#   * export all 29 -- doubles the user-facing surface of a package whose API is
#     deliberately tiered, and says "these are for you" to every user;
#   * leave them internal and let the satellite package use `:::` -- works, but
#     `R CMD check` reports it as a NOTE, and a NOTE you have decided to ignore
#     is how the next one gets ignored too;
#   * one exported hatch that hands over a named list -- the surface grows by
#     exactly one function, the names are listed in one place, and the check
#     stays silent because nothing unexported is reached through `:::`.
#
# This is the third. It is explicitly **not a stable API**: names in it are
# internal, may move between minor versions, and are documented as such.

#' Internal helpers for sclet's satellite packages
#'
#' Returns the state, record and readiness helpers that `sclet.ai` and
#' `sclet.backends` are built on. Most of what this returns is what a reader of
#' the object needs: how to read a record, how to write one, how to log a
#' command, how to build a readiness answer.
#'
#' **This is not a stable API.** The names are internal; they may be renamed or
#' removed in any release without a deprecation cycle. If you are writing a
#' third-party extension, ask for the specific function to be exported instead
#' of depending on this list.
#'
#' @return a named list of functions
#' @export
#' @examples
#' helpers <- sclet_internals()
#' names(helpers)
#' sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
#' helpers$sclet_get_state(sce)$schema_version
sclet_internals <- function() {
    names <- c(
        # reading the state
        "sclet_get_state", "sclet_set_state", "sclet_init_state",
        "sclet_state_types", "sclet_get_active_state", "sclet_get_active_assay",
        "sclet_get_active_ident", "sclet_get_commands",
        # records
        "sclet_get_state_record", "sclet_get_state_records",
        "sclet_set_state_record", "sclet_set_analysis_state",
        "sclet_complete_record", "sclet_new_record", "sclet_record_get",
        "sclet_registry_row", "sclet_registry_artifacts",
        # the compatibility cache
        "sclet_cache_put", "sclet_cache_get", "sclet_cache_clear",
        # provenance and logging
        "sclet_log_command", "sclet_record_runtime",
        "sclet_get_legacy_analysis_record",
        # the Python-environment layer (sclet.backends) uses these three and
        # the null-coalesce operator from the moved basilisk.R
        "sclet_error", "sclet_progress", "sclet_progress_start", "%||%",
        # answers a gate or a report needs
        "sclet_readiness_result", "sclet_pkg_installed",
        "sclet_resolve_expression_source", "sclet_resolve_hvg_method",
        "sclet_hvg_record", "sclet_get_hvg_cols", "sclet_get_hvg_nfeatures",
        # The other half of this hatch: everything in R/ai-shared.R, which is
        # the set of helpers that stayed in core *because* the moving half calls
        # them. Keeping the two lists in step is the whole job — a name in
        # ai-shared.R that is not here is invisible to `sclet.ai`, and the
        # failure surfaces as "could not find function" inside a server process
        # rather than at load time (measured 2026-12-21 on `sclet_mcp_code_records`).
        "sclet_ai_coerce_integer", "sclet_ai_plan_id",
        "sclet_ai_normalize_plan_actions", "sclet_ai_normalize_stop_conditions",
        "sclet_ai_normalize_success_criteria", "sclet_ai_range_vector",
        "sclet_mcp_code_records", "sclet_mcp_split"
    )
    # THE SECOND HALF, DERIVED: everything in this namespace that the AI layer
    # calls and that is not exported. It is computed from the namespace by name
    # pattern rather than typed out, because a hand-written list of 58 helpers
    # rots silently — twice on 2026-12-21 a helper was extracted into core and
    # not listed here, and the failure surfaced as "could not find function"
    # inside a subprocess rather than at load time.
    pattern <- paste0("^(", paste(c(
        "sclet_ai_", "sclet_mcp_", "new_sclet_ai", "validate_sclet_ai",
        "sclet_celldex_", "sclet_find_hvg_column", "sclet_decontx_available",
        "sclet_get_graph", "sclet_resolve_singleR_labels", "sclet_spatial_coords"
    ), collapse = "|"), ")")
    exported <- getNamespaceExports("sclet")
    derived <- grep(pattern, ls(asNamespace("sclet"), all.names = TRUE),
        value = TRUE)
    derived <- setdiff(derived, c(names, exported))
    # Only callables: `sclet_ai_catalogue_hook` is an environment (handing it
    # over would let a satellite write core's hook table) and a few names are
    # character vectors.
    derived <- derived[vapply(derived, function(nm) {
        is.function(get(nm, envir = asNamespace("sclet"), inherits = FALSE))
    }, logical(1))]
    names <- c(names, sort(derived))

    out <- lapply(names, function(nm) {
        if (!exists(nm, envir = asNamespace("sclet"), inherits = FALSE)) {
            stop("sclet_internals(): '", nm, "' is not defined in the sclet namespace.",
                call. = FALSE)
        }
        get(nm, envir = asNamespace("sclet"), inherits = FALSE)
    })
    names(out) <- names
    out
}
