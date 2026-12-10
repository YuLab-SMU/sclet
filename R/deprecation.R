# Deprecated argument names, one bridge at a time (2026-12-10).
#
# The package has five spellings of "assay", six of "grouping column", and two
# meanings of `id` (the output record in getters, an input record selector in
# Run*). D1 froze the target vocabulary: `assay`, `group_by`, `name` for an
# output record and `<type>_id` for an input selector, `n_features`/`n_pcs`.
# These helpers let an existing function accept both spellings while it moves,
# without inventing bare alias names that could collide with other packages.
#
# A canonical argument keeps its original position in the formals list, so
# positional calls are unaffected. A legacy spelling is appended AFTER `...`
# (or at the end when there is no `...`), is named-only, and warns once per
# function and name per session. Both spellings together are an error: a
# silent winner would make the record describe a different analysis.

.sclet_arg_deprecation_state <- new.env(parent = emptyenv())

sclet_arg_deprecated <- function(old, new, fn) {
    key <- paste0(fn, "::", old)
    if (isTRUE(.sclet_arg_deprecation_state[[key]])) {
        return(invisible(FALSE))
    }
    assign(key, TRUE, envir = .sclet_arg_deprecation_state)
    warning(sprintf(
        "`%s` in %s() is deprecated; use `%s` (warned once per name per session).",
        old, fn, new), call. = FALSE)
    invisible(TRUE)
}

sclet_resolve_arg_alias <- function(canonical, legacy, old, new, fn,
                                    canonical_missing, legacy_supplied) {
    if (legacy_supplied) {
        sclet_arg_deprecated(old, new, fn)
        if (!canonical_missing) {
            stop(sprintf("Use only one of `%s` and `%s`.", old, new), call. = FALSE)
        }
        return(legacy)
    }
    canonical
}

# Tests share one R session: a reset is needed before every "warns" assertion.
sclet_reset_arg_deprecation <- function() {
    keys <- ls(envir = .sclet_arg_deprecation_state, all.names = TRUE)
    if (length(keys)) {
        rm(list = keys, envir = .sclet_arg_deprecation_state)
    }
    invisible(TRUE)
}
