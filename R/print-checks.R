# Human-facing print for check/comparison results (2026-12-11).
# The full result list, including data.frames, is unchanged for code and AI.

sclet_check_result <- function(x, kind) {
    if (is.null(x)) return(NULL)
    attr(x, "sclet_check_kind") <- kind
    class(x) <- unique(c("sclet_check_result", setdiff(class(x), "sclet_check_result")))
    x
}

print.sclet_check_result <- function(x, ...) {
    kind <- attr(x, "sclet_check_kind") %||% "check"
    verdict <- as.character(x$verdict %||% "")[[1L]]
    heading <- switch(kind,
        normalization = "Normalization check",
        composition = "Composition check",
        design = "Design audit",
        communication = "Communication comparison",
        kind)
    cat(heading, "\n", sep = "")
    if (nzchar(verdict)) {
        plain <- switch(paste(kind, verdict, sep = ":"),
            "normalization:composition_effect" = "The two scales disagree; a down list may be dilution.",
            "normalization:scale_stable" = "The two scales agree.",
            "normalization:comparison_unavailable" = "Comparison could not run; see tmm_status.",
            "composition:composition_contributes" = "Cell-type composition may explain some markers.",
            "composition:composition_suggested" = "Possible composition shift; see suggestive types.",
            "composition:composition_stable" = "No composition shift detected.",
            "design:identifiable" = "The contrast has an identifiable unit.",
            "design:identifiable_within" = "The contrast is identifiable only within one stratum.",
            "design:not_identifiable" = "No independent unit carries both groups.",
            verdict)
        cat(plain, "\n", sep = "")
    }
    if (!is.null(x$within) && !is.na(x$within[[1L]])) {
        cat("Within: ", x$within, "\n", sep = "")
    }
    if (!is.null(x$unit) && !is.na(x$unit[[1L]])) {
        cat("Independent unit: ", x$unit, "\n", sep = "")
    }
    if (!is.null(x$n_primary)) {
        cat("Calls on the recorded scale: ", x$n_primary,
            "; other scale: ", x$n_other, "\n", sep = "")
    }
    if (!is.null(x$n_pairs)) {
        cat("Interactions: ", x$n_first, " and ", x$n_second,
            "; shared: ", x$n_in_both, "\n", sep = "")
    }
    notes <- x$notes
    if (length(notes)) {
        cat("Notes: ", paste(utils::head(as.character(notes), 3L), collapse = " "), "\n", sep = "")
    }
    cat("Next: str(x) for the full result (including tables).\n")
    invisible(x)
}

#' @export
print.sclet_check_result <- print.sclet_check_result

#' @export
print.sclet_check_analysis <- function(x, ...) {
    status <- as.character(x$status)
    bad <- x[status != "ok", , drop = FALSE]
    cat("sclet analysis checks: ", nrow(x) - nrow(bad), " ok, ",
        nrow(bad), " to review\n", sep = "")
    if (nrow(bad)) {
        for (i in seq_len(nrow(bad))) {
            cat("  - ", bad$check[[i]], ": ", bad$detail[[i]], "\n", sep = "")
        }
        cat("Next: fix the items above, then re-run CheckAnalysis(sce).\n")
    } else {
        cat("Next: keep the recorded parameters; the report can cite this object.\n")
    }
    cat("Full table: print(as.data.frame(x)) or CheckAnalysis in code.\n")
    invisible(x)
}
