# Human-facing print for check_*_readiness() results (2026-12-11).
# Structure is unchanged; only the console view is curated.

sclet_readiness_result <- function(x) {
    class(x) <- unique(c("sclet_readiness", setdiff(class(x), "sclet_readiness")))
    x
}

print.sclet_readiness <- function(x, ...) {
    status <- as.character(x$status %||% "unknown")[[1L]]
    label <- switch(status,
        ready_for_diagnostic = "Ready",
        ready = "Ready",
        clarification_required = "Needs your decision",
        not_ready = "Not ready",
        status)
    cat("sclet readiness: ", label, "\n", sep = "")
    q <- x$questions
    if (length(q)) {
        shown <- utils::head(as.character(q), 5L)
        cat("Questions:", paste0("- ", shown), sep = "\n  ")
        cat("\n")
        if (length(q) > length(shown)) {
            cat("  ... and ", length(q) - length(shown), " more (str(x) for all)\n", sep = "")
        }
    }
    blocked <- x$blocked_actions
    if (length(blocked)) {
        cat("Blocked: ", paste(blocked, collapse = ", "), "\n", sep = "")
    }
    cat("Next: satisfy the items above, then call str(x) for the full check.\n")
    invisible(x)
}

#' @export
print.sclet_readiness <- print.sclet_readiness
