# Human-facing print for analysis getter records (2026-12-11).
# The object keeps every field for code and AI; only the console view is curated,
# following print.sclet_status in R/status.R.

sclet_analysis_record <- function(x, type = NULL) {
    if (is.null(x)) return(NULL)
    attr(x, "sclet_record_type") <- type %||% x$type %||% "analysis"
    class(x) <- unique(c("sclet_analysis_record", setdiff(class(x), "sclet_analysis_record")))
    x
}

#' @export
print.sclet_analysis_record <- function(x, ...) {
    type <- attr(x, "sclet_record_type") %||% "analysis"
    cat("sclet ", type, " record", if (!is.null(x$id)) paste0(" '", x$id, "'") else "", "\n", sep = "")
    if (!is.null(x$method)) cat("method: ", x$method, "\n", sep = "")
    s <- x$summary
    if (is.list(s) && length(s)) {
        vals <- vapply(s, function(v) {
            if (length(v) == 1L && (is.character(v) || is.numeric(v) || is.logical(v))) {
                as.character(v)
            } else {
                paste0("<", paste(class(v)[1L], length(v)), ">")
            }
        }, character(1L))
        cat("summary: ", paste(names(vals), vals, sep = "=", collapse = ", "), "\n", sep = "")
    }
    cat("Next: str(x) for the full record; results live in x$artifacts.\n")
    invisible(x)
}
