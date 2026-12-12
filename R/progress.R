# Consistent progress language for long steps (2026-12-12).
# Short, honest, and suppressible with options(sclet.quiet_progress = TRUE).

#' @noRd
sclet_progress <- function(stage, detail = NULL, start = NULL) {
    if (isTRUE(getOption("sclet.quiet_progress", FALSE))) {
        return(invisible(NULL))
    }
    msg <- paste0("sclet: ", stage)
    if (!is.null(detail) && nzchar(as.character(detail)[[1L]])) {
        msg <- paste0(msg, " -- ", as.character(detail)[[1L]])
    }
    if (!is.null(start)) {
        secs <- as.numeric(difftime(Sys.time(), start, units = "secs"))
        msg <- paste0(msg, sprintf(" [%.1fs]", secs))
    }
    message(msg)
    invisible(NULL)
}

#' @noRd
sclet_progress_start <- function(stage, detail = NULL) {
    sclet_progress(stage, detail)
    Sys.time()
}
