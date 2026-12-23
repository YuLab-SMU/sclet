## Optional backends: the list comes from DESCRIPTION, so it cannot drift from
## what the package declares. Internal helpers first; the roxygen blocks below
## bind to the function that follows them.

sclet_description_path <- function() {
    path <- system.file("DESCRIPTION", package = "sclet")
    if (nzchar(path) && file.exists(path)) {
        return(path)
    }
    if (file.exists("DESCRIPTION")) {
        return(normalizePath("DESCRIPTION"))
    }
    stop("Cannot locate sclet's DESCRIPTION.", call. = FALSE)
}

sclet_description_field <- function(field) {
    desc <- read.dcf(sclet_description_path())
    if (!field %in% colnames(desc)) {
        return(character())
    }
    ## R CMD INSTALL re-wraps DESCRIPTION fields, so a version constraint can
    ## straddle a line break ("testthat (>=\n3.0.0)"). Collapse whitespace and
    ## drop the constraints -- which may themselves contain commas -- before
    ## splitting, or the list gains entries such as "3.0.0)".
    value <- gsub("\\s+", " ", desc[[1L, field]])
    value <- gsub("\\([^)]*\\)", "", value)
    parts <- trimws(strsplit(value, ",")[[1L]])
    parts[nzchar(parts)]
}

## Hints that are worth a line but are not derivable from DESCRIPTION. Only
## statements verified against the package indexes on 2026-12-15 are here.
sclet_backend_notes <- function() {
    c(
        infercnv = "needs JAGS at run time (via rjags)",
        rjags = "needs a JAGS installation",
        nichenetr = "archived on CRAN: GitHub only",
        CellChat = "not on CRAN/Bioconductor: GitHub only",
        ALRA = "not on CRAN/Bioconductor: GitHub only",
        Augur = "not on CRAN/Bioconductor: GitHub only",
        scPAS = "not on CRAN/Bioconductor: GitHub only",
        symphony = "not on CRAN/Bioconductor: GitHub only",
        ggbump = "not on CRAN/Bioconductor: GitHub only"
    )
}

#' Optional backends sclet can use
#'
#' @description
#' `sclet` wraps many optional packages, and none of them is installed with
#' `sclet`: a function that needs one stops with a message naming it. This
#' function lists them with the source they come from, and
#' [sclet_install_backend()] installs one.
#'
#' The list is derived from `DESCRIPTION` (`Suggests`, `Enhances` and
#' `Remotes`), so it cannot drift from what the package declares. It is exactly
#' `Suggests` + `Enhances`, which means the installers themselves (`pak`,
#' `remotes`, `BiocManager`) appear in it too. The two optional satellite
#' packages are deliberately NOT in `DESCRIPTION`'s `Remotes` (so installing
#' `sclet` does not unconditionally install them); their GitHub specs are
#' declared here instead.
#'
#' @return A data frame with one row per optional package and the columns
#'   `package`, `source` (`"CRAN/Bioconductor"` or `"GitHub"`), `spec` (what
#'   the installer passes on) and `note` (`NA` when there is nothing to add).
#' @export
#' @examples
#' backends <- sclet_backends()
#' head(backends)
#' backends[backends$source == "GitHub", c("package", "spec")]
sclet_backends <- function() {
    optional <- unique(c(sclet_description_field("Suggests"),
        sclet_description_field("Enhances")))
    satellites <- c(sclet.ai = "YuLab-SMU/sclet.ai",
        sclet.backends = "YuLab-SMU/sclet.backends")
    remotes <- c(sclet_description_field("Remotes"), satellites)
    ## `Remotes` entries are `owner/repo`; the repo name is the package name in
    ## every entry sclet declares. A `@ref` or subdirectory, if one ever
    ## appears, must not be mistaken for the package name.
    repo <- sub("^.*/", "", sub("@.*$", "", remotes))
    repo <- sub("/.*$", "", repo)
    is_github <- optional %in% repo
    spec <- optional
    spec[is_github] <- remotes[match(optional[is_github], repo)]

    notes <- sclet_backend_notes()
    note <- rep(NA_character_, length(optional))
    named <- optional[optional %in% names(notes)]
    note[match(named, optional)] <- unname(notes[named])

    out <- data.frame(
        package = optional,
        source = ifelse(is_github, "GitHub", "CRAN/Bioconductor"),
        spec = spec,
        note = note,
        stringsAsFactors = FALSE
    )
    out[order(out$package), , drop = FALSE]
}

#' Install one optional backend
#'
#' @description
#' Installs a package listed by [sclet_backends()]. `pak` is used when it is
#' installed, because it resolves CRAN, Bioconductor and GitHub sources
#' together and reports the system libraries a build needs; without it the
#' function falls back to `BiocManager::install()` (CRAN/Bioconductor) or
#' `remotes::install_github()` (GitHub).
#'
#' This is deliberately an explicit call. `sclet` never installs a package
#' while an analysis runs: what a run would install depends on when it ran, and
#' a failed build in the middle of an analysis is worse than a refusal at the
#' start.
#'
#' @param package Name of the package, as listed by [sclet_backends()].
#' @param lib Library to install into. Defaults to the first entry of
#'   `.libPaths()`.
#' @param confirm Ask before installing. Defaults to `interactive()`, so a
#'   script that wants the install must say `confirm = FALSE`.
#' @param ... Passed to the installer that ends up being used.
#' @return Invisibly, the installed version of `package`; `NULL` when the user
#'   declines at the prompt.
#' @export
#' @examples
#' \dontrun{
#' # needs a network connection
#' sclet_install_backend("miloR")
#' }
sclet_install_backend <- function(package, lib = .libPaths()[[1L]],
                                  confirm = interactive(), ...) {
    if (!is.character(package) || length(package) != 1L || is.na(package)) {
        stop("`package` must be a single package name.", call. = FALSE)
    }
    backends <- sclet_backends()
    if (!package %in% backends$package) {
        stop("'", package, "' is not an optional backend of sclet. ",
            "See `sclet_backends()` for the list.", call. = FALSE)
    }
    row <- backends[backends$package == package, , drop = FALSE]
    spec <- row$spec

    if (file.access(lib, 2) != 0) {
        stop("Cannot write to library '", lib, "'. Pass a writable `lib`.",
            call. = FALSE)
    }

    if (isTRUE(confirm)) {
        if (!interactive()) {
            message("Confirmation requested but the session is non-interactive; ",
                "pass confirm = FALSE to install '", package, "'.")
            return(invisible(NULL))
        }
        choice <- utils::menu(c("Yes", "No"),
            title = sprintf("Install '%s' (%s) into %s?", package, row$source, lib))
        if (!identical(choice, 1L)) {
            return(invisible(NULL))
        }
    }

    if (requireNamespace("pak", quietly = TRUE)) {
        pak::pkg_install(spec, lib = lib, ask = FALSE, ...)
    } else if (identical(row$source, "GitHub")) {
        if (!requireNamespace("remotes", quietly = TRUE)) {
            stop("Installing '", package, "' from GitHub needs the 'remotes' ",
                "package (or 'pak').", call. = FALSE)
        }
        remotes::install_github(spec, lib = lib, upgrade = "never", ...)
    } else {
        if (!requireNamespace("BiocManager", quietly = TRUE)) {
            stop("Installing '", package, "' needs the 'BiocManager' package ",
                "(or 'pak').", call. = FALSE)
        }
        BiocManager::install(spec, lib = lib, update = FALSE, ask = FALSE, ...)
    }

    if (!requireNamespace(package, quietly = TRUE)) {
        stop("The installer finished but '", package, "' still does not load.",
            call. = FALSE)
    }
    invisible(utils::packageVersion(package))
}
