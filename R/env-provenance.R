# Which Python environment produced a number.
#
# The analysis records name the method ("pySCENIC") and the parameters, but not
# the environment or the versions behind them -- an auditor asked "which
# pySCENIC" and the record could not answer (2026-12-04). The environment
# directory is keyed on the spec fingerprint, so the answer exists on disk; this
# puts it into the record.
#
# Reading versions costs a Python process, so the result is cached per session:
# an environment's fingerprint cannot change while it is on disk.

.sclet_env_provenance_cache <- new.env(parent = emptyenv())

# Import name -> distribution name, where they differ.
.sclet_env_dist_name <- c(scvi = "scvi-tools", regvelo = "regvelo", cellrank = "cellrank")

#' Provenance of one of sclet's Python environments
#'
#' The environment name, its directory (the spec fingerprint), the Python
#' version and the versions of the key packages it exists for. Recorded with any
#' analysis that runs through an environment, and reported by [sclet_env_check()].
#'
#' @param envname Environment name, as in [sclet_env_check()] (for example
#'   `"sclet_scenic_env"`).
#' @param packages Optional package names to report versions for; defaults to
#'   the modules the environment is registered for.
#' @param refresh Ignore the session cache.
#' @return A list with `env`, `path`, `python`, `packages` (a named character
#'   vector) and `available`.
#' @seealso [sclet_env_check()], [ServeMCP()]
#' @export
#' @examples
#' \dontrun{
#' sclet_env_provenance("sclet_scenic_env")
#' }
sclet_env_provenance <- function(envname, packages = NULL, refresh = FALSE) {
    entry <- sclet_env_entry(envname)
    if (is.null(entry)) {
        stop("Unknown environment: ", envname, call. = FALSE)
    }
    key <- envname
    if (!isTRUE(refresh) && !is.null(.sclet_env_provenance_cache[[key]])) {
        return(.sclet_env_provenance_cache[[key]])
    }
    path <- sclet_env_path(envname)
    built <- file.exists(file.path(path, ".sclet-built"))
    modules <- packages %||% entry$modules %||% character()
    probe <- list(env = envname, path = path,
        spec = sub("^.*-", "", basename(path)),
        python = NA_character_, packages = character(), available = built,
        probe_status = NA_character_)
    if (!built) {
        probe$probe_status <- "unavailable: environment not built"
        # Not cached: "this environment is not there" is cheap to re-check, and
        # caching it means a directory that appears later (or a test that points
        # the path elsewhere) leaves a stale empty answer behind.
        return(probe)
    }
    python <- sclet_env_python(path)
    script <- paste(
        "import json, sys",
        "out = {'python': sys.version.split()[0], 'packages': {}}",
        # A Python list literal, not deparse(): deparse() emits `c(...)`, which
        # Python reads as a call to an undefined name (measured 2026-12-04).
        sprintf("mods = [%s]", paste0("'", as.character(modules), "'", collapse = ", ")),
        # An import name and its distribution name are not always the same: the
        # module is `scvi`, the distribution is `scvi-tools`, so a version lookup
        # by module name finds nothing (2026-12-04). Subsetting a named vector
        # gives NA for the rest, so the fallback is an ifelse, not `%||%`.
        sprintf("dists = {%s}", paste0("'", as.character(modules), "': '",
            ifelse(is.na(dist_names <- .sclet_env_dist_name[as.character(modules)]),
                as.character(modules), unname(dist_names)), "'", collapse = ", ")),
        "from importlib.metadata import version, PackageNotFoundError",
        "import importlib.util",
        "for m in mods:",
        "    try:",
        "        out['packages'][m] = version(dists.get(m, m))",
        "    except PackageNotFoundError:",
        "        try:",
        "            found = importlib.util.find_spec(m) is not None",
        "        except Exception:",
        "            found = False",
        "        out['packages'][m] = 'present (no distribution metadata)' if found else None",
        "print(json.dumps(out))", sep = "\n")
    # Run a script file, not `-c`: system2() hands a multi-line argument to a
    # shell, which mangles it (measured 2026-12-04: "Syntax error: word
    # unexpected"), and quoting it for the shell breaks it the other way.
    script_file <- tempfile(fileext = ".py")
    writeLines(script, script_file)
    on.exit(unlink(script_file), add = TRUE)
    probe_error <- NULL
    output <- tryCatch(
        suppressWarnings(system2(python, script_file, stdout = TRUE,
            stderr = FALSE, timeout = 60, env = sclet_env_clean_vars(path))),
        error = function(e) {
            probe_error <<- conditionMessage(e)
            character()
        }
    )
    parsed <- tryCatch(jsonlite::fromJSON(paste(output, collapse = "")),
        error = function(e) {
            if (is.null(probe_error)) probe_error <<- conditionMessage(e)
            NULL
        })
    if (is.null(parsed) && is.null(probe_error)) {
        probe_error <- "no JSON returned by the probe"
    }
    if (!is.null(parsed)) {
        probe$python <- as.character(parsed$python %||% NA_character_)
        pkgs <- unlist(parsed$packages)
        pkgs <- pkgs[!is.na(pkgs)]
        probe$packages <- pkgs
    }
    # A failed probe is not provenance: do not cache it as if it were a
    # successful measurement for the rest of the session (2026-12-10).
    probe$probe_status <- if (is.null(probe_error)) {
        "ok"
    } else paste0("unavailable: ", probe_error)
    if (is.null(probe_error)) {
        .sclet_env_provenance_cache[[key]] <- probe
    }
    probe
}

# Attach an environment's provenance to an object's runtime block, so every
# record on that object can be read knowing which Python produced it.
sclet_record_env_provenance <- function(object, envname, packages = NULL) {
    object <- sclet_init_state(object)
    md <- S4Vectors::metadata(object)
    state <- md$sclet
    provenance <- sclet_env_provenance(envname, packages = packages)
    state$runtime$python_envs <- state$runtime$python_envs %||% list()
    state$runtime$python_envs[[envname]] <- provenance
    md$sclet <- state
    S4Vectors::metadata(object) <- md
    object
}
