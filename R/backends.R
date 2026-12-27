# Python environment API, implemented on top of pywork.
#
# pywork is the sole Python execution engine of sclet: it owns job contracts,
# environments (`inst/env/*.lock`) and verification. sclet keeps the public
# environment helpers (`sclet_env_path`, `sclet_env_check`, `sclet_gpu_status`,
# `sclet_env_python_path`, `sclet_env_run`) as thin wrappers over pywork so
# existing callers and documentation keep working without sclet.backends.

# Legacy hook registry kept as a no-op for older sclet.backends installs.
sclet_backend_hook <- new.env(parent = emptyenv())

#' Register Python environment implementation hooks (legacy, no-op)
#'
#' Retained for compatibility with `sclet.backends` releases that register
#' hooks on load. Environments are now provided by `pywork` directly; hooks
#' registered here are ignored.
#'
#' @param hooks Named list of functions, or `NULL`.
#' @return Invisibly, `NULL`.
#' @export
sclet_backend_register <- function(hooks = NULL) {
    invisible(NULL)
}

sclet_env_names <- function() names(.sclet_env_modules)

sclet_env_entry <- function(name) {
    if (!name %in% names(.sclet_env_modules)) {
        cond <- structure(
            list(message = paste0("Unknown environment: ", name), call = NULL),
            class = c("sclet_unknown_env", "error", "condition"))
        stop(cond)
    }
    list(env = name,
         modules = strsplit(.sclet_env_modules[[name]], ",", fixed = TRUE)[[1]])
}

# Interpreter inside an environment directory (POSIX and Windows layouts).
sclet_env_python <- function(envpath) {
    cands <- c(file.path(envpath, "bin", "python3"),
               file.path(envpath, "bin", "python"),
               file.path(envpath, "Scripts", "python.exe"))
    found <- cands[file.exists(cands)]
    if (length(found)) found[[1L]] else envpath
}

# Environment variables that must be cleared for a venv python to resolve its
# own libpython rather than the system one.
sclet_env_clean_vars <- function(path = NULL) {
    c(LD_LIBRARY_PATH = "", PYTHONHOME = "", PYTHONPATH = "")
}

sclet_env_device <- function(envname) {
    if (identical(envname, "sclet_gpu_env")) "cuda" else "cpu"
}

# Locate an existing sclet env directory (newest matching build wins).
sclet_env_dir <- function(envname) {
    root <- sclet_pywork_env_root()
    if (dir.exists(root)) {
        dirs <- list.dirs(root, recursive = FALSE, full.names = TRUE)
        hit <- dirs[startsWith(basename(dirs), paste0(envname, "-"))]
        if (length(hit)) {
            return(hit[order(file.info(hit)$mtime, decreasing = TRUE)[1L]])
        }
    }
    file.path(root, envname)
}

#' Path to one of sclet's Python environments
#'
#' Environments are managed by `pywork`: each environment has an exact lock
#' file shipped in `inst/env/` and is built on first use from that lock.
#'
#' @param envname The short environment name, e.g. `"sclet_scvi_env"`. One of
#'   `"sclet_scenic_env"`, `"sclet_scvi_env"`, `"sclet_cellrank_env"`,
#'   `"sclet_regvelo_env"`, `"sclet_cell2location_env"`,
#'   `"sclet_celloracle_env"`, `"sclet_cellphonedb_env"`, `"sclet_gpu_env"`.
#' @param create Logical. Build the environment now if it is not present.
#' @return The environment's directory path, invisibly.
#' @export
sclet_env_path <- function(envname, create = FALSE) {
    sclet_env_entry(envname)
    if (isTRUE(create)) {
        py <- sclet_pywork_resolve_env(envname)
        return(invisible(dirname(dirname(py))))
    }
    d <- sclet_env_dir(envname)
    if (!dir.exists(d)) {
        py <- tryCatch(sclet_pywork_resolve_env(envname), error = function(e) NULL)
        if (!is.null(py) && file.exists(py)) d <- dirname(dirname(py))
    }
    invisible(d)
}

#' Check that sclet's Python environments exist and import
#'
#' Reports, for each environment, whether its directory exists and — by
#' actually running its interpreter — whether the Python modules sclet needs
#' from it import. Read-only: builds nothing and never errors because an
#' environment is missing or broken.
#'
#' @param envname One environment name (see [sclet_env_path()]), or `NULL`
#'   (the default) for all eight.
#' @return A data frame with one row per environment and columns `env`, `path`,
#'   `exists`, `built_marker`, `importable`, `failed_modules` and `message`.
#' @seealso [sclet_env_path()], [sclet_env_run()]
#' @export
sclet_env_check <- function(envname = NULL) {
    names <- if (is.null(envname)) sclet_env_names() else {
        sclet_env_entry(envname)
        envname
    }
    rows <- lapply(names, function(nm) {
        d <- sclet_env_dir(nm)
        exists <- dir.exists(d)
        modules <- sclet_env_entry(nm)$modules
        failed <- character()
        importable <- NA
        msg <- ""
        py_ver <- NA_character_
        pkg_str <- ""
        if (exists) {
            v <- tryCatch(pywork::pywork_env_verify(d, modules),
                          error = function(e) list(ok = FALSE, failed = modules,
                                                   message = conditionMessage(e)))
            importable <- isTRUE(v$ok)
            failed <- as.character(v$failed)
            msg <- as.character(v$message %||% "")
            pv <- sclet_env_provenance(nm, packages = modules)
            py_ver <- pv$python
            if (length(pv$packages)) {
                pkg_str <- paste(names(pv$packages), pv$packages,
                                 sep = "=", collapse = ", ")
            }
        }
        data.frame(env = nm, path = d, exists = exists,
                   built_marker = exists, importable = importable,
                   failed_modules = I(list(failed)), message = msg,
                   python = py_ver, packages = pkg_str,
                   stringsAsFactors = FALSE)
    })
    do.call(rbind, rows)
}

#' Report what the GPU environment can see
#'
#' @return A list with `env_exists`, `python`, `torch`, `cuda`, `device_count`,
#'   `device_names` and `available`.
#' @export
sclet_gpu_status <- function() {
    py <- tryCatch(sclet_pywork_resolve_env("sclet_gpu_env"),
                   error = function(e) NULL)
    out <- list(env_exists = !is.null(py) && file.exists(py),
                python = py, torch = NA_character_, cuda = FALSE,
                device_count = 0L, device_names = character(),
                available = FALSE)
    if (!isTRUE(out$env_exists)) return(out)
    script <- tempfile(fileext = ".py")
    on.exit(unlink(script), add = TRUE)
    writeLines(c(
        "import json",
        "try:",
        "    import torch",
        "    info = {'torch': torch.__version__, 'cuda': bool(torch.cuda.is_available()),",
        "            'count': int(torch.cuda.device_count()) if torch.cuda.is_available() else 0,",
        "            'names': [torch.cuda.get_device_name(i) for i in range(torch.cuda.device_count())] if torch.cuda.is_available() else []}",
        "except Exception as e:",
        "    info = {'error': str(e)}",
        "print(json.dumps(info))"), script)
    res <- tryCatch(
        processx::run(py, script, env = sclet_env_clean_vars(),
                      error_on_status = FALSE),
        error = function(e) NULL)
    if (is.null(res) || res$status != 0L) return(out)
    info <- tryCatch(jsonlite::fromJSON(trimws(res$stdout)),
                     error = function(e) NULL)
    if (is.null(info)) return(out)
    out$torch <- info$torch %||% NA_character_
    out$cuda <- isTRUE(info$cuda)
    out$device_count <- as.integer(info$count %||% 0L)
    out$device_names <- as.character(info$names %||% character())
    out$available <- out$cuda
    out
}

sclet_gpu_scan <- function() {
    st <- sclet_gpu_status()
    list(usable = isTRUE(st$cuda), first = if (isTRUE(st$cuda)) "sclet_gpu_env" else NA_character_,
         environments = stats::setNames(isTRUE(st$cuda), "sclet_gpu_env"))
}

sclet_gpu_env_for <- function(envname) {
    st <- sclet_gpu_scan()
    if (isTRUE(st$usable)) "sclet_gpu_env" else NULL
}

#' Path to the python interpreter of one of sclet's environments
#'
#' @param envname The short environment name, e.g. `"sclet_scvi_env"`.
#' @param create Logical. Build the environment if it is missing.
#' @return The path to the interpreter, invisibly.
#' @export
sclet_env_python_path <- function(envname, create = FALSE) {
    sclet_env_entry(envname)
    invisible(sclet_pywork_resolve_env(envname))
}

#' Run a script in one of sclet's python environments
#'
#' @param envname The short environment name, e.g. `"sclet_scvi_env"`.
#' @param script Path to the Python script to run.
#' @param args Character vector of arguments passed to the script.
#' @param ... Further arguments passed to [system2()], e.g. `stdout`/`stderr`.
#' @return The exit status of the child process, invisibly.
#' @export
sclet_env_run <- function(envname, script, args = character(), ...) {
    python <- sclet_env_python_path(envname, create = TRUE)
    result <- system2(
        python,
        c(shQuote(normalizePath(script)), args),
        env = paste0(names(sclet_env_clean_vars()), "=", sclet_env_clean_vars()),
        ...
    )
    status <- attr(result, "status")
    if (is.null(status)) {
        status <- if (is.numeric(result) && length(result) == 1L) result else 0L
    }
    if (!identical(as.integer(status), 0L)) {
        stop("Python script failed in environment '", envname,
             "' (exit status ", status, "): ", script, call. = FALSE)
    }
    invisible(result)
}
