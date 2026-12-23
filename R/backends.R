# Dispatch to the optional `sclet.backends` package.
#
# The Python-environment layer (the eight basilisk environments, the build
# logic, `sclet_basilisk_run`) lives in `sclet.backends`. Core keeps the ten
# callable names as dispatchers into a hook table, so no call site changed and
# `sclet` installs without basilisk. The package is loaded lazily, on the first
# dispatcher call, and NEVER at startup: `system.file()` only tests for
# presence (the same check `zzz.R` uses for `sclet.ai`), because
# `requireNamespace()` in a startup hook loads the package.
sclet_backend_hook <- new.env(parent = emptyenv())

sclet_backend_missing <- function(parent = NULL) {
    sclet_error(
        "sclet_backends_missing",
        paste0(
            "This function needs the optional package 'sclet.backends'. ",
            "Install it with ",
            "remotes::install_github(\"YuLab-SMU/sclet.backends\")."
        ),
        parent = parent
    )
}

# These two thin seams exist so the absent/broken-install paths can be tested
# without mocking base functions (which with_mocked_bindings cannot bind in a
# package namespace under R CMD check).
sclet_backend_installed <- function() {
    nzchar(system.file(package = "sclet.backends"))
}

sclet_backend_load <- function() {
    loadNamespace("sclet.backends")
}

sclet_backend_get <- function(name) {
    fn <- sclet_backend_hook[[name]]
    if (!is.null(fn)) {
        return(fn)
    }
    if (!sclet_backend_installed()) {
        sclet_backend_missing()
    }
    # A broken installation (missing dependency, bad namespace) must report the
    # same actionable `sclet_backends_missing` condition as an absent one.
    tryCatch(
        sclet_backend_load(),
        error = function(e) {
            # A partial `.onLoad` may already have registered hooks before it
            # failed; clear only the ten hooks `sclet.backends` owns so a second
            # call cannot return a stale hook and custom hooks survive.
            sclet_backend_register(stats::setNames(
                rep(list(NULL), 10L),
                c("run", "env_path", "gpu_env_for", "gpu_status", "env_device",
                  "gpu_scan", "env_check", "env_clean_vars", "env_entry", "env_python")
            ))
            sclet_backend_missing(parent = e)
        }
    )
    fn <- sclet_backend_hook[[name]]
    if (is.null(fn)) {
        sclet_error(
            "sclet_backends_unregistered",
            paste0(
                "sclet.backends is installed but registered no backend hooks; ",
                "reinstall sclet.backends."
            )
        )
    }
    fn
}

#' Register the sclet.backends implementation hooks
#'
#' `sclet.backends` calls this from its `.onLoad` to hand the
#' Python-environment implementations to `sclet`. It is an internal
#' contract between the two packages, not a user-facing extension point.
#'
#' @param hooks A named list of functions to register, or `NULL` to clear the
#'   whole registry. A named element whose value is `NULL` removes just that
#'   hook, which lets `sclet.backends` unregister only its own hooks in
#'   `.onUnload`; every non-`NULL` value must be a function.
#' @return Invisibly, `NULL`.
#' @export
sclet_backend_register <- function(hooks = NULL) {
    if (is.null(hooks)) {
        rm(list = ls(sclet_backend_hook, all.names = TRUE), envir = sclet_backend_hook)
        return(invisible(NULL))
    }
    if (!is.list(hooks) || is.null(names(hooks)) ||
        any(is.na(names(hooks)) | !nzchar(names(hooks)))) {
        stop("`hooks` must be a named list of functions or NULL.", call. = FALSE)
    }
    # Index by position: a duplicated name in `hooks` would make `hooks[[nm]]`
    # always resolve to the first entry, silently bypassing validation and NULL
    # deletion of later entries. Validate the whole list first so a bad value
    # cannot leave earlier hooks registered.
    nms <- names(hooks)
    for (i in seq_along(hooks)) {
        value <- hooks[[i]]
        if (!is.null(value) && !is.function(value)) {
            stop("Hook `", nms[[i]], "` must be a function or NULL.", call. = FALSE)
        }
    }
    for (i in seq_along(hooks)) {
        nm <- nms[[i]]
        value <- hooks[[i]]
        if (is.null(value)) {
            if (exists(nm, envir = sclet_backend_hook, inherits = FALSE)) {
                rm(list = nm, envir = sclet_backend_hook)
            }
        } else {
            assign(nm, value, envir = sclet_backend_hook)
        }
    }
    invisible(NULL)
}

#' Report what the GPU environment can see
#'
#' Answers "is my card visible to the environment sclet would use?" before a
#' multi-hour run is started, which is the question a failed `import torch`
#' answers too late.
#'
#' @return A list with `env_exists`, `python`, `torch`, `cuda`, `device_count`,
#'   `device_names` and `available` (an internal predicate, not exported: the
#'   same check is reported here as the `available` field, so call this
#'   function rather than looking for a separate one).
#' @seealso [sclet_env_path()]
#' @export
#' @examples
#' \dontrun{
#' sclet_gpu_status()
#' }
sclet_gpu_status <- function() {
    sclet_backend_get("gpu_status")()
}

#' Path to one of sclet's Python environments
#'
#' `basilisk` names its environment directories after the version of the R
#' package that declares them (`.../sclet/<packageVersion>/<envname>`), so
#' upgrading the package used to make every environment disappear and be
#' reinstalled -- and, after `BIOC_DIR_EXPIRY_LIMIT` days, deleted.
#'
#' sclet keys the path on the environment **specification** instead: the
#' directory name is `<envname>-<hash>`, where the hash covers the pinned
#' packages, the pip requirements and `paths`. An unchanged specification
#' therefore survives every package upgrade, and only a real change to the
#' Python stack produces a new directory.
#'
#' The root directory is `SCLET_ENV_ROOT` if set, else
#' `BASILISK_EXTERNAL_DIR/sclet-envs`, else the user cache directory
#' (`tools::R_user_dir("sclet", "cache")`, under `envs`).
#'
#' # Building
#'
#' Every Python-backed function builds the environment it needs on first use.
#' `create = TRUE` does the same thing explicitly, which is the way to see the
#' full pip output and to build ahead of time (for example on a login node
#' with network access). The build is:
#'
#' * **locked** -- two R processes asking for the same environment do not
#'   build it twice; the second waits for the first and then finds it built;
#' * **checked** -- after the packages install, the modules listed for that
#'   environment (see [sclet_env_check()]) must import, otherwise the build
#'   fails with class `sclet_env_setup_failed` and names the modules;
#' * **marked** -- a file `.sclet-built` inside the directory is written only
#'   when both steps succeeded. A directory without it is not trusted: if its
#'   modules import it is adopted (marker written, nothing rebuilt -- this is
#'   how environments built by earlier versions are picked up), otherwise it is
#'   treated as an interrupted build, removed and built again.
#'
#' @param envname The short environment name, e.g. `"sclet_scvi_env"`. One of
#'   `"sclet_scenic_env"`, `"sclet_scvi_env"`, `"sclet_cellrank_env"`,
#'   `"sclet_regvelo_env"`, `"sclet_cell2location_env"`,
#'   `"sclet_celloracle_env"`, `"sclet_cellphonedb_env"`, `"sclet_gpu_env"`.
#' @param create Logical. Build the environment now if it is not already built
#'   (see *Building*). With `FALSE` (the default) nothing is created and the
#'   path is returned whether or not it exists.
#' @return The environment's directory path, invisibly.
#' @seealso [sclet_env_check()] to verify an environment, including how to
#'   repair a failed build.
#' @export
#' @examples
#' \dontrun{
#' sclet_env_path("sclet_scvi_env")
#' sclet_env_path("sclet_scvi_env", create = TRUE)
#' }
sclet_env_path <- function(envname, create = FALSE) {
    sclet_backend_get("env_path")(envname, create = create)
}

#' Check that sclet's Python environments exist and import
#'
#' Reports, for each environment, whether its directory exists, whether it
#' carries the `.sclet-built` completion marker, and -- by actually running its
#' interpreter -- whether the Python modules sclet needs from it import. A
#' successful `pip install` is not evidence that an environment works: every
#' failed attempt at building `sclet_cell2location_env` reported success until
#' `import cell2location` was tried.
#'
#' The check is read-only: it builds nothing, writes no marker and never
#' errors because an environment is missing or broken (that is the answer, not
#' a failure). Only an unknown `envname` is an error. Modules are imported with
#' `LD_LIBRARY_PATH` cleared, exactly as [sclet_env_run()] does, so the result
#' matches what a Python-backed function will see. An environment that exists
#' costs a few seconds per heavy module (importing `torch` or `scvi`); one that
#' does not exist costs nothing.
#'
#' The modules required per environment are fixed in sclet, one table for all
#' of them: for example `sclet_scvi_env` needs `scvi` and `scanpy`,
#' `sclet_cellrank_env` needs `cellrank`, `scvelo` and `scanpy`, and
#' `sclet_gpu_env` needs `torch`, `scvi`, `scvelo`, `cellrank` and `scanpy`.
#'
#' # Repairing an environment
#'
#' 1. Build it explicitly to see the full pip output:
#'    `sclet_env_path("<envname>", create = TRUE)`. Building runs under a lock
#'    and removes a half-built directory first, so it is safe to repeat.
#' 2. Confirm with `sclet_env_check("<envname>")`: `importable` must be `TRUE`
#'    and `failed_modules` empty.
#' 3. If the build cannot succeed on this machine (no network for pyenv to fetch
#'    Python, an unsuitable system toolchain), supply your own interpreter of the
#'    version the environment pins (`python=3.10` for most) and build again. Set
#'    `BASILISK_CUSTOM_PYTHON_3_10` to its path, `BASILISK_NO_PYENV` to `"1"`,
#'    and `SCLET_ENV_ROOT` to a directory you own, then repeat step 1 -- the
#'    version in the variable name is the major and minor of the pinned Python.
#' 4. A `GLIBCXX_...` / `CXXABI_...` "not found" failure is a host C++ runtime
#'    that is too old for a compiled extension. It cannot be fixed from R:
#'    install a newer `libstdc++` (Ubuntu 22.04 or later) or use a conda-backed
#'    basilisk backend.
#'
#' Changing a Python pin changes the environment's directory name, so the new
#' environment is built once on next use and the old directory is left in
#' place; it is safe to delete by hand once nothing uses it.
#'
#' @param envname One environment name (see [sclet_env_path()]), or `NULL`
#'   (the default) for all eight.
#' @return A data frame with one row per environment and columns `env`, `path`,
#'   `exists` (directory present), `built_marker` (`.sclet-built` present),
#'   `importable` (`TRUE`/`FALSE`, or `NA` when the directory does not exist and
#'   nothing could be tried), `failed_modules` (a list column of the modules
#'   that did not import) and `message` (the first line of each import error).
#' @seealso [sclet_env_path()], [sclet_env_run()]
#' @export
#' @examples
#' \dontrun{
#' sclet_env_check()
#' sclet_env_check("sclet_scvi_env")
#' # If importable is FALSE or the directory is missing:
#' sclet_env_path("sclet_scvi_env", create = TRUE)
#' }
sclet_env_check <- function(envname = NULL) {
    sclet_backend_get("env_check")(envname)
}



sclet_gpu_env_for <- function(envname) {
    sclet_backend_get("gpu_env_for")(envname)
}

sclet_env_device <- function(envname) {
    sclet_backend_get("env_device")(envname)
}

sclet_gpu_scan <- function() {
    sclet_backend_get("gpu_scan")()
}

sclet_env_clean_vars <- function(path = NULL) {
    sclet_backend_get("env_clean_vars")(path)
}

sclet_env_entry <- function(name) {
    sclet_backend_get("env_entry")(name)
}

sclet_env_python <- function(envpath) {
    sclet_backend_get("env_python")(envpath)
}

sclet_basilisk_run <- function(env, fun, ..., full.activation = TRUE,
                               fork = NULL, shared = NULL) {
    sclet_backend_get("run")(env, fun, ...,
        full.activation = full.activation, fork = fork, shared = shared)
}

#' Path to the python interpreter of one of sclet's environments
#'
#' The convenience counterpart to [sclet_env_path()] for callers that want to
#' run a script directly rather than through `basilisk`, e.g. a `system2()`
#' call or a `reticulate` session.
#'
#' Calling that interpreter from inside a long-running R process needs
#' `env = sclet_env_vars(...)`; see [sclet_env_run()], which does it for you.
#'
#' @param envname The short environment name, e.g. `"sclet_scvi_env"`.
#' @param create Logical. Build the environment if it is missing.
#' @return The path to the interpreter, invisibly.
#' @export
#' @examples
#' \dontrun{
#' sclet_env_python_path("sclet_scvi_env")
#' }
sclet_env_python_path <- function(envname, create = FALSE) {
    invisible(sclet_env_python(sclet_env_path(envname, create = create)))
}

#' Run a script in one of sclet's python environments
#'
#' A `reticulate`/`basilisk`-free way to execute Python in an environment sclet
#' manages: it locates the interpreter and runs `script` with a sanitised
#' environment.
#'
#' The sanitation matters. A process started from R inherits R's
#' `LD_LIBRARY_PATH` (`/usr/lib/R/lib` first), and a python interpreter under a
#' virtualenv then resolves the *system* `libpython` instead of its own. The
#' symptom is an import failure well away from the cause -- on this machine,
#' `import torch` died with `_ctypes ... undefined symbol:
#' _PyErr_SetLocaleString`, because `_ctypes` had been built against the pyenv
#' interpreter while `libpython3.12` came from the system. Clearing
#' `LD_LIBRARY_PATH` for the child fixes it.
#'
#' @param envname The short environment name, e.g. `"sclet_scvi_env"`.
#' @param script Path to the Python script to run.
#' @param args Character vector of arguments passed to the script.
#' @param ... Further arguments passed to [system2()], e.g. `stdout`/`stderr`.
#' @return The exit status of the child process, invisibly.
#' @export
#' @examples
#' \dontrun{
#' sclet_env_run("sclet_scvi_env", "train.py", c("--epochs", "10"))
#' }
sclet_env_run <- function(envname, script, args = character(), ...) {
    python <- sclet_env_python_path(envname, create = TRUE)
    result <- system2(
        python,
        c(shQuote(normalizePath(script)), args),
        env = sclet_env_clean_vars(),
        ...
    )
    # With `stdout = TRUE` system2() returns the captured output (a character
    # vector) and puts the exit status in an attribute; without it, it returns
    # the status as an integer. Both shapes are accepted here.
    status <- attr(result, "status")
    if (is.null(status)) {
        status <- if (is.numeric(result) && length(result) == 1L) result else 0L
    }
    if (!identical(as.integer(status), 0L)) {
        stop(
            "Python script failed in environment '", envname,
            "' (exit status ", status, "): ", script,
            call. = FALSE
        )
    }
    invisible(result)
}
