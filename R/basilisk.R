#' @importFrom basilisk BasiliskEnvironment
#' @importFrom digest digest
# SCENIC (pySCENIC) environment.
#
# pySCENIC 0.12.1 has known incompatibilities with newer transitive
# dependencies, so this environment pins a full, tested lock instead of only the
# top-level packages (#27):
#   * setuptools==80.9.0  - keeps `pkg_resources` importable (setuptools >= 81
#     removed it, breaking `import pkg_resources` in several pySCENIC deps).
#   * dask/distributed 2024.2.1 + dask-expr 0.5.3 - the scheduler pair that
#     avoids the `Nanny failed to start` / `diagnostics_port` regressions seen
#     with newer Dask.
#   * arboreto 0.1.6 - GRNBoost2 backend, pinned.
#   * pyarrow 20.0.0 - required for the intermediate feather/parquet
#     checkpointing used by `RunSCENIC(save_intermediate = TRUE)`.
#   * numpy 1.26.4 - kept for the rest of the stack; `np.object` is restored at
#     runtime by `sclet_numpy_compat()` because pySCENIC 0.12.1 still references
#     it (removed in numpy >= 1.24).
# `pyscenic` and `loompy` are PyPI-only, so they are installed via `pip` on both
# the conda and the pip/venv basilisk backends (#23).
# The GPU-capable environment. Separate from `sclet_scvi_env` on purpose: the
# CPU environment's pins are what every existing user has built and what the
# tests run against, and a CUDA torch is ~3 GB instead of ~200 MB. Nothing here
# changes unless a caller asks for a device.
#
# `device` selection is a parameter, not an environment choice: `sclet_gpu_env`
# is used only when the requested device is "cuda" (or "auto" and a card is
# visible), so a CPU-only user never downloads it.
sclet_gpu_env <- basilisk::BasiliskEnvironment(
    envname = "sclet_gpu_env",
    pkgname = "sclet",
    packages = c(
        "python=3.12",
        "scanpy=1.12.3",
        "anndata=0.13.2",
        "numpy=2.4.4",
        "pandas=3.0.5",
        # The plain PyPI wheel of this torch IS the CUDA build on Linux: its
        # dependencies pull the sixteen nvidia-*-cu13 libraries (measured on the
        # machine this pin was taken from -- torch 2.13.0 requires
        # nvidia-cudnn-cu13, nvidia-cublas, ... with platform_machine == x86_64).
        # There is no separate `pytorch-cuda` distribution to ask for.
        "torch==2.13.0",
        "scvi-tools=1.5.1",
        "scvelo=0.3.4",
        "cellrank=2.3.3",
        "cell2location=0.1.5"
    )
)

sclet_scenic_env <- basilisk::BasiliskEnvironment(
    envname = "sclet_scenic_env",
    pkgname = "sclet",
    packages = c(
        "python=3.10",
        "scanpy=1.10.1",
        "anndata=0.10.7",
        "numpy=1.26.4",
        "pandas=2.2.2"
    ),
    pip = c(
        "setuptools==80.9.0",
        "pyscenic==0.12.1",
        "loompy==3.0.7",
        "arboreto==0.1.6",
        "dask==2024.2.1",
        "distributed==2024.2.1",
        "dask-expr==0.5.3",
        "pyarrow==20.0.0"
    )
)

sclet_scvi_env <- basilisk::BasiliskEnvironment(
    envname = "sclet_scvi_env",
    pkgname = "sclet",
    packages = c(
        "python=3.12",
        "scanpy=1.10.1",
        "anndata=0.11.4",
        "numpy=1.26.4",
        "pandas=2.2.2",
        "scvi-tools=1.4.3"
    )
)

sclet_cellrank_env <- basilisk::BasiliskEnvironment(
    envname = "sclet_cellrank_env",
    pkgname = "sclet",
    packages = c(
        "python=3.12",
        "scanpy=1.10.1",
        "anndata=0.11.4",
        "numpy=1.26.4",
        "pandas=2.2.2",
        "scvelo=0.3.4",
        "cellrank=2.0.7"
    )
)

sclet_regvelo_env <- basilisk::BasiliskEnvironment(
    envname = "sclet_regvelo_env",
    pkgname = "sclet",
    packages = c(
        "python=3.10",
        "scanpy=1.10.3",
        "anndata=0.10.8",
        "numpy=1.26.4",
        "pandas=2.2.2",
        "scvelo=0.3.2",
        "scvi-tools=1.1.6",
        "pytorch=2.5.1"
    ),
    pip = c(
        "regvelo==0.4.2"
    )
)

# cell2location 0.1.5 on Python 3.10, pinned to a combination that has been
# verified to IMPORT, not merely to resolve.
#
# The history here is four failures, and each one looks like success until you
# try to use the environment:
#
#   1. The original pin (scvi-tools 1.2.2 + anndata 0.10.7) could never
#      resolve: cell2location 0.1.5 requires `scvi-tools>=1.3.0`, and
#      scvi-tools 1.3+ requires `anndata>=0.11`. pip: ResolutionImpossible.
#   2. A resolving combination then built fine and failed at import with
#      `No module named 'lamindb'` -- scvi-tools 1.3.1 imports lamindb at
#      module scope in `scvi/dataloaders/_custom_dataloders.py`, and lamindb is
#      not in cell2location's requires_dist.
#   3. Adding lamindb surfaced `No module named 'tiledbsoma'` from the same
#      module (TileDBDataModule, line 359).
#   4. Adding tiledbsoma surfaced `cannot import name 'deep_getattr' from
#      'pyro.infer.autoguide.utils'`: pyro 1.9.2 removed a function
#      cell2location still imports, so pyro must be held at 1.9.1.
#
# The set below imports successfully (verified 2026-10-24 in a uv venv and then
# in the built basilisk environment). Do not raise pyro: 1.9.2 is the version
# that removed `deep_getattr`.
sclet_cell2location_env <- basilisk::BasiliskEnvironment(
    envname = "sclet_cell2location_env",
    pkgname = "sclet",
    packages = c(
        "python=3.10",
        "scanpy=1.11.4",
        "anndata=0.11.4",
        "numpy=1.26.4",
        "pandas=2.2.2",
        "scvi-tools=1.3.1",
        "cell2location=0.1.5",
        # Not declared by cell2location, but imported by scvi-tools 1.3.1 at
        # module scope. Without them the environment builds and cannot be used.
        "lamindb=2.12.1",
        "tiledbsoma=2.3.0",
        # 1.9.2 removed `deep_getattr`, which cell2location's AutoAmortised*
        # messengers import.
        "pyro-ppl=1.9.1"
    )
)

sclet_celloracle_env <- basilisk::BasiliskEnvironment(
    envname = "sclet_celloracle_env",
    pkgname = "sclet",
    packages = c(
        "python=3.10",
        "scanpy=1.10.1",
        "anndata=0.10.7",
        "numpy=1.26.4",
        "pandas=2.2.2",
        "celloracle=0.20.0"
    )
)

sclet_cellphonedb_env <- basilisk::BasiliskEnvironment(
    envname = "sclet_cellphonedb_env",
    pkgname = "sclet",
    packages = c(
        "python=3.10",
        "anndata=0.10.7",
        "pandas=2.2.2"
    ),
    pip = c(
        "cellphonedb==5.0.0"
    )
)

# Resolve a basilisk environment object by its short name. This is what the
# public troubleshooting guidance uses, e.g.
#   sclet::sclet_env_path("sclet_cellrank_env")
# It returns the package-namespace BasiliskEnvironment object for `name`.
.env <- function(name) {
    envs <- list(
        sclet_scenic_env = sclet_scenic_env,
        sclet_scvi_env = sclet_scvi_env,
        sclet_cellrank_env = sclet_cellrank_env,
        sclet_regvelo_env = sclet_regvelo_env,
        sclet_cell2location_env = sclet_cell2location_env,
        sclet_celloracle_env = sclet_celloracle_env,
        sclet_cellphonedb_env = sclet_cellphonedb_env,
        sclet_gpu_env = sclet_gpu_env
    )
    if (!name %in% names(envs)) {
        cli::cli_abort(
            c(
                "Unknown sclet basilisk environment: {.val {name}}.",
                i = "Valid names are: {.val {names(envs)}}."
            ),
            class = "sclet_unknown_env"
        )
    }
    envs[[name]]
}

# Python environments that are NOT keyed on the package version.
#
# `basilisk::obtainEnvironmentPath()` builds its path as
# `<external>/<basilisk-version>/<pkgname>/<packageVersion(pkgname)>/<envname>`.
# Bumping `DESCRIPTION`'s Version therefore moves the whole tree, with two
# consequences -- the second one is the damaging one:
#
#   1. The old environment is no longer looked up, so the next call lands on a
#      directory that does not exist and `setupBasiliskEnv()` reinstalls the
#      entire stack: a multi-GB download triggered by editing a version string
#      that says nothing about the Python stack.
#   2. `dir.expiry::clearDirectories()` (reached via `unlockExternalDir()`)
#      deletes an old version directory once it has gone
#      `BIOC_DIR_EXPIRY_LIMIT` days (default 30) without being touched. So
#      releasing a new sclet eventually *deletes* the previous release's
#      environments; a user who upgrades twice a year pays for it twice.
#
# What an environment actually depends on is its SPEC -- the pinned `packages`
# and `pip` requirements, plus `paths` for `extra_packages`. Not the version of
# the R package that happens to declare it. So sclet names each directory after
# the environment and a hash of that spec: an unchanged spec survives every
# package upgrade, and only a genuine change to the Python stack moves the path.
#
# `paths` is part of the fingerprint on purpose: it carries `extra_packages`
# such as the `pyarrow`/`rmarkdown` bindings, and a change there does mean the
# environment has to be rebuilt.
sclet_env_spec_fingerprint <- function(env) {
    key <- c(env@envname, env@packages, env@paths)
    paste0(env@envname, "-", substr(
        digest::digest(paste(key, collapse = "\u0001"), algo = "md5"),
        1L, 12L
    ))
}

# Root holding sclet's own environments. `SCLET_ENV_ROOT` wins outright; otherwise
# `BASILISK_EXTERNAL_DIR` is honoured the same way basilisk honours it, so a user
# who already redirects basilisk's cache redirects this too.
sclet_env_root <- function() {
    root <- Sys.getenv("SCLET_ENV_ROOT", unset = NA_character_)
    if (!is.na(root) && nzchar(root)) {
        return(path.expand(root))
    }
    inst_path <- Sys.getenv("BASILISK_EXTERNAL_DIR", unset = NA_character_)
    if (!is.na(inst_path) && nzchar(inst_path)) {
        return(file.path(path.expand(inst_path), "sclet-envs"))
    }
    file.path(tools::R_user_dir("sclet", "cache"), "envs")
}

# `BASILISK_USE_SYSTEM_DIR=1` puts environments inside the library holding
# sclet. Keep that spelling working, and keep it version-free there too: one
# directory per environment for the whole library, not one per installed
# version.
sclet_env_use_system_dir <- function() {
    identical(Sys.getenv("BASILISK_USE_SYSTEM_DIR", NA), "1")
}

# Which device a Python-backed method should use.
#
# Three sources, most specific first: the call's own `device`, the session
# option, the environment variable. "auto" resolves to "cuda" only when the GPU
# environment exists AND reports a device -- never on the strength of a driver
# being installed, because a driver without the environment's CUDA wheels fails
# at `import torch`, not at the check.
sclet_ai_device <- function(device = NULL) {
    if (is.null(device) || !length(device) || is.na(device)) {
        device <- getOption("sclet.python.device",
            Sys.getenv("SCLET_PYTHON_DEVICE", "cpu"))
    }
    # An empty environment variable means "unset" in shell convention, and must
    # not reach the check as a value of its own.
    if (is.null(device) || !length(device) || is.na(device) || !nzchar(device)) {
        device <- "cpu"
    }
    device <- tolower(as.character(device)[[1L]])
    if (!device %in% c("auto", "cpu", "cuda")) {
        sclet_ai_error(
            "sclet_ai_invalid_device",
            paste0("`device` must be one of \"auto\", \"cpu\" or \"cuda\"; got \"", device, "\".")
        )
    }
    if (identical(device, "auto")) {
        return(if (sclet_gpu_available()) "cuda" else "cpu")
    }
    device
}

#' Whether the GPU environment can actually see a device
#'
#' Cheap and offline: it reads the environment directory, and only runs the
#' interpreter when that directory exists. Building nothing.
#'
#' @return Logical. `TRUE` only when `sclet_gpu_env` exists and its torch
#'   reports at least one CUDA device.
#' @noRd
sclet_gpu_available <- function() {
    path <- sclet_env_path("sclet_gpu_env")
    if (!dir.exists(path)) {
        return(FALSE)
    }
    python <- sclet_env_python(path)
    if (!file.exists(python)) {
        return(FALSE)
    }
    script <- tempfile(fileext = ".py")
    on.exit(unlink(script), add = TRUE)
    writeLines(c(
        "import sys",
        "try:",
        "    import torch",
        "    sys.exit(0 if torch.cuda.is_available() and torch.cuda.device_count() else 1)",
        "except Exception:",
        "    sys.exit(1)"
    ), script)
    status <- system2(python, shQuote(script), stdout = NULL, stderr = NULL,
        env = c("LD_LIBRARY_PATH=", "PYTHONHOME=", "PYTHONPATH="))
    identical(as.integer(status), 0L)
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
    path <- sclet_env_path("sclet_gpu_env")
    out <- list(
        env_exists = dir.exists(path),
        python = if (dir.exists(path)) sclet_env_python(path) else NA_character_,
        torch = NA_character_,
        cuda = FALSE,
        device_count = 0L,
        device_names = character(),
        available = FALSE
    )
    if (!out$env_exists) {
        return(out)
    }
    script <- tempfile(fileext = ".py")
    on.exit(unlink(script), add = TRUE)
    writeLines(c(
        "import json",
        "info = {'torch': None, 'cuda': False, 'count': 0, 'names': []}",
        "try:",
        "    import torch",
        "    info['torch'] = torch.__version__",
        "    info['cuda'] = bool(torch.cuda.is_available())",
        "    info['count'] = int(torch.cuda.device_count())",
        "    info['names'] = [torch.cuda.get_device_name(i) for i in range(info['count'])]",
        "except Exception:",
        "    pass",
        "print(json.dumps(info))"
    ), script)
    captured <- system2(out$python, shQuote(script), stdout = TRUE, stderr = NULL,
        env = c("LD_LIBRARY_PATH=", "PYTHONHOME=", "PYTHONPATH="))
    parsed <- tryCatch(jsonlite::fromJSON(paste(captured, collapse = "\n")),
        error = function(e) NULL)
    if (!is.null(parsed)) {
        out$torch <- parsed$torch %||% NA_character_
        out$cuda <- isTRUE(parsed$cuda)
        out$device_count <- as.integer(parsed$count %||% 0L)
        out$device_names <- as.character(parsed$names %||% character())
    }
    out$available <- isTRUE(out$cuda) && out$device_count > 0L
    out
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
#' @param envname The short environment name, e.g. `"sclet_scvi_env"`.
#' @param create Logical. Build the environment if the directory is missing.
#' @return The environment's directory path, invisibly.
#' @export
#' @examples
#' \dontrun{
#' sclet_env_path("sclet_scvi_env")
#' }
sclet_env_path <- function(envname, create = FALSE) {
    env <- .env(envname)
    name <- sclet_env_spec_fingerprint(env)
    base <- if (sclet_env_use_system_dir()) {
        file.path(tools::R_user_dir("sclet", "data"), "envs")
    } else {
        sclet_env_root()
    }
    path <- file.path(base, name)
    if (isTRUE(create) && !dir.exists(path)) {
        dir.create(base, recursive = TRUE, showWarnings = FALSE)
        basilisk::setupBasiliskEnv(
            path,
            packages = env@packages,
            paths = env@paths
        )
    }
    invisible(path)
}

# Interpreter inside an environment, across conda and venv layouts.
sclet_env_python <- function(envpath) {
    cands <- c(
        file.path(envpath, "bin", "python3"),
        file.path(envpath, "bin", "python")
    )
    found <- cands[file.exists(cands)]
    if (length(found)) {
        found[[1L]]
    } else {
        envpath
    }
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
        env = c("LD_LIBRARY_PATH=", "PYTHONHOME=", "PYTHONPATH="),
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

# Locate the directory holding the shared C/C++ libraries bundled inside a
# basilisk-managed conda environment. Some layouts use `lib`, others `lib64`.
sclet_env_libdir <- function(envpath) {
    cands <- c(file.path(envpath, "lib"), file.path(envpath, "lib64"))
    found <- cands[dir.exists(cands)]
    if (length(found)) {
        found[[1]]
    } else {
        NULL
    }
}

# Prepend the environment's own library directory to LD_LIBRARY_PATH so that
# compiled Python extensions (e.g. optree, scipy, pytorch, c-extensions built
# against a recent GCC) resolve a libstdc++/libgcc that is new enough instead of
# falling back to an outdated system one (e.g. `GLIBCXX_3.4.31 not found`).
# This only helps when the environment actually bundles a newer libstdc++:
# conda-backed basilisk environments ship `libstdc++-ng`, whereas the pip/venv
# backend leaves the env `lib`/`lib64` directory empty, so on that backend this
# is a no-op and the host runtime is used. The preceding variable is restored by
# the caller after the basilisk process has finished.
sclet_prepend_env_lib <- function(env) {
    envpath <- sclet_env_path(env@envname)
    libdir <- sclet_env_libdir(envpath)
    if (is.null(libdir)) {
        return(invisible(NULL))
    }
    old <- Sys.getenv("LD_LIBRARY_PATH", unset = "")
    if (nzchar(old)) {
        Sys.setenv(LD_LIBRARY_PATH = paste(libdir, old, sep = ":"))
    } else {
        Sys.setenv(LD_LIBRARY_PATH = libdir)
    }
    invisible(libdir)
}

# Turn a cryptic `GLIBCXX_... not found` / `CXXABI_... not found` /
# `libstdc++.so.6` import failure into an actionable error. The root cause is a
# host/toolchain mismatch (the C++ runtime the process actually uses is too old
# for a compiled Python extension). Detect both symbol families, since modern
# wheels can demand a newer `CXXABI_` version even when `GLIBCXX_` is satisfied.
sclet_glibcxx_error <- function(env, e) {
    msg <- conditionMessage(e)
    is_glibcxx <- grepl("(GLIBCXX|CXXABI)_[0-9]+\\.[0-9]+\\.[0-9]+", msg) &&
        grepl("not found", msg)
    if (!is_glibcxx) {
        stop(e)
    }
    envname <- env@envname
    cli::cli_abort(
        c(
            "The {.val {envname}} Python environment could not load a compiled C++ extension: the C++ runtime in use is too old.",
            "!" = "A Python extension was built against a newer {.file libstdc++} than is currently being resolved (e.g. {.val GLIBCXX_3.4.31} or {.val CXXABI_1.3.15} not found in {.file libstdc++.so.6}).",
            "i" = "This is a host/toolchain limitation, not a sclet bug, and it cannot be fixed from inside R.",
            "i" = "Either (a) provide a newer system C++ runtime (e.g. a newer {.pkg libstdc++6} / {.pkg gcc}; on Ubuntu that means >= 22.04 with GCC >= 12), or (b) run the environment on a conda-backed basilisk backend so the environment's own newer {.file libstdc++} is used. See the sclet NEWS for the minimum host requirement.",
            "i" = "Original error: {msg}"
        ),
        class = "sclet_glibcxx_not_found"
    )
}

# pandas >= 2.2 dropped the legacy `get_values()` API on Series/Categorical/Index
# (e.g. `'Categorical' object has no attribute 'get_values'`). Some dependency in the
# sclet Python stack still calls it, so restore it as an alias for the modern
# `to_numpy()` in the launched Python process. This runs before the user callback in
# `sclet_basilisk_run()`, is a no-op where `get_values` already exists (older pandas),
# and only affects the current process. It is package-scope (not a closure) so it
# serializes to the basilisk worker without capturing any S4 object.
sclet_pandas_compat <- function() {
    reticulate::py_run_string(paste0(
        "import pandas as pd\n",
        "for _c in (pd.Series, pd.Categorical, pd.Index):\n",
        "    if not hasattr(_c, 'get_values'):\n",
        "        _c.get_values = _c.to_numpy\n"
    ))
}

# numpy >= 1.24 removed the deprecated `np.object` alias, but pySCENIC 0.12.1
# still references it (e.g. `pyscenic/transform.py`), raising
# `AttributeError: module 'numpy' has no attribute 'object'`. Restore it as an
# alias for the Python builtin `object` in the launched process before any
# sclet callback imports pySCENIC. This runs in `sclet_basilisk_run()` ahead of
# the user callback; it is a no-op on numpy versions that still ship `np.object`
# and only affects the current process.
sclet_numpy_compat <- function() {
    reticulate::py_run_string(paste0(
        "try:\n",
        "    import numpy as np\n",
        "    if not hasattr(np, 'object'):\n",
        "        np.object = object\n",
        "except Exception:\n",
        "    pass\n"
    ))
}

# Turn a failure to create/activate an environment into an actionable error.
# basilisk deletes a partially-created virtualenv/conda env on setup failure, so
# a broken setup cannot be inspected in place — this points the user at the
# documented external-Python repair path instead of a generic R-side message.
sclet_env_setup_error <- function(env, e) {
    msg <- conditionMessage(e)
    is_glibcxx <- grepl("(GLIBCXX|CXXABI)_[0-9]+\\.[0-9]+\\.[0-9]+", msg) &&
        grepl("not found", msg)
    if (is_glibcxx) {
        return(sclet_glibcxx_error(env, e))
    }
    envname <- env@envname
    cli::cli_abort(
        c(
            "The {.val {envname}} Python environment could not be created or started.",
            "!" = "sclet cannot reliably create/repair a basilisk environment from inside R: on failure basilisk deletes the partially-created environment, and the useful pip/build traceback only appears in the R/Jupyter session output rather than in the R-side error.",
            "i" = "Original error: {msg}",
            "i" = "To inspect or repair the environment, build it manually and point basilisk at it (see the sclet NEWS 'RunSCENIC' entry for the documented steps). The typical setup is:",
            " " = "Sys.setenv(BASILISK_CUSTOM_PYTHON_3_10 = '<your-python-3.10>', BASILISK_EXTERNAL_DIR = '<your-env-root>', BASILISK_NO_PYENV = '1')",
            "i" = "If the message instead concerns a missing C++ symbol (GLIBCXX_/CXXABI_... not found), that is a host-toolchain limitation; see the sclet host-requirement guidance."
        ),
        class = "sclet_env_setup_failed"
    )
}

# Start a basilisk environment with its bundled libraries taking precedence
# over system ones, run `fun`, and tear the environment down again. This is the
# single entry point used for every sclet basilisk call.
#
# `full.activation = TRUE` makes basilisk run the environment's own activation
# (for a conda env that sources its `activate` script). This is what actually
# puts the environment's bundled `lib` directory first in the runtime search
# path of the worker that imports the Python extensions, so e.g. a conda env
# that ships a newer `libstdc++.so.6` is used instead of an outdated system one
# (the `GLIBCXX_/CXXABI_... not found` errors). It is a no-op for the default
# pip/venv backend beyond what the explicit LD_LIBRARY_PATH prepending below
# already does, so it is safe to leave on for every backend.
sclet_basilisk_run <- function(
    env,
    fun,
    ...,
    full.activation = TRUE,
    fork = basilisk::getBasiliskFork(),
    shared = basilisk::getBasiliskShared()
) {
    old_ld <- Sys.getenv("LD_LIBRARY_PATH", unset = NA)
    tryCatch(
        sclet_prepend_env_lib(env),
        error = function(e) sclet_env_setup_error(env, e)
    )
    on.exit({
        if (is.na(old_ld)) {
            Sys.unsetenv("LD_LIBRARY_PATH")
        } else {
            Sys.setenv(LD_LIBRARY_PATH = old_ld)
        }
    }, add = TRUE)

    proc <- tryCatch(
        basilisk::basiliskStart(
            env,
            full.activation = full.activation,
            fork = fork,
            shared = shared
        ),
        error = function(e) sclet_env_setup_error(env, e)
    )
    on.exit(basilisk::basiliskStop(proc), add = TRUE)

    # Restore the pandas `get_values()` API and the numpy `np.object` alias in the
    # worker before any callback runs, so dependencies that still rely on them
    # work on the pinned pandas/numpy versions (no-op otherwise).
    basilisk::basiliskRun(proc, sclet_pandas_compat)
    basilisk::basiliskRun(proc, sclet_numpy_compat)

    tryCatch(
        basilisk::basiliskRun(proc, fun = fun, ...),
        error = function(e) sclet_glibcxx_error(env, e)
    )
}
