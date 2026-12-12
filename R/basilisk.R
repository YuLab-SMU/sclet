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
        "cellrank=2.3.3"
        # cell2location is deliberately NOT here (decision D3, 2026-11-27). It
        # was listed once, but nothing in R/ runs cell2location in this
        # environment -- RunSpatialDeconvolution() uses `sclet_cell2location_env`
        # -- and it could not be imported here anyway: pyro 1.9.2 removed
        # `deep_getattr`, which cell2location still imports (see the history above
        # `sclet_cell2location_env`). Removing the pin changes this environment's
        # spec hash by design, so the old `sclet_gpu_env-<hash>` directory is
        # orphaned and the environment is rebuilt once on next use.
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
        # The PyPI distribution is `torch`. basilisk's venv backend rewrites a
        # single `=` to `==` and hands the result to pip, so the former
        # "pytorch=2.5.1" (a conda channel name) became `pytorch==2.5.1`, and the
        # PyPI project called `pytorch` is a placeholder with only 0.1.2 and 1.0.2:
        # the spec was unsatisfiable and this environment could never be built
        # (2026-11-27, `uv pip install --dry-run`: "no version of pytorch==2.5.1";
        # with `torch==2.5.1` the whole set resolves). It was never built on the
        # dev machine, so nobody had paid for the failure yet.
        "torch=2.5.1",
        # First real build, 2026-11-28 (pip resolved cleanly, `import regvelo`
        # did not), two layers, each hidden behind the previous:
        #   1. `ModuleNotFoundError: No module named 'pkg_resources'` from
        #      lightning 2.1.4 (pulled by scvi-tools 1.1.6),
        #      `lightning/fabric/__init__.py:40: __import__("pkg_resources")
        #      .declare_namespace(...)`. The venv's default setuptools is 84.2.1
        #      and setuptools >= 81 no longer ships pkg_resources: same cause and
        #      same pin as `sclet_scenic_env`.
        #   2. `No module named 'jaxlib.xla_extension'` from
        #      `scvi/module/base/_base_module.py:16 (from jaxlib.xla_extension
        #      import Device)`: unpinned, pip took jax/jaxlib 0.6.2, which
        #      removed that module. scvi-tools 1.1.6 does not bound jax. jax
        #      0.4.35 still has it; `uv pip install --dry-run` then selects the
        #      matching flax 0.10.4 / optax 0.2.5 / orbax-checkpoint 0.11.5 on its
        #      own, so only the pair jax/jaxlib needs holding.
        "setuptools=80.9.0",
        "jax=0.4.35",
        "jaxlib=0.4.35"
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
        # celloracle 0.20.0 declares `pandas>=1.0.3,<=1.5.3`, so the former
        # pandas=2.2.2 made this spec unsatisfiable (2026-11-27,
        # `uv pip install --dry-run`: "celloracle>=0.20.0 depends on
        # pandas<=1.5.3"); nobody had built the environment, so nobody had paid
        # for it. pandas 1.5.3 satisfies scanpy 1.10.1 and anndata 0.10.7 and
        # imports under numpy 1.26.4 (measured: `import celloracle` succeeds).
        "pandas=1.5.3",
        # celloracle pulls `velocyto`, an sdist whose setup.py imports numpy
        # without declaring it, so it cannot build in pip's isolated build
        # environment, and basilisk hands `packages` and `pip` to ONE `pip
        # install` call, so it cannot be ordered after numpy either. celloracle
        # is therefore installed by `sclet_env_build()` in a second step with
        # build isolation off (`post_install` in `sclet_env_registry()`), which
        # makes the build tools part of this spec: they must already be in the
        # venv by then.
        "setuptools=69.5.1",
        "wheel=0.48.0",
        "cython=3.3.2"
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

# THE one table of sclet's Python environments.
#
# Each entry is `<envname> = list(env = <BasiliskEnvironment>, modules = <chr>)`:
#   * `env`     - the declaration above (pins live there, not here).
#   * `modules` - the Python modules that must import for the environment to be
#                 accepted. A build is "done" when these import, not when pip
#                 exits 0 (four failed attempts at `sclet_cell2location_env` all
#                 "succeeded" until imported; see AGENTS.md). Derived from what
#                 each environment's pins actually provide and what the R side
#                 calls: keep it to top-level import names, one per pinned
#                 package that sclet's code touches.
#
# Everything that needs the list of environments -- `.env()`, the import
# check, `sclet_env_check()`, tests -- derives from this function. Adding an
# environment means adding exactly one entry here.
sclet_env_registry <- function() {
    list(
        sclet_scenic_env = list(
            env = sclet_scenic_env,
            modules = c("pyscenic", "arboreto", "loompy", "scanpy")
        ),
        sclet_scvi_env = list(
            env = sclet_scvi_env,
            modules = c("scvi", "scanpy")
        ),
        sclet_cellrank_env = list(
            env = sclet_cellrank_env,
            modules = c("cellrank", "scvelo", "scanpy")
        ),
        sclet_regvelo_env = list(
            env = sclet_regvelo_env,
            modules = c("regvelo", "scvelo", "scvi", "torch")
        ),
        sclet_cell2location_env = list(
            env = sclet_cell2location_env,
            modules = c("cell2location", "scvi", "scanpy")
        ),
        sclet_celloracle_env = list(
            env = sclet_celloracle_env,
            modules = c("celloracle", "scanpy"),
            # Installed after the base environment exists, with
            # `--no-build-isolation` (see the comment on the env itself). Part of
            # the spec fingerprint, so changing it moves the path.
            post_install = c("celloracle==0.20.0"),
            # velocyto's extension is compiled with -ffast-math, so gcc emits
            # glibc's vectorised `log10` (libmvec) but setuptools links no
            # `-lm`: `import velocyto` fails with `undefined symbol:
            # _ZGVdN4v_log10`. libmvec is a glibc library, so Linux only. The
            # linker script marks it AS_NEEDED, hence the explicit flags. A build
            # detail, deliberately NOT part of the spec fingerprint.
            post_install_env = if (identical(Sys.info()[["sysname"]], "Linux")) {
                c(LDFLAGS = "-Wl,--no-as-needed -lmvec -lm")
            } else {
                character()
            }
        ),
        sclet_cellphonedb_env = list(
            env = sclet_cellphonedb_env,
            modules = c("cellphonedb", "anndata", "pandas")
        ),
        sclet_gpu_env = list(
            env = sclet_gpu_env,
            modules = c("torch", "scvi", "scvelo", "cellrank", "scanpy")
        )
    )
}

sclet_env_names <- function() {
    names(sclet_env_registry())
}

# Resolve a basilisk environment object by its short name. This is what the
# public troubleshooting guidance uses, e.g.
#   sclet::sclet_env_path("sclet_cellrank_env")
# It returns the package-namespace BasiliskEnvironment object for `name`.
.env <- function(name) {
    sclet_env_entry(name)$env
}

sclet_env_entry <- function(name) {
    registry <- sclet_env_registry()
    if (!is.character(name) || length(name) != 1L || is.na(name) ||
        !name %in% names(registry)) {
        cli::cli_abort(
            c(
                "Unknown sclet basilisk environment: {.val {name}}.",
                i = "Valid names are: {.val {names(registry)}}."
            ),
            class = "sclet_unknown_env"
        )
    }
    registry[[name]]
}

# The Python modules that must import for `name` to count as built.
sclet_env_modules <- function(name) {
    sclet_env_entry(name)$modules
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
sclet_env_spec_fingerprint <- function(env, post_install = character()) {
    # `post_install` joins the key only when there is one, so the other seven
    # environments keep the paths they already have on disk.
    key <- c(env@envname, env@packages, env@paths)
    if (length(post_install)) {
        key <- c(key, "post_install", post_install)
    }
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
        # `auto` by default: a machine with a usable card should use it. The
        # cost of asking is one torch import in a built environment, cached per
        # session; a CPU-only machine falls through to "cpu".
        device <- getOption("sclet.python.device",
            Sys.getenv("SCLET_PYTHON_DEVICE", "auto"))
    }
    # An empty environment variable means "unset" in shell convention, and must
    # not reach the check as a value of its own.
    if (is.null(device) || !length(device) || is.na(device) || !nzchar(device)) {
        device <- "auto"
    }
    device <- tolower(as.character(device)[[1L]])
    if (!device %in% c("auto", "cpu", "cuda")) {
        sclet_ai_error(
            "sclet_ai_invalid_device",
            paste0("`device` must be one of \"auto\", \"cpu\" or \"cuda\"; got \"", device, "\".")
        )
    }
    if (identical(device, "auto")) {
        return(if (sclet_gpu_scan()$usable) "cuda" else "cpu")
    }
    device
}

# Which environments can see a card, cheapest useful answer first. `auto` asks
# this rather than only the dedicated GPU environment: a tool environment that
# carries the CUDA build of torch (scvi does) runs on the card without it.
sclet_gpu_environments <- function() {
    c("sclet_gpu_env", "sclet_scvi_env", "sclet_regvelo_env", "sclet_cellrank_env")
}

sclet_gpu_scan <- function() {
    found <- vapply(sclet_gpu_environments(), sclet_env_gpu_available, logical(1))
    list(
        environments = stats::setNames(found, sclet_gpu_environments()),
        usable = any(found),
        first = if (any(found)) names(found)[which(found)[[1L]]] else NA_character_
    )
}

# Does ONE environment see a CUDA device? Asked per environment, because the
# answer differs: the tool environments carry CPU-only torch, the dedicated
# `sclet_gpu_env` carries the CUDA build. Cached: the probe imports torch.
.sclet_env_gpu_cache <- new.env(parent = emptyenv())

sclet_env_gpu_available <- function(envname) {
    path <- sclet_env_path(envname)
    if (!dir.exists(path) || !file.exists(sclet_env_marker_path(path))) {
        return(FALSE)
    }
    if (!is.null(.sclet_env_gpu_cache[[envname]])) {
        return(.sclet_env_gpu_cache[[envname]])
    }
    python <- sclet_env_python(path)
    if (!file.exists(python)) {
        .sclet_env_gpu_cache[[envname]] <- FALSE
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
    status <- suppressWarnings(system2(python, script, stdout = FALSE, stderr = FALSE,
        env = sclet_env_clean_vars(path), timeout = 120))
    answer <- identical(as.integer(status), 0L)
    .sclet_env_gpu_cache[[envname]] <- answer
    answer
}

# The device a step in this environment actually runs on, for the record: the
# numbers from a card and from the CPU are not bit-identical.
sclet_env_device <- function(envname) {
    if (isTRUE(sclet_env_gpu_available(envname))) "cuda" else "cpu"
}

# Which environment should run a CUDA step, given the tool's own environment:
# the tool environment when it can see a card, else the dedicated GPU one.
sclet_gpu_env_for <- function(envname) {
    if (sclet_env_gpu_available(envname)) {
        return(envname)
    }
    if (sclet_env_gpu_available("sclet_gpu_env")) {
        return("sclet_gpu_env")
    }
    NULL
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
        env = sclet_env_clean_vars())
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
    # The scan runs either way: an absent dedicated environment does not mean
    # nothing can see a card.
    scan <- sclet_gpu_scan()
    attach_scan <- function(out) {
        out$environments <- scan$environments
        out$usable <- scan$usable
        out$would_use <- scan$first
        out$available <- isTRUE(out$available) || scan$usable
        out
    }
    if (!out$env_exists) {
        return(attach_scan(out))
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
        env = sclet_env_clean_vars())
    parsed <- tryCatch(jsonlite::fromJSON(paste(captured, collapse = "\n")),
        error = function(e) NULL)
    if (!is.null(parsed)) {
        out$torch <- parsed$torch %||% NA_character_
        out$cuda <- isTRUE(parsed$cuda)
        out$device_count <- as.integer(parsed$count %||% 0L)
        out$device_names <- as.character(parsed$names %||% character())
    }
    out$available <- isTRUE(out$cuda) && out$device_count > 0L
    attach_scan(out)
}

# The environment variables a child Python needs cleared. A process started
# from R inherits R's `LD_LIBRARY_PATH`, and a venv interpreter then resolves the
# *system* `libpython`; see `sclet_env_run()` for the failure it causes.
sclet_env_clean_vars <- function(path = NULL) {
    # `LD_LIBRARY_PATH` empty: R's own loader path makes a venv python resolve
    # the system libpython. The cache variables are pointed inside the
    # environment: importing torch otherwise writes `torchinductor_*` into the
    # working directory, and R CMD check reports it as detritus in the temp
    # directory (2026-12-04).
    caches <- if (is.null(path)) {
        character()
    } else {
        cache <- file.path(path, ".cache")
        c(paste0("TORCHINDUCTOR_CACHE_DIR=", cache),
            paste0("TRITON_CACHE_DIR=", cache),
            paste0("TORCH_HOME=", cache),
            paste0("XDG_CACHE_HOME=", cache))
    }
    c("LD_LIBRARY_PATH=", "PYTHONHOME=", "PYTHONPATH=", caches)
}

# Directory that holds every environment directory (see `sclet_env_path()`).
sclet_env_base <- function() {
    if (sclet_env_use_system_dir()) {
        file.path(tools::R_user_dir("sclet", "data"), "envs")
    } else {
        sclet_env_root()
    }
}

# --- Lazy build: lock, completion marker, import acceptance -----------------
#
# The invariant: an environment is BUILT when `<envdir>/.sclet-built` exists,
# and that file is written only after (a) the builder returned and (b) every
# module in `sclet_env_modules(envname)` imported. `dir.exists()` says nothing
# -- `setupBasiliskEnv()` creates the directory first and fills it over several
# minutes, so a build killed halfway (SIGKILL, power loss, closed laptop) leaves
# a directory that looks identical to a finished one.
#
# Why a marker and not "build into a temp sibling and rename": a virtualenv
# bakes its own absolute path into `pyvenv.cfg`, `bin/activate` and every
# console-script shebang (see .dev/python-notes.md), so a renamed tree is broken.
# The environment has to be built at its final path.
#
# Why a lock: two R processes starting the same first-use build would both run
# `setupBasiliskEnv()`, which begins by deleting the target. We take basilisk's
# own exported `lockExternalDir()` (dir.expiry/filelock, i.e. `flock`) on the
# environment path. It needs no new dependency, blocks the second process until
# the first finishes, and -- unlike a lock-directory + mtime scheme -- has no
# stale-lock problem: the kernel drops an `flock` when its owner dies. (On
# network filesystems without working `flock` the lock degrades to advisory;
# that is a basilisk-wide limitation.) The lock files are `central-00LOCK` and
# `<envdir>-00LOCK`, siblings in the root. Callers that find the marker never take
# the lock, so a built environment on a read-only root still works.
#
# Environments built before the marker existed (every one under
# ~/.cache/R/sclet/envs when this was introduced) have no marker. They must NOT
# be rebuilt blindly -- that is 10+ minutes and several GB per environment for
# something that already works -- so a directory without a marker is judged by
# the import check: it passes -> write the marker ("adoption", nothing is
# rebuilt); it fails, or the directory is empty / has no interpreter -> it is
# an interrupted or broken build, remove it and build again. The adoption check
# is what makes "no marker" safe to treat as "unknown", not "bad".
sclet_env_marker_path <- function(path) {
    file.path(path, ".sclet-built")
}

# The single seam that actually builds an environment. Tests mock this (and
# `sclet_env_import_check()`) so lazy-build logic is exercised without pip.
# Install requirements into an existing environment with build isolation off,
# for sdists that import a build dependency without declaring it. Runs in the
# same cleaned process environment as every other direct call into an env's
# interpreter, and stops with the tail of pip's output if it fails.
#
# `--no-cache-dir` matters: pip caches the wheel it builds from an sdist and the
# cache key does not include compiler flags, so a velocyto wheel built once
# WITHOUT `-lmvec` was silently reused on the next build and the fix appeared not
# to work (2026-11-27). This step exists to get a fresh build with the flags it
# was given.
sclet_env_pip_install <- function(path, requirements, env = character()) {
    python <- sclet_env_python(path)
    # system2() pastes `env` into the shell command line unquoted, so a value with
    # spaces has to be quoted here.
    extra <- if (length(env)) paste0(names(env), "=", shQuote(unname(env))) else character()
    out <- suppressWarnings(system2(
        python,
        c("-m", "pip", "install", "--no-user", "--no-build-isolation",
            "--no-cache-dir", shQuote(requirements)),
        stdout = TRUE, stderr = TRUE,
        env = c(sclet_env_clean_vars(), extra)
    ))
    status <- attr(out, "status")
    if (!is.null(status) && status != 0L) {
        stop(
            "pip install ", paste(requirements, collapse = " "),
            " failed (exit ", status, "):\n",
            paste(utils::tail(out, 25L), collapse = "\n"),
            call. = FALSE
        )
    }
    invisible(path)
}

sclet_env_build <- function(envname, path) {
    env <- .env(envname)
    started <- sclet_progress_start("building Python environment", paste0(
        envname, " (first call only; later calls reuse it)"))
    dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
    basilisk::setupBasiliskEnv(
        path,
        packages = env@packages,
        paths = env@paths
    )
    entry <- sclet_env_entry(envname)
    if (length(entry$post_install)) {
        sclet_progress("installing extra Python packages", envname)
        sclet_env_pip_install(path, entry$post_install, entry$post_install_env)
    }
    sclet_progress("environment ready", envname, started)
    invisible(path)
}

# Import every module in `sclet_env_modules(envname)` in `path`'s interpreter,
# with the same cleaned environment `sclet_env_run()` uses. NEVER errors: any
# failure to even start Python is reported as "not importable".
#
# Returns list(ok, failed, message). Modules are imported in one process, each
# in its own try, and progress is printed per module, so a segfault in one
# import still leaves the others classified (everything not confirmed OK is
# reported failed).
sclet_env_import_check <- function(envname, path = sclet_env_path(envname),
                                   timeout = 900) {
    modules <- sclet_env_modules(envname)
    python <- sclet_env_python(path)
    if (!utils::file_test("-f", python)) {
        return(list(
            ok = FALSE,
            failed = modules,
            message = paste0("no Python interpreter found under ", path)
        ))
    }
    script <- tempfile(fileext = ".py")
    on.exit(unlink(script), add = TRUE)
    writeLines(c(
        "import importlib, sys",
        "for m in sys.argv[1:]:",
        "    try:",
        "        importlib.import_module(m)",
        "        print('SCLET_OK\\t' + m, flush=True)",
        "    except BaseException as e:",
        "        text = (type(e).__name__ + ': ' + str(e)).strip().splitlines()",
        "        print('SCLET_FAIL\\t' + m + '\\t' + (text[0] if text else ''), flush=True)"
    ), script)
    out <- tryCatch(
        suppressWarnings(system2(
            python, c(shQuote(script), modules),
            stdout = TRUE, stderr = FALSE,
            env = sclet_env_clean_vars(path), timeout = timeout
        )),
        error = function(e) structure(character(), error = conditionMessage(e))
    )
    out <- as.character(out)
    ok_mods <- sub("^SCLET_OK\t", "", grep("^SCLET_OK\t", out, value = TRUE))
    fail_lines <- grep("^SCLET_FAIL\t", out, value = TRUE)
    failed <- setdiff(modules, ok_mods)
    if (!length(failed)) {
        return(list(ok = TRUE, failed = character(),
            message = "all modules import"))
    }
    detail <- vapply(failed, function(m) {
        hit <- fail_lines[startsWith(fail_lines, paste0("SCLET_FAIL\t", m, "\t"))]
        if (length(hit)) {
            sub(paste0("^SCLET_FAIL\t", m, "\t"), "", hit[[1L]])
        } else {
            "the interpreter exited or timed out before importing it"
        }
    }, character(1))
    list(
        ok = FALSE,
        failed = failed,
        message = paste0(failed, ": ", detail, collapse = "; ")
    )
}

# TRUE for a symlink, dangling or not. `Sys.readlink()` returns NA (not "") for a
# path that does not exist, and `nzchar(NA)` is TRUE -- so test both.
sclet_env_is_symlink <- function(path) {
    target <- Sys.readlink(path)
    !is.na(target) && nzchar(target)
}

# Delete an environment directory, refusing anything that is not exactly
# `<env root>/sclet_*_env-<12 hex>`. The target is resolved to an absolute path
# and compared with the resolved root first, so no value that reaches here (a
# bad SCLET_ENV_ROOT, an empty string, a symlink pointing elsewhere) can delete
# outside the environment root.
sclet_env_remove_dir <- function(path) {
    base <- sclet_env_base()
    if (!is.character(path) || length(path) != 1L || is.na(path) ||
        !nzchar(path) || !nzchar(base)) {
        stop("refusing to remove an environment directory: empty path",
            call. = FALSE)
    }
    if (!file.exists(path) && !sclet_env_is_symlink(path)) {
        return(invisible(TRUE))
    }
    if (sclet_env_is_symlink(path)) {
        # A symlinked environment (e.g. a hand-made alias): drop the link, never
        # the tree it points at.
        unlink(path)
        return(invisible(!file.exists(path)))
    }
    target <- normalizePath(path, winslash = "/", mustWork = TRUE)
    root <- normalizePath(base, winslash = "/", mustWork = FALSE)
    if (!identical(dirname(target), root) ||
        !grepl("^sclet_[a-z0-9_]+_env-[0-9a-f]{12}$", basename(target))) {
        stop(
            "refusing to remove '", target, "': it is not an sclet environment ",
            "directory directly under the environment root '", root, "'",
            call. = FALSE
        )
    }
    unlink(target, recursive = TRUE, force = TRUE)
    if (dir.exists(target)) {
        stop("could not remove the partial environment at '", target, "'",
            call. = FALSE)
    }
    invisible(TRUE)
}

sclet_env_write_marker <- function(envname, path) {
    writeLines(
        c(
            paste0("spec: ", basename(path)),
            paste0("modules: ", paste(sclet_env_modules(envname), collapse = ",")),
            paste0("written: ", format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"))
        ),
        sclet_env_marker_path(path)
    )
    invisible(path)
}

# Body of the lazy build; runs with the environment lock held.
sclet_env_ensure_locked <- function(envname, path) {
    marker <- sclet_env_marker_path(path)
    # Another process may have finished the build while we waited for the lock.
    if (file.exists(marker)) {
        return(invisible(path))
    }
    if (dir.exists(path) || sclet_env_is_symlink(path)) {
        files <- list.files(path, all.files = TRUE, no.. = TRUE)
        verdict <- if (length(files)) {
            sclet_env_import_check(envname, path)
        } else {
            list(ok = FALSE, failed = sclet_env_modules(envname),
                message = "the directory is empty")
        }
        if (isTRUE(verdict$ok)) {
            # Pre-marker environment that works: adopt it, build nothing.
            sclet_env_write_marker(envname, path)
            cli::cli_inform(
                "Adopted the existing {.val {envname}} environment at {.path {path}} (all required modules import).",
                class = "sclet_env_adopted"
            )
            return(invisible(path))
        }
        cli::cli_inform(
            c(
                "The {.val {envname}} environment at {.path {path}} has no completion marker and does not import ({verdict$message}).",
                i = "Treating it as an interrupted build: removing it and building again."
            ),
            class = "sclet_env_rebuilding"
        )
        sclet_env_remove_dir(path)
    }
    sclet_env_build(envname, path)
    if (!dir.exists(path)) {
        stop("the environment builder returned without creating '", path, "'",
            call. = FALSE)
    }
    verdict <- sclet_env_import_check(envname, path)
    if (!isTRUE(verdict$ok)) {
        stop(
            "the environment was built but these required Python modules do ",
            "not import: ", verdict$message,
            call. = FALSE
        )
    }
    sclet_env_write_marker(envname, path)
    invisible(path)
}

# Make sure `envname` is built, building it under the lock if needed. Any
# failure becomes a `sclet_env_setup_failed` error with repair advice.
sclet_env_ensure <- function(envname) {
    path <- sclet_env_path(envname)
    if (file.exists(sclet_env_marker_path(path))) {
        return(invisible(path))
    }
    env <- .env(envname)
    tryCatch(
        {
            dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
            lock <- basilisk::lockExternalDir(path, exclusive = TRUE)
            sclet_env_locked_run(lock, envname, path)
        },
        error = function(e) sclet_env_setup_error(env, e)
    )
    invisible(path)
}

# Run the lazy build with `lock` held and always release it.
sclet_env_locked_run <- function(lock, envname, path) {
    on.exit(basilisk::unlockExternalDir(lock, clear = FALSE), add = TRUE)
    sclet_env_ensure_locked(envname, path)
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
    env <- .env(envname)
    path <- file.path(sclet_env_base(), sclet_env_spec_fingerprint(
        env, sclet_env_entry(envname)$post_install
    ))
    if (isTRUE(create)) {
        sclet_env_ensure(envname)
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
    envnames <- if (is.null(envname)) sclet_env_names() else envname
    for (n in envnames) {
        sclet_env_entry(n)
    }
    rows <- lapply(envnames, function(n) {
        path <- sclet_env_path(n)
        exists <- dir.exists(path)
        verdict <- if (exists) {
            tryCatch(
                sclet_env_import_check(n, path),
                error = function(e) {
                    list(ok = FALSE, failed = sclet_env_modules(n),
                        message = conditionMessage(e))
                }
            )
        } else {
            list(
                ok = NA, failed = character(),
                message = paste0(
                    "the environment directory does not exist; build it with ",
                    "sclet_env_path(\"", n, "\", create = TRUE)"
                )
            )
        }
        # `runtime` is what the ledger records with an analysis: the interpreter
        # version and the packages the environment exists for. Only probed when
        # the environment is importable, because the probe runs Python.
        provenance <- if (isTRUE(verdict$ok)) {
            tryCatch(sclet_env_provenance(n), error = function(e) NULL)
        } else NULL
        list(
            env = n, path = path, exists = exists,
            built_marker = file.exists(sclet_env_marker_path(path)),
            importable = verdict$ok, failed = verdict$failed,
            message = verdict$message,
            python = provenance$python %||% NA_character_,
            packages = if (length(provenance$packages)) {
                paste(names(provenance$packages), unname(provenance$packages), sep = "@",
                    collapse = ", ")
            } else {
                ""
            }
        )
    })
    out <- data.frame(
        env = vapply(rows, `[[`, character(1), "env"),
        path = vapply(rows, `[[`, character(1), "path"),
        exists = vapply(rows, `[[`, logical(1), "exists"),
        built_marker = vapply(rows, `[[`, logical(1), "built_marker"),
        importable = vapply(rows, function(r) r$importable, logical(1)),
        python = vapply(rows, `[[`, character(1), "python"),
        packages = vapply(rows, `[[`, character(1), "packages"),
        stringsAsFactors = FALSE
    )
    out$failed_modules <- lapply(rows, `[[`, "failed")
    out$message <- vapply(rows, `[[`, character(1), "message")
    out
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

# The `BASILISK_CUSTOM_PYTHON_<major>_<minor>` variable basilisk reads for an
# environment, derived from its `python=` pin (3.10 -> BASILISK_CUSTOM_PYTHON_3_10).
sclet_env_custom_python_var <- function(env) {
    pin <- grep("^python=", env@packages, value = TRUE)
    version <- if (length(pin)) sub("^python=+", "", pin[[1L]]) else "3.12"
    parts <- utils::head(strsplit(version, ".", fixed = TRUE)[[1L]], 2L)
    paste0("BASILISK_CUSTOM_PYTHON_", paste(parts, collapse = "_"))
}

# Turn a failure to create/activate an environment into an actionable error.
# The first thing to try is the explicit build, which shows the full pip output
# (the R-side message of a failed lazy build is only the last error line).
# Errors that are already classified (a second wrap on the way out of
# `sclet_basilisk_run()`) pass through unchanged.
sclet_env_setup_error <- function(env, e) {
    if (inherits(e, c("sclet_env_setup_failed", "sclet_glibcxx_not_found"))) {
        stop(e)
    }
    msg <- conditionMessage(e)
    is_glibcxx <- grepl("(GLIBCXX|CXXABI)_[0-9]+\\.[0-9]+\\.[0-9]+", msg) &&
        grepl("not found", msg)
    if (is_glibcxx) {
        return(sclet_glibcxx_error(env, e))
    }
    envname <- env@envname
    build_cmd <- paste0("sclet::sclet_env_path(\"", envname, "\", create = TRUE)")
    check_cmd <- paste0("sclet::sclet_env_check(\"", envname, "\")")
    python_var <- sclet_env_custom_python_var(env)
    cli::cli_abort(
        c(
            "The {.val {envname}} Python environment could not be created or started.",
            "i" = "Original error: {msg}",
            "i" = "Build it explicitly to see the full pip output (safe to repeat; a half-built directory is removed first): {.code {build_cmd}}",
            "i" = "Then verify that its modules import: {.code {check_cmd}}",
            "i" = "If it cannot be built here (no network for pyenv, no suitable Python), build it from your own interpreter of the pinned version: set {.envvar {python_var}} to its path, {.envvar BASILISK_NO_PYENV} to {.val 1} and {.envvar SCLET_ENV_ROOT} to a writable directory, then run the build command again. See {.code ?sclet_env_check}.",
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
    # Build on first use (under a lock, import-checked, marker-gated) and hand
    # basilisk the resulting directory as a PLAIN PATH. basilisk 1.26's
    # `basiliskStart()` calls `obtainEnvironmentPath()` on `env`, which for a
    # string (no package name) returns it unchanged -- no lookup, no creation,
    # no version in the path -- and `useBasiliskEnv()` then activates that
    # directory exactly as it did for the object form. Passing the object would
    # send basilisk to its own `<external>/<ver>/sclet/<pkgver>/<envname>` tree.
    envpath <- tryCatch(
        sclet_env_path(env@envname, create = TRUE),
        error = function(e) sclet_env_setup_error(env, e)
    )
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
            envpath,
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
