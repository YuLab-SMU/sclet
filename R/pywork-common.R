# Shared helpers for sclet's pywork-engine adapters.
#
# pywork is the sole Python execution engine of sclet. Environment names
# resolve to interpreters from (in order): an explicit path, a pywork-managed
# env, an existing sclet env directory under SCLET_ENV_ROOT or the sclet
# application cache directory (yulab.utils::user_dir), or a fresh venv built
# from the exact lock shipped in inst/env/. No directory is created directly
# under the user's home.

#' Resolve a sclet env name to a python interpreter for pywork (internal)
#' @noRd
sclet_pywork_env_root <- function() {
    root <- Sys.getenv("SCLET_ENV_ROOT", unset = NA_character_)
    if (!is.na(root) && nzchar(root)) return(path.expand(root))
    file.path(yulab.utils::user_dir("sclet", which = "cache"), "envs")
}

#' Map a sclet environment name to its shipped lock file (internal)
#' @noRd
sclet_pywork_env_lock <- function(env) {
    map <- c(
        sclet_scvi_env           = "scvi.lock",
        sclet_gpu_env            = "gpu.lock",
        sclet_cell2location_env  = "c2l.lock",
        sclet_cellphonedb_env    = "cpidb.lock",
        sclet_scenic_env         = "scenic.lock",
        sclet_celloracle_env     = "celloracle.lock",
        sclet_cellrank_env       = "cellrank.lock",
        sclet_regvelo_env        = "regvelo.lock"
    )
    if (!env %in% names(map)) return(NULL)
    p <- system.file("env", map[[env]], package = "sclet")
    if (nzchar(p)) p else NULL
}

# Directory a lock-built environment lands in: `<root>/<env>-<lockhash12>`,
# the same `<env>-<hash>` shape the retired basilisk builder used, so
# `sclet_env_dir()`'s prefix scan finds it and a changed lock produces a new
# directory instead of mutating a live environment.
sclet_pywork_env_build_dir <- function(env, lockfile) {
    hash <- unname(digest::digest(file = lockfile, algo = "sha256"))
    file.path(sclet_pywork_env_root(), paste0(env, "-", substr(hash, 1L, 12L)))
}

sclet_pywork_resolve_env <- function(env, create = TRUE) {
    if (is.null(env) || !is.character(env) || length(env) != 1L || !nzchar(env)) {
        return(NULL)
    }
    # 1. Explicit python path or an env directory containing one.
    if (grepl("[/\\\\]", env) || file.exists(env)) {
        py <- tryCatch(pywork::pywork_python(env), error = function(e) NULL)
        if (!is.null(py) && nzchar(py)) return(py)
    }
    # 2. pywork-managed env by name.
    if (env %in% names(pywork::pywork_env_list())) {
        return(pywork::pywork_python(env))
    }
    # 3. Existing sclet env directory (reuses already-installed environments;
    #    newest matching directory wins).
    root <- sclet_pywork_env_root()
    if (dir.exists(root)) {
        dirs <- list.dirs(root, recursive = FALSE, full.names = TRUE)
        hit <- dirs[startsWith(basename(dirs), paste0(env, "-"))]
        if (length(hit)) {
            hit <- hit[order(file.info(hit)$mtime, decreasing = TRUE)[1L]]
            py <- tryCatch(pywork::pywork_python(hit), error = function(e) NULL)
            if (!is.null(py) && nzchar(py)) return(py)
        }
    }
    # 4. Build from the exact lock shipped in inst/env/ — only when the caller
    #    asked for it. Read-only probes (`sclet_env_check`, `sclet_gpu_status`,
    #    `sclet_env_provenance`, device selection) pass create = FALSE: a
    #    multi-GB `uv pip install` must never be a side effect of asking
    #    "does this environment exist".
    lf <- sclet_pywork_env_lock(env)
    if (!is.null(lf)) {
        if (!isTRUE(create)) return(env)   # unresolved; callers report clearly
        d <- pywork::pywork_env_create(
            env, lock = lf, quiet = TRUE,
            path = sclet_pywork_env_build_dir(env, lf))
        return(pywork::pywork_python(d))
    }
    env  # pywork_submit will report a clear error
}

# Content-keyed input writing: on a cache hit, hard-link the shared store copy
# into the job dir and skip writing the h5ad/mtx entirely; on a miss, write
# once and commit to the store for future jobs.
sclet_pywork_input <- function(key, rel_path, jobdir, writer) {
    if (is.null(key) || is.na(key) || !nzchar(key)) {
        stop("sclet_pywork_input: a content key is required (source content ",
             "hash or an explicit version tag)", call. = FALSE)
    }
    if (!requireNamespace("pywork", quietly = TRUE)) {
        stop("pywork input cache requires the 'pywork' package", call. = FALSE)
    }
    # Mix the writer's code into the cache key so changing how an input is
    # written (e.g. mtx orientation) automatically invalidates old entries.
    writer_sig <- unname(digest::digest(deparse(body(writer)), algo = "sha256"))
    key <- unname(digest::digest(list(key, writer_sig), algo = "sha256"))
    dst <- file.path(jobdir, rel_path)
    cached <- pywork::pywork_input_path(key)
    if (!is.null(cached)) {
        pywork::pywork_input_link(cached, dst, key = key)
        return(invisible(dst))
    }
    writer(dst)
    pywork::pywork_input_commit(dst, key = key)
    invisible(dst)
}

# Combine a matrix/SCE content key with extra contextual data (e.g. batch
# labels or cell-type labels stored in obs) into one stable hex key.
sclet_pywork_key <- function(x, ...) {
    extra <- list(...)
    payload <- c(list(pywork::pywork_content_key(x)), extra)
    unname(digest::digest(payload, algo = "sha256"))
}
