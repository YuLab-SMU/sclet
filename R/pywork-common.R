# Shared helpers for sclet's pywork-engine adapters.
#
# pywork (the runtime) does not know sclet environment names: it accepts a
# python path, an env directory, or a pywork-managed env. Adapters resolve
# sclet's named environments (e.g. "sclet_scvi_env") to the python path here
# before handing the spec to pywork.

#' Resolve a sclet env name for pywork (internal)
#' @noRd
sclet_pywork_resolve_env <- function(env) {
    if (is.character(env) && length(env) == 1L && nzchar(env) &&
        !grepl("[/\\\\]", env) && !file.exists(env)) {
        p <- tryCatch(sclet_env_python_path(env, create = FALSE),
                      error = function(e) NULL)
        if (!is.null(p) && nzchar(p)) return(p)
    }
    env
}

# Content-keyed input writing: on a cache hit, link the shared store copy
# into the job dir and skip writing the h5ad/mtx entirely; on a miss, write
# once and commit to the store for future jobs.
sclet_pywork_input <- function(key, rel_path, jobdir, writer) {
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
