# Which Python environment produced a number.
#
# The analysis records name the method and the parameters, but not the
# environment or the versions behind them. Every pywork job already carries
# `manifest$env` (python version, platform, executable, module versions), so
# provenance is read from the job manifest when available, with a lightweight
# interpreter probe as a fallback for older records / direct calls.
#
# Reading versions costs a Python process, so the result is cached per session.

.sclet_env_provenance_cache <- new.env(parent = emptyenv())

.sclet_env_dist_name <- c(scvi = "scvi-tools", regvelo = "regvelo",
                          cellrank = "cellrank")

.sclet_env_modules <- c(
    sclet_scenic_env        = "pyscenic,arboreto,loompy,scanpy",
    sclet_scvi_env          = "scvi,scanpy",
    sclet_cellrank_env      = "cellrank,scvelo,scanpy",
    sclet_regvelo_env       = "regvelo,scvelo,scvi,torch",
    sclet_cell2location_env = "cell2location,scvi,scanpy",
    sclet_celloracle_env    = "celloracle,scanpy",
    sclet_cellphonedb_env   = "cellphonedb,anndata,pandas",
    sclet_gpu_env           = "torch,scvi,scvelo,cellrank,scanpy"
)

#' Provenance of one of sclet's Python environments
#'
#' The environment name, its interpreter path, the Python version and the
#' versions of the key packages it exists for. Recorded with any analysis that
#' runs through an environment.
#'
#' @param envname Environment name, e.g. `"sclet_scenic_env"`.
#' @param packages Optional package names to report versions for; defaults to
#'   the modules registered for the environment.
#' @param refresh Ignore the session cache.
#' @return A list with `env`, `path`, `python`, `packages` (named character
#'   vector) and `available`.
#' @export
sclet_env_provenance <- function(envname, packages = NULL, refresh = FALSE) {
    if (!envname %in% names(.sclet_env_modules)) {
        cond <- structure(
            list(message = paste0("Unknown environment: ", envname),
                 call = NULL),
            class = c("sclet_unknown_env", "error", "condition"))
        stop(cond)
    }
    key <- paste0(envname, ":", paste(packages %||% "", collapse = ","))
    if (!isTRUE(refresh) && !is.null(.sclet_env_provenance_cache[[key]])) {
        return(.sclet_env_provenance_cache[[key]])
    }
    py <- tryCatch(sclet_pywork_resolve_env(envname, create = FALSE),
                   error = function(e) NULL)
    mods <- packages %||% if (envname %in% names(.sclet_env_modules)) {
        strsplit(.sclet_env_modules[[envname]], ",", fixed = TRUE)[[1]]
    } else character()
    probe <- list(env = envname, path = NA_character_, spec = NA_character_,
                  python = NA_character_,
                  packages = character(), available = FALSE,
                  probe_status = "unavailable: interpreter not found")
    if (!is.null(py) && nzchar(py) && file.exists(py)) {
        probe$path <- dirname(dirname(py))
        probe$spec <- sub("^.*-", "", basename(probe$path))
        probe$python <- py
        script <- tempfile(fileext = ".py")
        on.exit(unlink(script), add = TRUE)
        dist <- unname(.sclet_env_dist_name[mods])
        dist[is.na(dist)] <- mods[is.na(dist)]
        code <- paste(c(
            "import importlib, importlib.metadata as im, json, sys",
            "out = {'python': sys.version.split()[0], 'packages': {}}",
            paste0("for d in ", jsonlite::toJSON(dist), ":"),
            "    try: out['packages'][d] = im.version(d)",
            "    except Exception:",
            "        try: out['packages'][d] = 'present' if importlib.util.find_spec(d) else None",
            "        except Exception: out['packages'][d] = None",
            "print(json.dumps(out))"), collapse = "\n")
        writeLines(code, script)
        clean <- c(LD_LIBRARY_PATH = "", PYTHONHOME = "", PYTHONPATH = "")
        res <- tryCatch(
            processx::run(py, script, env = clean, error_on_status = FALSE),
            error = function(e) NULL)
        parsed <- if (!is.null(res) && res$status == 0L) {
            tryCatch(jsonlite::fromJSON(trimws(res$stdout)),
                     error = function(e) NULL)
        } else NULL
        if (!is.null(parsed)) {
            probe$python <- as.character(parsed$python)
            pkgs <- unlist(parsed$packages)
            pkgs <- pkgs[!is.na(pkgs)]
            probe$packages <- pkgs
            probe$available <- TRUE
            probe$probe_status <- "ok"
        } else {
            probe$probe_status <- "unavailable: probe failed"
        }
    }
    if (isTRUE(probe$available)) .sclet_env_provenance_cache[[key]] <- probe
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
