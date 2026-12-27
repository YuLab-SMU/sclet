# RegVelo adapter for the pywork job engine (contract v2).
#
# Contract written by R via pywork::pywork_contract(); Python entry:
# inst/adapters/regvelo_v2.py:run. Returns the same list shape as
# sclet_run_regvelo_python so the shared RunRegVelo tail is unchanged.
# Internal: called by RunRegVelo(backend = "pywork").

#' Run RegVelo through the pywork job engine (internal)
#'
#' @noRd
sclet_pywork_run_regvelo <- function(spliced, unspliced, prior_W,
                                     regulators, features, cell_names,
                                     reduction = NULL, emb = NULL,
                                     max_epochs = 1500L, lam = 1, lam2 = 0,
                                     batch_size = NULL, seed = 0L,
                                     model_params = list(),
                                     env = "sclet_regvelo_env", ...) {
    if (!requireNamespace("pywork", quietly = TRUE)) {
        stop("backend = \"pywork\" requires the 'pywork' package", call. = FALSE)
    }
    env <- sclet_pywork_resolve_env(env)
    jobdir <- pywork::pywork_jobdir("regvelo")

    key <- sclet_pywork_key(spliced, unspliced, prior_W, regulators, features,
                            cell_names, reduction, emb, max_epochs, lam, lam2,
                            batch_size, seed, model_params)
    sclet_pywork_input(key, "inputs/counts", jobdir, function(dst) {
        pywork::pywork_write_mtx(Matrix::t(spliced), dst,
                                 features = features, barcodes = cell_names)
        file.copy(file.path(dst, "matrix.mtx"), file.path(dst, "spliced.mtx"))
        Matrix::writeMM(Matrix::t(unspliced), file.path(dst, "unspliced.mtx"))
    })
    utils::write.csv(prior_W, file.path(jobdir, "inputs", "prior_grn.csv"))
    writeLines(regulators, file.path(jobdir, "inputs", "regulators.txt"))
    inputs <- list(
        counts     = pywork::pywork_input("inputs/counts"),
        prior_grn  = pywork::pywork_input("inputs/prior_grn.csv"),
        regulators = pywork::pywork_input("inputs/regulators.txt")
    )
    if (!is.null(reduction) && !is.null(emb)) {
        emb_df <- as.data.frame(emb); rownames(emb_df) <- cell_names
        utils::write.csv(emb_df, file.path(jobdir, "inputs", "emb.csv"))
        inputs$emb <- pywork::pywork_input("inputs/emb.csv")
    }

    script <- system.file("adapters", "regvelo_v2.py", package = "sclet",
                          mustWork = TRUE)
    ct <- pywork::pywork_contract(
        entry = paste0(script, ":run"),
        inputs = inputs,
        outputs = list(
            velocity     = pywork::pywork_output(
                "artifacts/velocity.parquet", ids = "input_cols"),
            cell_vectors = pywork::pywork_output(
                "artifacts/cell_vectors.json", format = "json"),
            rowdata      = pywork::pywork_output(
                "artifacts/rowdata.json", format = "json"),
            meta         = pywork::pywork_output(
                "artifacts/meta.json", format = "json")),
        params = list(max_epochs = max_epochs, lam = lam, lam2 = lam2,
                      batch_size = batch_size, seed = seed,
                      reduction = reduction, model_params = model_params,
                      adapter = "regvelo"),
        input_ids = cell_names,
        adapter = "regvelo",
        adapter_version = as.character(utils::packageVersion("sclet")),
        seed = seed,
        packages = c("regvelo", "scvelo", "scanpy", "anndata", "pyarrow"),
        env_verify = c("regvelo", "scvelo", "scanpy", "anndata", "pyarrow"),
        root = jobdir)
    res <- pywork::pywork_run_contract(ct, env = env, jobdir = jobdir, ...)
    # On-disk artifact is genes x cells; orient = "columns" returns cells x genes
    velocity <- as.matrix(pywork::pywork_read_matrix(
        res$artifacts$velocity, ids = cell_names, orient = "columns"))
    colnames(velocity) <- features
    cv <- pywork::pywork_read_json_artifact(res$artifacts$cell_vectors)
    rd_list <- pywork::pywork_read_json_artifact(res$artifacts$rowdata)
    rowdata <- lapply(rd_list, function(v) {
        out <- rep(NA_real_, length(features)); names(out) <- features
        out[features] <- as.numeric(v)
        out
    })
    list(
        velocity = velocity,
        latent_time = cv$latent_time,
        velocity_confidence = cv$velocity_confidence,
        directional_uncertainty = cv$directional_uncertainty,
        rowdata = rowdata,
        regulators = regulators,
        genes = features
    )
}
