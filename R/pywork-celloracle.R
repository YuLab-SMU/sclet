# CellOracle adapter for the pywork job engine (contract v2).
#
# Contract written by R via pywork::pywork_contract(); Python entry:
# inst/adapters/celloracle_v2.py:run. Internal: called by
# RunInSilicoPerturbation(engine = "pywork").

#' Run CellOracle in silico perturbation through the pywork job engine (internal)
#'
#' Returns the cells x k embedding shift matrix (same shape as the basilisk
#' path), ready for the shared reducedDim / state tail.
#'
#' @noRd
sclet_pywork_run_celloracle <- function(expr_mat, gene_names, cell_names,
                                        clusters, emb, target_gene,
                                        perturbation_value = 0.0,
                                        base_grn_path,
                                        reduction = "PCA",
                                        env = "sclet_celloracle_env", ...) {
    if (!requireNamespace("pywork", quietly = TRUE)) {
        stop("engine = \"pywork\" requires the 'pywork' package", call. = FALSE)
    }
    if (!requireNamespace("Matrix", quietly = TRUE)) {
        stop("Matrix is required to write mtx", call. = FALSE)
    }
    env <- sclet_pywork_resolve_env(env)
    jobdir <- pywork::pywork_jobdir("celloracle")

    hash_file <- function(p) unname(digest::digest(file = p, algo = "sha256"))
    key <- sclet_pywork_key(expr_mat, "mtx-v1", gene_names, cell_names,
                            clusters, emb, target_gene, perturbation_value,
                            reduction, hash_file(base_grn_path))
    sclet_pywork_input(key, "inputs/counts", jobdir, function(dst) {
        pywork::pywork_write_mtx(Matrix::t(expr_mat), dst,
                                 features = gene_names,
                                 barcodes = cell_names)
    })
    # Clusters and embedding are small; write directly.
    utils::write.csv(data.frame(cell = cell_names,
                                cluster = as.character(clusters)),
                     file.path(jobdir, "inputs", "clusters.csv"),
                     row.names = FALSE, quote = FALSE)
    emb_df <- as.data.frame(emb)
    rownames(emb_df) <- cell_names
    utils::write.csv(emb_df, file.path(jobdir, "inputs", "emb.csv"))
    file.copy(base_grn_path, file.path(jobdir, "inputs", "base_grn.csv"),
              copy.mode = TRUE)

    script <- system.file("adapters", "celloracle_v2.py", package = "sclet",
                          mustWork = TRUE)
    ct <- pywork::pywork_contract(
        entry = paste0(script, ":run"),
        inputs = list(
            counts   = pywork::pywork_input("inputs/counts"),
            clusters = pywork::pywork_input("inputs/clusters.csv"),
            emb      = pywork::pywork_input("inputs/emb.csv"),
            base_grn = pywork::pywork_input("inputs/base_grn.csv")),
        outputs = list(shift = pywork::pywork_output(
            "artifacts/shift.parquet", ids = "input", min_rows = 1)),
        params = list(target_gene = target_gene,
                      perturbation_value = perturbation_value,
                      reduction_name = reduction,
                      adapter = "celloracle"),
        input_ids = cell_names,
        adapter = "celloracle",
        adapter_version = as.character(utils::packageVersion("sclet")),
        packages = c("celloracle", "scanpy", "anndata", "pyarrow"),
        env_verify = c("celloracle", "scanpy", "anndata", "pyarrow"),
        root = jobdir)
    res <- pywork::pywork_run_contract(ct, env = env, jobdir = jobdir, ...)
    pywork::pywork_read_matrix(res$artifacts$shift, ids = cell_names)
}
