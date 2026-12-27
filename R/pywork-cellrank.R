# CellRank adapter for the pywork job engine (contract v2).
#
# Contract written by R via pywork::pywork_contract(); Python entry:
# inst/adapters/cellrank_v2.py:run. Returns the same list shape as
# sclet_run_cellrank_python so the shared RunCellRank tail is unchanged.
# Internal: called by RunCellRank(backend = "pywork").

#' Run CellRank through the pywork job engine (internal)
#'
#' @noRd
sclet_pywork_run_cellrank <- function(velocity, spliced, unspliced,
                                      clusters, emb, reduction,
                                      cell_names, gene_names,
                                      env = "sclet_cellrank_env", ...) {
    if (!requireNamespace("pywork", quietly = TRUE)) {
        stop("engine = \"pywork\" requires the 'pywork' package", call. = FALSE)
    }
    env <- sclet_pywork_resolve_env(env)
    jobdir <- pywork::pywork_jobdir("cellrank")

    key <- sclet_pywork_key(velocity, spliced, unspliced, clusters, emb,
                            reduction, gene_names, cell_names)
    sclet_pywork_input(key, "inputs/counts", jobdir, function(dst) {
        pywork::pywork_write_mtx(Matrix::t(spliced), dst,
                                 features = gene_names, barcodes = cell_names)
        file.copy(file.path(dst, "matrix.mtx"), file.path(dst, "spliced.mtx"))
        Matrix::writeMM(Matrix::t(velocity), file.path(dst, "velocity.mtx"))
        Matrix::writeMM(Matrix::t(unspliced), file.path(dst, "unspliced.mtx"))
    })
    utils::write.csv(data.frame(cluster = as.character(clusters)),
                     file.path(jobdir, "inputs", "clusters.csv"),
                     row.names = FALSE, quote = FALSE)
    emb_df <- as.data.frame(emb); rownames(emb_df) <- cell_names
    utils::write.csv(emb_df, file.path(jobdir, "inputs", "emb.csv"))

    script <- system.file("adapters", "cellrank_v2.py", package = "sclet",
                          mustWork = TRUE)
    ct <- pywork::pywork_contract(
        entry = paste0(script, ":run"),
        inputs = list(
            counts   = pywork::pywork_input("inputs/counts"),
            clusters = pywork::pywork_input("inputs/clusters.csv"),
            emb      = pywork::pywork_input("inputs/emb.csv")),
        outputs = list(
            terminal_states  = pywork::pywork_output(
                "artifacts/terminal_states.json", format = "json"),
            meta             = pywork::pywork_output(
                "artifacts/meta.json", format = "json"),
            absorption_probs = pywork::pywork_output(
                "artifacts/absorption_probs.parquet", ids = "input",
                min_rows = 1),
            lineage_drivers  = pywork::pywork_output(
                "artifacts/lineage_drivers.parquet", ids = "self",
                id_col = "gene")),
        params = list(reduction_name = reduction, adapter = "cellrank"),
        input_ids = cell_names,
        adapter = "cellrank",
        adapter_version = as.character(utils::packageVersion("sclet")),
        packages = c("cellrank", "scvelo", "scanpy", "anndata", "pyarrow"),
        env_verify = c("cellrank", "scvelo", "scanpy", "anndata", "pyarrow"),
        root = jobdir)
    res <- pywork::pywork_run_contract(ct, env = env, jobdir = jobdir, ...)
    meta <- pywork::pywork_read_json_artifact(res$artifacts$meta)
    drivers <- pywork::pywork_read_table(res$artifacts$lineage_drivers,
                                         id_col = "gene")
    if (!nrow(drivers)) drivers <- NULL
    list(
        terminal_states = pywork::pywork_read_json_artifact(
            res$artifacts$terminal_states),
        absorption_probs = as.matrix(pywork::pywork_read_matrix(
            res$artifacts$absorption_probs, ids = cell_names)),
        absorption_prob_names = meta$lineages,
        lineage_drivers = drivers
    )
}
