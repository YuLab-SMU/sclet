# CellPhoneDB adapter for the pywork job engine (contract v2).
#
# Contract v2: one R-written contract.json (inputs + SHA-256, params,
# expected outputs); python side is inst/adapters/cpidb_v2.py exposing
# run(job), with no argparse / write_manifest / .ids sidecars.
# This is the third pywork adapter and the first whose outputs carry NO
# row IDs (ligand-receptor x cell-type-pair tables) — ids = NULL path.
#
# Internal: called by RunCellPhoneDB(engine = "pywork").

#' Run CellPhoneDB through the pywork job engine (internal, contract v2)
#'
#' Returns `list(pvalues, means)` data.frames read back from the validated
#' artifacts — the same shape `sclet_basilisk_run()` produces, so the
#' interaction-parsing tail of RunCellPhoneDB is shared unchanged.
#'
#' @noRd
sclet_pywork_cpidb <- function(mat, gene_names, cell_meta,
                               species = "human", threads = 4,
                               iterations = 1000, pvalue = 0.05,
                               env = "sclet_cellphonedb_env",
                               wait = TRUE, ...) {
    if (!requireNamespace("pywork", quietly = TRUE)) {
        stop("engine = \"pywork\" requires the 'pywork' package", call. = FALSE)
    }
    env <- sclet_pywork_resolve_env(env)
    if (is.null(dim(mat)) || nrow(mat) != length(gene_names) ||
        ncol(mat) != nrow(cell_meta)) {
        stop("mat/gene_names/cell_meta dimensions inconsistent", call. = FALSE)
    }
    cell_ids <- as.character(cell_meta$cell)
    if (anyDuplicated(cell_ids)) stop("duplicate cell barcodes", call. = FALSE)

    if (!requireNamespace("Matrix", quietly = TRUE)) {
        stop("Matrix is required to write mtx", call. = FALSE)
    }
    jobdir <- pywork::pywork_jobdir("cpidb")

    # CPDB 5.0.0 _read_mtx expects a directory with matrix.mtx (genes x
    # cells), barcodes.tsv and features.tsv. Pure Matrix::writeMM avoids
    # the dense CSV (~50x slower / 4x larger) and the anndata version
    # mismatch between zellkonverter (0.11.4) and the CPDB env (0.10.7).
    mtx_key <- sclet_pywork_key(mat, gene_names, cell_ids)
    sclet_pywork_input(mtx_key, "inputs/counts", jobdir, function(dst) {
        dir.create(dst, recursive = TRUE, showWarnings = FALSE)
        Matrix::writeMM(mat, file.path(dst, "matrix.mtx"))
        writeLines(gene_names, file.path(dst, "features.tsv"))
        writeLines(cell_ids, file.path(dst, "barcodes.tsv"))
    })

    meta_file <- file.path(jobdir, "inputs", "meta.csv")
    utils::write.csv(cell_meta, meta_file, row.names = FALSE, quote = FALSE)

    script <- system.file("adapters", "cpidb_v2.py", package = "sclet",
                          mustWork = TRUE)
    ct <- pywork::pywork_contract(
        entry = paste0(script, ":run"),
        inputs = list(counts = pywork::pywork_input("inputs/counts"),
                      meta   = pywork::pywork_input("inputs/meta.csv")),
        outputs = list(
            pvalues = pywork::pywork_output("artifacts/pvalues.txt", ids = NULL),
            means   = pywork::pywork_output("artifacts/means.txt", ids = NULL)),
        params = list(threads = threads, iterations = iterations,
                      pvalue = pvalue, counts_data = "hgnc_symbol",
                      species = species, adapter = "cellphonedb"),
        adapter = "cellphonedb",
        adapter_version = as.character(utils::packageVersion("sclet")),
        env_verify = "cellphonedb",
        root = jobdir)
    res <- pywork::pywork_run_contract(ct, env = env, jobdir = jobdir,
                                       wait = wait, ...)
    if (!wait) return(res)

    # Same shape as the basilisk path's res_list: two data.frames whose
    # pair columns are "A|B" cell-type combinations. CPDB writes TSV with
    # a named id column — read via the generalized table reader.
    list(
        pvalues = pywork::pywork_read_table(res$artifacts$pvalues,
                                            sep = "\t",
                                            id_col = "id_cp_interaction"),
        means   = pywork::pywork_read_table(res$artifacts$means,
                                            sep = "\t",
                                            id_col = "id_cp_interaction")
    )
}
