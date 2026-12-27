# pySCENIC adapter for the pywork job engine (contract v2).
#
# Contract written by R via pywork::pywork_contract(); Python entry:
# inst/adapters/scenic_v2.py:run. Multi-stage checkpoints are opaque to
# pywork and live in checkpoints/ (resumable via resume_from).
# Internal: called by RunSCENIC(engine = "pywork").

#' Run pySCENIC through the pywork job engine (internal)
#'
#' Returns the regulons x cells AUC matrix (same shape as the basilisk path),
#' ready for the shared altExp / state tail of RunSCENIC.
#'
#' @noRd
sclet_pywork_run_scenic <- function(expr_mat, gene_names, cell_names,
                                    tfs_path, motif_annotations_path,
                                    database_paths, num_workers = 1L,
                                    seed = 123L, env = "sclet_scenic_env",
                                    output_dir = NULL,
                                    save_intermediate = FALSE,
                                    resume = FALSE, min_genes = 20L, ...) {
    if (!requireNamespace("pywork", quietly = TRUE)) {
        stop("engine = \"pywork\" requires the 'pywork' package", call. = FALSE)
    }
    if (!requireNamespace("Matrix", quietly = TRUE)) {
        stop("Matrix is required to write mtx", call. = FALSE)
    }
    env <- sclet_pywork_resolve_env(env)
    jobdir <- pywork::pywork_jobdir("scenic")

    # expr_mat is cells x genes; Matrix::writeMM writes genes x cells
    # (rows = features, columns = cells), matching the mtx convention.
    # Pure Matrix::writeMM avoids anndata version coupling between
    # zellkonverter and the target Python env.
    hash_file <- function(p) unname(digest::digest(file = p, algo = "sha256"))
    expr_key <- sclet_pywork_key(expr_mat, "mtx-v1", gene_names, cell_names,
                                 hash_file(tfs_path),
                                 hash_file(motif_annotations_path),
                                 vapply(database_paths, hash_file, character(1)))
    sclet_pywork_input(expr_key, "inputs/expr", jobdir, function(dst) {
        dir.create(dst, recursive = TRUE, showWarnings = FALSE)
        Matrix::writeMM(Matrix::t(expr_mat), file.path(dst, "matrix.mtx"))
        writeLines(gene_names, file.path(dst, "features.tsv"))
        writeLines(cell_names, file.path(dst, "barcodes.tsv"))
    })

    # Reference files are declared inputs (SHA-256 verified, content-addressed);
    # multiple cisTarget databases use a multi-path input descriptor.
    # Preserve the original basename: ctxcore infers the cisTarget DB kind
    # from the filename suffix (e.g. ".motifs_vs_genes.rankings.feather").
    db_rel <- file.path("inputs", paste0("db", seq_along(database_paths), "-",
                                         basename(database_paths)))
    for (i in seq_along(database_paths)) {
        sclet_pywork_input(NULL, db_rel[i], jobdir, function(dst) {
            file.copy(database_paths[i], dst, copy.mode = TRUE)
        })
    }
    file.copy(tfs_path, file.path(jobdir, "inputs", "tfs.txt"),
              copy.mode = TRUE)
    file.copy(motif_annotations_path,
              file.path(jobdir, "inputs", "motifs.tbl"), copy.mode = TRUE)

    script <- system.file("adapters", "scenic_v2.py", package = "sclet",
                          mustWork = TRUE)
    inputs <- list(
        expr   = pywork::pywork_input("inputs/expr"),
        tfs    = pywork::pywork_input("inputs/tfs.txt"),
        motifs = pywork::pywork_input("inputs/motifs.tbl")
    )
    if (length(db_rel)) inputs$databases <- pywork::pywork_input(db_rel)

    resume_from <- if (isTRUE(resume) && !is.null(output_dir) &&
                       dir.exists(output_dir)) output_dir else NULL

    ct <- pywork::pywork_contract(
        entry = paste0(script, ":run"),
        inputs = inputs,
        outputs = list(auc = pywork::pywork_output(
            "artifacts/auc.parquet", ids = "input_cols", min_rows = 1)),
        params = list(num_workers = num_workers, seed = seed,
                      min_genes = min_genes,
                      save_intermediate = isTRUE(save_intermediate),
                      resume = isTRUE(resume), adapter = "pyscenic"),
        input_ids = cell_names,
        adapter = "pyscenic",
        adapter_version = as.character(utils::packageVersion("sclet")),
        seed = seed,
        packages = c("pyscenic", "arboreto", "ctxcore", "pyarrow"),
        env_verify = c("pyscenic", "arboreto", "ctxcore", "pyarrow"),
        resume_from = resume_from,
        root = jobdir)
    res <- pywork::pywork_run_contract(ct, env = env, jobdir = jobdir, ...)

    # On-disk artifact is regulons x cells (columns = cell IDs).
    # orient = "columns" returns cells x regulons — the same shape the
    # basilisk callback returns, so the shared RunSCENIC tail can be reused.
    as.matrix(pywork::pywork_read_matrix(
        res$artifacts$auc, ids = cell_names, orient = "columns"))
}
