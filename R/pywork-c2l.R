# cell2location adapter for the pywork job engine (contract v2).
#
# Contract written by R via pywork::pywork_contract(); Python entry:
# inst/adapters/c2l_v2.py:run. Internal: called by
# RunSpatialDeconvolution(engine = "pywork").

#' Run cell2location deconvolution through the pywork job engine (internal)
#'
#' Returns the spots x cell-types abundance matrix (colnames
#' `q05cell_abundance_w_sf_<label>`), ready for the shared colData tail of
#' RunSpatialDeconvolution.
#'
#' @noRd
sclet_pywork_run_c2l <- function(sce_spatial, sce_ref, ref_group_key,
                                 ref_batch_key = NULL, common_genes,
                                 max_epochs = 250L, env = "sclet_cell2location_env",
                                 device = c("cpu", "cuda"), seed = 1L,
                                 wait = TRUE, ...) {
    device <- match.arg(device)
    if (!requireNamespace("pywork", quietly = TRUE)) {
        stop("engine = \"pywork\" requires the 'pywork' package", call. = FALSE)
    }
    env <- sclet_pywork_resolve_env(env)
    if (!requireNamespace("zellkonverter", quietly = TRUE)) {
        stop("zellkonverter is required to write h5ad", call. = FALSE)
    }
    for (nm in c("sce_spatial", "sce_ref")) {
        obj <- get(nm)
        if (!"counts" %in% SummarizedExperiment::assayNames(obj)) {
            stop("assay 'counts' required in ", nm, call. = FALSE)
        }
    }
    if (!ref_group_key %in% colnames(SummarizedExperiment::colData(sce_ref))) {
        stop("ref_group_key '", ref_group_key, "' not in colData(sce_ref)",
             call. = FALSE)
    }
    if (!is.null(ref_batch_key) &&
        !ref_batch_key %in% colnames(SummarizedExperiment::colData(sce_ref))) {
        stop("ref_batch_key '", ref_batch_key, "' not in colData(sce_ref)",
             call. = FALSE)
    }
    if (!length(common_genes)) stop("no common genes", call. = FALSE)

    # --- reference h5ad: counts + labels (+batch) in obs ---
    ref_genes <- intersect(common_genes, rownames(sce_ref))
    ref_sub <- sce_ref[ref_genes, , drop = FALSE]
    SummarizedExperiment::assays(ref_sub) <-
        SummarizedExperiment::assays(ref_sub)["counts"]
    ref_cn <- colnames(ref_sub); ref_rn <- rownames(ref_sub)
    ref_cd <- S4Vectors::DataFrame(
        labels = as.character(SummarizedExperiment::colData(sce_ref)[[ref_group_key]]),
        row.names = ref_cn)
    if (!is.null(ref_batch_key)) {
        ref_cd$batch <- as.character(
            SummarizedExperiment::colData(sce_ref)[[ref_batch_key]])
    }
    SummarizedExperiment::colData(ref_sub) <- ref_cd
    SummarizedExperiment::rowData(ref_sub) <-
        SummarizedExperiment::rowData(ref_sub)[, 0, drop = FALSE]
    S4Vectors::metadata(ref_sub) <- list()
    colnames(ref_sub) <- ref_cn; rownames(ref_sub) <- ref_rn

    # --- spatial h5ad: counts only ---
    sp_genes <- intersect(common_genes, rownames(sce_spatial))
    sp_sub <- sce_spatial[sp_genes, , drop = FALSE]
    SummarizedExperiment::assays(sp_sub) <-
        SummarizedExperiment::assays(sp_sub)["counts"]
    sp_cn <- colnames(sp_sub); sp_rn <- rownames(sp_sub)
    SummarizedExperiment::colData(sp_sub) <-
        S4Vectors::DataFrame(row.names = sp_cn)
    SummarizedExperiment::rowData(sp_sub) <-
        SummarizedExperiment::rowData(sp_sub)[, 0, drop = FALSE]
    S4Vectors::metadata(sp_sub) <- list()
    colnames(sp_sub) <- sp_cn; rownames(sp_sub) <- sp_rn

    spot_ids <- colnames(sp_sub)
    if (anyDuplicated(spot_ids)) stop("duplicate spot IDs", call. = FALSE)
    if (anyDuplicated(ref_cn)) stop("duplicate reference cell IDs", call. = FALSE)

    jobdir <- pywork::pywork_jobdir("c2l")

    ref_key <- sclet_pywork_key(ref_sub, S4Vectors::as.data.frame(ref_cd))
    sp_key <- pywork::pywork_content_key(sp_sub)
    sclet_pywork_input(ref_key, "inputs/ref.h5ad", jobdir, function(dst) {
        zellkonverter::writeH5AD(ref_sub, dst)
    })
    sclet_pywork_input(sp_key, "inputs/spatial.h5ad", jobdir, function(dst) {
        zellkonverter::writeH5AD(sp_sub, dst)
    })
    writeLines(sp_rn, file.path(jobdir, "inputs", "var_names.txt"))
    writeLines(ref_cn, file.path(jobdir, "inputs", "ref_cell_ids.txt"))

    script <- system.file("adapters", "c2l_v2.py", package = "sclet",
                          mustWork = TRUE)
    ct <- pywork::pywork_contract(
        entry = paste0(script, ":run"),
        inputs = list(ref    = pywork::pywork_input("inputs/ref.h5ad"),
                      spatial = pywork::pywork_input("inputs/spatial.h5ad")),
        outputs = list(deconv = pywork::pywork_output(
            "artifacts/deconv.parquet", ids = "input", min_rows = 1)),
        params = list(max_epochs = max_epochs, labels_key = "labels",
                      batch_key = ref_batch_key, device = device,
                      seed = seed,
                      n_common_genes = length(sp_rn),
                      ref_group_key = ref_group_key,
                      adapter = "cell2location"),
        input_ids = spot_ids,
        adapter = "cell2location",
        adapter_version = as.character(utils::packageVersion("sclet")),
        device = device, seed = seed,
        packages = c("cell2location", "scvi-tools", "pyarrow"),
        env_verify = c("anndata", "cell2location", "scvi", "pyarrow"),
        root = jobdir)
    res <- pywork::pywork_run_contract(ct, env = env, jobdir = jobdir,
                                       wait = wait, ...)
    if (!wait) return(res)

    # output rows are spots in cell_ids order (validator enforced the set)
    mat <- pywork::pywork_read_matrix(res$artifacts$deconv, ids = spot_ids)
    rownames(mat) <- spot_ids
    attr(mat, "pywork_job") <- res$manifest
    mat
}
