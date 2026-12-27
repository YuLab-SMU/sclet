# scVI adapter for the pywork engine (contract v2).
#
# Entry: inst/adapters/scvi_v2.py:run; contract written by R via
# pywork::pywork_contract(). Internal: called by
# RunIntegration(method = "scVI", engine = "pywork").

#' Run scVI through the pywork job engine (internal, contract v2)
#'
#' @noRd
sclet_pywork_run_scvi <- function(object, batch, features = NULL,
                                  env = "sclet_scvi_env", epochs = NULL,
                                  seed = 1L, device = c("cpu", "cuda"),
                                  name = "scVI", wait = TRUE, ...) {
    device <- match.arg(device)
    if (!requireNamespace("pywork", quietly = TRUE)) {
        stop("engine = \"pywork\" requires the 'pywork' package",
             call. = FALSE)
    }
    env <- sclet_pywork_resolve_env(env)
    if (!requireNamespace("SummarizedExperiment", quietly = TRUE)) {
        stop("SummarizedExperiment is required", call. = FALSE)
    }
    if (!"counts" %in% SummarizedExperiment::assayNames(object)) {
        stop("assay 'counts' required", call. = FALSE)
    }
    if (!batch %in% colnames(SummarizedExperiment::colData(object))) {
        stop("batch column '", batch, "' not in colData", call. = FALSE)
    }
    if (is.null(features)) {
        features <- rownames(object)
    }
    features <- intersect(features, rownames(object))
    if (!length(features)) stop("no features left after subsetting", call. = FALSE)

    batch_vec <- as.character(SummarizedExperiment::colData(object)[[batch]])

    # Strip to counts + batch only (same recipe as the basilisk path, plus
    # batch kept as a colData column so it lands in the h5ad obs table).
    sce_sub <- object[features, , drop = FALSE]
    SummarizedExperiment::assays(sce_sub) <-
        SummarizedExperiment::assays(sce_sub)["counts"]
    cell_cn <- colnames(sce_sub); feat_rn <- rownames(sce_sub)
    SummarizedExperiment::colData(sce_sub) <-
        S4Vectors::DataFrame(batch = batch_vec, row.names = cell_cn)
    SummarizedExperiment::rowData(sce_sub) <-
        SummarizedExperiment::rowData(sce_sub)[, 0, drop = FALSE]
    S4Vectors::metadata(sce_sub) <- list()
    colnames(sce_sub) <- cell_cn; rownames(sce_sub) <- feat_rn

    cell_ids <- colnames(sce_sub)
    feat_ids <- rownames(sce_sub)
    if (anyDuplicated(cell_ids)) stop("duplicate cell IDs", call. = FALSE)
    if (anyDuplicated(feat_ids)) stop("duplicate feature IDs", call. = FALSE)

    if (!requireNamespace("zellkonverter", quietly = TRUE)) {
        stop("zellkonverter is required to write h5ad", call. = FALSE)
    }
    jobdir <- pywork::pywork_jobdir("scvi")

    key <- sclet_pywork_key(sce_sub, batch_vec)
    sclet_pywork_input(key, "inputs/data.h5ad", jobdir, function(dst) {
        zellkonverter::writeH5AD(sce_sub, dst)
    })
    writeLines(feat_ids, file.path(jobdir, "inputs", "var_names.txt"))

    script <- system.file("adapters", "scvi_v2.py", package = "sclet",
                          mustWork = TRUE)
    ct <- pywork::pywork_contract(
        entry = paste0(script, ":run"),
        inputs = list(data = pywork::pywork_input("inputs/data.h5ad")),
        outputs = list(latent = pywork::pywork_output(
            "artifacts/latent.parquet", ids = "input", min_rows = 1)),
        params = list(epochs = epochs, seed = seed,
                      batch_key = batch, device = device,
                      n_features = length(features), adapter = "scvi"),
        input_ids = cell_ids,
        adapter = "scvi",
        adapter_version = as.character(utils::packageVersion("sclet")),
        device = device, seed = seed,
        packages = c("scvi-tools", "pytorch_lightning", "pyarrow"),
        env_verify = c("anndata", "scvi", "scanpy", "pyarrow"),
        root = jobdir)
    res <- pywork::pywork_run_contract(ct, env = env, jobdir = jobdir,
                                       wait = wait, ...)
    if (!wait) return(res)

    latent <- pywork::pywork_read_matrix(res$artifacts$latent,
                                         ids = cell_ids)
    colnames(latent) <- paste0(name, "_", seq_len(ncol(latent)))
    rownames(latent) <- cell_ids

    SingleCellExperiment::reducedDim(object, name) <- latent
    attr(object, "pywork_job") <- res$manifest
    object
}
