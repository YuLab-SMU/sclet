#' Run In Silico Perturbation
#'
#' This function performs in silico gene perturbation (e.g., virtual knockout) using 
#' `celloracle` via pywork. It predicts the shift in cell states upon perturbation.
#'
#' @param sce A SingleCellExperiment object.
#' @param target_gene String. The name of the gene to perturb.
#' @param perturbation_value Numeric. The expression value to set for the target gene (e.g., 0 for knockout).
#' @param base_grn_path Character. Path to the base GRN file (e.g., from motif scanning).
#' @param cluster_key String. The column in `colData(sce)` containing cluster labels.
#' @param reduction String. Reduction to use for kNN graph. Defaults to "PCA".
#' @param engine Execution engine: `"pywork"` (the sole engine, detached
#'   file-contract job via the pywork package).
#' @param ... Additional arguments.
#' 
#' @return A SingleCellExperiment object with predicted cell state shifts recorded.
#' @importFrom cli cli_abort
#' @importFrom S4Vectors metadata metadata<-
#' @importFrom SummarizedExperiment colData colData<- assay
#' @export
#' @examples
#' sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
#' \dontrun{
#' # needs the reticulate package and the CellOracle Python environment
#' sce <- RunInSilicoPerturbation(sce, target_gene = "Gene_0001",
#'                                base_grn_path = "base_grn.csv")
#' }
RunInSilicoPerturbation <- function(sce, target_gene, perturbation_value = 0.0, base_grn_path, cluster_key = ActiveIdent(sce), reduction = "PCA", engine = c("pywork"), ...) {
    engine <- match.arg(engine)
    if (!requireNamespace("pywork", quietly = TRUE)) {
        stop("The 'pywork' package is required to run CellOracle.", call. = FALSE)
    }
    
    if (!target_gene %in% rownames(sce)) {
        stop(sprintf("Target gene '%s' not found in sce.", target_gene))
    }
    
    if (!file.exists(base_grn_path)) {
        stop(sprintf("Base GRN file '%s' not found.", base_grn_path))
    }
    
    if (!"counts" %in% SummarizedExperiment::assayNames(sce)) {
        stop("Assay 'counts' is required.")
    }
    
    counts_mat <- sclet_extract_cell_feature_matrix(sce, "counts")
    clusters <- as.character(SummarizedExperiment::colData(sce)[[cluster_key]])
    
    if (!reduction %in% SingleCellExperiment::reducedDimNames(sce)) {
        cli::cli_abort(
            "Reduction {.val {reduction}} not found in {.cls SingleCellExperiment}.",
            class = "sclet_missing_reduction"
        )
    }
    emb <- SingleCellExperiment::reducedDim(sce, reduction)
    
    message("Running CellOracle via pywork (detached job)...")
    co_res <- sclet_pywork_run_celloracle(
        expr_mat = counts_mat,
        gene_names = colnames(counts_mat),
        cell_names = rownames(counts_mat),
        clusters = clusters,
        emb = emb,
        target_gene = target_gene,
        perturbation_value = perturbation_value,
        base_grn_path = base_grn_path,
        reduction = reduction)

    # Store the shift vector in reducedDim, e.g., "co_shift_<gene>"
    rownames(co_res) <- colnames(sce)
    colnames(co_res) <- paste0("shift_", seq_len(ncol(co_res)))

    shift_reduction <- paste0("co_shift_", target_gene)
    SingleCellExperiment::reducedDim(sce, shift_reduction) <- co_res

    # Register state via the standard analysis-state contract
    perturbation_id <- paste0("celloracle_", target_gene)
    sce <- sclet_record_env_provenance(sce, "sclet_celloracle_env")
    sce <- sclet_cache_put(
        sce,
        "celloracle",
        list(
            id = perturbation_id,
            method = "CellOracle",
            target_gene = target_gene,
            perturbation_value = perturbation_value,
            reduction = reduction,
            cluster_key = cluster_key,
            shift_reduction = shift_reduction,
            timestamp = Sys.time()
        )
    )
    sce <- sclet_set_state_record(
        object = sce,
        type = "perturbation",
        id = perturbation_id,
        active = TRUE,
        value = list(
            method = "celloracle::Oracle",
            inputs = list(
                assay = "counts",
                cluster_key = cluster_key,
                reduction = reduction,
                base_grn_path = base_grn_path
            ),
            artifacts = list(shift_reduction = shift_reduction),
            params = list(
                device = "cpu",
                target_gene = target_gene,
                perturbation_value = perturbation_value,
                engine = engine
            ),
            summary = list(n_cells = ncol(sce)),
            shift_reduction = shift_reduction,
            # Every state record needs a stamp: the AI trace diff detects a
            # same-id rewrite by `created_at`, and a record without one made a
            # re-run invisible to the graph (measured 2026-10-23).
            created_at = Sys.time()
        )
    )
    sce <- sclet_log_command(
        sce,
        "RunInSilicoPerturbation",
        params = list(
            target_gene = target_gene,
            perturbation_value = perturbation_value,
            id = perturbation_id
        ),
        outputs = list(
            analysis = "celloracle",
            perturbation = perturbation_id
        )
    )

    return(sce)
}
