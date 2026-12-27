#' Run pySCENIC Pipeline
#'
#' This function runs the pySCENIC pipeline (GRN inference, motif enrichment, and AUCell scoring)
#' via the pywork job engine to isolate the Python environment. The resulting AUC matrix is stored as an 
#' alternative experiment (`altExp`) in the SingleCellExperiment object, and the analysis state 
#' is updated to track the SCENIC results.
#'
#' @param sce A SingleCellExperiment object.
#' @param tfs_path Character. Path to the transcription factors list file (e.g., a `.txt` file with one TF per line).
#' @param motif_annotations_path Character. Path to the motif annotations file (e.g., a `.tbl` file).
#' @param database_paths Character vector. Paths to the cisTarget ranking databases (`.feather` files).
#' @param assay_use Character. The name of the assay to use for inference. Defaults to "counts".
#' @param num_workers Integer. Number of workers for parallel processing. Defaults to 1.
#' @param seed Integer. Random seed for reproducibility. Defaults to 123.
#' @param name Character. Record id for this SCENIC run. Defaults to "scenic".
#' @param output_dir Character. Directory for intermediate checkpoints. Required
#'   when `save_intermediate` or `resume` is `TRUE`. Defaults to `NULL`.
#' @param save_intermediate Logical. Whether to persist intermediate steps to
#'   `output_dir` as parquet checkpoints (GRNBoost2 adjacency and the pruned
#'   motif data frame) so a failed downstream step does not force a full rerun.
#'   Defaults to `FALSE`.
#' @param resume Logical. Whether to reuse checkpoints already present in
#'   `output_dir`, skipping any completed step (GRNBoost2 and/or motif pruning).
#'   AUCell is always recomputed from the SCE. Defaults to `FALSE`.
#' @param min_genes Minimum number of genes in a co-expression module (passed
#'   to `pyscenic.utils.modules_from_adjacencies` on the pywork engine).
#' @param engine Execution engine: `"pywork"` (the sole engine, detached
#'   file-contract job via the pywork package).
#' 
#' @return A SingleCellExperiment object with the SCENIC AUC matrix stored in `altExp(sce, "SCENIC_AUC")`
#'   and the state registered in the analysis-state contract.
#' 
#' @importFrom S4Vectors metadata metadata<-
#' @importFrom SummarizedExperiment assay
#' @importFrom SingleCellExperiment altExp altExp<-
#' @export
#' @examples
#' sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
#' \dontrun{
#' # needs the reticulate package and the pySCENIC Python environment
#' sce <- RunSCENIC(sce, tfs_path = "tfs.txt",
#'                  motif_annotations_path = "motifs.tbl",
#'                  database_paths = "ctx.db.feather")
#' }
RunSCENIC <- function(sce, tfs_path, motif_annotations_path, database_paths, 
                      assay_use = "counts", num_workers = 1L, seed = 123L,
                      name = "scenic", output_dir = NULL,
                      save_intermediate = FALSE, resume = FALSE,
                      min_genes = 20L, engine = c("pywork")) {
    engine <- match.arg(engine)
    if (!requireNamespace("pywork", quietly = TRUE)) {
        cli::cli_abort("{.pkg pywork} is required to run pySCENIC.",
                       class = "sclet_package_missing")
    }
    
    if (!assay_use %in% SummarizedExperiment::assayNames(sce)) {
        cli::cli_abort(
            "Assay {.val {assay_use}} not found in the {.cls SingleCellExperiment} object.",
            class = "sclet_missing_assay"
        )
    }
    
    if (!file.exists(tfs_path)) {
        cli::cli_abort(
            "TFs file not found: {.val {tfs_path}}",
            class = "sclet_file_not_found"
        )
    }
    if (!file.exists(motif_annotations_path)) {
        cli::cli_abort(
            "Motif annotations file not found: {.val {motif_annotations_path}}",
            class = "sclet_file_not_found"
        )
    }
    for (db in database_paths) {
        if (!file.exists(db)) {
            cli::cli_abort(
                "Database file not found: {.val {db}}",
                class = "sclet_file_not_found"
            )
        }
    }

    if ((isTRUE(save_intermediate) || isTRUE(resume)) &&
        (is.null(output_dir) || !nzchar(output_dir))) {
        cli::cli_abort(
            c(
                "{.arg output_dir} must be supplied when {.arg save_intermediate} or {.arg resume} is {.val TRUE}.",
                i = "Set {.arg output_dir} to a writable directory for SCENIC checkpoints."
            ),
            class = "sclet_missing_output_dir"
        )
    }
    if (!is.null(output_dir) && nzchar(output_dir) && !dir.exists(output_dir)) {
        dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
    }
    
    message("Extracting expression matrix...")
    # pySCENIC supports sparse inputs, so keep the matrix sparse across the R/Python boundary.
    expr_mat <- sclet_extract_cell_feature_matrix(sce, assay_use)
    gene_names <- colnames(expr_mat)
    cell_names <- rownames(expr_mat)

    message("Running pySCENIC via pywork (detached job)...")
    auc_matrix <- sclet_pywork_run_scenic(
        expr_mat = expr_mat, gene_names = gene_names,
        cell_names = cell_names, tfs_path = tfs_path,
        motif_annotations_path = motif_annotations_path,
        database_paths = database_paths, num_workers = num_workers,
        seed = seed, output_dir = output_dir,
        save_intermediate = save_intermediate, resume = resume,
        min_genes = min_genes)
    engine_name <- "sclet_scenic_env"

    # auc_matrix is a pandas DataFrame returned as R data.frame (cells x regulons)
    # Convert to matrix (regulons x cells)
    auc_mat <- t(as.matrix(auc_matrix))
    
    # Store as altExp
    auc_sce <- SingleCellExperiment(assays = list(AUC = auc_mat))
    altExp(sce, "SCENIC_AUC") <- auc_sce

    scenic_analysis <- list(
        id = name,
        method = "pySCENIC",
        assay_use = assay_use,
        num_workers = num_workers,
        seed = seed,
        artifacts = list(
            altExp = "SCENIC_AUC",
            output_dir = if (is.null(output_dir)) NULL else output_dir
        ),
        regulon_names = rownames(auc_mat),
        timestamp = Sys.time()
    )
    # Which pySCENIC, in which environment: the record names the method, this
    # names the interpreter and its package versions.
    sce <- sclet_record_env_provenance(sce, engine_name)
    sce <- sclet_cache_put(sce, sclet_analysis_key("scenic", name), scenic_analysis)
    sce <- sclet_set_state_record(
        object = sce,
        type = "scenic",
        id = name,
        active = TRUE,
        value = list(
            method = "pySCENIC",
            inputs = list(
                assay = assay_use,
                tfs_path = tfs_path,
                motif_annotations_path = motif_annotations_path,
                database_paths = database_paths
            ),
            artifacts = list(
                analysis_key = name,
                altExp = "SCENIC_AUC",
                assay = "AUC",
                output_dir = if (is.null(output_dir)) NULL else output_dir
            ),
            params = list(
                num_workers = num_workers,
                seed = seed,
                save_intermediate = isTRUE(save_intermediate),
                resume = isTRUE(resume),
                engine = engine
            ),
            summary = list(
                n_regulons = nrow(auc_mat),
                n_cells = ncol(auc_mat)
            ),
            regulon_names = rownames(auc_mat),
            created_at = Sys.time()
        )
    )
    
    cli::cli_alert_success("pySCENIC completed. AUC matrix stored in altExp(sce, 'SCENIC_AUC').")
    return(sce)
}

#' Plot SCENIC regulon activity on an embedding
#'
#' @title plot_scenic_activity
#' @param object A SingleCellExperiment object.
#' @param regulon Character. Regulon name to display.
#' @param reduction Character. Dimensional reduction to use. If `NULL`, uses
#'   `DefaultReduction(object)`.
#' @param id Optional scenic record id.
#' @param assay Character. Assay name inside the SCENIC altExp. Defaults to "AUC".
#' @param point_size Numeric. Point size. Defaults to 0.6.
#' @param low,high Colors for the activity gradient.
#' @return A ggplot object.
#' @export
#' @examples
#' sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
#' auc <- SingleCellExperiment::SingleCellExperiment(
#'     assays = list(AUC = matrix(runif(2 * 20), nrow = 2,
#'                                 dimnames = list(c("reg1", "reg2"), colnames(sce)))))
#' SingleCellExperiment::altExp(sce, "SCENIC_AUC") <- auc
#' SingleCellExperiment::reducedDim(sce, "PCA") <- matrix(rnorm(40), ncol = 2,
#'     dimnames = list(colnames(sce), c("PC1", "PC2")))
#' # a SCENIC result, as RunSCENIC() would record it
#' record <- list(id = "scenic", type = "scenic", method = "pySCENIC",
#'                artifacts = list(altExp = "SCENIC_AUC"))
#' S4Vectors::metadata(sce)$sclet$states$records$scenic$scenic <- record
#' S4Vectors::metadata(sce)$sclet$states$active$scenic <- "scenic"
#' plot_scenic_activity(sce, regulon = "reg1")
plot_scenic_activity <- function(object, regulon, reduction = NULL, id = NULL,
                                 assay = "AUC", point_size = 0.6,
                                 low = "grey90", high = "firebrick") {
    if (!requireNamespace("ggplot2", quietly = TRUE)) {
        stop("Package 'ggplot2' is needed for this function to work. Please install it.")
    }

    scenic_record <- get_scenic(object, id = id)
    if (is.null(scenic_record)) {
        stop("No SCENIC results found. Please run RunSCENIC() first.")
    }

    alt_exp_name <- scenic_record$artifacts$altExp
    if (is.null(alt_exp_name)) {
        alt_exp_name <- "SCENIC_AUC"
    }
    if (!alt_exp_name %in% SingleCellExperiment::altExpNames(object)) {
        stop(sprintf("SCENIC altExp '%s' not found in object.", alt_exp_name))
    }

    if (is.null(reduction)) {
        reduction <- DefaultReduction(object)
    }
    if (is.null(reduction) || !reduction %in% SingleCellExperiment::reducedDimNames(object)) {
        stop("A valid dimensional reduction is required to plot SCENIC activity.")
    }

    auc_sce <- SingleCellExperiment::altExp(object, alt_exp_name)
    auc_mat <- SummarizedExperiment::assay(auc_sce, assay)
    if (!regulon %in% rownames(auc_mat)) {
        stop(sprintf("Regulon '%s' not found in altExp '%s' assay '%s'.", regulon, alt_exp_name, assay))
    }

    emb <- SingleCellExperiment::reducedDim(object, reduction)
    df <- data.frame(
        dim1 = emb[, 1],
        dim2 = emb[, 2],
        activity = as.numeric(auc_mat[regulon, ]),
        stringsAsFactors = FALSE
    )
    df <- df[order(df$activity), , drop = FALSE]

    ggplot2::ggplot(df, ggplot2::aes(x = .data$dim1, y = .data$dim2, color = .data$activity)) +
        ggplot2::geom_point(size = point_size) +
        ggplot2::scale_color_gradient(low = low, high = high) +
        ggplot2::labs(
            x = paste0(reduction, "_1"),
            y = paste0(reduction, "_2"),
            color = "AUC",
            title = regulon
        ) +
        ggplot2::theme_classic()
}

#' Run Gene Regulatory Network analysis
#'
#' Unified semantic entry point for gene regulatory network inference. Currently
#' delegates to `RunSCENIC()` as the primary backend, keeping "GRN analysis" as
#' the user-facing concept rather than "pySCENIC" as the implementation detail.
#' Future backends (e.g. SCENIC+, decoupleR, FigR) can be routed through the
#' same interface.
#'
#' @param sce A SingleCellExperiment object.
#' @param tfs_path Character. Path to the transcription factors list file.
#' @param motif_annotations_path Character. Path to the motif annotations file.
#' @param database_paths Character vector. Paths to cisTarget ranking databases.
#' @param assay_use Character. Assay for inference. Defaults to "counts".
#' @param method Character. GRN backend. Currently only `"SCENIC"` is supported.
#' @param name Character. Record id. Defaults to `"grn"`.
#' @param ... Additional arguments passed to the backend.
#'
#' @return Updated SingleCellExperiment with GRN results.
#' @export
#' @examples
#' sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
#' \dontrun{
#' # needs the reticulate package and the pySCENIC Python environment
#' sce <- RunGRN(sce, tfs_path = "tfs.txt",
#'               motif_annotations_path = "motifs.tbl",
#'               database_paths = "ctx.db.feather")
#' }
RunGRN <- function(sce, tfs_path, motif_annotations_path, database_paths,
                   assay_use = "counts", method = c("SCENIC"), name = "grn", ...) {
    method <- match.arg(method)
    if (identical(method, "SCENIC")) {
        sce <- RunSCENIC(
            sce,
            tfs_path = tfs_path,
            motif_annotations_path = motif_annotations_path,
            database_paths = database_paths,
            assay_use = assay_use,
            name = name,
            ...
        )
    }
    sce
}
