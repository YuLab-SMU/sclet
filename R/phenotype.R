# Translate the failure modes of the scPAS backend into a message a user can act on.
#
# scPAS 0.2.0 (aiminXie/scPAS, last commit 2026-11-09) branches on
# `substr(packageVersion("Seurat"), 1, 1) == "5"` and otherwise calls
# `GetAssayData(slot = "data")`, which SeuratObject >= 5 made defunct; with Seurat 6
# installed its KNN imputation then fails building the data layer. The package
# cannot run under Seurat 6 at all (found 2026-11-28, the first real execution of
# run_phenotype_association). sclet cannot fix a dependency's internals, so it
# names the problem instead of surfacing `lifecycle_error_deprecated` from three
# call levels down.
sclet_phenotype_backend_problem <- function(msg) {
    if (grepl("GetAssayData|slot.*deprecat|is now defunct", msg, ignore.case = TRUE)) {
        return(paste0(
            "scPAS 0.2.0 is not compatible with SeuratObject >= 5: it calls ",
            "GetAssayData(slot = ), defunct since SeuratObject 5.0.0. Nothing in ",
            "sclet can fix that. Use an environment with Seurat 5, or a scPAS ",
            "build whose GetAssayData calls use `layer =`. Original error: ", msg))
    }
    if (grepl("'data' must be of a vector type", msg, ignore.case = TRUE)) {
        return(paste0(
            "scPAS built a Seurat object with no 'data' layer for the assay it ",
            "was given (a known failure of scPAS 0.2.0 with Seurat 6). Use Seurat ",
            "5, or a patched scPAS. Original error: ", msg))
    }
    NULL
}

#' Run phenotype association analysis using scPAS
#'
#' @title RunPhenotypeAssociation
#' @param sce a SingleCellExperiment object
#' @param bulk_matrix Bulk expression matrix of related disease. Each row represents a gene and each column represents a sample.
#' @param phenotype_data Phenotype annotation of each bulk sample. It can be a continuous variable, a binary group vector, or clinical survival data (two-column matrix with 'time' and 'status').
#' @param family Response type for the regression model. Can be 'gaussian', 'binomial', or 'cox'.
#' @param ... Additional arguments passed to \code{scPAS::scPAS}
#' @return an updated SingleCellExperiment object with phenotype association scores added to colData
#' @export
#' @importFrom SummarizedExperiment colData colData<-
#' @importFrom S4Vectors metadata metadata<-
#' @examples
#' sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
#' \dontrun{
#' # needs the scPAS package
#' bulk_matrix <- matrix(rnorm(50 * 6), nrow = 50,
#'                       dimnames = list(rownames(sce), paste0("B", 1:6)))
#' phenotype_data <- data.frame(time = 1:6, status = c(0, 1, 0, 1, 0, 1))
#' sce <- RunPhenotypeAssociation(sce, bulk_matrix = bulk_matrix,
#'                                phenotype_data = phenotype_data, family = "cox")
#' }
RunPhenotypeAssociation <- function(sce, bulk_matrix, phenotype_data, family = "cox", ...) {
    if (!requireNamespace("scPAS", quietly = TRUE)) {
        stop("Please install 'scPAS' via remotes::install_github('aiminXie/scPAS')")
    }
    
    # Check inputs
    if (is.null(bulk_matrix) || is.null(phenotype_data)) {
        stop("Both 'bulk_matrix' and 'phenotype_data' must be provided.")
    }
    
    # scPAS typically prefers a Seurat object to utilize pre-constructed networks
    # Convert SCE to Seurat
    seurat_obj <- as.Seurat(sce)
    # scPAS defaults to `assay = "RNA"`, and does `DefaultAssay(sc_dataset) <- assay`
    # before anything else -- but as.Seurat() names the converted assay after the
    # SCE's, typically "originalexp". Every call therefore stopped with "Cannot
    # find 'RNA' assay" (found 2026-11-28, first real execution of
    # run_phenotype_association). Point scPAS at the assay that actually exists,
    # unless the caller chose one.
    dots <- list(...)
    if (is.null(dots$assay)) {
        dots$assay <- SeuratObject::DefaultAssay(seurat_obj)
    }
    
    message("Running scPAS for phenotype association...")
    # scPAS modifies the seurat object and returns it
    # We use capture.output or just let it print
    res_seurat <- tryCatch(
        do.call(scPAS::scPAS, c(list(
            bulk_dataset = bulk_matrix,
            sc_dataset = seurat_obj,
            phenotype = phenotype_data,
            family = family), dots)),
        error = function(e) {
            problem <- sclet_phenotype_backend_problem(conditionMessage(e))
            if (is.null(problem)) stop(e)
            stop(structure(
                class = c("sclet_scpas_incompatible", "error", "condition"),
                list(message = problem, call = NULL)
            ))
        }
    )
    
    # Extract results back to SCE
    # scPAS adds columns to meta.data, such as scPAS_score, scPAS_class, etc.
    # We'll identify new columns and add them to colData(sce)
    old_cols <- colnames(seurat_obj@meta.data)
    new_cols <- colnames(res_seurat@meta.data)
    added_cols <- setdiff(new_cols, old_cols)
    
    if (length(added_cols) > 0) {
        for (col in added_cols) {
            SummarizedExperiment::colData(sce)[[col]] <- res_seurat@meta.data[[col]]
        }
    }
    
    # Extract model parameters from misc
    if (!is.null(res_seurat@misc$scPAS_para)) {
        md <- S4Vectors::metadata(sce)
        md$phenotype_assoc <- res_seurat@misc$scPAS_para
        S4Vectors::metadata(sce) <- md
    }
    
    # Log and update analysis state
    sce <- sclet_log_command(
        sce,
        "RunPhenotypeAssociation",
        params = list(family = family, ...)
    )
    
    sce <- sclet_set_analysis_state(
        object = sce,
        type = "phenotype",
        id = "scPAS",
        method = "scPAS::scPAS",
        inputs = list(
            bulk_matrix = "external",
            phenotype_data = "external"
        ),
        artifacts = list(
            colData = added_cols
        ),
        params = list(
            family = family,
            ...
        ),
        summary = list(
            added_columns = added_cols
        )
    )
    
    return(sce)
}
