#' Run standard single-cell analysis workflow
#' 
#' @description **Deprecated.** Use [RunBasicWorkflow()] instead. A call prints
#' a one-time-per-session message saying so (a message, not a warning, so
#' existing scripts, vignettes and examples keep running clean).
#'
#' This is the same seven-step sequence -- NormalizeData, FindVariableFeatures,
#' ScaleData, RunPCA, FindNeighbors, FindClusters, RunUMAP -- that
#' `RunBasicWorkflow()` runs, written before that function existed. Two default
#' pipelines in one package leave a new user choosing between them, so this one
#' carries the deprecation notice rather than a second set of defaults. It
#' keeps working and is not going away; existing scripts and the book continue
#' to call it.
#'
#' @section What changes when you switch:
#' `RunBasicWorkflow()` derives the dimensions used by `FindNeighbors()` and
#' `RunUMAP()` from `n_pcs`, so the `npcs`/`dims` split here has no equivalent.
#' `RunStandardPipeline(nfeatures = 2000, npcs = 50, dims = 1:30)` behaves like
#' `RunBasicWorkflow(n_features = 2000, n_pcs = 50)` with the first 50
#' components consumed; if you relied on `npcs = 50, dims = 1:30` (compute 50,
#' consume 30), set `n_pcs = 30` and accept 30 components, or call `RunPCA()`
#' and the downstream steps directly.
#'
#' @title RunStandardPipeline
#' @param object a SingleCellExperiment object
#' @param nfeatures number of highly variable features to select, default is 2000
#' @param npcs number of principal components to compute, default is 50
#' @param dims dimensions of PCA to use for neighbor finding and UMAP, default is 1:30
#' @param resolution clustering resolution, default is 0.8
#' @param ... additional parameters passed to individual steps (currently not fully forwarded)
#' @return an updated SingleCellExperiment object
#' @seealso [RunBasicWorkflow()]
#' @export
#' @examples
#' sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
#' sce <- RunStandardPipeline(sce, nfeatures = 20, npcs = 5, dims = 1:5)
#' SingleCellExperiment::reducedDimNames(sce)
#'
#' # The supported spelling of the same pipeline:
#' sce <- RunBasicWorkflow(sce, n_features = 20, n_pcs = 5, verbose = FALSE)
RunStandardPipeline <- function(object, nfeatures = 2000, npcs = 50, dims = 1:30, resolution = 0.8, ...) {
    cli::cli_inform(
        c(
            "{.fn RunStandardPipeline} is deprecated; use {.fn RunBasicWorkflow} instead.",
            "i" = "{.code RunBasicWorkflow(n_features =, n_pcs =)} derives the dimensions from {.arg n_pcs}; there is no separate {.arg dims}."
        ),
        .frequency = "once",
        .frequency_id = "sclet_RunStandardPipeline_deprecated"
    )
    object <- NormalizeData(object)
    object <- FindVariableFeatures(object, nfeatures = nfeatures)
    object <- ScaleData(object)
    object <- RunPCA(object, ncomponents = npcs)
    object <- FindNeighbors(object, dims = dims)
    object <- FindClusters(object, resolution = resolution)
    object <- RunUMAP(object, dims = dims)
    return(object)
}
