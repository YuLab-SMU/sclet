#' @include state.R
NULL

#' Run DoubletFinder to identify and filter doublets
#'
#' @title RunDoubletFinder
#' @param sce a SingleCellExperiment object
#' @param seed integer seed for the scDblFinder run, or `NULL` to leave it
#' unseeded. scDblFinder simulates artificial doublets and trains a classifier
#' with R's random numbers, so without a seed the same object gets different
#' scores on each call (scores differed by up to 0.32 between seeds); the seed
#' is recorded in the `doublet_finder` record's `params`, and the caller's RNG
#' stream is restored afterwards.
#' @param ... additional parameters passed to `scDblFinder::scDblFinder()`
#' @return an updated SingleCellExperiment object with doublet scores and classes
#' @export
#' @importFrom SummarizedExperiment colData colData<- assayNames
#' @examples
#' sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
#' \dontrun{
#' # needs the 'scDblFinder' Suggests package
#' sce <- RunDoubletFinder(sce)
#' head(colData(sce)$scDblFinder.class)
#' }
RunDoubletFinder <- function(sce, seed = 1L, ...) {
    if (!requireNamespace("scDblFinder", quietly = TRUE)) {
        stop("Please install the 'scDblFinder' package to use RunDoubletFinder.")
    }
    
    # Check if 'counts' assay exists
    if (!"counts" %in% SummarizedExperiment::assayNames(sce)) {
        stop("The 'counts' assay is required for scDblFinder.")
    }
    
    prev_state <- sclet_get_state(sce)
    
    # Run scDblFinder
    # scDblFinder::scDblFinder returns a SCE with several colData columns:
    # scDblFinder.class, scDblFinder.score, scDblFinder.weighted, etc.
    res <- sclet_with_seed(seed, scDblFinder::scDblFinder(sce, ...))
    
    # Transfer the required columns to the original sce object
    cd <- SummarizedExperiment::colData(res)
    SummarizedExperiment::colData(sce)$scDblFinder.score <- cd$scDblFinder.score
    SummarizedExperiment::colData(sce)$scDblFinder.class <- cd$scDblFinder.class
    
    sce <- sclet_restore_state(sce, prev_state)
    
    # Log the command and update analysis state
    sce <- sclet_log_command(
        sce,
        "RunDoubletFinder",
        params = c(list(seed = seed), list(...))
    )
    
    doublet_count <- sum(cd$scDblFinder.class == "doublet", na.rm = TRUE)
    singlet_count <- sum(cd$scDblFinder.class == "singlet", na.rm = TRUE)
    
    sce <- sclet_set_analysis_state(
        object = sce,
        type = "preprocess",
        id = "doublet_finder",
        method = "scDblFinder",
        inputs = list(assay = "counts"),
        artifacts = list(
            colData = c("scDblFinder.score", "scDblFinder.class")
        ),
        params = c(list(seed = seed), list(...)),
        summary = list(
            doublet_count = doublet_count,
            singlet_count = singlet_count
        )
    )
    
    return(sce)
}

# Can `celda::decontX()` actually run here?
#
# celda 1.30 (Bioconductor 3.23) moved the algorithm into the separate
# `decontX` package: `celda::decontX()` became a stub that calls
# `decontX::decontX()` and stops when that package is absent. Checking only
# `requireNamespace("celda")` therefore reported "ready" and then failed at run
# time (2026-11-26: celda was upgraded to 1.30.0 on the dev machine, and six
# tests plus the `run_decontx` action began failing). Older celda still carries
# the implementation itself. The call site stays `celda::decontX()`, which is
# correct for both; only the availability question changed.
sclet_decontx_available <- function() {
    if (!requireNamespace("celda", quietly = TRUE)) {
        return(FALSE)
    }
    if (requireNamespace("decontX", quietly = TRUE)) {
        return(TRUE)
    }
    utils::packageVersion("celda") < "1.30.0"
}

#' Run decontX to remove ambient RNA contamination
#'
#' @title RunDecontX
#' @param sce a SingleCellExperiment object
#' @param assay the name of the assay to use as input. Defaults to "counts".
#' @param ... additional parameters passed to \code{celda::decontX}
#' @return an updated SingleCellExperiment object with 'decontXcounts' assay
#' @export
#' @importFrom SummarizedExperiment assay assay<- colData colData<- assayNames
#' @examples
#' sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
#' \dontrun{
#' # needs the 'celda' and 'decontX' Suggests packages
#' sce <- RunDecontX(sce)
#' SummarizedExperiment::assayNames(sce)
#' }
RunDecontX <- function(sce, assay = "counts", ...) {
    if (!sclet_decontx_available()) {
        stop(
            "RunDecontX needs a working decontX backend. ",
            "Install it with BiocManager::install('decontX'); celda >= 1.30 ",
            "only forwards to that package.",
            call. = FALSE
        )
    }
    
    if (!assay %in% SummarizedExperiment::assayNames(sce)) {
        stop("Assay '", assay, "' not found in assays(sce).")
    }
    
    prev_state <- sclet_get_state(sce)
    
    counts_mat <- SummarizedExperiment::assay(sce, assay)
    
    # Run decontX
    # celda::decontX returns a list containing 'decontXcounts', 'contamination', etc.
    res <- celda::decontX(counts_mat, ...)
    
    # Store the decontaminated matrix into a new assay
    SummarizedExperiment::assay(sce, "decontXcounts") <- res$decontXcounts
    
    # Optional: store contamination scores in colData
    SummarizedExperiment::colData(sce)$decontX_contamination <- res$contamination
    
    sce <- sclet_restore_state(sce, prev_state)
    
    # Update layers
    sce <- sclet_set_layer(
        sce,
        name = "decontXcounts",
        assay = "decontXcounts",
        role = "cleaned",
        params = list(source = assay, ...)
    )
    
    # Log the command and update analysis state
    sce <- sclet_log_command(
        sce,
        "RunDecontX",
        params = list(assay = assay, ...)
    )
    
    sce <- sclet_set_analysis_state(
        object = sce,
        type = "preprocess",
        id = "decontX",
        method = "celda::decontX",
        inputs = list(assay = assay),
        artifacts = list(
            assay = "decontXcounts",
            colData = "decontX_contamination"
        ),
        params = list(assay = assay, ...),
        summary = list(
            mean_contamination = mean(res$contamination, na.rm = TRUE)
        )
    )
    
    return(sce)
}
