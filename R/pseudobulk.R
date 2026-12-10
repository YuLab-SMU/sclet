#' Aggregate expression for pseudobulk analysis
#' 
#' Aggregates expression values by groups (e.g. cluster and sample) to create a pseudobulk object.
#' 
#' @title AggregateExpression
#' @param object A SingleCellExperiment object
#' @param group_by A character vector of column names in colData(object) to group by. 
#'        Typically c("cluster", "sample").
#' @param assay Assay to aggregate. Default is "counts".
#' @param assay.type Deprecated alias of `assay`.
#' @param fun Aggregation function. Default is "sum".
#' @return A SummarizedExperiment (or SingleCellExperiment) with one column per
#'   observed combination of the grouping variables. The summed assay comes
#'   first and is named after `assay` (`counts` by default); `colData` holds
#'   the grouping variables, `ncells` (cells per group) and any per-cell column
#'   that is constant within a group (`NA` otherwise). Per-cell size factors are
#'   not carried over: a pseudobulk sample has no per-cell `sizeFactor`, and an
#'   all-`NA` column made DESeq2 stop in [FindMarkers_pseudobulk()].
#' @importFrom SummarizedExperiment SummarizedExperiment assay
#' @importFrom Matrix rowSums
#' @importFrom methods as
#' @importFrom scuttle aggregateAcrossCells
#' @export
#' @examples
#' sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
#' colData(sce)$sample <- rep(c("s1", "s2"), length.out = ncol(sce))
#' \dontrun{
#' # needs the 'scrapper' Suggests package
#' agg <- AggregateExpression(sce, group_by = "sample")
#' dim(agg)
#' }
AggregateExpression <- function(object, group_by, assay = "counts", fun = "sum",
                                assay.type = NULL) {
    assay <- sclet_resolve_arg_alias(assay, assay.type,
        "assay.type", "assay", "AggregateExpression",
        missing(assay), !missing(assay.type))

    if (!all(group_by %in% colnames(colData(object)))) {
        stop("Not all grouping variables are present in colData.")
    }
    
    # Use scrapper::aggregateAcrossCells.se if available, otherwise fallback to scuttle
    # It returns a SummarizedExperiment
    ids <- colData(object)[, group_by, drop=FALSE]
    
    # aggregateAcrossCells handles "sum" (counts) naturally
    # If other stats needed, we might need other approach, but for pseudobulk DE, sum is standard.
    if (fun != "sum") {
        warning("Currently only 'sum' is supported optimally. Using 'sum'.")
    }
    
    if (requireNamespace("scrapper", quietly = TRUE) && identical(assay, "counts") && identical(fun, "sum")) {
        ids_list <- stats::setNames(lapply(group_by, function(x) colData(object)[[x]]), group_by)
        agg_sce <- tryCatch(
            scrapper::aggregateAcrossCells.se(object, ids_list),
            error = function(e) NULL
        )
    } else {
        agg_sce <- NULL
    }

    if (is.null(agg_sce)) {
        agg_sce <- sclet_muffle_known_warnings(
            scuttle::aggregateAcrossCells(object, ids = ids, use.assay.type = assay, statistics = "sum"),
            patterns = c("'aggregateAcrossCells' is deprecated")
        )
    }

    sclet_tidy_pseudobulk(agg_sce, group_by = group_by, assay.type = assay)
}

# Bring the scrapper and scuttle aggregation outputs to one shape that a
# count-based DE backend can consume directly:
# - the summed assay is named after its source (`counts`), first in the list;
#   scrapper calls it `sums`;
# - one column per grouping variable plus `ncells`; scrapper adds `factor.<g>`
#   duplicates and calls the cell count `counts`, scuttle repeats a grouping
#   column that already existed in colData;
# - per-cell size factors are dropped. Summing cells has no per-sample size
#   factor to carry, and both aggregators fill the column with NA, which
#   DESeq2 refuses ("the sizeFactor column in colData contains NA") on every
#   logNormCounts()-ed input. The DE backend re-estimates library sizes.
sclet_tidy_pseudobulk <- function(agg, group_by, assay.type = "counts") {
    an <- SummarizedExperiment::assayNames(agg)
    if ("sums" %in% an && !assay.type %in% an) {
        an[an == "sums"] <- assay.type
        SummarizedExperiment::assayNames(agg) <- an
    }
    if (assay.type %in% an && !identical(an[[1]], assay.type)) {
        SummarizedExperiment::assays(agg) <- SummarizedExperiment::assays(agg)[c(assay.type, setdiff(an, assay.type))]
    }

    cd <- SummarizedExperiment::colData(agg)
    cn <- colnames(cd)
    drop <- cn %in% c(paste0("factor.", group_by), "sizeFactor") | duplicated(cn)
    if ("counts" %in% cn && !"ncells" %in% cn && !"counts" %in% group_by) {
        cn[cn == "counts"] <- "ncells"
        colnames(cd) <- cn
    }
    cd <- cd[, !drop, drop = FALSE]
    if (inherits(agg, "SingleCellExperiment")) {
        # SingleCellExperiment keeps sizeFactors in colData$sizeFactor; resetting
        # through the accessor also clears it there.
        SingleCellExperiment::sizeFactors(agg) <- NULL
    }
    SummarizedExperiment::colData(agg) <- cd
    agg
}


#' Find markers using pseudobulk DE (DESeq2)
#' 
#' Performs differential expression analysis on pseudobulk data using DESeq2.
#' 
#' @title FindMarkers_pseudobulk
#' @param object A SingleCellExperiment or SummarizedExperiment object (output of AggregateExpression)
#' @param design A formula for the design matrix (e.g. ~ condition).
#' @param contrast A character vector specifying the contrast (e.g. c("condition", "treated", "control")).
#' @param ... Additional arguments passed to DESeq2::DESeq
#' @return A data.frame with DE results
#' @export
#' @examples
#' sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
#' colData(sce)$sample <- rep(paste0("s", 1:4), each = 5)
#' colData(sce)$condition <- rep(c("ctrl", "treat"), each = 10)
#' \dontrun{
#' # needs the 'DESeq2' Suggests package
#' agg <- AggregateExpression(sce, group_by = c("sample", "condition"))
#' res <- FindMarkers_pseudobulk(agg, design = ~ condition,
#'     contrast = c("condition", "treat", "ctrl"))
#' head(res)
#' }
FindMarkers_pseudobulk <- function(object, design, contrast, ...) {
    if (!requireNamespace("DESeq2", quietly = TRUE)) {
        stop("Package 'DESeq2' is needed for pseudobulk DE. Please install it.")
    }

    # A per-cell `sizeFactor` column means pseudobulk samples were built by an
    # aggregator that copied it through (as NA); DESeq2 would take it as
    # pre-computed size factors and stop. AggregateExpression() no longer
    # carries it; this guards objects aggregated elsewhere.
    sf <- SummarizedExperiment::colData(object)$sizeFactor
    if (!is.null(sf) && anyNA(sf)) {
        SummarizedExperiment::colData(object)$sizeFactor <- NULL
    }
    
    dds <- tryCatch(
        DESeq2::DESeqDataSet(object, design = design),
        error = function(e) NULL
    )
    if (is.null(dds)) {
        counts_mat <- assay(object, "counts")
        if (!is.matrix(counts_mat)) counts_mat <- as.matrix(counts_mat)
        mode(counts_mat) <- "integer"
        dds <- DESeq2::DESeqDataSetFromMatrix(
            countData = counts_mat,
            colData = colData(object),
            design = design
        )
    }
    
    # Run DESeq
    dds <- DESeq2::DESeq(dds, ...)
    
    # Get results
    res <- DESeq2::results(dds, contrast = contrast)
    
    return(as.data.frame(res))
}
