#' One entry point for the common plots
#'
#' `Plot(sce)` picks the most useful plot from the object's current state;
#' `Plot(sce, what = "feature", features = ...)` routes to the corresponding
#' specialized plot function. It is a dispatcher only — all plotting remains
#' in the existing functions. For `what = "marker"`, gene names are read from
#' the marker table's row names (as written by `FindMarkers()`), with an
#' explicit `gene` column accepted for older records.
#'
#' @param object A `SingleCellExperiment`.
#' @param what Plot type. `NULL`/`"auto"` uses the active reduction.
#'   One of `"auto"`, `"reduction"`, `"umap"`, `"group"`, `"identity"`,
#'   `"feature"`, `"gene"`, `"marker"`.
#' @param features Features to plot for `what = "feature"`/`"gene"`.
#' @param group_by Grouping column for `what = "group"`/`"identity"`. Defaults
#'   to the active identity.
#' @param reduction Reduction name; defaults to the active reduction.
#' @param ... Passed to the underlying plot function.
#' @return The plot object from the underlying function.
#' @export
#' @examples
#' sce <- scuttle::mockSCE(ncells = 20, ngenes = 30)
#' sce <- RunBasicWorkflow(sce, n_features = 20L, n_pcs = 3L, verbose = FALSE)
#' Plot(sce)
Plot <- function(object, what = NULL, features = NULL, group_by = NULL,
                 reduction = NULL, ...) {
    available <- c("auto", "reduction", "umap", "group", "identity",
        "feature", "gene", "marker")
    if (is.null(what)) what <- "auto"
    what <- match.arg(as.character(what)[[1L]], available)
    active_reduction <- if (is.null(reduction)) {
        tryCatch(DefaultReduction(object), error = function(e) NULL)
    } else reduction
    if (is.null(active_reduction)) {
        stop("No reduction is active. Run RunBasicWorkflow(sce) or RunPCA(sce) first.",
            call. = FALSE)
    }
    switch(what,
        auto = DimPlot(object, reduction = active_reduction, ...),
        reduction = DimPlot(object, reduction = active_reduction, ...),
        umap = DimPlot(object, reduction = active_reduction, ...),
        group = CellDimPlot(object, group.by = group_by %||% ActiveIdent(object),
            reduction = active_reduction, ...),
        identity = CellDimPlot(object, group.by = group_by %||% ActiveIdent(object),
            reduction = active_reduction, ...),
        feature = {
            if (is.null(features)) {
                stop("`features` is required for what = 'feature'.", call. = FALSE)
            }
            FeatureDimPlot(object, features = features,
                reduction = active_reduction, ...)
        },
        gene = {
            if (is.null(features)) {
                stop("`features` is required for what = 'gene'.", call. = FALSE)
            }
            FeatureDimPlot(object, features = features,
                reduction = active_reduction, ...)
        },
        marker = {
            detest <- get_detest(object)
            table <- if (!is.null(detest)) detest$artifacts$result else NULL
            if (is.null(table) || !nrow(table)) {
                stop("No marker table is recorded. Run RunDEtest(sce) first, or pass features.",
                    call. = FALSE)
            }
            # FindMarkers() keeps gene names in row names, not in a `gene`
            # column. Older records may carry an explicit column; accept both.
            genes <- if ("gene" %in% colnames(table)) {
                as.character(table$gene)
            } else rownames(table)
            genes <- genes[!is.na(genes) & nzchar(genes)]
            if (!length(genes)) {
                stop("The marker table has no gene names. Pass features explicitly.",
                    call. = FALSE)
            }
            feats <- utils::head(genes, 5L)
            FeatureDimPlot(object, features = feats,
                reduction = active_reduction, ...)
        }
    )
}
