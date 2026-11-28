#' build KNN graph
#' 
#' @title FindNeighbors
#' @param object a SingleCellExperiment object
#' @param dims integer vector of dimensions (columns) of the reduction used to
#' build the KNN graph.
#' @param reduction reduction to use. If NULL, the computation space is used:
#' the active reduction when it is PCA or an integrated embedding (e.g.
#' `HARMONY`), the space the active display embedding was computed from, else
#' `"PCA"`. A display embedding (UMAP, tSNE, ...) is never the default; pass
#' `reduction =` explicitly to build the graph on one. The reduction used is
#' recorded in the graph record.
#' @param k number of neighbors
#' @param snn_type how shared nearest neighbours are weighted:
#'   `"jaccard"` (default) gives weights in `[0, 1]`, `"rank"` gives weights
#'   that run from 0 to `k - 0.5`. Jaccard is the default because rank weights
#'   make `resolution` depend on `k`: on pbmc3k, `resolution = 0.8` returned 9
#'   clusters at `k = 5`, 9 at `k = 10` and 5 at `k = 20`, while Jaccard returned
#'   11, 9 and 9 (measured 2026-11-28). Jaccard is also on Seurat's scale, so
#'   `resolution` means roughly what a Seurat user expects. `"rank"` is kept for
#'   reproducing a graph built before this default changed; the type used is
#'   recorded in the graph record either way.
#' @return updated SingleCellExperiment object with KNN graph
#' @importFrom bluster makeSNNGraph
#' @export
#' @examples
#' sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
#' sce <- RunPCA(sce, ncomponents = 5)
#' sce <- FindNeighbors(sce, dims = 1:5)
#' DefaultGraph(sce)
FindNeighbors <- function(object, dims, reduction = NULL, k = 10,
    snn_type = c("jaccard", "rank")) {
    snn_type <- match.arg(snn_type)
    if (is.null(reduction)) {
        reduction <- sclet_default_compute_reduction(object, context = "FindNeighbors")
    }
    if (!reduction %in% SingleCellExperiment::reducedDimNames(object)) {
        stop("FindNeighbors: reduction '", reduction, "' not found in reducedDims(object).", call. = FALSE)
    }
    n_dims <- ncol(SingleCellExperiment::reducedDim(object, reduction))
    if (is.numeric(dims) && length(dims) > 0 && max(dims) > n_dims) {
        stop(
            "FindNeighbors: `dims` asks for dimension ", max(dims), " but reduction '",
            reduction, "' has only ", n_dims, " dimension(s). Pass `reduction =` ",
            "explicitly or lower `dims`.", call. = FALSE
        )
    }
    source_reduction <- reduction
    reduction_id <- tolower(reduction)
    reduction_state <- sclet_get_state_record(object, "reduction", reduction_id)
    integration <- NULL
    layer <- NULL
    if (!is.null(reduction_state)) {
        layer <- reduction_state$inputs$layer
        integration <- reduction_state$inputs$integration
    }
    # Hand the dimension subset straight to makeSNNGraph. Writing it into a
    # scratch reduction first (`set_dimred()` did: reducedDim(object, ".dimred"))
    # left that scratch on the object permanently -- after a plain PBMC 10k
    # pipeline on 2026-10-19, reducedDimNames() was c("PCA", ".dimred") and the
    # stray entry was an 11,769 x 30 duplicate of PCA[, 1:30], visible to every
    # later step that enumerates reductions. The subset is a local matrix.
    dimred <- SingleCellExperiment::reducedDim(object, source_reduction)[, dims, drop = FALSE]
    # Jaccard weights, not rank weights. Rank weights run from 0 to k - 0.5, so
    # `resolution` silently depends on `k`: on pbmc3k the same resolution 0.8
    # returned 9 clusters at k = 5, 9 at k = 10 and 5 at k = 20 (measured
    # 2026-11-28). Jaccard weights are bounded in [0, 1], which makes the
    # resolution mean the same thing at any k and puts it on Seurat's scale --
    # jaccard + igraph Louvain at 0.8 returns 9 clusters on pbmc3k, the same as
    # Seurat's own FindClusters() at 0.5-0.8, where the rank graph returned 5.
    # `rank` stays available for a graph that matches an older analysis.
    graph <- bluster::makeSNNGraph(
        dimred,
        k = k,
        type = snn_type
    )
    object <- sclet_set_graph(
        object,
        graph = graph,
        name = "knn_graph",
        params = list(dims = dims, reduction = source_reduction, k = k, type = snn_type)
    )
    object <- sclet_set_analysis_state(
        object = object,
        type = "graph",
        id = "knn_graph",
        method = "bluster::makeSNNGraph",
        inputs = list(
            dims = dims,
            reduction = source_reduction,
            layer = layer,
            integration = integration
        ),
        artifacts = list(
            graph = "knn_graph"
        ),
        params = list(
            k = k,
            type = snn_type
        ),
        summary = list(
            n_vertices = igraph::vcount(graph),
            n_edges = igraph::ecount(graph)
        )
    )
    object <- sclet_log_command(
        object,
        "FindNeighbors",
        params = list(dims = dims, reduction = source_reduction, k = k)
    )
    return(object)
}

#' identify clusters
#' 
#' @title FindClusters
#' @param object a SingleCellExperiment object
#' @param resolution resolution for the Louvain modularity optimisation, passed
#'   to `igraph::cluster_louvain()`. **This number is not Seurat's `resolution`
#'   and does not transfer.** Measured on pbmc3k (2,700 cells, 2,000 scran HVGs,
#'   SNN graph k = 20): at 10 PCs this returns 6 / 7 / 9 clusters at resolution
#'   0.5 / 0.88 / 1.6, where Seurat's own `FindClusters()` returns 9-10 at 0.5-0.8
#'   on the same cells; at 30 PCs it is 4 / 6 / 8. The scale is roughly three
#'   times coarser. A cluster count is a property of the graph, the number of PCs
#'   and this number together -- never of the dataset alone. Sweep a few values if
#'   the user has a granularity in mind, and report the count with the parameters
#'   that produced it.
#' @param seed integer seed for the Louvain clustering. `igraph::cluster_louvain()`
#'   consumes random numbers, so the same graph and resolution otherwise return
#'   different labels on each call; the seed is recorded with the clustering
#'   state so a plan's clusters can actually be reproduced.
#' @return updated SingleCellExperiment object with clustering memberships
#' @importFrom igraph cluster_louvain
# @importFrom SingleCellExperiment 'colLabels<-'
#' @export
#' @examples
#' sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
#' sce <- RunPCA(sce, ncomponents = 5)
#' sce <- FindNeighbors(sce, dims = 1:5)
#' sce <- FindClusters(sce, resolution = 1)
#' table(Idents(sce))
FindClusters <- function(object, resolution = 0.5, seed = 1L) {
    graph_name <- DefaultGraph(object)
    if (is.null(graph_name)) {
        graph_name <- "knn_graph"
    }
    g <- get_graph(object, graph_name, "object")
    if (is.null(g)) {
        stop("No KNN graph found. Please run FindNeighbors() first.")
    }
    graph_state <- sclet_get_state_record(object, "graph", graph_name)
    if (is.null(seed) || !length(seed) || is.na(seed[[1L]])) {
        seed <- 1L
    }
    seed <- as.integer(seed[[1L]])
    # Seed locally and restore afterwards: a clustering call must not move the
    # caller's random stream. Without any seed (the behaviour until
    # 2026-10-19) two runs of the same plan returned 13 and 12 clusters on
    # PBMC 10k, so "re-run the plan and get the same clusters" was not true.
    had_seed <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
    previous_seed <- if (had_seed) get(".Random.seed", envir = globalenv(), inherits = FALSE) else NULL
    on.exit({
        if (had_seed) {
            assign(".Random.seed", previous_seed, envir = globalenv())
        } else if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
            rm(".Random.seed", envir = globalenv())
        }
    }, add = TRUE)
    set.seed(seed)
    clusters <- igraph::cluster_louvain(g, resolution=resolution)

    SingleCellExperiment::colLabels(object) <- factor(clusters$membership)
    object <- sclet_set_active_ident(object, "colLabels")
    object <- sclet_set_analysis_state(
        object = object,
        type = "clustering",
        id = "louvain_clusters",
        method = "igraph::cluster_louvain",
        inputs = list(
            graph = graph_name,
            reduction = if (!is.null(graph_state)) graph_state$inputs$reduction else NULL,
            layer = if (!is.null(graph_state)) graph_state$inputs$layer else NULL,
            integration = if (!is.null(graph_state)) graph_state$inputs$integration else NULL
        ),
        artifacts = list(
            ident = "colLabels"
        ),
        params = list(
            resolution = resolution,
            seed = seed
        ),
        summary = list(
            n_clusters = length(unique(clusters$membership))
        )
    )
    object <- sclet_log_command(
        object,
        "FindClusters",
        params = list(resolution = resolution, seed = seed)
    )
    return(object)
}

#' access the clustering memberships
#' 
#' @title Idents
#' @param object a SingleCellExperiment object
#' @return clustering memberships
#' @export
#' @importFrom SummarizedExperiment colData
#' @importFrom stats setNames
#' @examples
#' sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
#' sce <- RunPCA(sce, ncomponents = 5)
#' sce <- FindNeighbors(sce, dims = 1:5)
#' sce <- FindClusters(sce, resolution = 1)
#' head(Idents(sce))
Idents <- function(object) {
    active_ident <- ActiveIdent(object)
    if (is.null(active_ident)) {
        return(NULL)
    }
    if (identical(active_ident, "colLabels")) {
        if (is.null(colLabels(object))) {
            return(NULL)
        }
        return(setNames(colLabels(object), colnames(object)))
    }
    values <- colData(object)[[active_ident]]
    if (is.null(values)) {
        return(NULL)
    }
    setNames(values, colnames(object))
}

#' rename cluster ids
#' 
#' @title RenameIdents
#' @param object a SingleCellExperiment object
#' @param new_ids new ID labels: a named vector mapping old to new levels
#'   (unmatched levels are kept), a single label, or one label per level.
#' @details The levels of the **active identity** (`ActiveIdent(object)`, the
#' column [Idents()] reads) are renamed, and the active identity is left
#' unchanged. Levels mapped to the same new label are merged.
#' @return updated SingleCellExperiment object
#' @importFrom SingleCellExperiment colLabels
#' @importFrom SingleCellExperiment "colLabels<-"
#' @export 
#' @examples
#' sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
#' SingleCellExperiment::colLabels(sce) <- factor(rep(c("c1", "c2"), 10))
#' sce <- RenameIdents(sce, c(c1 = "TypeA", c2 = "TypeB"))
#' levels(SingleCellExperiment::colLabels(sce))
RenameIdents <- function(object, new_ids) {
    # Rename the levels of the column that Idents() actually reads -- the
    # ACTIVE identity -- and leave the active identity where it was. (It used
    # to rename colLabels unconditionally and then reset the active identity to
    # colLabels, so a user who had switched to e.g. `celltype` saw nothing
    # change and silently lost their active identity.)
    active_ident <- ActiveIdent(object)
    old_ids <- if (is.null(active_ident)) NULL else Idents(object)
    if (is.null(old_ids)) {
        stop("No identities found in 'object'. Please run FindClusters() first or set `ActiveIdent(object)`.")
    }
    old_ids <- unname(old_ids)
    if (!is.factor(old_ids)) {
        old_ids <- factor(old_ids)
    }
    lv <- levels(old_ids)

    if (is.null(names(new_ids))) {
        if (length(new_ids) == 1) {
            labels <- rep(new_ids, length(lv))
        } else {
            if (length(new_ids) != length(lv)) {
                stop("`new_ids` must have length equal to number of identity levels, or be a named vector mapping old->new.")
            }
            labels <- new_ids
        }
    } else {
        labels <- lv
        matched <- intersect(names(new_ids), lv)
        labels[match(matched, lv)] <- unname(new_ids[matched])
    }

    renamed <- factor(
        old_ids,
        levels = lv,
        labels = labels
    )
    if (identical(active_ident, "colLabels")) {
        colLabels(object) <- renamed
    } else {
        SummarizedExperiment::colData(object)[[active_ident]] <- renamed
    }

    return(object)
}
