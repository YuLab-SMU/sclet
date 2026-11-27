## Ordering the samples along a trajectory.
##
## The sample embedding from `RunSampleEmbedding()` turns each sample into a
## point; scSLIDE then fits a trajectory through those points and reads a
## pseudotime off it. Milo has no equivalent, because Milo's unit of analysis
## is the neighbourhood, not the sample.
##
## What comes out of this is an ORDERING, not a finding. The root of a
## trajectory is a biological claim supplied by the caller, and a pseudotime is
## only meaningful relative to that root; the package records which root was
## used so the claim travels with the number. Read it next to
## `get_sample_embedding()` and `RunSampleEmbeddingStability()`: an ordering built
## on unstable coordinates is an ordering of noise.

# Which cluster each sample belongs to, from a supplied column, a supplied
# vector, or a cut of the sample dendrogram.
sclet_sample_clusters <- function(coords, sample_design, group, n_clusters) {
    n_samples <- nrow(coords)

    if (is.character(group) && length(group) == 1L) {
        if (is.null(sample_design) || !group %in% colnames(sample_design)) {
            stop("`group` names a column that is not in the sample design: ",
                group, call. = FALSE)
        }
        labels <- sample_design[[group]]
    } else if (!is.null(group)) {
        labels <- group
    } else {
        if (is.null(n_clusters)) {
            # A cluster count silently decides how many branches the
            # trajectory may have, so it is never guessed.
            stop("Supply `group` (sample labels or a design column) or ",
                "`n_clusters`; the trajectory's shape depends on it.",
                call. = FALSE)
        }
        n_clusters <- as.integer(n_clusters)
        if (is.na(n_clusters) || n_clusters < 2L || n_clusters > n_samples - 1L) {
            stop("`n_clusters` must be between 2 and n_samples - 1 (",
                n_samples - 1L, "); got ", n_clusters, ".", call. = FALSE)
        }
        tree <- stats::hclust(stats::dist(coords), method = "ward.D2")
        labels <- paste0("c", stats::cutree(tree, k = n_clusters))
    }

    labels <- as.character(labels)
    if (length(labels) != n_samples) {
        stop("Cluster labels must have one value per sample (", n_samples,
            "); got ", length(labels), ".", call. = FALSE)
    }
    if (anyNA(labels)) {
        stop("Cluster labels contain NA.", call. = FALSE)
    }
    if (length(unique(labels)) < 2L) {
        stop("A trajectory needs at least two clusters; all samples fell in '",
            unique(labels)[[1L]], "'.", call. = FALSE)
    }
    labels
}

# Per-cluster sample counts and the condition number of each cluster's
# within-cluster covariance.
#
# This exists because the failure it explains is reported far from its cause:
# `TrajectoryUtils` inverts a between-cluster covariance, and when a cluster is
# too small or its samples lie on a straight line, `slingshot` dies with
# "Cannot create a graph object because the adjacency matrix contains NAs" or a
# bare `solve.default` error. Neither names a cluster. Measured on SEA-AD
# (89 donors, 2026-11-15): the same sample embedding fitted at 3 clusters and
# not at 5, and nothing in the error said which cluster was the problem.
sclet_cluster_geometry <- function(coords, labels) {
    rows <- lapply(sort(unique(labels)), function(g) {
        idx <- which(labels == g)
        x <- coords[idx, , drop = FALSE]
        n <- length(idx)
        cond <- Inf
        if (n >= 2L) {
            cond <- tryCatch(kappa(stats::cov(x)), error = function(e) Inf)
            if (!is.finite(cond)) cond <- Inf
        }
        data.frame(cluster = g, n = n, condition = cond,
                   stringsAsFactors = FALSE)
    })
    out <- do.call(rbind, rows)
    # Worst first: the degenerate cluster is the one to look at.
    out[order(-out$condition, out$n), , drop = FALSE]
}

# One line naming every cluster's size and condition number, for the error
# message below.
sclet_cluster_geometry_note <- function(coords, labels) {
    geometry <- sclet_cluster_geometry(coords, labels)
    worst <- geometry[1L, , drop = FALSE]
    list(
        detail = paste(
            sprintf("%s n=%d cond=%s", geometry$cluster, geometry$n,
                    formatC(geometry$condition, format = "g", digits = 3)),
            collapse = "; "
        ),
        worst = worst$cluster[[1L]],
        worst_n = worst$n[[1L]],
        worst_cond = worst$condition[[1L]]
    )
}

#' Order samples along a trajectory
#'
#' Fits a principal curve through the sample-level embedding produced by
#' [RunSampleEmbedding()] and reads a pseudotime for each sample, which is what
#' scSLIDE does with its landmark table and Milo does not do at all.
#'
#' The result is an **ordering**, not a finding. A pseudotime is defined
#' relative to a root, and choosing the root is a claim about the biology, not
#' a default the method can supply: pass `start_cluster` and the record will
#' say which cluster it was. When no root is given, `slingshot` picks one and
#' the record marks `root_source = "automatic"` so the claim is not silently
#' attributed to the caller.
#'
#' Read the ordering next to the embedding it was built on. A trajectory fitted
#' to coordinates that [RunSampleEmbeddingStability()] shows to be noise is an
#' ordering of noise.
#'
#' The record stores the embedding it was fitted to as `inputs$embedding_id`
#' (and the Milo record behind that embedding as `inputs$milo_id`).
#'
#' @param sce A `SingleCellExperiment` carrying a `sample_embedding` record.
#' @param embedding_id Optional `sample_embedding` record id (the `name` given
#'   to [RunSampleEmbedding()]). Defaults to the active one.
#' @param group Either sample-level cluster labels (one per sample), or the
#'   name of a column in the embedding record's sample design. When `NULL`,
#'   `n_clusters` is required.
#' @param n_clusters Number of clusters to cut the sample dendrogram into, used
#'   only when `group` is `NULL`. Never guessed: the number of clusters decides
#'   how many branches the trajectory may have.
#' @param start_cluster Cluster the trajectory starts from. When `NULL`,
#'   `slingshot` chooses and the record says so.
#' @param name Record id of the OUTPUT record. Defaults to
#'   `"sample_trajectory"`.
#' @param ... Passed to `slingshot::slingshot()` (e.g. `omega`, `extend`).
#'
#' @return The `SingleCellExperiment` with a `sample_trajectory` record. Read
#'   it with [get_sample_trajectory()].
#'
#' @seealso [RunSampleEmbedding()], [RunSampleEmbeddingStability()],
#'   [RunSampleTrajectoryAssociation()]
#' @family sample-level analysis
#' @examples
#' sce <- scuttle::mockSCE(ncells = 30, ngenes = 50)
#' embedding <- data.frame(sample = paste0("s", 1:6), PC1 = seq_len(6))
#' record <- list(id = "se", type = "sample_embedding",
#'     method = "miloR::nhoodCounts/pca", artifacts = list(embedding = embedding))
#' state <- list(states = list(active = list(sample_embedding = "se"),
#'     records = list(sample_embedding = list(se = record))))
#' S4Vectors::metadata(sce)$sclet <- state
#' \dontrun{
#' # needs the slingshot package
#' sce <- RunSampleTrajectory(sce, n_clusters = 2, start_cluster = "c1")
#' get_sample_trajectory(sce)$artifacts$pseudotime
#' }
#'
#' @export
RunSampleTrajectory <- function(sce,
                                embedding_id = NULL,
                                group = NULL,
                                n_clusters = NULL,
                                start_cluster = NULL,
                                name = "sample_trajectory",
                                ...) {
    if (!is(sce, "SingleCellExperiment")) {
        stop("The input `sce` must be a SingleCellExperiment.", call. = FALSE)
    }
    if (!requireNamespace("slingshot", quietly = TRUE)) {
        stop("Package 'slingshot' is needed for this function to work. ",
            "Please install it.", call. = FALSE)
    }

    embedding_record <- get_sample_embedding(sce, id = embedding_id)
    if (is.null(embedding_record)) {
        stop("No `sample_embedding` record",
            if (!is.null(embedding_id)) paste0(" '", embedding_id, "'"),
            " found. Run RunSampleEmbedding() first.",
            call. = FALSE)
    }
    embedding <- embedding_record$artifacts$embedding
    if (is.null(embedding) || !nrow(embedding)) {
        stop("The `sample_embedding` record carries no coordinates.", call. = FALSE)
    }

    sample_col <- "sample"
    if (!sample_col %in% colnames(embedding)) {
        stop("The embedding record has no 'sample' column.", call. = FALSE)
    }
    coordinate_cols <- setdiff(colnames(embedding), sample_col)
    coords <- as.matrix(embedding[, coordinate_cols, drop = FALSE])
    rownames(coords) <- as.character(embedding[[sample_col]])
    if (nrow(coords) < 3L) {
        stop("A sample trajectory needs at least 3 samples; got ", nrow(coords),
            ".", call. = FALSE)
    }

    # A constant coordinate carries no ordering information, and it makes the
    # within-cluster covariance singular, which `slingshot` reports as a
    # `solve()` error rather than as a bad input. The last PCA axes of a sample
    # embedding come out at (near) zero variance, so this is a real case.
    spread <- apply(coords, 2L, stats::sd)
    keep <- spread > sqrt(.Machine$double.eps)
    if (sum(keep) < 2L) {
        stop("A sample trajectory needs at least two coordinates with ",
            "non-zero spread; got ", sum(keep), " of ", ncol(coords),
            ". Re-run RunSampleEmbedding() with more components.",
            call. = FALSE)
    }
    coords <- coords[, keep, drop = FALSE]

    sample_design <- embedding_record$artifacts$sample_design
    labels <- sclet_sample_clusters(
        coords,
        sample_design = sample_design,
        group = group,
        n_clusters = n_clusters
    )
    # A cluster of one sample has no covariance at all, so it cannot be a
    # vertex of the cluster graph; slingshot would fail later with "adjacency
    # matrix contains NAs", which names nothing. Measured on SEA-AD at 5
    # clusters (2026-11-15): ward.D2 produced clusters of 14, 21, 51, 2 and 1.
    sizes <- table(labels)
    if (any(sizes < 2L)) {
        stop("Cluster(s) with fewer than 2 samples: ",
            paste(names(sizes)[sizes < 2L], collapse = ", "),
            " (sizes: ",
            paste(sprintf("%s=%d", names(sizes), as.integer(sizes)),
                  collapse = ", "),
            "). A single sample has no covariance and cannot be a vertex of ",
            "the cluster graph. Use fewer clusters, or `group` labels that ",
            "keep at least two samples in each.", call. = FALSE)
    }
    if (!is.null(start_cluster) && !start_cluster %in% labels) {
        stop("`start_cluster` '", start_cluster, "' is not one of the clusters: ",
            paste(sort(unique(labels)), collapse = ", "), ".", call. = FALSE)
    }
    root_source <- if (is.null(start_cluster)) "automatic" else "supplied"

    # `TrajectoryUtils` inverts the between-cluster covariance, so a sample
    # embedding that is effectively one-dimensional dies here with a bare
    # `solve.default` error that says nothing about the input.
    sds <- tryCatch(
        slingshot::slingshot(
            coords, labels,
            start.clus = start_cluster,
            ...
        ),
        error = function(e) {
            note <- sclet_cluster_geometry_note(coords, labels)
            stop("slingshot could not fit a trajectory through these ",
                "coordinates: ", conditionMessage(e), "\n",
                "Cluster geometry, worst first: ", note$detail, "\n",
                "The most degenerate cluster is '", note$worst, "' (",
                note$worst_n, " samples, condition number ",
                formatC(note$worst_cond, format = "g", digits = 3), "). ",
                "A cluster whose samples are collinear, or which has too few ",
                "samples for its covariance to be inverted, cannot be a vertex ",
                "of the cluster graph. Merge clusters (fewer `n_clusters`), or ",
                "supply `group` labels that keep several samples in each.",
                call. = FALSE)
        }
    )

    pseudotime <- slingshot::slingPseudotime(sds)
    pseudotime <- as.matrix(pseudotime)
    lineages <- slingshot::slingLineages(sds)

    ordering <- data.frame(
        sample = rownames(coords),
        cluster = labels,
        pseudotime = pseudotime[, 1L],
        stringsAsFactors = FALSE
    )
    # One column per lineage: with more than one, a sample can carry a
    # different position on each branch and collapsing them would hide that.
    by_lineage <- data.frame(
        sample = rownames(coords),
        stringsAsFactors = FALSE
    )
    for (i in seq_len(ncol(pseudotime))) {
        by_lineage[[paste0("lineage", i)]] <- pseudotime[, i]
    }

    sce <- sclet_set_analysis_state(
        object = sce,
        type = "sample_trajectory",
        id = name,
        method = "slingshot::slingshot",
        inputs = list(
            source = "sample_embedding",
            embedding_id = embedding_record$id,
            milo_id = embedding_record$inputs$milo_id,
            group = if (is.character(group) && length(group) == 1L) group else NULL,
            n_clusters = if (is.null(group)) as.integer(n_clusters) else NULL,
            start_cluster = start_cluster
        ),
        artifacts = list(
            analysis_key = "sample_trajectory",
            pseudotime = ordering,
            pseudotime_by_lineage = by_lineage,
            lineages = lineages
        ),
        params = list(
            n_samples = as.integer(nrow(coords)),
            n_clusters = as.integer(length(unique(labels))),
            n_lineages = as.integer(length(lineages)),
            coordinates_used = colnames(coords),
            root_source = root_source
        ),
        summary = list(
            n_samples = as.integer(nrow(coords)),
            n_clusters = as.integer(length(unique(labels))),
            n_lineages = as.integer(length(lineages)),
            n_clusters_in_first_lineage =
                as.integer(length(lineages[[1L]]))
        ),
        active = TRUE
    )
    sce <- sclet_log_command(
        sce,
        "RunSampleTrajectory",
        params = list(
            embedding_id = embedding_record$id,
            n_clusters = as.integer(length(unique(labels))),
            start_cluster = start_cluster,
            root_source = root_source,
            name = name
        ),
        outputs = list(
            analysis = "sample_trajectory",
            pseudotime = name
        )
    )

    sce
}
