#' Run the standard basic single-cell workflow
#'
#' A beginner-oriented convenience wrapper that chains the standard sclet
#' preprocessing, dimensionality reduction, graph and clustering steps in the
#' conventional order. It is purely deterministic: no AI call is made and no
#' action registry is involved. This is the "do not think about the details"
#' entry point; expert users should call the individual functions directly.
#'
#' Every step delegates to the corresponding existing sclet function, which is
#' responsible for its own state registration. This function only sequences
#' the calls and never re-implements any analysis logic.
#'
#' @title RunBasicWorkflow
#' @param object a SingleCellExperiment object.
#' @param n_features number of highly variable features requested by
#'   `FindVariableFeatures()`.
#' @param n_pcs number of principal components requested by `RunPCA()` and the
#'   number of leading dimensions used by `FindNeighbors()` and `RunUMAP()`.
#' @param cluster_resolution clustering resolution passed to `FindClusters()`.
#' @param steps Character vector naming the steps to run, in execution order.
#'   Supported names are `"normalize"`, `"variable_features"`, `"scale"`,
#'   `"pca"`, `"neighbors"`, `"clusters"` and `"umap"`.
#' @param verbose Logical. Report progress with `cli::cli_alert_info()`, matching
#'   the logging style used elsewhere in the package.
#' @return the updated SingleCellExperiment object.
#' @export
#' @examples
#' sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
#' sce <- RunBasicWorkflow(sce, n_features = 20, n_pcs = 5, verbose = FALSE)
#' SingleCellExperiment::reducedDimNames(sce)
#' table(SingleCellExperiment::colLabels(sce))
RunBasicWorkflow <- function(
    object,
    n_features = 2000,
    n_pcs = 30,
    cluster_resolution = 0.5,
    steps = c("normalize", "variable_features", "scale", "pca", "neighbors", "clusters", "umap"),
    verbose = TRUE) {
    if (!inherits(object, "SingleCellExperiment")) {
        stop("object must be a SingleCellExperiment", call. = FALSE)
    }
    supported <- c("normalize", "variable_features", "scale", "pca",
        "neighbors", "clusters", "umap")
    requested_steps <- unique(as.character(steps))
    steps <- requested_steps[nzchar(requested_steps)]
    unknown <- setdiff(steps, supported)
    if (length(unknown)) {
        stop("unknown step(s): ", paste(unknown, collapse = ", "),
            ". Supported steps: ", paste(supported, collapse = ", "), call. = FALSE)
    }
    steps <- supported[supported %in% steps]
    if (!length(steps)) {
        stop("`steps` must name at least one step", call. = FALSE)
    }
    # The steps have a dependency order. Reordering silently makes the record
    # describe a different run than the caller asked for, so say so.
    if (!identical(requested_steps, steps)) {
        cli::cli_inform(
            "{.fn RunBasicWorkflow} runs steps in dependency order: {.val {steps}} ",
            "(requested {.val {requested_steps}})."
        )
    }
    n_features <- as.numeric(n_features)
    requested_n_pcs <- n_pcs <- as.numeric(n_pcs)
    if (length(n_features) != 1L || !is.finite(n_features) || n_features < 1) {
        stop("n_features must be one positive number", call. = FALSE)
    }
    if (length(n_pcs) != 1L || !is.finite(n_pcs) || n_pcs < 1) {
        stop("n_pcs must be one positive number", call. = FALSE)
    }
    # a principal component count can never exceed what the data supports
    n_pcs <- max(1L, min(as.integer(n_pcs), nrow(object), ncol(object)))
    if (!identical(as.integer(requested_n_pcs), n_pcs)) {
        cli::cli_inform(
            "{.arg n_pcs} reduced from {requested_n_pcs} to {n_pcs}: ",
            "the data has {nrow(object)} features and {ncol(object)} cells."
        )
    }

    announce <- function(step, label) {
        if (isTRUE(verbose)) {
            cli::cli_alert_info("Running basic workflow step {.val {step}}: {label}")
        }
    }

    if ("normalize" %in% steps) {
        announce("normalize", "NormalizeData()")
        object <- NormalizeData(object)
    }
    if ("variable_features" %in% steps) {
        announce("variable_features", "FindVariableFeatures()")
        object <- FindVariableFeatures(object, n_features = n_features)
    }
    if ("scale" %in% steps) {
        announce("scale", "ScaleData()")
        # Pass the variable features, not the default (every gene). `ScaleData()`
        # splices the scaled rows into the source matrix and records them, and
        # `RunPCA()` on the `scaled` layer uses *those* rows unless told
        # otherwise. Scaling all 32738 rows therefore made the PCA run over the
        # whole matrix, most of it zero-variance, and the first UMAP came out as
        # a hollow ring (pbmc3k, 2700 cells, 10 clusters; the HVG PCA gives 8
        # well-separated ones). Measured 2026-12-15.
        features <- if ("variable_features" %in% steps &&
                length(VariableFeatures(object))) {
            VariableFeatures(object)
        } else {
            NULL
        }
        object <- ScaleData(object, features = features)
    }
    if ("pca" %in% steps) {
        announce("pca", "RunPCA()")
        object <- RunPCA(object, n_pcs = n_pcs)
    }
    # neighbors, clusters and UMAP all consume leading dimensions of a reduction
    use_dims <- if ("PCA" %in% SingleCellExperiment::reducedDimNames(object)) {
        seq_len(min(n_pcs, ncol(SingleCellExperiment::reducedDim(object, "PCA"))))
    } else {
        NULL
    }
    if ("neighbors" %in% steps) {
        if (is.null(use_dims)) {
            stop("step 'neighbors' requires a PCA reduction; include the 'pca' step", call. = FALSE)
        }
        announce("neighbors", "FindNeighbors()")
        object <- FindNeighbors(object, dims = use_dims, reduction = "PCA")
    }
    if ("clusters" %in% steps) {
        announce("clusters", "FindClusters()")
        object <- FindClusters(object, resolution = cluster_resolution)
    }
    if ("umap" %in% steps) {
        if (is.null(use_dims)) {
            stop("step 'umap' requires a PCA reduction; include the 'pca' step", call. = FALSE)
        }
        announce("umap", "RunUMAP()")
        object <- RunUMAP(object, dims = use_dims, reduction = "PCA")
    }
    object
}
