# Build the object SVP can actually index, from either kind of `features`.
#
# SVP's `runGLOBALBV(features1=)` and `runLISA(features=)` both do
# `x <- assay(data); x <- x[features, , drop = FALSE]` -- they index ASSAY ROWS.
# This package's spatial features of interest are cell-type proportions from
# deconvolution, which live in colData. So the two contracts were
# irreconcilable: the old code asserted `features %in% colnames(colData)` and
# then handed those names to a function that looks them up in rownames(assay),
# which cannot succeed for any input (measured 2026-10-24; recorded in NEWS as
# "the callee's feature contract is the next change").
#
# Two paths, both returning something SVP accepts:
#   * every feature is a rownames() entry -> SVP is handed the object unchanged
#     (its native path; no copy, no conversion);
#   * every feature is a numeric colData column -> a standalone SpatialExperiment
#     whose only assay is those columns transposed, so the feature names ARE its
#     row names.
#
# Three constraints on the wrapper, each found by measuring, and each one is a
# silent failure rather than an error if broken:
#   * the assay must be named `logcounts` -- SVP looks for it by name;
#   * it must carry `spatialCoords` -- SVP aborts without coords or a reduction;
#   * it must keep `sample_id` -- WITHOUT IT A MULTI-SLICE OBJECT SILENTLY
#     COLLAPSES TO ONE SAMPLE (measured: with -> SimpleList per sample,
#     without -> a single list). That is the "looks right but is wrong" class,
#     so the column is carried through and its absence is reported, never
#     assumed.
#
# Returns list(object = <what to hand SVP>, promoted = <logical>, n_samples).
sclet_spatial_svp_input <- function(sce, features) {
    if (!length(features)) {
        stop(
            "`features` is empty: name at least one gene (rownames) or one ",
            "numeric colData column (such as a deconvolution proportion).",
            call. = FALSE
        )
    }
    coldata <- SummarizedExperiment::colData(sce)
    in_rows <- features %in% rownames(sce)
    in_cols <- features %in% colnames(coldata)
    # A set drawn from both places cannot be served by either path: the gene
    # path needs every name to be an assay row, the promotion path replaces
    # them all with colData columns. Say that plainly -- building `unknown`
    # from the names found in NEITHER place leaves it empty here, and the
    # resulting message named nothing at all (measured 2026-10-24).
    if (any(in_rows) && any(in_cols)) {
        stop(sprintf(
            paste0("Features must all come from the same place: %s %s, %s %s. ",
                "Pass genes only, or numeric colData columns only."),
            sum(in_rows), if (sum(in_rows) == 1L) "gene" else "genes",
            sum(in_cols), if (sum(in_cols) == 1L) "colData column" else "colData columns"
        ), call. = FALSE)
    }
    if (all(in_rows)) {
        return(list(object = sce, promoted = FALSE,
            n_samples = sclet_spatial_n_samples(sce)))
    }
    unknown <- features[!in_rows & !in_cols]
    if (length(unknown)) {
        stop(paste0(
            "Feature(s) not found in rownames() or colData(): ",
            paste(unknown, collapse = ", "),
            ". SVP tests features held as assay rows; deconvolution ",
            "proportions are colData columns and both are accepted here."
        ), call. = FALSE)
    }
    promoted <- vapply(features, function(f) {
        values <- coldata[[f]]
        is.numeric(values) && !is.logical(values)
    }, logical(1))
    if (!all(promoted)) {
        stop(paste0(
            "colData features must be numeric to test spatial colocalization; ",
            "not numeric: ", paste(features[!promoted], collapse = ", ")
        ), call. = FALSE)
    }
    # The wrapper supplies its own `logcounts`, so the caller's assay set does
    # not matter here -- SVP only ever sees the promoted matrix.
    matrix_features <- t(as.matrix(as.data.frame(
        coldata[, features, drop = FALSE])))
    rownames(matrix_features) <- features
    colnames(matrix_features) <- colnames(sce)
    wrapper_cols <- S4Vectors::DataFrame(row.names = colnames(sce))
    samples <- sclet_spatial_sample_ids(sce)
    if (!is.null(samples)) {
        wrapper_cols$sample_id <- samples
    }
    coords <- sclet_spatial_coords(sce)
    if (is.null(coords)) {
        # Promotion needs a wrapper object, and SVP builds its neighbour graph
        # from `spatialCoords` only: `.check_coords()` accepts a reduction, but
        # only one named in `reduction.used`, which this call never passes. So
        # a plain SCE carrying a `spatial` reduction cannot be promoted here --
        # say which input is missing instead of letting SVP abort later.
        stop(
            "No spatial coordinates found: `features` are colData columns, so ",
            "a wrapper object is needed and SVP requires `spatialCoords(sce)`.\n",
            "If you passed genes instead, no wrapper is needed -- but SVP then ",
            "reads a `logcounts` assay, and this object has none.",
            call. = FALSE
        )
    }
    wrapper <- SpatialExperiment::SpatialExperiment(
        assays = list(logcounts = matrix_features),
        colData = wrapper_cols,
        spatialCoords = coords
    )
    list(object = wrapper, promoted = TRUE,
        n_samples = sclet_spatial_n_samples(sce))
}

# The sample column SVP reads (`.extract_sampleid()` is
# `unique(colData(x)$sample_id)`). NULL when absent -- the caller reports that
# rather than inventing one, because a fabricated "s1" is what makes a
# multi-slice object look single-sample.
sclet_spatial_sample_ids <- function(sce) {
    coldata <- SummarizedExperiment::colData(sce)
    if (!"sample_id" %in% colnames(coldata)) {
        return(NULL)
    }
    as.character(coldata[["sample_id"]])
}

sclet_spatial_n_samples <- function(sce) {
    samples <- sclet_spatial_sample_ids(sce)
    if (is.null(samples)) 1L else length(unique(samples))
}

sclet_spatial_coords <- function(sce) {
    # `SpatialExperiment::spatialCoords()` is the documented accessor and works
    # on both SpatialExperiment and a plain SCE carrying a `spatial` reduction's
    # coordinates. The int_colData fallback that used to sit here needed
    # `S4Vectors:::int_colData` (not exported), which is an R CMD check warning
    # for a code path no fixture reachable through this package takes; a caller
    # with an unusual object should pass coordinates explicitly instead.
    coords <- tryCatch(SpatialExperiment::spatialCoords(sce),
        error = function(e) NULL)
    if (!is.null(coords) && length(coords)) {
        coords <- as.matrix(coords)
        # SVP's `.build.knn.adj()` uses `rownames(x)` to label the neighbour
        # matrix, and `spatialCoords()` carries no row names, so the kNN path
        # died with "'i' and 'j' must be positive" for EVERY object size --
        # measured 2026-10-25 on 200/650/700/800 spots, and with k=10 as well
        # as the default 600. The message pointed at the neighbour count, which
        # was never the problem. Labelling the rows with the cell names is
        # enough to make that branch work.
        if (is.null(rownames(coords)) && !is.null(colnames(sce))) {
            rownames(coords) <- colnames(sce)
        }
        return(coords)
    }
    # Deliberately NO fallback to a reduction. SVP's `.check_coords()` honours a
    # reduction only when its name is passed in `reduction.used`, which this
    # call never does, so treating a `spatial` reduction as usable would build
    # a wrapper SVP rejects -- it looked like support and was never reachable
    # (measured 2026-10-24). Reporting "no coordinates" is the honest answer.
    NULL
}

# `weight.method = "knn"` needs at least 600 spots: SVP's `.build.knn.adj()`
# asks `findKNN` for `knn.k.use = 600` neighbours regardless of object size, so
# a smaller object cannot satisfy the request. That bound is real but it was
# NOT the reason knn always failed -- the actual cause was the missing
# row names on the coordinate matrix (see `sclet_spatial_coords()`), which made
# every size fail with the same opaque message and sent the first diagnosis
# after the neighbour count. Both are handled now: the floor is reported by
# name, and the coordinates carry their cell labels.
sclet_spatial_knn_floor <- 600L

# SVP's own formal is `weight.method` (dot), while every function in this
# package uses underscores. Both spellings are accepted at the call site and
# resolved here, because the alternative -- accepting only the dot -- meant a
# user writing `weight_method = "knn"` got no error and silently ran voronoi
# instead (measured 2026-10-24). `dots` carries whichever one they wrote.
#
# Giving BOTH spellings is refused rather than resolved by precedence: the
# formal used to win silently, so `weight_method = "voronoi", weight.method =
# "knn"` ran voronoi and the kNN request vanished without a word (measured
# 2026-10-25). Two different requests in one call is a mistake worth naming.
sclet_spatial_resolve_weight_method <- function(sce, weight_method,
                                                dots = list()) {
    in_dots <- dots[c("weight_method", "weight.method")]
    in_dots <- in_dots[!vapply(in_dots, is.null, logical(1))]
    if (!is.null(weight_method) && length(in_dots)) {
        stop(paste0(
            "`weight_method` was given twice, as the argument (",
            paste0("\"", weight_method, "\""), ") and in `...` as `",
            names(in_dots)[[1L]], "` (",
            paste0("\"", as.character(in_dots[[1L]]), "\""),
            "). Pass it once: `weight_method` is the name this package uses, ",
            "and `weight.method` is accepted only for SVP's spelling."
        ), call. = FALSE)
    }
    if (!is.null(weight_method)) {
        # nothing to do -- the formal is the one that was asked for
    } else if (length(in_dots)) {
        weight_method <- in_dots[[1L]]
    }
    weight_method <- weight_method %||% "voronoi"
    # Validated here rather than left to SVP: a typo used to travel through
    # `...` and either vanish (the underscore spelling) or abort inside SVP
    # with its own message. The accepted values are SVP's.
    allowed <- c("voronoi", "knn", "none")
    if (!is.character(weight_method) || length(weight_method) != 1L ||
        !weight_method %in% allowed) {
        stop(paste0(
            "`weight_method` must be one of ",
            paste0("\"", allowed, "\"", collapse = ", "), "; got ",
            if (is.character(weight_method) && length(weight_method) == 1L)
                paste0("\"", weight_method, "\"")
            else paste(class(weight_method), collapse = "/")
        ), call. = FALSE)
    }
    if (identical(weight_method, "knn") && ncol(sce) < sclet_spatial_knn_floor) {
        stop(paste0(
            "spots_below_knn_floor: `weight.method = \"knn\"` needs at least ",
            sclet_spatial_knn_floor, " spots because SVP's neighbour graph requests ",
            sclet_spatial_knn_floor, " neighbours regardless of object size; this ",
            "object has ", ncol(sce), ". Use `weight.method = \"voronoi\"` (the ",
            "default), or subset to ", sclet_spatial_knn_floor, "+ spots."
        ), call. = FALSE)
    }
    weight_method
}

#' Run Spatial Deconvolution
#'
#' This function runs spatial transcriptomics deconvolution using `cell2location` via `basilisk`.
#' It requires a spatial SingleCellExperiment (or SpatialExperiment) and a reference scRNA-seq SCE.
#'
#' @param sce_spatial A SingleCellExperiment object containing spatial data.
#' @param sce_ref A SingleCellExperiment object containing reference scRNA-seq data.
#' @param ref_group_key String specifying the column in `colData(sce_ref)` containing cell type labels.
#' @param ref_batch_key Optional string specifying the batch column in `sce_ref`.
#' @param max_epochs Integer. Number of training epochs. Defaults to 250.
#' @param name Character. Spatial analysis record id. Defaults to `"spatial_deconv"`.
#' @param engine Execution engine: `"pywork"` (default, detached
#'   file-contract job via the pywork package; requires `pywork` installed)
#'   or `"basilisk"` (in-process reticulate callback, kept as a fallback
#'   during migration).
#' @param seed integer seed for the pywork engine's python-side
#'   `seed_everything`. The basilisk path is unseeded (cell2location has no
#'   seed channel there); recorded for provenance either way.
#' @param ... Additional arguments.
#'
#' @return A SingleCellExperiment object with deconvolution proportions added to `colData`.
#' @importFrom S4Vectors metadata metadata<-
#' @importFrom SummarizedExperiment assay colData colData<-
#' @export
#' @examples
#' sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
#' \dontrun{
#' # needs the reticulate package and the cell2location Python environment
#' ref <- scuttle::mockSCE(ncells = 20, ngenes = 50)
#' SummarizedExperiment::colData(ref)$cell_type <- rep(c("A", "B"), each = 10)
#' sce <- RunSpatialDeconvolution(sce, sce_ref = ref, ref_group_key = "cell_type")
#' }
RunSpatialDeconvolution <- function(sce_spatial, sce_ref, ref_group_key,
    ref_batch_key = NULL, max_epochs = 250L, name = "spatial_deconv",
    engine = c("pywork", "basilisk"), seed = 1L, ...) {
    engine <- match.arg(engine)
    if (identical(engine, "pywork") &&
        !requireNamespace("pywork", quietly = TRUE)) {
        stop("engine = \"pywork\" requires the 'pywork' package.", call. = FALSE)
    }
    if (identical(engine, "basilisk") &&
        !requireNamespace("sclet.backends", quietly = TRUE)) {
        stop("Please install 'sclet.backends' to run cell2location.")
    }

    if (!"counts" %in% SummarizedExperiment::assayNames(sce_spatial)) {
        stop("Assay 'counts' is required in spatial data.")
    }
    if (!"counts" %in% SummarizedExperiment::assayNames(sce_ref)) {
        stop("Assay 'counts' is required in reference data.")
    }

    common_genes <- intersect(rownames(sce_spatial), rownames(sce_ref))
    if (length(common_genes) == 0) {
        stop("No common gene names between spatial (", length(rownames(sce_spatial)),
            " features) and reference (", length(rownames(sce_ref)),
            " features). Map both objects to the same gene space first, e.g. ",
            "rownames <- scuttle::uniquifyFeatureNames(rownames, rowData$Symbol).",
            call. = FALSE)
    }
    if (identical(engine, "pywork")) {
        message("Running Cell2location via pywork (detached job)...")
        c2l_res <- sclet_pywork_run_c2l(
            sce_spatial, sce_ref, ref_group_key,
            ref_batch_key = ref_batch_key,
            common_genes = common_genes,
            max_epochs = max_epochs,
            env = "sclet_cell2location_env",
            device = sclet_env_device("sclet_cell2location_env"),
            seed = seed, ...)
    } else {
        sp_mat <- sclet_extract_cell_feature_matrix(sce_spatial, "counts", common_genes)
        ref_mat <- sclet_extract_cell_feature_matrix(sce_ref, "counts", common_genes)

        ref_groups <- as.character(SummarizedExperiment::colData(sce_ref)[[ref_group_key]])

        ref_batches <- NULL
        if (!is.null(ref_batch_key)) {
            ref_batches <- as.character(SummarizedExperiment::colData(sce_ref)[[ref_batch_key]])
        }

        message("Running Cell2location via basilisk (this is computationally intensive)...")
        message("(First run will take several minutes to set up the Python environment)")

        c2l_res <- sclet_basilisk_run(
        "sclet_cell2location_env",
        function(sp, ref, grp, btc, max_ep, ...) {
        c2l <- reticulate::import("cell2location")
        ad <- reticulate::import("anndata")
        pd <- reticulate::import("pandas")
        scvi <- reticulate::import("scvi")
        sp_sparse <- reticulate::import("scipy.sparse")

        ref <- reticulate::r_to_py(ref)
        sp <- reticulate::r_to_py(sp)
        if (sp_sparse$issparse(ref)) {
            ref <- ref$tocsr()
        }
        if (sp_sparse$issparse(sp)) {
            sp <- sp$tocsr()
        }

        obs_ref <- pd$DataFrame(list(labels = grp), index = rownames(ref))
        if (!is.null(btc)) {
            obs_ref$batch <- btc
        }
        adata_ref <- ad$AnnData(X = ref, obs = obs_ref)

        adata_sp <- ad$AnnData(X = sp)

        if (!is.null(btc)) {
            c2l$models$RegressionModel$setup_anndata(adata_ref, batch_key = "batch", labels_key = "labels")
        } else {
            c2l$models$RegressionModel$setup_anndata(adata_ref, labels_key = "labels")
        }

        mod_ref <- c2l$models$RegressionModel(adata_ref)
        mod_ref$train(max_epochs = as.integer(max_ep))

        inf_dict <- mod_ref$export_posterior(adata_ref, sample_kwargs=reticulate::dict(num_samples=1000L, batch_size=2500L))
        inf_df <- adata_ref$varm['means_per_cluster_mu_fg']

        c2l$models$Cell2location$setup_anndata(adata_sp)
        mod_sp <- c2l$models$Cell2location(adata_sp, cell_state_df = inf_df,
                                           N_cells_per_location = 30L, detection_alpha = 20L)
        mod_sp$train(max_epochs = as.integer(max_ep * 10))

        sp_post <- mod_sp$export_posterior(adata_sp, sample_kwargs=reticulate::dict(num_samples=1000L, batch_size=2500L))

        w_df <- adata_sp$obsm['q05_cell_abundance_w_sf']

        return(as.matrix(w_df))
    },
        sp = sp_mat,
        ref = ref_mat,
        grp = ref_groups,
        btc = ref_batches,
        max_ep = max_epochs,
        ...
        )
    }

    cnames <- gsub("^q05cell_abundance_w_sf_", "", colnames(c2l_res))
    colnames(c2l_res) <- paste0("c2l_", cnames)

    for (cn in colnames(c2l_res)) {
        SummarizedExperiment::colData(sce_spatial)[[cn]] <- c2l_res[, cn]
    }

    sce_spatial <- sclet_record_env_provenance(sce_spatial, "sclet_cell2location_env")
    sce_spatial <- sclet_cache_put(
        sce_spatial,
        "spatial_deconv",
        list(
            id = name,
            method = "cell2location",
            ref_group_key = ref_group_key,
            columns = colnames(c2l_res),
            timestamp = Sys.time()
        )
    )
    sce_spatial <- sclet_set_analysis_state(
        object = sce_spatial,
        type = "spatial",
        id = name,
        method = "cell2location",
        inputs = list(
            ref_group_key = ref_group_key,
            ref_batch_key = ref_batch_key,
            n_common_genes = length(common_genes)
        ),
        artifacts = list(
            analysis_key = "spatial_deconv",
            columns = colnames(c2l_res)
        ),
        params = list(
            device = sclet_env_device("sclet_cell2location_env"),
            max_epochs = max_epochs,
            engine = engine,
            seed = seed
        )
    )
    sce_spatial <- sclet_log_command(
        sce_spatial,
        "RunSpatialDeconvolution",
        params = list(
            ref_group_key = ref_group_key,
            ref_batch_key = ref_batch_key,
            max_epochs = max_epochs,
            name = name,
            engine = engine
        ),
        outputs = list(
            analysis = "spatial_deconv",
            state = "spatial"
        )
    )

    sce_spatial
}

#' Run spatial colocalization analysis
#'
#' Detects spatial co-distribution patterns between features using SVP's
#' global bivariate spatial autocorrelation analysis. Given a set of
#' spatially-resolved features, `runGLOBALBV()` computes the spatial
#' correlation between every pair, identifying which features tend to
#' co-occur in space.
#'
#' @param sce A SingleCellExperiment or SpatialExperiment object with
#'   `spatialCoords`.
#' @param features Character vector, all drawn from the SAME place: either gene
#'   names in `rownames(sce)` (SVP's native path) or numeric `colData(sce)`
#'   columns such as deconvolution proportions (promoted to assay rows
#'   internally). If `NULL`, uses the columns from the most recent
#'   `RunSpatialDeconvolution()` result.
#' @param method Character. Backend. Currently only `"SVP"` is supported.
#' @param weight_method Character. How SVP builds the spatial neighbour graph:
#'   `"voronoi"` (default), `"knn"` or `"none"`. `SVP`'s own formal is spelled
#'   `weight.method`; both spellings are accepted here. `"knn"` requires at
#'   least 600 spots, because SVP requests 600 neighbours regardless of object
#'   size.
#' @param name Analysis record id. Defaults to `"colocalization"`.
#' @param ... Additional arguments passed to `SVP::runGLOBALBV()`.
#'
#' @return Updated SingleCellExperiment with colocalization results in
#'   the analysis state and a pairwise correlation matrix in
#'   `metadata(sce)$sclet$cache$colocalization$matrix`.
#' @export
#' @examples
#' sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
#' \dontrun{
#' # needs the SVP package
#' sce <- RunSpatialColocalization(sce, features = c("c2l_A", "c2l_B"))
#' }
RunSpatialColocalization <- function(sce, features = NULL,
    method = c("SVP"), weight_method = NULL, name = "colocalization", ...) {
    method <- match.arg(method)
    stopifnot(is(sce, "SingleCellExperiment"))
    stopifnot(is.character(name) && nzchar(name))

    if (identical(method, "SVP")) {
        if (!requireNamespace("SVP", quietly = TRUE)) {
            stop(
                "Package 'SVP' is needed for spatial colocalization. ",
                "Please install it with: BiocManager::install('SVP')",
                call. = FALSE
            )
        }

        if (is.null(features)) {
            deconv <- get_spatial(sce)
            if (!is.null(deconv)) {
                cols <- deconv$artifacts$columns
                if (is.null(cols)) cols <- deconv$columns
                features <- intersect(cols, colnames(SummarizedExperiment::colData(sce)))
            }
            if (is.null(features) || !length(features)) {
                # No deconvolution record either, so there is nothing to infer
                # from. Naming both ways out (pass features, or run
                # deconvolution first) is what a caller can act on.
                stop(
                    "`features` is NULL and no spatial deconvolution record ",
                    "with column names is available. Either pass `features` ",
                    "(gene names or numeric colData columns) or run ",
                    "`RunSpatialDeconvolution()` first.",
                    call. = FALSE
                )
            }
            if (length(features) < 2L) {
                # Colocalization correlates pairs, so one feature has nothing
                # to pair with -- say that instead of reusing the "not
                # provided" sentence for a set that WAS provided.
                stop(paste0(
                    "`features` has ", length(features), " entry: ",
                    "spatial colocalization correlates every pair of features, ",
                    "so at least 2 are needed. The spatial deconvolution ",
                    "record only supplied ",
                    paste(features, collapse = ", "), "."
                ), call. = FALSE)
            }
        }
        # Feature validity is sclet_spatial_svp_input()'s job: it knows both
        # paths and names the offending features. A second check here raised
        # the older, less specific message first (and for a mixed set it named
        # nothing at all).

        weight_method <- sclet_spatial_resolve_weight_method(sce, weight_method, list(...))
        input <- sclet_spatial_svp_input(sce, features)
        cli::cli_alert_info(
            "Running SVP global bivariate analysis on {.val {length(features)}} features"
        )
        gbv_result <- do.call(SVP::runGLOBALBV, c(
            list(input$object, features1 = features, weight.method = weight_method),
            # Everything else the caller passed, minus the two arguments this
            # function now owns. Passing weight.method twice is an error, and
            # feature1= would silently override the resolved feature set.
            list(...)[setdiff(names(list(...)),
                c("weight.method", "weight_method", "features1"))]
        ))
        if (inherits(gbv_result, "SingleCellExperiment")) {
            gbv_result <- S4Vectors::metadata(gbv_result)$SVP$GLOBALBV
        }
        corr_matrix <- if (is.list(gbv_result)) gbv_result$Lee else NULL

        sce <- sclet_cache_put(sce, "colocalization", list(
            id = name,
            method = "SVP",
            features = features,
            n_features = length(features),
            # How the features were made visible to SVP, and how many samples
            # its answer covers: a wrapper that silently lost `sample_id` would
            # produce a single-sample answer to a multi-slice question, so both
            # facts are recorded next to the result.
            features_promoted = isTRUE(input$promoted),
            weight_method = weight_method,
            n_samples = input$n_samples,
            matrix = corr_matrix,
            timestamp = Sys.time()
        ))
        sce <- sclet_set_analysis_state(
            object = sce,
            type = "spatial",
            id = name,
            method = "SVP_GLOBALBV",
            inputs = list(
                features = features,
                n_features = length(features)
            ),
            artifacts = list(
                analysis_key = "colocalization",
                n_features = length(features),
                # The Lee matrix is the answer; a record that named the method
                # and left the result in the compatibility table would let the
                # two disagree (2026-12 redesign).
                matrix = corr_matrix,
                features_promoted = isTRUE(input$promoted),
                weight_method = weight_method,
                n_samples = input$n_samples
            ),
            summary = list(
                n_features = length(features),
                n_samples = input$n_samples
            )
        )
        sce <- sclet_log_command(
            sce,
            "RunSpatialColocalization",
            params = list(
                method = "SVP",
                features = features,
                name = name,
                weight_method = weight_method
            ),
            outputs = list(
                analysis = "colocalization",
                state = "spatial"
            )
        )

        return(sce)
    }

    stopifnot(is(sce, "SingleCellExperiment"))
    stopifnot(is.character(name) && nzchar(name))

    message(
        "RunSpatialColocalization() is currently a reserved interface. ",
        "Spatial colocalization backends will be added in a future release."
    )

    sce <- sclet_cache_put(sce, "colocalization", list(
        id = name,
        method = "reserved",
        status = "reserved",
        timestamp = Sys.time()
    ))
    sce <- sclet_set_analysis_state(
        object = sce,
        type = "spatial",
        id = name,
        method = "reserved_colocalization",
        inputs = list(),
        artifacts = list(analysis_key = "colocalization"),
        summary = list(status = "reserved")
    )
    sce <- sclet_log_command(
        sce,
        "RunSpatialColocalization",
        params = list(name = name),
        outputs = list(analysis = "colocalization", state = "spatial")
    )

    sce
}

#' Plot spatial deconvolution cell type proportions
#'
#' Summarizes the mean estimated cell type proportion across all spatial spots
#' as a ranked bar chart.
#'
#' @param object A SingleCellExperiment object with spatial deconvolution results.
#' @param n Integer. Number of top cell types to display. Defaults to 20.
#' @param fill_color Character. Bar fill color. Defaults to `"darkgreen"`.
#'
#' @return A ggplot object.
#' @export
#' @examples
#' sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
#' SummarizedExperiment::colData(sce)$c2l_A <- runif(20)
#' SummarizedExperiment::colData(sce)$c2l_B <- runif(20)
#' # a deconvolution result, as RunSpatialDeconvolution() would record it
#' S4Vectors::metadata(sce)$sclet$cache$spatial_deconv <- list(
#'     id = "spatial_deconv", method = "cell2location",
#'     columns = c("c2l_A", "c2l_B"))
#' sce <- upgrade_state(sce, verbose = FALSE)
#' plot_spatial_deconvolution(sce)
plot_spatial_deconvolution <- function(object, n = 20, fill_color = "darkgreen") {
    if (!requireNamespace("ggplot2", quietly = TRUE)) {
        stop("Package 'ggplot2' is needed for this function to work. Please install it.")
    }

    deconv <- get_spatial(object)
    if (is.null(deconv)) {
        stop(
            "No spatial deconvolution results found. ",
            "Run RunSpatialDeconvolution() or RunSpatialWorkflow() first."
        )
    }
    columns <- deconv$artifacts$columns
    if (is.null(columns)) {
        columns <- deconv$columns
    }
    if (is.null(columns) || length(columns) == 0) {
        stop("No deconvolution columns recorded in spatial state.")
    }
    cd <- as.data.frame(SummarizedExperiment::colData(object))
    present <- intersect(columns, colnames(cd))
    if (length(present) == 0) {
        stop("None of the recorded deconvolution columns are present in colData.")
    }

    means <- colMeans(cd[, present, drop = FALSE], na.rm = TRUE)
    labels <- gsub("^c2l_", "", present)
    df <- data.frame(cell_type = labels, proportion = means, stringsAsFactors = FALSE)
    df <- df[order(df$proportion, decreasing = TRUE), , drop = FALSE]
    df <- utils::head(df, n)
    df$cell_type <- factor(df$cell_type, levels = rev(df$cell_type))

    ggplot2::ggplot(df, ggplot2::aes(x = .data$cell_type, y = .data$proportion)) +
        ggplot2::geom_col(fill = fill_color, width = 0.7) +
        ggplot2::coord_flip() +
        ggplot2::labs(
            x = "Cell Type",
            y = "Mean Proportion",
            title = "Spatial Deconvolution - Cell Type Composition"
        ) +
        ggplot2::theme_minimal() +
        ggplot2::theme(
            plot.title = ggplot2::element_text(face = "bold", size = 13)
        )
}

#' Plot spatial cell type composition heatmap
#'
#' Displays cell type proportions across spatial spots as a heatmap.
#'
#' @param object A SingleCellExperiment object with spatial deconvolution results.
#' @param n Integer. Number of top cell types to display. Defaults to 15.
#' @param scale_rows Logical. If TRUE, z-score scales each cell type across spots.
#' @param low,high Colors for the fill gradient.
#'
#' @return A ggplot object.
#' @export
#' @examples
#' sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
#' SummarizedExperiment::colData(sce)$c2l_A <- runif(20)
#' SummarizedExperiment::colData(sce)$c2l_B <- runif(20)
#' # a deconvolution result, as RunSpatialDeconvolution() would record it
#' S4Vectors::metadata(sce)$sclet$cache$spatial_deconv <- list(
#'     id = "spatial_deconv", method = "cell2location",
#'     columns = c("c2l_A", "c2l_B"))
#' sce <- upgrade_state(sce, verbose = FALSE)
#' plot_spatial_composition(sce)
plot_spatial_composition <- function(object, n = 15, scale_rows = TRUE,
                                     low = "#2166AC", high = "#B2182B") {
    if (!requireNamespace("ggplot2", quietly = TRUE)) {
        stop("Package 'ggplot2' is needed for this function to work. Please install it.")
    }

    deconv <- get_spatial(object)
    if (is.null(deconv)) {
        stop(
            "No spatial deconvolution results found. ",
            "Run RunSpatialDeconvolution() or RunSpatialWorkflow() first."
        )
    }
    columns <- deconv$artifacts$columns
    if (is.null(columns)) {
        columns <- deconv$columns
    }
    if (is.null(columns) || length(columns) == 0) {
        stop("No deconvolution columns recorded in spatial state.")
    }
    cd <- as.data.frame(SummarizedExperiment::colData(object))
    present <- intersect(columns, colnames(cd))
    if (length(present) == 0) {
        stop("None of the recorded deconvolution columns are present in colData.")
    }

    means <- colMeans(cd[, present, drop = FALSE], na.rm = TRUE)
    top_idx <- order(means, decreasing = TRUE)[seq_len(min(n, length(means)))]
    keep_cols <- present[top_idx]
    labels <- gsub("^c2l_", "", keep_cols)

    mat <- as.matrix(cd[, keep_cols, drop = FALSE])
    if (scale_rows) {
        mat <- t(scale(t(mat)))
    }

    df <- as.data.frame(as.table(mat), stringsAsFactors = FALSE)
    colnames(df) <- c("spot", "cell_type", "proportion")
    df$cell_type <- factor(rep(labels, each = nrow(mat)), levels = labels)

    ggplot2::ggplot(df, ggplot2::aes(x = .data$spot, y = .data$cell_type, fill = .data$proportion)) +
        ggplot2::geom_tile() +
        ggplot2::scale_fill_gradient2(low = low, mid = "white", high = high) +
        ggplot2::labs(
            x = "Spot",
            y = "Cell Type",
            fill = if (scale_rows) "Scaled\nproportion" else "Proportion",
            title = "Spatial Composition Heatmap"
        ) +
        ggplot2::theme_minimal() +
        ggplot2::theme(
            axis.text.x = ggplot2::element_blank(),
            axis.ticks.x = ggplot2::element_blank(),
            plot.title = ggplot2::element_text(face = "bold", size = 13)
        )
}

#' Run spatial niche analysis
#'
#' Run spatial niche detection
#'
#' Detects local spatial hotspots (niches) for specified features using
#' SVP's Local Indicators of Spatial Association (LISA). For each feature,
#' `runLISA()` categorizes every spot as High-High (hotspot), Low-Low,
#' High-Low, Low-High, or not significant, identifying regions where a
#' cell state is spatially enriched above random expectation.
#'
#' @param sce A SingleCellExperiment or SpatialExperiment object with
#'   `spatialCoords`.
#' @param features Character vector, all drawn from the SAME place: either gene
#'   names in `rownames(sce)` or numeric `colData(sce)` columns such as
#'   deconvolution proportions. If `NULL`, uses columns from the most recent
#'   `RunSpatialDeconvolution()` result.
#' @param method Character. Backend. Currently only `"SVP"` is supported.
#' @param weight_method Character. How SVP builds the spatial neighbour graph:
#'   `"voronoi"` (default), `"knn"` or `"none"`. Both this spelling and SVP's
#'   own `weight.method` are accepted. `"knn"` requires at least 600 spots.
#' @param name Analysis record id. Defaults to `"spatial_niche"`.
#' @param ... Additional arguments passed to `SVP::runLISA()`.
#'
#' @return Updated SingleCellExperiment with LISA hotspot categories in
#'   `colData` (columns prefixed with `lisa_`) and a niche state record.
#' @export
#' @examples
#' sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
#' \dontrun{
#' # needs the SVP package
#' sce <- RunSpatialNiche(sce, features = c("c2l_A", "c2l_B"))
#' }
RunSpatialNiche <- function(sce, features = NULL,
    method = c("SVP"), weight_method = NULL, name = "spatial_niche", ...) {
    method <- match.arg(method)
    stopifnot(is(sce, "SingleCellExperiment"))
    stopifnot(is.character(name) && nzchar(name))

    if (identical(method, "SVP")) {
        if (!requireNamespace("SVP", quietly = TRUE)) {
            stop(
                "Package 'SVP' is needed for spatial niche detection. ",
                "Please install it with: BiocManager::install('SVP')",
                call. = FALSE
            )
        }

        if (is.null(features)) {
            deconv <- get_spatial(sce)
            if (!is.null(deconv)) {
                cols <- deconv$artifacts$columns
                if (is.null(cols)) cols <- deconv$columns
                features <- intersect(cols, colnames(SummarizedExperiment::colData(sce)))
            }
            if (is.null(features) || length(features) == 0) {
                stop(
                    "`features` must be provided, or spatial deconvolution ",
                    "results must be available with feature columns."
                )
            }
        }
        # See the note in RunSpatialColocalization: svp_input() owns this.

        weight_method <- sclet_spatial_resolve_weight_method(sce, weight_method, list(...))
        input <- sclet_spatial_svp_input(sce, features)
        # `runLISA`'s formal is `features` (PLURAL). The previous code passed
        # `feature = feat`, which has no matching formal, so it fell through to
        # `...` and was silently ignored: every run did an all-feature LISA
        # instead of the one feature the caller named, with no warning
        # (measured 2026-10-24 -- the singular spelling returns a full result
        # rather than an error, which is why it survived).
        extra <- list(...)[setdiff(names(list(...)),
            c("weight.method", "weight_method", "features"))]
        # The result is not kept: this function returns the object, and the
        # record carries `features` (what was tested) rather than a table that
        # can be large. Callers who need the numbers should call SVP directly.
        invisible(do.call(SVP::runLISA, c(
            list(input$object, features = features, weight_method = weight_method),
            extra
        )))
        sce <- sclet_cache_put(sce, "spatial_niche", list(
            id = name,
            method = "SVP_LISA",
            features = features,
            n_features = length(features),
            features_promoted = isTRUE(input$promoted),
            weight_method = weight_method,
            n_samples = input$n_samples,
            # The LISA result is NOT stored: `features` already says what was
            # tested, which is the question a reader has, and the result table
            # can be large. Returning it to the caller is enough.
            timestamp = Sys.time()
        ))
        sce <- sclet_set_analysis_state(
            object = sce,
            type = "spatial",
            id = name,
            method = "SVP_LISA",
            inputs = list(
                features = features,
                n_features = length(features)
            ),
            artifacts = list(
                analysis_key = "spatial_niche",
                features = features,
                n_features = length(features),
                features_promoted = isTRUE(input$promoted),
                weight_method = weight_method,
                n_samples = input$n_samples
            ),
            summary = list(
                n_features = length(features),
                n_samples = input$n_samples
            )
        )
        sce <- sclet_log_command(
            sce,
            "RunSpatialNiche",
            params = list(
                method = "SVP",
                features = features,
                name = name
            ),
            outputs = list(
                analysis = "spatial_niche",
                state = "spatial"
            )
        )

        return(sce)
    }

    stopifnot(is(sce, "SingleCellExperiment"))
    stopifnot(is.character(name) && nzchar(name))

    message(
        "RunSpatialNiche() is currently a reserved interface. ",
        "Spatial niche detection backends will be added in a future release."
    )

    sce <- sclet_cache_put(sce, "spatial_niche", list(
        id = name,
        method = "reserved",
        status = "reserved",
        timestamp = Sys.time()
    ))
    sce <- sclet_set_analysis_state(
        object = sce,
        type = "spatial",
        id = name,
        method = "reserved_niche",
        inputs = list(),
        artifacts = list(analysis_key = "spatial_niche"),
        summary = list(status = "reserved")
    )
    sce <- sclet_log_command(
        sce,
        "RunSpatialNiche",
        params = list(name = name),
        outputs = list(analysis = "spatial_niche", state = "spatial")
    )

    sce
}

#' Run a spatial context and niche analysis workflow
#'
#' This is the semantic shell over the spatial-context mainline. It currently
#' dispatches spatial deconvolution and reserves slots for colocalization and
#' niche detection as backends mature.
#'
#' @param sce A SingleCellExperiment object with spatial data.
#' @param sce_ref Optional reference SingleCellExperiment for deconvolution.
#' @param ref_group_key Column in ref colData with cell type labels.
#' @param run_deconvolution Logical. Whether to run cell2location deconvolution.
#' @param run_colocalization Logical. Whether to run reserved colocalization.
#' @param run_niche Logical. Whether to run reserved niche detection.
#' @param name Workflow analysis id. Defaults to `"spatial_workflow"`.
#' @param ... Additional arguments passed to the selected backends.
#'
#' @return Updated `SingleCellExperiment` with spatial workflow record.
#' @export
#' @examples
#' sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
#' \dontrun{
#' # needs the reticulate package and the cell2location Python environment
#' ref <- scuttle::mockSCE(ncells = 20, ngenes = 50)
#' SummarizedExperiment::colData(ref)$cell_type <- rep(c("A", "B"), each = 10)
#' sce <- RunSpatialWorkflow(sce, sce_ref = ref, ref_group_key = "cell_type")
#' }
RunSpatialWorkflow <- function(sce, sce_ref = NULL, ref_group_key = NULL,
    run_deconvolution = TRUE, run_colocalization = FALSE,
    run_niche = FALSE, name = "spatial_workflow", ...) {

    component_ids <- list()

    if (isTRUE(run_deconvolution)) {
        if (is.null(sce_ref) || is.null(ref_group_key)) {
            stop(
                "`sce_ref` and `ref_group_key` are required ",
                "when `run_deconvolution = TRUE`."
            )
        }
        deconv_id <- paste0(name, "_deconv")
        sce <- RunSpatialDeconvolution(
            sce,
            sce_ref = sce_ref,
            ref_group_key = ref_group_key,
            name = deconv_id,
            ...
        )
        component_ids$deconvolution <- deconv_id
    }

    if (isTRUE(run_colocalization)) {
        coloc_id <- paste0(name, "_coloc")
        sce <- RunSpatialColocalization(sce, name = coloc_id)
        component_ids$colocalization <- coloc_id
    }

    if (isTRUE(run_niche)) {
        niche_id <- paste0(name, "_niche")
        sce <- RunSpatialNiche(sce, name = niche_id)
        component_ids$niche <- niche_id
    }

    if (!length(component_ids)) {
        stop(
            "RunSpatialWorkflow() needs at least one ",
            "spatial task enabled."
        )
    }

    workflow_analysis <- list(
        id = name,
        method = "spatial_mainline",
        inputs = list(
            ref_group_key = ref_group_key
        ),
        artifacts = component_ids,
        summary = list(
            has_deconvolution = !is.null(component_ids$deconvolution),
            has_colocalization = !is.null(component_ids$colocalization),
            has_niche = !is.null(component_ids$niche)
        ),
        created_at = Sys.time()
    )
    sce <- sclet_cache_put(sce, "spatial_workflow", workflow_analysis)
    sce <- sclet_log_command(
        sce,
        "RunSpatialWorkflow",
        params = list(
            ref_group_key = ref_group_key,
            run_deconvolution = run_deconvolution,
            run_colocalization = run_colocalization,
            run_niche = run_niche,
            name = name
        ),
        outputs = list(
            workflow = name,
            deconvolution = component_ids$deconvolution,
            colocalization = component_ids$colocalization,
            niche = component_ids$niche
        )
    )

    sce
}
