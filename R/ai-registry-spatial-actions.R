# sclet_ai_registry_spatial_actions(): EXECUTING spatial actions.
#
# Separate from `ai-registry-spatial-multimodal.R` on purpose: that file is the
# read-only catalog (readiness / evidence summaries / comparisons, none of them
# mutating). Mixing a mutating action in would destroy the property that a test
# asserts about that group. `include = "spatial"` now yields both.
#
# Internal: called by AIDefaultExecutionRegistry() in ai-execution.R.
sclet_ai_registry_spatial_actions <- function(object, include) {
    actions <- list()

    # ---- cell2location deconvolution --------------------------------------
    #
    # Needs a SECOND object (the scRNA-seq reference), which a planner cannot
    # supply: `planner_visible = FALSE`, driver path only. The spatial object keeps
    # its identity; this action does not replace it.
    if ("spatial" %in% include) {
    actions <- c(actions, list(
        run_spatial_deconvolution = AIAction(
            name = "run_spatial_deconvolution",
            description = paste(
                "Estimate per-spot cell-type abundance with cell2location against a",
                "scRNA-seq reference SingleCellExperiment, registering one bounded",
                "evidence node (common genes, abundance columns, spot count). The",
                "reference and the reference's group column are supplied by the caller;",
                "this action never chooses a reference. It runs a Python model through",
                "basilisk and it is computationally intensive."
            ),
            handler = function(object, params) {
                name <- params$name %||% "spatial_deconv"
                args <- list(
                    sce_spatial = object,
                    sce_ref = params$sce_ref,
                    ref_group_key = params$ref_group_key,
                    name = name
                )
                if (!is.null(params$ref_batch_key)) args$ref_batch_key <- params$ref_batch_key
                if (!is.null(params$max_epochs)) args$max_epochs <- as.integer(params$max_epochs)
                result <- do.call(RunSpatialDeconvolution, args)
                record <- sclet_ai_mainline_record(result, "spatial", name,
                    "run_spatial_deconvolution")
                columns <- record$artifacts$columns %||% character()
                sclet_ai_record_mainline_evidence(
                    result,
                    list(
                        id = paste0("ev:spatial_deconv_", sclet_ai_evidence_id_token(name)),
                        kind = "deterministic_summary",
                        claim_level = "measured",
                        values = list(
                            n_common_genes = sclet_ai_require_number(record$inputs,
                                "n_common_genes", "the spatial deconvolution record's inputs"),
                            n_columns = length(columns),
                            n_cells = ncol(result)
                        )
                    ),
                    source = name
                )
            },
            input_schema = list(
                sce_ref = list(type = "object", required = TRUE),
                ref_group_key = list(type = "character", required = TRUE),
                ref_batch_key = "character",
                max_epochs = "integer",
                name = "character"
            ),
            prerequisites = function(object, params, planned = NULL) {
                if (!base::requireNamespace("basilisk", quietly = TRUE)) {
                    return("optional_package_missing: basilisk is required for run_spatial_deconvolution (the Python environment)")
                }
                if (!inherits(params$sce_ref, "SingleCellExperiment")) {
                    return("reference_missing: run_spatial_deconvolution needs `sce_ref`, a scRNA-seq reference SingleCellExperiment")
                }
                for (side in c("spatial", "reference")) {
                    target <- if (identical(side, "spatial")) object else params$sce_ref
                    if (!"counts" %in% SummarizedExperiment::assayNames(target)) {
                        return(paste0(
                            "counts_assay_missing: run_spatial_deconvolution needs a 'counts' assay in the ",
                            side, " object"
                        ))
                    }
                }
                key <- params$ref_group_key
                if (is.null(key) || !is.character(key) || length(key) != 1L ||
                    !key %in% colnames(SummarizedExperiment::colData(params$sce_ref))) {
                    return(paste0(
                        "reference_group_missing: `ref_group_key` must name a colData column of the reference carrying cell types; available: ",
                        paste(colnames(SummarizedExperiment::colData(params$sce_ref)),
                            collapse = ", ")
                    ))
                }
                if (!length(intersect(rownames(object), rownames(params$sce_ref)))) {
                    return("no_common_genes: the spatial and reference objects share no gene identifiers")
                }
                TRUE
            },
            returns = "sce",
            output_schema = list(
                required_states = list(spatial = "any", ai_evidence = "any"),
                note = paste(
                    "Per-spot abundances land in colData. The evidence node carries",
                    "counts of common genes and columns, never an abundance value."
                )
            ),
            allowed_state_types = c("spatial", "ai_evidence"),
            estimated_cost = "high",
            idempotent = FALSE,
            planner_visible = FALSE
        )
    ))
    }

    # ---- colocalization and niche (SVP) ------------------------------------
    #
    # Both are `planner_visible = FALSE`: `features` is the user's modelling
    # choice (which cell-type proportions to test against each other), and a
    # model must not invent it. They are also cheap relative to deconvolution
    # -- pure R, seconds -- which is why the cost is "medium".
    #
    # The evidence is `associated`, not `measured`: SVP's Lee statistic is a
    # permutation statistic (its own default `permutation = 100`), so the node
    # reports how the number was produced (permutation count, weight method,
    # spot count) instead of presenting a p-value as a measurement. The Lee
    # matrix itself stays in the analysis record, not in the node: evidence
    # values admit numbers and logicals, never matrices.
    if ("spatial" %in% include) {
    actions <- c(actions, list(
        run_spatial_colocalization = AIAction(
            name = "run_spatial_colocalization",
            description = paste(
                "Test pairwise spatial co-distribution of features with SVP's global",
                "bivariate statistic, registering one bounded evidence node (feature",
                "count, spot count, sample count, permutation count). Features may be",
                "genes (assay rows) or numeric colData columns such as deconvolution",
                "proportions; the caller chooses which, and this action never picks a",
                "feature set. The statistic is a permutation statistic, so the",
                "evidence is a spatial association, not a measurement."
            ),
            handler = function(object, params) {
                name <- params$name %||% "colocalization"
                args <- list(
                    sce = object,
                    features = params$features,
                    name = name
                )
                if (!is.null(params$weight_method)) args$weight.method <- params$weight_method
                if (!is.null(params$permutation)) args$permutation <- as.integer(params$permutation)
                result <- do.call(RunSpatialColocalization, args)
                record <- sclet_ai_mainline_record(result, "spatial", name,
                    "run_spatial_colocalization")
                sclet_ai_record_mainline_evidence(
                    result,
                    list(
                        id = paste0("ev:spatial_coloc_",
                            sclet_ai_evidence_id_token(name)),
                        kind = "deterministic_summary",
                        claim_level = "associated",
                        # The record nests counts under `summary` and the
                        # promotion flag under `artifacts`; reading them off the
                        # top level yields NA and a silent zero (measured).
                        values = list(
                            n_features = sclet_ai_require_number(record$summary,
                                "n_features", "the colocalization record's summary"),
                            n_spots = as.integer(ncol(result)),
                            n_samples = sclet_ai_require_number(record$summary,
                                "n_samples", "the colocalization record's summary"),
                            # Absent when the caller did not set it and the
                            # engine's own default ran: a legitimate NA,
                            # declared `optional` below.
                            permutation = sclet_ai_mainline_number(params$permutation),
                            features_promoted = isTRUE(record$artifacts$features_promoted)
                        )
                    ),
                    source = name,
                    optional = "permutation"
                )
            },
            input_schema = list(
                features = list(type = "character_vector", required = TRUE),
                weight_method = "character",
                permutation = "integer",
                name = "character"
            ),
            prerequisites = function(object, params, planned = NULL) {
                gate <- sclet_ai_spatial_svp_gate(object, params)
                if (!isTRUE(gate)) return(gate)
                if (length(params$features %||% character()) < 2L) {
                    return(paste(
                        "features_insufficient: run_spatial_colocalization needs at",
                        "least two features to correlate; got",
                        length(params$features %||% character())
                    ))
                }
                TRUE
            },
            returns = "sce",
            output_schema = list(
                required_states = list(spatial = "any", ai_evidence = "any"),
                note = paste(
                    "The Lee matrix lands in the colocalization analysis record;",
                    "the evidence node carries counts, never the matrix."
                )
            ),
            allowed_state_types = c("spatial", "ai_evidence"),
            estimated_cost = "medium",
            idempotent = FALSE,
            planner_visible = FALSE
        ),
        run_spatial_niche = AIAction(
            name = "run_spatial_niche",
            description = paste(
                "Detect spatial niches for the requested features with SVP's LISA,",
                "registering one bounded evidence node (feature count, spot count,",
                "sample count). Features may be genes or numeric colData columns such",
                "as deconvolution proportions; the caller chooses which. The result",
                "is a local spatial association per feature, not a cluster label."
            ),
            handler = function(object, params) {
                name <- params$name %||% "spatial_niche"
                args <- list(sce = object, features = params$features, name = name)
                if (!is.null(params$weight_method)) args$weight.method <- params$weight_method
                result <- do.call(RunSpatialNiche, args)
                record <- sclet_ai_mainline_record(result, "spatial", name,
                    "run_spatial_niche")
                sclet_ai_record_mainline_evidence(
                    result,
                    list(
                        id = paste0("ev:spatial_niche_",
                            sclet_ai_evidence_id_token(name)),
                        kind = "deterministic_summary",
                        claim_level = "associated",
                        values = list(
                            n_features = sclet_ai_require_number(record$summary,
                                "n_features", "the niche record's summary"),
                            n_spots = as.integer(ncol(result)),
                            n_samples = sclet_ai_require_number(record$summary,
                                "n_samples", "the niche record's summary"),
                            features_promoted = isTRUE(record$artifacts$features_promoted)
                        )
                    ),
                    source = name
                )
            },
            input_schema = list(
                features = list(type = "character_vector", required = TRUE),
                weight_method = "character",
                name = "character"
            ),
            prerequisites = function(object, params, planned = NULL) {
                gate <- sclet_ai_spatial_svp_gate(object, params)
                if (!isTRUE(gate)) return(gate)
                if (!length(params$features %||% character())) {
                    return(paste(
                        "features_missing: run_spatial_niche needs `features`,",
                        "one or more genes or numeric colData columns"
                    ))
                }
                TRUE
            },
            returns = "sce",
            output_schema = list(
                required_states = list(spatial = "any", ai_evidence = "any"),
                note = paste(
                    "LISA results land in the spatial_niche analysis record; the",
                    "evidence node carries counts."
                )
            ),
            allowed_state_types = c("spatial", "ai_evidence"),
            estimated_cost = "medium",
            idempotent = FALSE,
            planner_visible = FALSE
        )
    ))
    }

    actions
}

# The gates both SVP actions share. Each one names the missing input rather
# than the action, per the convention the mainline actions established.
sclet_ai_spatial_svp_gate <- function(object, params) {
    if (!base::requireNamespace("SVP", quietly = TRUE)) {
        return("optional_package_missing: SVP is required for spatial colocalization and niche detection")
    }
    coords <- sclet_spatial_coords(object)
    has_logcounts <- "logcounts" %in% SummarizedExperiment::assayNames(object)
    if (is.null(coords)) {
        # Without coordinates SVP cannot build a neighbour graph at all, on
        # either path. Say what to add instead of letting SVP abort.
        return(paste(
            "spatial_coords_missing: the object carries no `spatialCoords`",
            "(and no spatial/UMAP/TSNE reduction), so SVP has nothing to build",
            "a neighbour graph from"
        ))
    }
    features <- params$features %||% character()
    if (!length(features)) {
        return(paste(
            "features_missing: name at least one gene (a rownames entry) or one",
            "numeric colData column such as a deconvolution proportion"
        ))
    }
    coldata <- SummarizedExperiment::colData(object)
    in_rows <- features %in% rownames(object)
    in_cols <- features %in% colnames(coldata)
    # These three refusals mirror what the callee raises, moved forward to
    # validation so a plan is refused before any run: a billed planning round
    # spent on a feature set that cannot work is waste, and a gate is the
    # documented place to name the missing input.
    if (any(in_rows) && any(in_cols)) {
        return(paste0(
            "features_mixed_sources: features must all come from the same place; ",
            sum(in_rows), " are genes (assay rows) and ", sum(in_cols),
            " are colData columns. Pass genes only, or numeric colData columns only"
        ))
    }
    unknown <- features[!in_rows & !in_cols]
    if (length(unknown)) {
        return(paste0(
            "features_not_found: not in rownames() or colData(): ",
            paste(unknown, collapse = ", ")
        ))
    }
    if (length(in_cols)) {
        numeric_features <- vapply(features, function(f) {
            values <- coldata[[f]]
            is.numeric(values) && !is.logical(values)
        }, logical(1))
        if (!all(numeric_features)) {
            return(paste0(
                "features_not_numeric: colData features must be numeric to be ",
                "tested spatially; not numeric: ",
                paste(features[!numeric_features], collapse = ", ")
            ))
        }
    }
    if (length(features) && all(in_rows) && !has_logcounts) {
        # SVP's native path indexes a `logcounts` assay by name; a gene feature
        # set on an object without one cannot be served.
        return(paste(
            "logcounts_assay_missing: `features` are genes (assay rows), and",
            "SVP reads a `logcounts` assay; normalise the object first, or",
            "request features held as numeric colData columns"
        ))
    }
    TRUE
}
