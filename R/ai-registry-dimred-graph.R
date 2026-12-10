# sclet_ai_registry_dimred_graph(): built-in AI actions for dimensional reduction and the neighbour graph.
#
# Split out of AIDefaultExecutionRegistry() as a pure move: the action
# definitions below are unchanged from the original registry body. Nothing
# was reworded, reordered or re-parameterised.
# Two groups, one file: they are the PCA/UMAP-then-neighbours pair, and the
#   registry emits dimred before graph in this order.
#
# Internal: called by AIDefaultExecutionRegistry() in ai-execution.R, never
# exported. `include` is already validated and normalised by the caller, and
# each block keeps its original `%in% include` guard, so group selection
# (including the composite confirm_design predicate) behaves as before.

# A two-element, non-consecutive `dims` is almost certainly a RANGE written as
# its endpoints.
#
# Measured 2026-11-27 on a real model: two of three plans for "cluster the cells
# and find markers" wrote `dims = [1, 30]` for find_neighbors. The plan validated,
# the step completed, and the graph was built on PC 1 and PC 30 -- two columns of
# the reduction, not thirty -- with nothing anywhere saying so. A string such as
# "1:30" is expanded by `sclet_ai_vector_param()`; a numeric pair is taken
# literally, and nobody wants a neighbour graph on PC 1 and PC 30. The engine does
# not guess which was meant (it never infers what a plan "really" asked for): it
# refuses, and says how to write each reading. Consecutive pairs (`c(1, 2)`) and
# anything longer than two are unaffected.
sclet_ai_dims_range_problem <- function(dims) {
    if (is.null(dims) || length(dims) != 2L || anyNA(dims)) {
        return(NULL)
    }
    if (dims[[2L]] - dims[[1L]] <= 1L) {
        return(NULL)
    }
    paste0(
        "dims = [", dims[[1L]], ", ", dims[[2L]], "] is two dimensions (",
        dims[[1L]], " and ", dims[[2L]], "), not the range ", dims[[1L]], ":",
        dims[[2L]], ". For the range write \"", dims[[1L]], ":", dims[[2L]],
        "\" or list every dimension; to use exactly these two, pick ",
        "consecutive ones"
    )
}

sclet_ai_registry_dimred_graph <- function(object, include) {
    actions <- list()
    # Blocks are mutually exclusive by construction, so appending to an
    # initially empty list reproduces the old `actions <- c(actions, ...)`
    # and keeps registry order identical.
    if ("dimred" %in% include) {
    actions <- c(actions, list(
        run_pca = AIAction(
            name = "run_pca",
            description = "Compute and register a PCA reduction.",
            handler = function(object, params) RunPCA(
                object,
                subset_row = sclet_ai_gene_selector(
                    object,
                    sclet_ai_resolve_deferred_selector(object, params$subset_row, "subset_row"),
                    arg = "subset_row"
                ),
                exprs_values = params$exprs_values %||% NULL,
                layer = params$layer %||% NULL,
                # The action's schema keeps `ncomponents`; the function's
                # canonical spelling is `n_pcs`.
                n_pcs = params$ncomponents %||% 50
            ),
            input_schema = list(
                subset_row = "character_vector",
                exprs_values = "character",
                layer = "character",
                ncomponents = "integer"
            ),
            prerequisites = function(object, params, planned = NULL) {
                available <- planned$assays %||% SummarizedExperiment::assayNames(object)
                source <- params$exprs_values %||% params$layer %||%
                    planned$active_assay %||% tryCatch(DefaultLayer(object), error = function(e) NULL)
                if (!is.null(source) && !source %in% available) {
                    return(paste0("PCA source assay/layer is not available: ", source))
                }
                if (!length(available)) return("at least one assay is required")
                if (sclet_ai_is_deferred_gene_selector(params$subset_row)) {
                    return(TRUE)
                }
                sclet_ai_selector_problem(object, params$subset_row, "subset_row")
            },
            returns = "sce",
            output_schema = list(
                reduction = "PCA",
                required_reductions = "PCA",
                required_states = list(reduction = "pca"),
                active_reduction = "PCA"
            ),
            allowed_state_types = "reduction",
            estimated_cost = "medium",
            idempotent = TRUE
        ),
        run_umap = AIAction(
            name = "run_umap",
            description = "Compute and register a UMAP reduction from an existing reduction.",
            handler = function(object, params) RunUMAP(
                object,
                dims = if (is.null(params$dims)) NULL else sclet_ai_vector_param(params$dims, "integer"),
                reduction = params$reduction %||% NULL,
                layer = params$layer %||% NULL
            ),
            input_schema = list(
                dims = "integer_vector",
                reduction = "character",
                layer = "character"
            ),
            prerequisites = function(object, params, planned = NULL) {
                reduction <- params$reduction %||% planned$active_reduction %||% DefaultReduction(object)
                # Scalar guard first: `${step_N.output.<field>}` naming a
                # multi-valued schema key resolves (after projection) to a
                # vector, and `!reduction %in% available` on length > 1
                # raises a bare condition error instead of returning a
                # validation message. Found 2026-10-14 via the integration
                # benchmark (a plan referencing run_integration's
                # three-value allowed_reductions).
                if (length(reduction) > 1L || (!is.null(reduction) && !is.character(reduction))) {
                    return("reduction_invalid: reduction must be a single reduction name")
                }
                available <- planned$reductions %||% SingleCellExperiment::reducedDimNames(object)
                if (is.null(reduction) || !reduction %in% available) {
                    return("reduction_missing: a valid source reduction is required; run run_pca first")
                }
                range_problem <- sclet_ai_dims_range_problem(
                    if (is.null(params$dims)) NULL else sclet_ai_vector_param(params$dims, "integer"))
                if (!is.null(range_problem)) {
                    return(paste0("dims_range_ambiguous: ", range_problem))
                }
                TRUE
            },
            returns = "sce",
            output_schema = list(
                reduction = "UMAP",
                required_reductions = "UMAP",
                required_states = list(reduction = "umap"),
                active_reduction = "UMAP"
            ),
            allowed_state_types = "reduction",
            estimated_cost = "medium",
            idempotent = TRUE
        ),
        run_diffusion_map = AIAction(
            name = "run_diffusion_map",
            description = paste(
                "Compute a diffusion map from an existing reduction and register it",
                "as the `DM` reduction. Diffusion maps preserve global manifold",
                "distances, which is useful when a trajectory continues past the ends",
                "of a UMAP projection; it is an alternative view, not a replacement",
                "for PCA or UMAP."
            ),
            handler = function(object, params) RunDiffusionMap(
                object,
                # The action's public parameter stays `n_components` (plans and
                # older objects use it); the function's canonical spelling is
                # `n_pcs`, so bridge here rather than warning on every plan.
                n_pcs = params$n_components %||% 50L,
                reduction = params$reduction %||% NULL
            ),
            input_schema = list(
                n_components = "integer",
                reduction = "character"
            ),
            prerequisites = function(object, params, planned = NULL) {
                if (!base::requireNamespace("destiny", quietly = TRUE)) {
                    return("optional_package_missing: destiny is required for run_diffusion_map")
                }
                reduction <- params$reduction %||% planned$active_reduction %||%
                    DefaultReduction(object)
                # Same scalar guard as run_umap: a projected multi-valued schema
                # key arrives as a vector and makes `%in%` raise a bare
                # condition error instead of returning a validation message.
                if (length(reduction) > 1L ||
                    (!is.null(reduction) && !is.character(reduction))) {
                    return("reduction_invalid: reduction must be a single reduction name")
                }
                available <- planned$reductions %||%
                    SingleCellExperiment::reducedDimNames(object)
                if (is.null(reduction) || !reduction %in% available) {
                    return(paste(
                        "reduction_missing: a valid source reduction is required; run run_pca first.",
                        "Available:", paste(available, collapse = ", ")
                    ))
                }
                TRUE
            },
            returns = "sce",
            output_schema = list(
                reduction = "DM",
                required_reductions = "DM",
                active_reduction = "DM",
                note = paste(
                    "The DM reduction is written and made active. No state record",
                    "type is registered for it: RunDiffusionMap() logs the command",
                    "and sets the active reduction, but writes no analysis record,",
                    "so no evidence node is produced here either."
                )
            ),
            allowed_state_types = "reduction",
            estimated_cost = "low",
            idempotent = TRUE,
            # Driver-only: a diffusion map is an alternative view of the same
            # manifold, and whether to use it instead of UMAP is the user's
            # call, not something to offer the planner as a step it may pick.
            planner_visible = FALSE
        )
    ))
    }

    if ("graph" %in% include) {
    actions <- c(actions, list(
        find_neighbors = AIAction(
            name = "find_neighbors",
            description = "Build and register a KNN/SNN graph from a reduction.",
            handler = function(object, params) FindNeighbors(
                object,
                dims = sclet_ai_vector_param(params$dims, "integer"),
                reduction = params$reduction %||% NULL,
                k = params$k %||% 10,
                snn_type = params$snn_type %||% "jaccard"
            ),
            input_schema = list(
                dims = list(type = "integer_vector", required = TRUE),
                reduction = "character",
                k = "integer",
                # Exposed so a plan can say which weighting it used: the type is
                # recorded in the graph record, and "rank" reproduces a graph
                # built before the default changed (see ?FindNeighbors).
                snn_type = "character"
            ),
            prerequisites = function(object, params, planned = NULL) {
                reduction <- params$reduction %||% planned$active_reduction %||% DefaultReduction(object) %||% "PCA"
                # Same scalar guard as run_umap: a projected multi-valued
                # reference arrives as a vector and made the %in% test
                # below raise "condition has length > 1" (measured
                # 2026-10-14 via the integration benchmark).
                if (length(reduction) > 1L || !is.character(reduction)) {
                    return("reduction_invalid: reduction must be a single reduction name")
                }
                available <- planned$reductions %||% SingleCellExperiment::reducedDimNames(object)
                if (!reduction %in% available) {
                    return(paste0("reduction_missing: reduction is not available: ", reduction))
                }
                dims <- if (is.null(params$dims)) NULL else sclet_ai_vector_param(params$dims, "integer")
                # When the reduction is only PLANNED (registered by an
                # upstream step, e.g. HARMONY from run_integration), the
                # object does not carry it yet and neither does
                # `planned$reduction_dims` -- and `[[` on a missing name
                # THROWS rather than returning NULL, so even the `%||%`
                # fallback could not save it (the `invalid subscript 'type'`
                # error was from inside reducedDim after the first throw was
                # bypassed; both layers must be guarded). The third layer of
                # the same deferred-projection gap found 2026-10-14. Skip
                # the upper bound when the dimension count is not knowable
                # at planning time; execution stays the authority.
                rd <- planned$reduction_dims
                max_dim <- if (!is.null(rd) && reduction %in% names(rd)) {
                    rd[[reduction]]
                } else {
                    tryCatch(ncol(SingleCellExperiment::reducedDim(object, reduction)),
                        error = function(e) NULL)
                }
                if (is.null(dims)) {
                    return("dims_missing: dims must be within the selected reduction; supply them, e.g. 1:20")
                }
                if (any(dims < 1L) || (!is.null(max_dim) && any(dims > max_dim))) {
                    return(paste0("dims_out_of_range: dims must be within the selected reduction",
                        if (!is.null(max_dim)) paste0(" (1..", max_dim, ")") else ""))
                }
                range_problem <- sclet_ai_dims_range_problem(dims)
                if (!is.null(range_problem)) {
                    return(paste0("dims_range_ambiguous: ", range_problem))
                }
                TRUE
            },
            returns = "sce",
            output_schema = list(
                graph = "knn_graph",
                active_graph = "knn_graph",
                required_graphs = "knn_graph",
                required_states = list(graph = "knn_graph")
            ),
            allowed_state_types = "graph",
            estimated_cost = "medium",
            idempotent = TRUE
        )
    ))
    }

    actions
}
