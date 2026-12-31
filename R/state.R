sclet_state_template <- function() {
    list(
        schema_version = "0.1.3",
        active = list(),
        layers = list(),
        states = list(
            active = list(),
            records = list()
        ),
        features = list(),
        graphs = list(),
        cache = list(),
        commands = list(),
        # What produced this object: the package, R and the backends whose
        # numbers are in the records. Written once, on the first state write,
        # because a record that cannot say which version produced it cannot be
        # reproduced: a reviewer asked "which pySCENIC" of a record that named
        # only `method = "pySCENIC"` (2026-12-04).
        runtime = NULL
    )
}

# The versions a reader needs: this package, R, the platform, and the packages
# whose output is stored on the object. Cheap to compute and written once.
sclet_runtime_provenance <- function() {
    version_of <- function(pkg) {
        if (!requireNamespace(pkg, quietly = TRUE)) return(NA_character_)
        as.character(utils::packageVersion(pkg))
    }
    list(
        sclet = version_of("sclet"),
        R = paste(R.version$major, R.version$minor, sep = "."),
        platform = R.version$platform,
        deps = stats::setNames(
            vapply(c("SingleCellExperiment", "SummarizedExperiment", "scuttle", "scater",
                "bluster", "igraph", "presto", "scran", "pywork"),
                version_of, character(1)),
            c("SingleCellExperiment", "SummarizedExperiment", "scuttle", "scater",
                "bluster", "igraph", "presto", "scran", "pywork")
        ),
        recorded_at = Sys.time()
    )
}

# Write the runtime block unless one is already there. A different version
# arriving later (an upgrade mid-session) is kept in `runtime_history` rather
# than overwriting what earlier records were produced with.
sclet_record_runtime <- function(object) {
    object <- sclet_init_state(object)
    md <- S4Vectors::metadata(object)
    state <- sclet_get_state(object)
    if (is.null(state$runtime)) {
        state$runtime <- sclet_runtime_provenance()
        md$sclet <- state
        S4Vectors::metadata(object) <- md
    }
    object
}

sclet_modify_list <- function(x, val) {
    if (!is.list(x) || !is.list(val)) {
        return(val)
    }
    vnames <- names(val)
    vnames <- vnames[nzchar(vnames)]
    for (v in vnames) {
        xv <- x[[v]]
        vv <- val[[v]]
        if (is.list(xv) && is.list(vv) && 
            (is.null(class(xv)) || identical(class(xv), "list")) &&
            (is.null(class(vv)) || identical(class(vv), "list"))) {
            x[[v]] <- sclet_modify_list(xv, vv)
        } else {
            x[[v]] <- vv
        }
    }
    x
}

sclet_merge_state <- function(base, override = NULL) {
    if (is.null(override)) {
        return(base)
    }
    merged <- sclet_modify_list(base, override)
    if (!is.null(override$commands)) {
        merged$commands <- override$commands
    }
    merged
}

sclet_default_command_outputs <- function(command) {
    switch(
        command,
        NormalizeData = list(assay = "logcounts"),
        FindVariableFeatures = list(feature_set = "hvg"),
        ScaleData = list(assay = "scaled"),
        RunPCA = list(reduction = "PCA"),
        runPCA = list(reduction = "PCA"),
        RunUMAP = list(reduction = "UMAP"),
        FindNeighbors = list(graph = "knn_graph"),
        FindClusters = list(ident = "colLabels"),
        RunSingleR = list(analysis = "annotation", state = "annotation"),
        RunSlingshot = list(analysis = "trajectory"),
        RunSlingshot_trajectory = list(analysis = "trajectory"),
        RunVelocity = list(analysis = "velocity", state = "velocity"),
        RunRegVelo = list(analysis = "velocity", state = "velocity"),
        RunCellRank = list(analysis = "cellrank", state = "trajectory"),
        RunCellFate = list(analysis = "cellrank", state = "trajectory"),
        RunSuperCell = list(analysis = "supercell"),
        RunMilo = list(analysis = "milo"),
        runMilo = list(analysis = "milo"),
        RunCellChat = list(analysis = "cellchat"),
        BatchRemover = list(analysis = "batch", layer = "corrected", state = "integration"),
        RunPerturbationPriority = list(analysis = "augur", state = "priority"),
        RunRareCellDetection = list(analysis = "rare_cells", state = "rare_cells"),
        RunSpatialDeconvolution = list(analysis = "spatial_deconv", state = "spatial"),
        list()
    )
}

sclet_init_state <- function(object) {
    md <- S4Vectors::metadata(object)
    if (is.null(md$sclet)) {
        md$sclet <- sclet_state_template()
        S4Vectors::metadata(object) <- md
    }
    # Every write path goes through here, so this is where the object learns
    # which package, R and backends it came from -- once.
    if (is.null(sclet_get_state(object)$runtime)) {
        md <- S4Vectors::metadata(object)
        state <- md$sclet
        state$runtime <- sclet_runtime_provenance()
        md$sclet <- state
        S4Vectors::metadata(object) <- md
    }
    object
}

sclet_get_state <- function(object) {
    md <- S4Vectors::metadata(object)
    state <- md$sclet
    if (is.null(state)) {
        return(sclet_state_template())
    }
    state <- sclet_merge_state(sclet_state_template(), state)
    # Objects written before the 2026-12 rename keep the flat result table
    # under `analyses`; the current name is `cache`. Fold it in here so every
    # reader (and `upgrade_state()`) sees one table, then drop the legacy key
    # so nothing writes to it again. Entries already in `cache` win.
    if (!is.null(state$analyses)) {
        if (is.null(state$cache)) {
            state$cache <- state$analyses
            state$analyses <- NULL
        } else if (is.list(state$analyses) && is.list(state$cache) &&
                   !is.null(names(state$analyses))) {
            missing_keys <- setdiff(names(state$analyses), names(state$cache))
            if (length(missing_keys)) {
                state$cache[missing_keys] <- state$analyses[missing_keys]
            }
            state$analyses <- NULL
        }
        # Unnamed or non-list legacy content cannot be merged by key; leave it
        # under `analyses` rather than dropping it silently.
    }
    state
}

sclet_set_state <- function(object, state) {
    md <- S4Vectors::metadata(object)
    md$sclet <- sclet_merge_state(sclet_state_template(), state)
    S4Vectors::metadata(object) <- md
    object
}

sclet_restore_state <- function(object, previous_state = NULL) {
    md <- S4Vectors::metadata(object)
    current_state <- md$sclet
    if (is.null(previous_state)) {
        previous_state <- sclet_state_template()
    }
    if (is.null(current_state)) {
        current_state <- list()
    }
    md$sclet <- sclet_merge_state(sclet_state_template(), sclet_merge_state(previous_state, current_state))
    S4Vectors::metadata(object) <- md
    object
}

sclet_internal_metadata_keys <- function() {
    c(
        "sclet",
        "hvgcols",
        "hvgmethod",
        "nVariableFeatures",
        "knn_graph",
        "slingshot_info",
        "milo_results",
        "SuperCell",
        "batch_correction"
    )
}

sclet_strip_internal_metadata <- function(metadata) {
    if (is.null(metadata) || length(metadata) == 0) {
        return(list())
    }
    metadata[setdiff(names(metadata), sclet_internal_metadata_keys())]
}

sclet_merge_external_metadata <- function(...) {
    inputs <- list(...)
    merged <- list()
    for (x in inputs) {
        if (inherits(x, "SingleCellExperiment")) {
            x <- S4Vectors::metadata(x)
        }
        merged <- sclet_modify_list(merged, sclet_strip_internal_metadata(x))
    }
    merged
}

sclet_rebuild_internal_state <- function(object, hvg = NULL, commands = NULL, active_assay = NULL) {
    external_metadata <- sclet_strip_internal_metadata(S4Vectors::metadata(object))
    state <- sclet_state_template()
    if (!is.null(hvg)) {
        state$features$hvg <- hvg
    }
    if (!is.null(commands)) {
        state$commands <- commands
    }
    if (!is.null(active_assay) && active_assay %in% SummarizedExperiment::assayNames(object)) {
        state$active$assay <- active_assay
    }
    external_metadata$sclet <- state
    S4Vectors::metadata(object) <- external_metadata
    object
}

sclet_set_active_reduction <- function(object, reduction) {
    object <- sclet_init_state(object)
    md <- S4Vectors::metadata(object)
    state <- sclet_get_state(object)
    state$active$reduction <- reduction
    md$sclet <- state
    S4Vectors::metadata(object) <- md
    object
}

sclet_set_active_assay <- function(object, assay) {
    object <- sclet_init_state(object)
    md <- S4Vectors::metadata(object)
    state <- sclet_get_state(object)
    state$active$assay <- assay
    md$sclet <- state
    S4Vectors::metadata(object) <- md
    object
}

sclet_get_active_assay <- function(object) {
    state <- sclet_get_state(object)
    assay <- state$active$assay
    if (!is.null(assay)) {
        return(assay)
    }
    assay_names <- SummarizedExperiment::assayNames(object)
    for (candidate in c("scaled", "logcounts", "reconstructed", "counts")) {
        if (candidate %in% assay_names) {
            return(candidate)
        }
    }
    if (length(assay_names) > 0) {
        return(assay_names[[1]])
    }
    NULL
}

sclet_get_layer_registry <- function(object) {
    state <- sclet_get_state(object)
    layers <- state$layers
    if (is.null(layers)) {
        layers <- list()
    }
    assay_names <- SummarizedExperiment::assayNames(object)
    for (assay_name in assay_names) {
        if (is.null(layers[[assay_name]])) {
            layers[[assay_name]] <- list(
                assay = assay_name,
                role = assay_name,
                params = list()
            )
        }
    }
    layers
}

sclet_set_layer <- function(object, name, assay = NULL, role = NULL, params = list(), active = TRUE) {
    object <- sclet_init_state(object)
    md <- S4Vectors::metadata(object)
    state <- sclet_get_state(object)

    if (is.null(assay)) {
        assay <- name
    }
    if (!assay %in% SummarizedExperiment::assayNames(object)) {
        stop("Assay '", assay, "' not found in assays(object).")
    }
    if (is.null(role)) {
        role <- name
    }

    state$layers[[name]] <- list(
        assay = assay,
        role = role,
        params = params
    )
    if (isTRUE(active)) {
        state$active$layer <- name
    }
    md$sclet <- state
    S4Vectors::metadata(object) <- md
    object
}

sclet_get_active_layer <- function(object) {
    state <- sclet_get_state(object)
    layer <- state$active$layer
    if (!is.null(layer)) {
        return(layer)
    }
    layers <- sclet_get_layer_registry(object)
    for (candidate in c("scaled", "logcounts", "corrected", "reconstructed", "counts")) {
        if (candidate %in% names(layers)) {
            return(candidate)
        }
    }
    active_assay <- sclet_get_active_assay(object)
    if (!is.null(active_assay)) {
        return(active_assay)
    }
    if (length(layers) > 0) {
        return(names(layers)[[1]])
    }
    NULL
}

sclet_set_active_layer <- function(object, layer) {
    object <- sclet_init_state(object)
    md <- S4Vectors::metadata(object)
    state <- sclet_get_state(object)
    layers <- sclet_get_layer_registry(object)
    if (!layer %in% names(layers)) {
        stop("Layer '", layer, "' not found in sclet layer registry.")
    }
    state$active$layer <- layer
    md$sclet <- state
    S4Vectors::metadata(object) <- md
    object
}

sclet_get_layer <- function(object, name = NULL) {
    layers <- sclet_get_layer_registry(object)
    if (is.null(name)) {
        name <- sclet_get_active_layer(object)
    }
    layers[[name]]
}

sclet_resolve_layer <- function(object, layer = NULL) {
    layers <- sclet_get_layer_registry(object)
    if (is.null(layer)) {
        layer <- sclet_get_active_layer(object)
    }
    if (is.null(layer)) {
        return(NULL)
    }
    entry <- layers[[layer]]
    if (!is.null(entry)) {
        return(list(
            layer = layer,
            assay = entry$assay,
            role = entry$role,
            params = entry$params
        ))
    }
    if (layer %in% SummarizedExperiment::assayNames(object)) {
        return(list(
            layer = layer,
            assay = layer,
            role = layer,
            params = list()
        ))
    }
    stop("Layer '", layer, "' not found.")
}

sclet_resolve_expression_source <- function(
    object,
    layer = NULL,
    assay = NULL,
    prefer_nonscaled = FALSE,
    fallback_layers = c("logcounts"),
    context = "analysis"
) {
    assay_names <- SummarizedExperiment::assayNames(object)
    if (!is.null(assay)) {
        if (!assay %in% assay_names) {
            stop("Assay '", assay, "' not found in object.")
        }
        return(list(
            layer = assay,
            assay = assay,
            role = assay,
            params = list()
        ))
    }

    resolved <- sclet_resolve_layer(object, layer = layer)
    if (is.null(resolved)) {
        stop("No valid layer found in object.")
    }

    if (isTRUE(prefer_nonscaled) && identical(resolved$role, "scaled")) {
        layer_names <- Layers(object)
        for (candidate in fallback_layers) {
            if (candidate %in% layer_names) {
                fallback <- sclet_resolve_layer(object, candidate)
                message(
                    "Using '", fallback$assay, "' for ", context,
                    " instead of active layer '", resolved$layer, "'."
                )
                return(fallback)
            }
        }
    }

    resolved
}

sclet_resolve_integration_dependency <- function(object, layer = NULL) {
    integration_id <- sclet_get_active_state(object, "integration")
    if (is.null(integration_id)) {
        return(NULL)
    }
    integration <- sclet_get_state_record(object, "integration", integration_id)
    if (is.null(integration)) {
        return(NULL)
    }
    if (is.null(layer)) {
        layer <- sclet_get_active_layer(object)
    }
    artifact_layer <- integration$artifacts$layer
    if (!is.null(layer) && !is.null(artifact_layer) && !identical(layer, artifact_layer)) {
        return(NULL)
    }
    list(
        type = "integration",
        id = integration_id,
        method = integration$method,
        layer = artifact_layer,
        assay = integration$artifacts$assay
    )
}

sclet_get_active_reduction <- function(object) {
    state <- sclet_get_state(object)
    reduction <- state$active$reduction
    if (!is.null(reduction)) {
        return(reduction)
    }
    rd_names <- SingleCellExperiment::reducedDimNames(object)
    for (candidate in c("UMAP", "PCA", "tSNE")) {
        if (candidate %in% rd_names) {
            return(candidate)
        }
    }
    if (length(rd_names) > 0) {
        return(rd_names[[1]])
    }
    NULL
}

sclet_set_active_ident <- function(object, ident) {
    object <- sclet_init_state(object)
    md <- S4Vectors::metadata(object)
    state <- sclet_get_state(object)
    state$active$ident <- ident
    md$sclet <- state
    S4Vectors::metadata(object) <- md
    object
}

sclet_get_active_ident <- function(object) {
    state <- sclet_get_state(object)
    ident <- state$active$ident
    if (!is.null(ident)) {
        return(ident)
    }
    if (!is.null(SingleCellExperiment::colLabels(object))) {
        return("colLabels")
    }
    NULL
}

sclet_log_command <- function(object, command, params = list(), outputs = NULL) {
    object <- sclet_init_state(object)
    md <- S4Vectors::metadata(object)
    state <- sclet_get_state(object)
    if (is.null(outputs)) {
        outputs <- sclet_default_command_outputs(command)
    }
    entry <- list(
        command = command,
        params = params,
        outputs = outputs,
        timestamp = Sys.time()
    )
    state$commands <- c(state$commands, list(entry))
    md$sclet <- state
    S4Vectors::metadata(object) <- md
    object
}

sclet_get_commands <- function(object) {
    state <- sclet_get_state(object)
    cmds <- state$commands
    if (is.null(cmds)) {
        return(list())
    }
    cmds
}

sclet_get_hvg_cols <- function(object) {
    record <- sclet_hvg_record(object)
    cols <- record$artifacts$rowData_cols %||% sclet_get_state(object)$features$hvg$rowData_cols
    if (!is.null(cols)) {
        return(cols)
    }
    md <- S4Vectors::metadata(object)
    if (!is.null(md$hvgcols)) {
        return(md$hvgcols)
    }
    rd_names <- colnames(SummarizedExperiment::rowData(object))
    if (all(c("mean", "variance", "variance.expected", "variance.standardized") %in% rd_names)) {
        return(c("mean", "variance", "variance.expected", "variance.standardized"))
    }
    cols <- intersect(c("mean", "total", "tech", "bio", "p.value", "FDR"), rd_names)
    if (length(cols) == 0) {
        return(NULL)
    }
    cols
}

sclet_get_hvg_method <- function(object) {
    record <- sclet_hvg_record(object)
    method <- record$artifacts$method %||% sclet_get_state(object)$features$hvg$method
    if (!is.null(method)) {
        return(method)
    }
    md <- S4Vectors::metadata(object)
    if (!is.null(md$hvgmethod)) {
        return(md$hvgmethod)
    }
    rd_names <- colnames(SummarizedExperiment::rowData(object))
    if (any(c("bio", "total") %in% rd_names)) {
        return("scran")
    }
    if ("variance.standardized" %in% rd_names) {
        return("seurat")
    }
    NULL
}

sclet_resolve_hvg_method <- function(object, method = NULL, allow_legacy = FALSE) {
    if (!is.null(method)) {
        return(match.arg(method, c("seurat", "scran", "scrapper")))
    }

    inferred <- sclet_get_hvg_method(object)
    if (!is.null(inferred) && !identical(inferred, "seurat")) {
        return(inferred)
    }

    rd_names <- colnames(SummarizedExperiment::rowData(object))
    if (any(c("bio", "total") %in% rd_names)) {
        return("scran")
    }

    if (isTRUE(allow_legacy) && ("variance.standardized" %in% rd_names || identical(inferred, "seurat"))) {
        return("seurat")
    }

    NULL
}

# The HVG selection is a recorded analysis, not a side pocket of the state.
# It used to live only in `state$features$hvg`, a top-level key the ledger never
# looked at -- on PBMC 10k the planner could not see which selection was in
# force (2026-10-19). It is a `preprocess` record with id "hvg" now; the legacy
# key is still read so objects written before this change keep answering, and
# that fallback is the stage-6 deletion target.
sclet_hvg_record <- function(object) {
    sclet_get_state_record(object, "preprocess", id = "hvg")
}

sclet_get_hvg_nfeatures <- function(object) {
    record <- sclet_hvg_record(object)
    nfeatures <- record$artifacts$n %||% sclet_get_state(object)$features$hvg$n
    if (!is.null(nfeatures)) {
        return(nfeatures)
    }
    md <- S4Vectors::metadata(object)
    md$nVariableFeatures
}

sclet_set_hvg_state <- function(object, nfeatures = NULL, method = NULL, hvgcols = NULL, selected = NULL) {
    object <- sclet_init_state(object)
    record <- sclet_hvg_record(object)
    artifacts <- record$artifacts %||% list()
    # A later call may set only one field (a re-run with a new method keeps the
    # rowData columns); merge rather than replace, which is what the legacy
    # key did.
    if (!is.null(nfeatures)) {
        artifacts$n <- nfeatures
    }
    if (!is.null(method)) {
        artifacts$method <- method
    }
    if (!is.null(hvgcols)) {
        artifacts$rowData_cols <- hvgcols
    }
    if (!is.null(selected)) {
        artifacts$selected <- selected
    }
    sclet_set_state_record(
        object, "preprocess",
        id = "hvg",
        active = FALSE,          # preprocessing's active record is a real step, not HVG
        value = list(
            method = method %||% record$method %||% "hvg",
            inputs = list(),
            artifacts = artifacts,
            params = list(),
            summary = list(n = nfeatures %||% artifacts$n)
        )
    )
}

sclet_set_graph <- function(object, graph, name = "knn_graph", params = list(), active = TRUE) {
    object <- sclet_init_state(object)
    md <- S4Vectors::metadata(object)
    state <- sclet_get_state(object)
    state$graphs[[name]] <- list(
        object = graph,
        params = params
    )
    if (isTRUE(active)) {
        state$active$graph <- name
    }
    md$sclet <- state
    S4Vectors::metadata(object) <- md
    object
}

sclet_get_legacy_graph_entry <- function(object, name) {
    if (!identical(name, "knn_graph")) {
        return(NULL)
    }
    legacy <- S4Vectors::metadata(object)$knn_graph
    if (is.null(legacy)) {
        return(NULL)
    }
    list(object = legacy)
}

sclet_get_graph <- function(object, name = NULL) {
    state <- sclet_get_state(object)
    if (is.null(name)) {
        name <- state$active$graph
    }
    if (!is.null(name)) {
        graph_entry <- state$graphs[[name]]
        if (!is.null(graph_entry$object)) {
            return(graph_entry$object)
        }
    }
    legacy_entry <- sclet_get_legacy_graph_entry(object, name)
    if (!is.null(legacy_entry$object)) {
        return(legacy_entry$object)
    }
    NULL
}

sclet_set_active_graph <- function(object, name) {
    object <- sclet_init_state(object)
    md <- S4Vectors::metadata(object)
    state <- sclet_get_state(object)
    state$active$graph <- name
    md$sclet <- state
    S4Vectors::metadata(object) <- md
    object
}

sclet_get_active_graph <- function(object) {
    state <- sclet_get_state(object)
    graph <- state$active$graph
    if (!is.null(graph)) {
        return(graph)
    }
    if (!is.null(sclet_get_legacy_graph_entry(object, "knn_graph"))) {
        return("knn_graph")
    }
    if (length(state$graphs) > 0) {
        return(names(state$graphs)[[1]])
    }
    NULL
}

sclet_cache_put <- function(object, name, value) {
    object <- sclet_init_state(object)
    object <- sclet_record_runtime(object)
    md <- S4Vectors::metadata(object)
    state <- sclet_get_state(object)
    # The cache keeps exactly one previous value, for the same reason the typed
    # store does: a re-run is a revision, not an event that must never happen.
    #
    # WHAT THE `cache` IS (2026-12 redesign, stage 6): working state that a
    # multi-step analysis carries between calls -- a map of per-run results, a
    # workflow summary. It is NOT a result home: no exported accessor may read
    # it, `GetAnalysisLedger()` does not report it, and nothing may prefer it to
    # a record. The name used to be `analyses`, and that name is what let
    # `get_rare_cells()` read a table while `RunRareCellDetection()` wrote a
    # record. `tests/testthat/test-record-contract.R` empties the cache and
    # asserts every exported accessor still answers, which is the invariant.
    previous <- state$cache[[name]]
    if (!is.null(previous) && !identical(previous, value)) {
        prior <- state$previous_cache
        if (is.null(prior)) prior <- list()
        prior[[name]] <- previous
        state$previous_cache <- prior
        state$superseded_cache <- NULL
    }
    state$cache[[name]] <- value
    md$sclet <- state
    S4Vectors::metadata(object) <- md
    object
}

# One analysis per engine name means the second run of the same engine silently
# replaced the first. Keys are namespaced by the record id now; the bare engine
# key is still read so objects written before this change keep working.
sclet_analysis_key <- function(engine, id) {
    if (is.null(id) || !nzchar(as.character(id))) return(engine)
    paste0(engine, "::", as.character(id))
}

#' Drop every cache entry, keeping the records
#'
#' Used by the invariant test that says no exported accessor reads the cache,
#' and by anyone who wants a smaller object without losing a recorded analysis.
#'
#' @keywords internal
#' @noRd
sclet_cache_clear <- function(object) {
    state <- sclet_get_state(object)
    state$cache <- list()
    state$previous_cache <- NULL
    state$superseded_cache <- NULL
    sclet_set_state(object, state)
}

sclet_cache_get <- function(object, name, legacy_key = NULL, engine = NULL) {
    state <- sclet_get_state(object)
    value <- state$cache[[name]]
    if (!is.null(value)) {
        return(value)
    }
    # Ask for the newest run of an engine: keys are "<engine>::<id>".
    if (!is.null(engine)) {
        stored <- names(state$cache)
        if (is.character(stored) && length(stored)) {
            prefix <- paste0(engine, "::")
            keys <- stored[startsWith(stored, prefix)]
            if (length(keys)) {
                return(state$cache[[keys[[length(keys)]]]])
            }
        }
    }
    if (is.null(legacy_key)) {
        return(NULL)
    }
    md <- S4Vectors::metadata(object)
    legacy_value <- md[[legacy_key]]
    if (is.null(legacy_value)) {
        return(NULL)
    }
    if (is.list(legacy_value)) {
        return(legacy_value)
    }
    list(dataset = legacy_value)
}

sclet_get_legacy_analysis_record <- function(object, type) {
    md <- S4Vectors::metadata(object)
    switch(
        type,
        trajectory = {
            legacy <- md$slingshot_info
            if (is.null(legacy)) {
                return(NULL)
            }
            list(
                method = "slingshot",
                dataset = legacy
            )
        },
        milo = md$milo_results,
        aggregation = {
            legacy <- md$SuperCell
            if (is.null(legacy)) {
                return(NULL)
            }
            list(object = legacy)
        },
        batch = md$batch_correction,
        NULL
    )
}

sclet_state_types <- function() {
    # The set of record types is the registry's row set, in registry order.
    # It used to be a literal vector here, which is how the registry and the
    # validator could disagree (2026-12 redesign).
    names(sclet_analysis_registry())
}

sclet_validate_state_type <- function(type) {
    if (!is.character(type) || length(type) != 1 || is.na(type) || !nzchar(type)) {
        stop("`type` must be a single non-empty character string.")
    }
    if (!type %in% sclet_state_types()) {
        stop(
            "Unsupported state type '", type, "'. Supported types are: ",
            paste(sclet_state_types(), collapse = ", "), "."
        )
    }
    invisible(type)
}

sclet_get_state_records <- function(object, type = NULL) {
    state <- sclet_get_state(object)
    records <- state$states$records
    if (is.null(records)) {
        records <- list()
    }
    if (is.null(type)) {
        return(records)
    }
    sclet_validate_state_type(type)
    type_records <- records[[type]]
    if (is.null(type_records)) {
        return(list())
    }
    type_records
}

sclet_get_active_state <- function(object, type = NULL) {
    state <- sclet_get_state(object)
    active <- state$states$active
    if (is.null(active)) {
        active <- list()
    }
    if (is.null(type)) {
        return(active)
    }
    sclet_validate_state_type(type)
    active[[type]]
}

sclet_set_active_state <- function(object, type, id) {
    sclet_validate_state_type(type)
    object <- sclet_init_state(object)
    state <- sclet_get_state(object)
    if (!is.null(id) && is.null(state$states$records[[type]][[id]])) {
        stop("State record '", id, "' does not exist for type '", type, "'.")
    }
    state$states$active[[type]] <- id
    sclet_set_state(object, state)
}

sclet_get_state_record <- function(object, type, id = NULL) {
    sclet_validate_state_type(type)
    records <- sclet_get_state_records(object, type)
    if (is.null(id)) {
        id <- sclet_get_active_state(object, type)
    }
    if (!is.null(id)) {
        return(records[[id]])
    }
    if (length(records) == 1) {
        return(records[[1]])
    }
    NULL
}

sclet_set_state_record <- function(object, type, value, id = NULL, active = TRUE,
                                   replace = TRUE) {
    sclet_validate_state_type(type)
    if (!is.list(value)) {
        stop("`value` must be a list.")
    }

    object <- sclet_init_state(object)
    state <- sclet_get_state(object)
    records <- state$states$records
    if (is.null(records)) {
        records <- list()
    }
    type_records <- records[[type]]
    if (is.null(type_records)) {
        type_records <- list()
    }

    if (is.null(id)) {
        id <- value$id
    }
    if (is.null(id) || !nzchar(id)) {
        id <- paste0(type, "_", length(type_records) + 1L)
    }

    # One gate for every writer: complete the record through the constructor,
    # so a malformed shape fails here rather than surfacing as a silent NULL in
    # whichever consumer reads it first (2026-12 redesign, stage 1).
    record <- sclet_complete_record(utils::modifyList(
        list(
            id = id,
            type = type,
            status = "completed"
        ),
        value
    ))
    # Re-running an analysis under the same id.
    #
    # WHAT THIS REPLACED (2026-12 redesign, stage 3): the earlier version of the
    # record was copied into `states$superseded`, one full copy per re-run, and
    # every replacement warned. Three consequences, none of them intended:
    # a session that refit a model twenty times carried twenty copies of the
    # result (and of every probe table inside it), the object grew without
    # bound, and the warning made a legitimate "I re-ran it" look like a
    # mistake. It was introduced to keep the command log honest -- entries cite
    # an id, and an id pointed at newer numbers after a re-run -- but a copy of
    # the old result does not fix that: nothing connects the log entry to which
    # copy it meant.
    #
    # The fix is a revision number on the record and one previous version kept,
    # not an unbounded history. A log entry that cites an id now also has the
    # revision to cite, and a reader that wants "what did this look like before"
    # has exactly one honest answer instead of N indistinguishable ones.
    #
    # Compared unclassed: a record saved before the class existed must still
    # count as unchanged, or every object written by an older release starts
    # reporting a revision on its first re-run.
    # `revision` is bookkeeping, not content: compare the records without it, or
    # every re-run of an identical analysis would count as a new revision.
    # `created_at` is likewise a write timestamp stamped by every
    # `sclet_set_analysis_state()` writer, and the field order of a hand-built
    # record is not content either: normalise all three before comparing.
    comparable <- function(x) {
        x$revision <- NULL
        x$created_at <- NULL
        x <- x[sort(names(x))]
        unclass(x)
    }
    previous <- type_records[[id]]
    revision <- 1L
    if (!is.null(previous) && !identical(comparable(previous), comparable(record))) {
        if (!isTRUE(replace)) {
            stop("state record '", id, "' of type '", type,
                "' already exists with different values; pass replace = TRUE ",
                "or use a new id.", call. = FALSE)
        }
        revision <- as.integer(previous$revision %||% 1L) + 1L
        prior <- state$states$previous
        if (is.null(prior)) prior <- list()
        bucket <- prior[[type]]
        if (is.null(bucket)) bucket <- list()
        bucket[[id]] <- previous                    # exactly one, never a list
        prior[[type]] <- bucket
        state$states$previous <- prior
    } else if (!is.null(previous)) {
        revision <- as.integer(previous$revision %||% 1L)
    }
    # `states$superseded` from an older object is dropped on the next write of
    # any kind: it is unbounded and nothing reads it any more.
    state$states$superseded <- NULL
    record$revision <- revision
    type_records[[id]] <- record
    records[[type]] <- type_records
    state$states$records <- records
    if (isTRUE(active)) {
        state$states$active[[type]] <- id
    }
    sclet_set_state(object, state)
}

sclet_set_analysis_state <- function(
    object,
    type,
    id,
    method,
    inputs = list(),
    artifacts = list(),
    params = list(),
    summary = list(),
    active = TRUE
) {
    sclet_set_state_record(
        object = object,
        type = type,
        id = id,
        active = active,
        value = list(
            method = method,
            inputs = inputs,
            artifacts = artifacts,
            params = params,
            summary = summary,
            created_at = Sys.time()
        )
    )
}

# Run `expr` with a fixed RNG seed, and put the caller's RNG state back
# afterwards.
#
# WHY THIS EXISTS: the same plan run twice must produce the same result. On
# 2026-10-19 that was not true for clustering: two runs of the same plan
# returned 13 and 12 clusters on PBMC 10k, because Louvain's tie-breaking
# depends on the RNG. A package that records "what was done" but not "under
# which random state" cannot claim reproducibility, and this package's whole
# premise is that the analysis state is the record of the analysis.
#
# WHY IT RESTORES THE SEED: `set.seed()` alone silently moves the user's RNG
# stream. A user who calls RunUMAP() between two of their own simulations
# would silently get different numbers, and would have no way to know. Saving
# and restoring `.Random.seed` keeps the package's reproducibility guarantee
# without imposing it on the caller's session.
#
# The seed used is returned, so the caller can record it in the analysis
# state -- a seed that is not written down is not reproducible.
sclet_with_seed <- function(seed, expr) {
    if (is.null(seed)) {
        return(force(expr))
    }
    if (!is.numeric(seed) || length(seed) != 1L || is.na(seed) || !is.finite(seed)) {
        stop("`seed` must be a single finite number or NULL.", call. = FALSE)
    }
    had_seed <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
    previous_seed <- if (had_seed) {
        get(".Random.seed", envir = globalenv(), inherits = FALSE)
    } else {
        NULL
    }
    on.exit({
        if (had_seed) {
            assign(".Random.seed", previous_seed, envir = globalenv())
        } else if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
            rm(".Random.seed", envir = globalenv())
        }
    }, add = TRUE)
    set.seed(as.integer(seed))
    force(expr)
}

# For functions that call set.seed() deep in their body: save the caller's RNG
# state and restore it on exit, rather than silently moving their stream.
sclet_save_rng <- function() {
    had <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
    list(had = had, previous = if (had) {
        get(".Random.seed", envir = globalenv(), inherits = FALSE)
    } else NULL)
}

sclet_restore_rng <- function(saved) {
    if (isTRUE(saved$had)) {
        assign(".Random.seed", saved$previous, envir = globalenv())
    } else if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
        rm(".Random.seed", envir = globalenv())
    }
    invisible(TRUE)
}
