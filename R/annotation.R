# Normalize a celldex dataset spelling to the bare export name.
#
# `run_annotation(ref=)` documents "a celldex dataset name", and a real model
# wrote the unambiguous but literately namespaced forms `<celldex::MonacoImmuneData>`
# and `celldex::MonacoImmuneData` (measured 2026-10-17, first executed pbmc3k
# annotation attempt). The handler's `grepl("Data$")` test then rejected the
# value AFTER the plan had been paid for and the six upstream steps had run,
# which no repair round can recover -- execution does not re-plan.
#
# This parses the spelling; it never picks a reference. A placeholder such as
# "HELD - user-supplied celldex reference required" still returns NULL, and so
# does a typo, so the user's choice remains the only thing that can arrive.
# Deliberately package-free: validation must work whether or not celldex is
# installed, and the handler is what verifies the export exists.
sclet_celldex_reference_name <- function(value) {
    if (!is.character(value) || length(value) != 1L || is.na(value)) return(NULL)
    name <- trimws(value)
    # `<celldex::MonacoImmuneData>`, "celldex::MonacoImmuneData", `...`
    name <- gsub("^[<`'\"]+|[>`'\"]+$", "", name)
    name <- trimws(name)
    name <- sub("^celldex\\s*::\\s*", "", name)
    name <- trimws(name)
    if (!grepl("^[A-Za-z][A-Za-z0-9.]*Data$", name)) return(NULL)
    name
}

# Resolve a celldex export. The seam exists so tests can pin the handler path
# without downloading a reference.
sclet_celldex_dataset <- function(name) {
    if (!requireNamespace("celldex", quietly = TRUE)) return(NULL)
    fun <- tryCatch(getExportedValue("celldex", name), error = function(e) NULL)
    if (!is.function(fun)) return(NULL)
    fun
}

# The one evidence id run_annotation() records its bounded annotation summary
# under. The action handler verifies the node through this function rather than
# recomputing the id, so the id looked up is by construction the id written.
sclet_ai_annotation_evidence_id <- function(name) {
    paste0("ev:annotation_", sclet_ai_evidence_id_token(name))
}

# Resolve the `labels` argument against a reference.
#
# One definition, shared by RunSingleR() and by the run_annotation prerequisite:
# they disagreed once, and the disagreement was observable in both directions.
# RunSingleR passed the string straight to SingleR (which asserts on a label
# count), while the prerequisite counted the string as a one-element label
# vector and rejected the documented "colData column name" spelling outright.
#
# Returns list(labels = <vector or untouched character>, problem = NULL|string).
# A single string equal to a colData column of a SummarizedExperiment reference
# becomes that column. A single string that is not a column is only legal when
# the reference has one sample, where one label is exactly right; otherwise the
# problem names the columns that do exist.
sclet_resolve_singleR_labels <- function(ref, labels) {
    if (!is.character(labels) || length(labels) != 1L || is.na(labels) || !nzchar(labels) ||
            !methods::is(ref, "SummarizedExperiment")) {
        return(list(labels = labels, problem = NULL))
    }
    ref_coldata <- SummarizedExperiment::colData(ref)
    if (labels %in% colnames(ref_coldata)) {
        return(list(labels = ref_coldata[[labels]], problem = NULL))
    }
    if (ncol(ref) == 1L) {
        return(list(labels = labels, problem = NULL))
    }
    list(labels = NULL, problem = paste0(
        "`labels` must be one label per reference sample or a colData column of ",
        "`ref`; '", labels, "' is not a column. Available: ",
        paste(colnames(ref_coldata), collapse = ", ")
    ))
}

#' Run SingleR for cell type annotation
#' 
#' Wrapper for SingleR to perform automatic cell type annotation.
#' 
#' @title RunSingleR
#' @param object A SingleCellExperiment object
#' @param ref Reference dataset (e.g. from celldex). If NULL, will try to use HumanPrimaryCellAtlasData.
#' @param labels Labels in the reference dataset. Either one label per reference
#'   sample, or -- for a `SummarizedExperiment` reference -- the name of one of
#'   its `colData` columns (e.g. `"label.main"`). If NULL, tries to use
#'   'label.main'. A single string that is not a `colData` column of a
#'   multi-sample reference is rejected rather than passed to SingleR as a
#'   one-label vector, which fails there with an opaque assertion.
#' @param assay Assay to use for annotation. If NULL, resolved from `layer`.
#' @param assay.type Deprecated alias of `assay`.
#' @param layer Layer to use for annotation. If NULL, use `DefaultLayer(object)`.
#' @param name Annotation/mapping record id. Defaults to `"singler"`.
#' @param ... Additional arguments passed to SingleR::SingleR
#' @return A SingleCellExperiment object with annotation added to colData
#' @export
#' @examples
#' sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
#' sce <- NormalizeData(sce)
#' \dontrun{
#' # needs the 'SingleR' Suggests package and a reference dataset
#' ref <- scuttle::mockSCE(ncells = 20, ngenes = 50)
#' ref <- NormalizeData(ref)
#' colData(ref)$label.main <- rep(c("A", "B"), length.out = ncol(ref))
#' sce <- RunSingleR(sce, ref = ref, labels = "label.main")
#' colnames(colData(sce))
#' }
RunSingleR <- function(object, ref = NULL, labels = NULL, assay = NULL,
                       layer = NULL, name = "singler", ..., assay.type = NULL) {
    assay <- sclet_resolve_arg_alias(assay, assay.type,
        "assay.type", "assay", "RunSingleR",
        missing(assay), !missing(assay.type))
    if (!requireNamespace("SingleR", quietly = TRUE)) {
        stop("Package 'SingleR' is needed for this function to work. Please install it.")
    }
    
    if (is.null(ref)) {
        if (!requireNamespace("celldex", quietly = TRUE)) {
            stop("Package 'celldex' is needed to load default reference. Please install it.")
        }
        # The reference is a DESIGN decision, not a default: which atlas is
        # right depends on species, tissue and what the cells are, and
        # substituting HumanPrimaryCellAtlasData silently makes every label
        # downstream conditional on a choice the user never made. It also
        # downloads a few hundred MB without saying so. `check_annotation_readiness()`
        # already reports this as `clarification_required` and asks which
        # reference to use; the caller should answer, not have one picked for
        # it. Measured 2026-10-22: `ref = NULL` loaded the human atlas and
        # carried on.
        stop(
            "`ref` must be supplied, or the reference chosen explicitly: the right atlas ",
            "depends on the species and tissue, and picking one silently would make every ",
            "label conditional on a choice nobody made. Pass `ref = celldex::<Dataset>()` ",
            "with `labels`, or record the choice with ConfirmAIDesignSemantics() and let the ",
            "AI layer supply it. See check_annotation_readiness() for what is missing.",
            call. = FALSE
        )
    }
    
    if (is.null(labels)) {
        if ("label.main" %in% colnames(SummarizedExperiment::colData(ref))) {
            labels <- ref$label.main
        } else {
            stop("Please specify 'labels' for the reference dataset.")
        }
    }
    
    # A single string is the documented spelling for "use this colData column of
    # the reference" -- `run_annotation` accepts it at validation, and the
    # skills describe it that way. SingleR itself only understands a label per
    # reference sample, so an unresolved string reaches it as a one-element
    # vector and dies on `length(curlabels) == ncol(curref)`. Measured on
    # pbmc3k + MonacoImmuneData on 2026-10-17: the whole chain executed and then
    # failed inside SingleR with exactly that assertion.
    resolved_labels <- sclet_resolve_singleR_labels(ref, labels)
    if (!is.null(resolved_labels$problem)) {
        stop(resolved_labels$problem, call. = FALSE)
    }
    labels <- resolved_labels$labels

    source <- sclet_resolve_expression_source(
        object = object,
        layer = layer,
        assay = assay,
        prefer_nonscaled = TRUE,
        context = "SingleR"
    )
    
    pred <- SingleR::SingleR(test = object, ref = ref, labels = labels, assay.type.test = source$assay, ...)
    
    labels_col <- if (identical(name, "singler")) "SingleR_labels" else paste0(name, "_labels")
    pruned_labels_col <- if (identical(name, "singler")) "SingleR_pruned.labels" else paste0(name, "_pruned.labels")
    score_col <- paste0(name, "_score")

    # Add predictions to colData
    SummarizedExperiment::colData(object)[[labels_col]] <- pred$labels
    SummarizedExperiment::colData(object)[[pruned_labels_col]] <- pred$pruned.labels
    if ("delta.next" %in% colnames(pred)) {
        SummarizedExperiment::colData(object)[[score_col]] <- pred$delta.next
    } else {
        score_col <- NULL
    }
    
    # Check for integration dependency
    integration_id <- NULL
    integration_dep <- sclet_resolve_integration_dependency(object, layer = source$layer)
    if (!is.null(integration_dep)) {
        integration_id <- integration_dep$id
    }
    
    state_inputs <- list(
        assay = source$assay,
        layer = source$layer,
        reference_class = class(ref)[[1]]
    )
    
    if (!is.null(integration_id)) {
        state_inputs$integration <- list(id = integration_id)
    }
    
    state_artifacts <- list(
        labels_col = labels_col,
        pruned_labels_col = pruned_labels_col,
        score_col = score_col
    )
    state_summary <- list(
        n_labels = length(unique(stats::na.omit(pred$labels))),
        n_pruned_labels = length(unique(stats::na.omit(pred$pruned.labels))),
        mean_score = if (!is.null(score_col)) mean(SummarizedExperiment::colData(object)[[score_col]], na.rm = TRUE) else NULL
    )
    
    object <- sclet_set_analysis_state(
        object = object,
        type = "annotation",
        id = name,
        method = "SingleR",
        inputs = state_inputs,
        artifacts = state_artifacts,
        summary = state_summary,
        active = TRUE
    )
    
    # Also register as mapping for cross-compatibility
    mapping_artifacts <- list(
        labels_col = labels_col,
        pruned_labels_col = pruned_labels_col,
        score_col = score_col,
        mapping_type = "reference_mapping"
    )
    object <- sclet_set_analysis_state(
        object = object,
        type = "mapping",
        id = name,
        method = "SingleR",
        inputs = utils::modifyList(state_inputs, list(mode = "label_transfer")),
        artifacts = mapping_artifacts,
        summary = state_summary,
        active = TRUE
    )
    
    object <- sclet_log_command(
        object,
        "RunSingleR",
        params = list(
            layer = source$layer,
            assay.type = source$assay,
            name = name
        ),
        outputs = list(
            annotation = name,
            mapping = name
        )
    )
    
    message(sprintf(
        "Annotation added to colData columns: '%s' and '%s'",
        labels_col,
        pruned_labels_col
    ))
    
    return(object)
}

#' Run reference mapping through a unified semantic entry point
#'
#' This wrapper keeps "reference mapping" as the stable user-facing concept,
#' while routing to a concrete backend such as `SingleR` or the lightweight
#' KNN mapper.
#'
#' @title RunReferenceMapping
#' @param object A SingleCellExperiment object
#' @param ref Reference dataset
#' @param labels Labels in the reference dataset
#' @param method Backend to use. One of `"SingleR"`, `"KNN"`, or `"Symphony"`.
#' @param assay.type Assay to use for `SingleR`. Ignored for other methods.
#' @param layer Layer to use for mapping.
#' @param features Features to use for `method = "KNN"`. Ignored for other methods.
#' @param k Number of neighbors for `method = "KNN"` or kNN prediction in Symphony.
#' @param vars Character vector of batch variables for Symphony reference building.
#' @param name Mapping record id.
#' @param ... Additional arguments passed to the selected backend.
#' @return A SingleCellExperiment object with mapping results added and recorded.
#' @export
#' @examples
#' sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
#' sce <- NormalizeData(sce)
#' sce <- FindVariableFeatures(sce, method = "scran", n_features = 20)
#' \dontrun{
#' # needs a reference dataset and the 'BiocNeighbors' Suggests package
#' ref <- scuttle::mockSCE(ncells = 20, ngenes = 50)
#' ref <- NormalizeData(ref)
#' colData(ref)$label.main <- rep(c("A", "B"), length.out = ncol(ref))
#' sce <- RunReferenceMapping(sce, ref, labels = "label.main", method = "KNN")
#' colnames(colData(sce))
#' }
RunReferenceMapping <- function(object, ref, labels = NULL,
                                method = c("SingleR", "KNN", "Symphony"),
                                assay.type = NULL, layer = NULL,
                                features = NULL, k = 5, vars = NULL,
                                name = "mapping", ...) {
    method <- match.arg(method)

    if (identical(method, "SingleR")) {
        return(RunSingleR(
            object = object,
            ref = ref,
            labels = labels,
            assay.type = assay.type,
            layer = layer,
            name = name,
            ...
        ))
    }

    if (identical(method, "Symphony")) {
        return(RunSymphonyMapping(
            object = object,
            ref = ref,
            labels = labels,
            vars = vars,
            k = k,
            layer = layer,
            name = name,
            ...
        ))
    }

    RunKNNPredict(
        object = object,
        ref = ref,
        labels = labels,
        features = features,
        layer = layer,
        k = k,
        name = name,
        ...
    )
}

#' Run KNN-based reference mapping for label transfer
#' 
#' A lightweight alternative to SingleR that maps cells to a reference dataset
#' using KNN in a shared feature space (e.g., highly variable genes).
#' 
#' @title RunKNNPredict
#' @param object A SingleCellExperiment object
#' @param ref Reference dataset (SingleCellExperiment or similar with colData)
#' @param labels Labels in the reference dataset to transfer. If NULL, tries to use 'label.main'.
#' @param features Features to use for mapping. If NULL, uses the intersection of 
#' highly variable features from `object` and available features in `ref`.
#' @param layer Layer to use for mapping. If NULL, uses `DefaultLayer(object)`.
#' @param k Number of nearest neighbors to use for prediction.
#' @param name Mapping record id. Defaults to `"knn_map"`.
#' @param ... Additional arguments
#' @return A SingleCellExperiment object with predicted labels added to colData
#' @export
#' @examples
#' sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
#' sce <- NormalizeData(sce)
#' sce <- FindVariableFeatures(sce, method = "scran", n_features = 20)
#' \dontrun{
#' # needs the 'BiocNeighbors' Suggests package and a reference dataset
#' ref <- scuttle::mockSCE(ncells = 20, ngenes = 50)
#' ref <- NormalizeData(ref)
#' colData(ref)$label.main <- rep(c("A", "B"), length.out = ncol(ref))
#' sce <- RunKNNPredict(sce, ref, labels = "label.main")
#' colnames(colData(sce))
#' }
RunKNNPredict <- function(object, ref, labels = NULL, features = NULL, layer = NULL, k = 5, name = "knn_map", ...) {
    if (!requireNamespace("BiocNeighbors", quietly = TRUE)) {
        stop("Package 'BiocNeighbors' is needed for this function to work. Please install it.")
    }
    
    if (is.null(labels)) {
        if ("label.main" %in% colnames(SummarizedExperiment::colData(ref))) {
            labels <- ref$label.main
        } else if ("label" %in% colnames(SummarizedExperiment::colData(ref))) {
            labels <- ref$label
        } else {
            stop("Please specify 'labels' for the reference dataset.")
        }
    } else {
        if (length(labels) == 1 && is.character(labels) && labels %in% colnames(SummarizedExperiment::colData(ref))) {
            labels <- SummarizedExperiment::colData(ref)[[labels]]
        }
    }
    
    source <- sclet_resolve_expression_source(
        object = object,
        layer = layer,
        assay = NULL,
        prefer_nonscaled = FALSE,
        context = "KNN Mapping"
    )
    
    if (is.null(features)) {
        features <- VariableFeatures(object)
        if (length(features) == 0) {
            features <- rownames(object)
        }
        features <- intersect(features, rownames(ref))
    }
    if (length(features) == 0) {
        stop("No overlapping features found between object and reference.")
    }
    
    # Keep matrices sparse to avoid materializing large dense cell-by-gene blocks.
    query_mat <- sclet_extract_cell_feature_matrix(
        object = object,
        assay_name = source$assay,
        features = features
    )
    
    # Find matching assay in ref, prefer logcounts or the same name
    ref_assay <- "logcounts"
    if (!ref_assay %in% SummarizedExperiment::assayNames(ref)) {
        ref_assay <- SummarizedExperiment::assayNames(ref)[1]
    }
    ref_mat <- sclet_extract_cell_feature_matrix(
        object = ref,
        assay_name = ref_assay,
        features = features
    )
    
    # Run KNN
    # By default queryKNN returns indices.
    # BiocNeighbors 2.0.x-2.4.x cannot dispatch on dgCMatrix inputs (see #25);
    # sclet_as_knn_matrix() falls back to ordinary matrices on those versions.
    knn_res <- BiocNeighbors::queryKNN(
        X = sclet_as_knn_matrix(ref_mat),
        query = sclet_as_knn_matrix(query_mat),
        k = k
    )
    
    # Predict label by majority vote among K neighbors
    pred_labels <- apply(knn_res$index, 1, function(idx) {
        neighbor_labels <- labels[idx]
        # Get mode
        tab <- table(neighbor_labels)
        names(tab)[which.max(tab)]
    })
    
    # Calculate a simple confidence score: proportion of the majority label among K neighbors
    conf_scores <- apply(knn_res$index, 1, function(idx) {
        neighbor_labels <- labels[idx]
        tab <- table(neighbor_labels)
        max(tab) / k
    })
    
    col_name <- paste0(name, "_labels")
    conf_col_name <- paste0(name, "_score")
    SummarizedExperiment::colData(object)[[col_name]] <- pred_labels
    SummarizedExperiment::colData(object)[[conf_col_name]] <- conf_scores
    
    # Register state
    state_inputs <- list(
        assay = source$assay,
        layer = source$layer,
        features = length(features),
        k = k,
        reference_class = class(ref)[[1]]
    )
    
    state_artifacts <- list(
        labels_col = col_name,
        score_col = conf_col_name,
        mapping_type = "knn_reference_mapping"
    )
    
    state_summary <- list(
        n_labels = length(unique(pred_labels)),
        n_reference_labels = length(unique(labels))
    )
    
    object <- sclet_set_analysis_state(
        object = object,
        type = "mapping",
        id = name,
        method = "KNNPredict",
        inputs = utils::modifyList(state_inputs, list(mode = "label_transfer")),
        artifacts = state_artifacts,
        summary = state_summary,
        active = TRUE
    )
    
    object <- sclet_log_command(
        object,
        "RunKNNPredict",
        params = list(
            layer = source$layer,
            k = k,
            name = name
        ),
        outputs = list(
            mapping = name
        )
    )
    
    message(sprintf("KNN mapping added to colData column: '%s'", col_name))
    return(object)
}

#' Run Symphony reference mapping
#'
#' Symphony builds a harmonized reference atlas and then maps query cells
#' into the same space, predicting cell type labels via k-NN.
#'
#' @param object A SingleCellExperiment query object.
#' @param ref A SingleCellExperiment reference object with cell type labels.
#' @param labels Character. Column in `colData(ref)` with reference labels, or a
#'   character vector of labels.
#' @param vars Character vector of batch variables for Symphony reference building.
#' @param k Integer. Number of neighbors for kNN prediction. Defaults to 5.
#' @param layer Character. Expression layer to use. Defaults to "logcounts".
#' @param name Character. Mapping record id. Defaults to `"symphony_map"`.
#' @param ... Additional arguments passed to `symphony::buildReference()`.
#'
#' @return Updated SingleCellExperiment with Symphony mapping in colData.
#' @export
#' @examples
#' sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
#' \dontrun{
#' # needs the 'symphony' package, which is not declared in DESCRIPTION
#' ref <- scuttle::mockSCE(ncells = 20, ngenes = 50)
#' ref <- NormalizeData(ref)
#' colData(ref)$label.main <- rep(c("A", "B"), length.out = ncol(ref))
#' sce <- RunSymphonyMapping(sce, ref, labels = "label.main")
#' colnames(colData(sce))
#' }
RunSymphonyMapping <- function(object, ref, labels = NULL, vars = NULL,
                               k = 5, layer = NULL, name = "symphony_map", ...) {
    if (!requireNamespace("symphony", quietly = TRUE)) {
        stop(
            "Package 'symphony' is needed for this function to work. ",
            "It is no longer available on CRAN; please install it from ",
            "GitHub with: remotes::install_github('immunogenomics/symphony')",
            call. = FALSE
        )
    }
    if (!is(object, "SingleCellExperiment")) {
        stop("`object` must be a SingleCellExperiment object.")
    }
    if (!is(ref, "SingleCellExperiment")) {
        stop("`ref` must be a SingleCellExperiment object.")
    }

    if (is.null(labels)) {
        if ("label.main" %in% colnames(SummarizedExperiment::colData(ref))) {
            label_col <- "label.main"
        } else if ("label" %in% colnames(SummarizedExperiment::colData(ref))) {
            label_col <- "label"
        } else {
            stop("Please specify `labels` for the reference dataset.")
        }
    } else if (length(labels) == 1 && is.character(labels) &&
               labels %in% colnames(SummarizedExperiment::colData(ref))) {
        label_col <- labels
    } else {
        label_col <- "symphony_label_temp"
        ref[[label_col]] <- as.character(labels)
    }
    ref_labels <- as.character(SummarizedExperiment::colData(ref)[[label_col]])

    common_genes <- intersect(rownames(object), rownames(ref))
    if (length(common_genes) == 0) {
        stop("No common genes between query and reference objects.")
    }
    # Subset a WORKING copy, not `object`: the query used to be returned with
    # only the reference's genes (pbmc4k 33,694 -> 30,205 in the 2026-11-28 run),
    # silently dropping every gene the reference lacks. A mapping writes two
    # columns; it must not change the feature space.
    query_full <- object
    object <- object[common_genes, , drop = FALSE]
    ref <- ref[common_genes, , drop = FALSE]

    src <- if (is.null(layer)) {
        sclet_resolve_expression_source(
            object, prefer_nonscaled = TRUE,
            fallback_layers = c("logcounts"), context = "Symphony mapping"
        )
    } else {
        sclet_resolve_expression_source(
            object, layer = layer, context = "Symphony mapping"
        )
    }
    ref_src <- if (!is.null(layer) && layer %in% Layers(ref)) {
        sclet_resolve_expression_source(
            ref, layer = layer, context = "Symphony reference"
        )
    } else {
        sclet_resolve_expression_source(
            ref, prefer_nonscaled = TRUE,
            fallback_layers = c("logcounts"), context = "Symphony reference"
        )
    }

    ref_exp <- as.matrix(SummarizedExperiment::assay(ref, ref_src$assay))
    ref_meta <- as.data.frame(SummarizedExperiment::colData(ref))

    cli::cli_alert_info("Building Symphony reference with {.val {ncol(ref_exp)}} cells")
    sym_ref <- symphony::buildReference(
        exp_ref = ref_exp,
        metadata_ref = ref_meta,
        vars = vars,
        verbose = FALSE,
        ...
    )

    query_exp <- as.matrix(SummarizedExperiment::assay(object, src$assay))
    query_meta <- as.data.frame(SummarizedExperiment::colData(object))

    cli::cli_alert_info("Mapping {.val {ncol(query_exp)}} query cells onto reference")
    sym_query <- symphony::mapQuery(
        exp_query = query_exp,
        metadata_query = query_meta,
        ref_obj = sym_ref,
        vars = vars,
        verbose = FALSE,
        do_normalize = FALSE
    )

    cli::cli_alert_info("Predicting labels via k-NN (k = {.val {k}})")
    sym_query <- symphony::knnPredict(
        sym_query,
        sym_ref,
        train_labels = ref_labels,
        k = k,
        save_as = "symphony_predicted",
        confidence = TRUE
    )

    predicted_labels <- sym_query$meta_data$symphony_predicted
    # symphony::knnPredict(save_as = "symphony_predicted", confidence = TRUE) writes
    # the score to `<save_as>_prob` (symphony 0.1.3). This read used to ask for
    # `<save_as>_confidence`, got NULL, fell through to NA, and every query cell
    # got `symphony_confidence = NA` while the step still completed and wrote its
    # evidence node (the node carries cell counts only, so it could not see it).
    # Found 2026-11-28 by the first real execution of map_reference_symphony.
    pred_confidence <- sym_query$meta_data$symphony_predicted_prob
    if (is.null(pred_confidence)) {
        stop(
            "symphony::knnPredict did not return `symphony_predicted_prob`; ",
            "found meta_data columns: ",
            paste(colnames(sym_query$meta_data), collapse = ", "),
            ". The symphony version may have renamed its confidence column.",
            call. = FALSE
        )
    }

    query_full$symphony_predicted <- as.character(predicted_labels)
    query_full$symphony_confidence <- as.numeric(pred_confidence)
    object <- query_full

    object <- sclet_cache_put(
        object,
        "mapping",
        list(
            id = name,
            method = "Symphony",
            label_col = "symphony_predicted",
            confidence_col = "symphony_confidence",
            k = k,
            vars = vars,
            n_common_genes = length(common_genes),
            timestamp = Sys.time()
        )
    )
    object <- sclet_set_analysis_state(
        object = object,
        type = "mapping",
        id = name,
        method = "Symphony",
        inputs = list(
            layer = src$layer,
            assay = src$assay,
            vars = vars,
            k = k
        ),
        artifacts = list(
            analysis_key = "mapping",
            label_col = "symphony_predicted",
            confidence_col = "symphony_confidence"
        ),
        summary = list(
            n_query_cells = ncol(object),
            n_ref_cells = ncol(ref),
            n_common_genes = length(common_genes)
        )
    )
    object <- sclet_log_command(
        object,
        "RunReferenceMapping",
        params = list(
            method = "Symphony",
            vars = vars,
            k = k,
            layer = src$layer,
            name = name
        ),
        outputs = list(
            analysis = "mapping",
            state = "mapping"
        )
    )

    object
}

#' Plot query groups versus transferred reference labels
#'
#' This visualization summarizes label transfer results as a heatmap whose rows
#' are query groups (for example clusters) and whose columns are predicted
#' reference labels.
#'
#' @title plot_reference_label_transfer_heatmap
#' @param object A SingleCellExperiment object.
#' @param group.by Query grouping variable. If `NULL`, uses `ActiveIdent(object)`.
#'   The special value `"colLabels"` uses `SingleCellExperiment::colLabels(object)`.
#' @param id Optional mapping record id. If `NULL`, uses the active mapping record.
#' @param labels_col Optional predicted-label column in `colData(object)`. If
#'   `NULL`, resolves it from the selected mapping record.
#' @param normalize One of `"row"`, `"column"`, or `"none"`.
#' @param show_text Logical. If `TRUE`, draws values on the tiles.
#' @param digits Integer. Number of digits to show when normalized values are plotted.
#' @param low,high Colors for the fill gradient.
#' @return A ggplot object.
#' @export
#' @examples
#' sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
#' colData(sce)$SingleR_labels <- rep(c("T_cell", "B_cell"), length.out = ncol(sce))
#' colData(sce)$cluster <- rep(c("c1", "c2"), length.out = ncol(sce))
#' sce <- upgrade_state(sce, verbose = FALSE)
#' p <- plot_reference_label_transfer_heatmap(sce, group.by = "cluster")
#' nrow(p$data)
plot_reference_label_transfer_heatmap <- function(
    object,
    group.by = NULL,
    id = NULL,
    labels_col = NULL,
    normalize = c("row", "column", "none"),
    show_text = TRUE,
    digits = 2,
    low = "white",
    high = "#B2182B"
) {
    if (!requireNamespace("ggplot2", quietly = TRUE)) {
        stop("Package 'ggplot2' is needed for this function to work. Please install it.")
    }

    normalize <- match.arg(normalize)
    mapping_record <- get_mapping(object, id = id)
    if (is.null(mapping_record)) {
        stop("No mapping results found. Please run RunReferenceMapping() first.")
    }

    if (is.null(labels_col)) {
        labels_col <- mapping_record$artifacts$labels_col
    }
    if (is.null(labels_col) || !labels_col %in% colnames(SummarizedExperiment::colData(object))) {
        stop("Could not resolve a valid transferred-label column from the mapping record.")
    }

    if (is.null(group.by)) {
        group.by <- ActiveIdent(object)
    }
    if (is.null(group.by)) {
        stop("No active identity found. Please provide `group.by`.")
    }

    if (identical(group.by, "colLabels")) {
        query_group <- SingleCellExperiment::colLabels(object)
        if (is.null(query_group)) {
            stop("group.by is 'colLabels' but `colLabels(object)` is empty.")
        }
    } else if (group.by %in% colnames(SummarizedExperiment::colData(object))) {
        query_group <- SummarizedExperiment::colData(object)[[group.by]]
    } else {
        stop(sprintf("Grouping column '%s' not found in colData(object).", group.by))
    }

    reference_label <- SummarizedExperiment::colData(object)[[labels_col]]
    keep <- !is.na(query_group) & !is.na(reference_label)
    if (!any(keep)) {
        stop("No non-missing query groups and transferred labels available to plot.")
    }

    df <- data.frame(
        query_group = as.character(query_group[keep]),
        reference_label = as.character(reference_label[keep]),
        stringsAsFactors = FALSE
    )

    heatmap_df <- as.data.frame(
        table(
            query_group = df$query_group,
            reference_label = df$reference_label
        ),
        stringsAsFactors = FALSE
    )

    heatmap_df$query_group <- factor(heatmap_df$query_group, levels = unique(df$query_group))
    heatmap_df$reference_label <- factor(heatmap_df$reference_label, levels = unique(df$reference_label))

    if (identical(normalize, "row")) {
        totals <- ave(heatmap_df$Freq, heatmap_df$query_group, FUN = sum)
        heatmap_df$value <- ifelse(totals > 0, heatmap_df$Freq / totals, NA_real_)
        heatmap_df$label <- formatC(heatmap_df$value, digits = digits, format = "f")
        fill_name <- "Row proportion"
    } else if (identical(normalize, "column")) {
        totals <- ave(heatmap_df$Freq, heatmap_df$reference_label, FUN = sum)
        heatmap_df$value <- ifelse(totals > 0, heatmap_df$Freq / totals, NA_real_)
        heatmap_df$label <- formatC(heatmap_df$value, digits = digits, format = "f")
        fill_name <- "Column proportion"
    } else {
        heatmap_df$value <- heatmap_df$Freq
        heatmap_df$label <- as.character(heatmap_df$Freq)
        fill_name <- "Count"
    }

    p <- ggplot2::ggplot(
        heatmap_df,
        ggplot2::aes(x = .data$reference_label, y = .data$query_group, fill = .data$value)
    ) +
        ggplot2::geom_tile(color = "white", linewidth = 0.3) +
        ggplot2::scale_fill_gradient(low = low, high = high, name = fill_name) +
        ggplot2::labs(
            x = "Predicted reference label",
            y = if (identical(group.by, "colLabels")) "Query group (colLabels)" else group.by
        ) +
        ggplot2::theme_minimal() +
        ggplot2::theme(
            axis.text.x = ggplot2::element_text(angle = 45, hjust = 1),
            panel.grid = ggplot2::element_blank()
        )

    if (isTRUE(show_text)) {
        p <- p + ggplot2::geom_text(ggplot2::aes(label = .data$label), size = 3)
    }

    p
}

#' Plot mapping confidence by transferred label
#'
#' This plot summarizes the confidence or score associated with transferred
#' reference labels. For `KNN` backends this usually corresponds to the
#' majority-neighbor proportion; for `SingleR` it uses the stored delta-based
#' score when available.
#'
#' @title plot_reference_label_confidence
#' @param object A SingleCellExperiment object.
#' @param id Optional mapping record id. If `NULL`, uses the active mapping record.
#' @param labels_col Optional transferred-label column in `colData(object)`. If
#'   `NULL`, resolves it from the selected mapping record.
#' @param score_col Optional confidence-score column in `colData(object)`. If
#'   `NULL`, resolves it from the selected mapping record.
#' @param type One of `"violin"` or `"boxplot"`.
#' @param sort_by_score Logical. If `TRUE`, orders labels by median score.
#' @param point_size Numeric. Point size for jittered observations.
#' @param jitter_width Numeric. Jitter width for overlaid points.
#' @return A ggplot object.
#' @export
#' @examples
#' sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
#' colData(sce)$SingleR_labels <- rep(c("T_cell", "B_cell"), length.out = ncol(sce))
#' colData(sce)$singler_score <- seq_len(ncol(sce))
#' sce <- upgrade_state(sce, verbose = FALSE)
#' p <- plot_reference_label_confidence(sce, labels_col = "SingleR_labels",
#'     score_col = "singler_score")
#' nrow(p$data)
plot_reference_label_confidence <- function(
    object,
    id = NULL,
    labels_col = NULL,
    score_col = NULL,
    type = c("violin", "boxplot"),
    sort_by_score = TRUE,
    point_size = 0.5,
    jitter_width = 0.15
) {
    if (!requireNamespace("ggplot2", quietly = TRUE)) {
        stop("Package 'ggplot2' is needed for this function to work. Please install it.")
    }

    type <- match.arg(type)
    mapping_record <- get_mapping(object, id = id)
    if (is.null(mapping_record)) {
        stop("No mapping results found. Please run RunReferenceMapping() first.")
    }

    if (is.null(labels_col)) {
        labels_col <- mapping_record$artifacts$labels_col
    }
    if (is.null(score_col)) {
        score_col <- mapping_record$artifacts$score_col
    }
    if (is.null(labels_col) || !labels_col %in% colnames(SummarizedExperiment::colData(object))) {
        stop("Could not resolve a valid transferred-label column from the mapping record.")
    }
    if (is.null(score_col) || !score_col %in% colnames(SummarizedExperiment::colData(object))) {
        stop("Could not resolve a valid confidence-score column from the mapping record.")
    }

    df <- data.frame(
        reference_label = SummarizedExperiment::colData(object)[[labels_col]],
        score = SummarizedExperiment::colData(object)[[score_col]],
        stringsAsFactors = FALSE
    )
    df <- df[!is.na(df$reference_label) & !is.na(df$score), , drop = FALSE]
    if (nrow(df) == 0) {
        stop("No non-missing transferred labels and confidence scores available to plot.")
    }

    if (isTRUE(sort_by_score)) {
        med <- stats::aggregate(score ~ reference_label, data = df, FUN = stats::median)
        med <- med[order(med$score, decreasing = TRUE), , drop = FALSE]
        df$reference_label <- factor(df$reference_label, levels = med$reference_label)
    } else {
        df$reference_label <- factor(df$reference_label, levels = unique(df$reference_label))
    }

    p <- ggplot2::ggplot(df, ggplot2::aes(x = .data$reference_label, y = .data$score))
    if (identical(type, "violin")) {
        p <- p + ggplot2::geom_violin(
            ggplot2::aes(fill = .data$reference_label),
            color = NA,
            alpha = 0.7,
            scale = "width"
        )
    } else {
        p <- p + ggplot2::geom_boxplot(
            ggplot2::aes(fill = .data$reference_label),
            outlier.shape = NA,
            alpha = 0.7
        )
    }

    p +
        ggplot2::geom_jitter(width = jitter_width, size = point_size, alpha = 0.35) +
        ggplot2::labs(
            x = "Predicted reference label",
            y = "Confidence / score"
        ) +
        ggplot2::theme_minimal() +
        ggplot2::theme(
            axis.text.x = ggplot2::element_text(angle = 45, hjust = 1),
            legend.position = "none",
            panel.grid.minor = ggplot2::element_blank()
        )
}
