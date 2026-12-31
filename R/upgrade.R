# upgrade_state(): bring an object written by an older release up to the current
# record contract.
#
# WHY THIS FILE EXISTS (2026-12 redesign, stage 6)
#
# Three results used to be manufactured *at read time*: `get_annotation()` and
# `get_mapping()` built a record out of a `SingleR_labels` colData column, and
# `get_integration()` built one out of the legacy batch correction. That made
# `has_annotation(sce)` true for an object that never ran an annotation step,
# and it meant the answer depended on which getter you asked rather than on what
# the object recorded.
#
# The fix is not to keep the trick, and not to break the objects that rely on
# it: it is to write those records ONCE, explicitly, and then read records only.
# `upgrade_state()` is that moment. Call it on an old `.rds` and the rest of the
# package stops having to guess.
#
# What it does, in order:
#   1. materialise the SingleR annotation and mapping records;
#   2. materialise the batch-correction integration record;
#   3. move `state$features$hvg` into a `preprocess`/`hvg` record;
#   4. collapse `states$superseded` (unbounded, one full copy per re-run) into
#      the single `states$previous` entry the current writer keeps;
#   5. complete every existing record and stamp the record `schema`.
#
# It is idempotent: running it twice changes nothing the second time.

#' The SingleR record an annotation reader used to invent on the fly
#' @keywords internal
#' @noRd
sclet_derive_annotation_record <- function(object, requested_id = NULL) {
    if (!sclet_singleR_column_present(object, requested_id)) {
        return(NULL)
    }
    cd <- SummarizedExperiment::colData(object)
    list(
        id = "singler",
        type = "annotation",
        method = "SingleR",
        artifacts = list(
            labels_col = "SingleR_labels",
            pruned_labels_col = if ("SingleR_pruned.labels" %in% colnames(cd)) {
                "SingleR_pruned.labels"
            } else {
                NULL
            }
        ),
        summary = list(n_labels = length(unique(cd$SingleR_labels)))
    )
}

#' The mapping record an annotation reader used to invent on the fly
#' @keywords internal
#' @noRd
sclet_derive_mapping_record <- function(object, requested_id = NULL) {
    if (!sclet_singleR_column_present(object, requested_id)) {
        return(NULL)
    }
    cd <- SummarizedExperiment::colData(object)
    list(
        id = "singler",
        type = "mapping",
        method = "SingleR",
        inputs = list(mode = "label_transfer"),
        artifacts = list(
            labels_col = "SingleR_labels",
            pruned_labels_col = if ("SingleR_pruned.labels" %in% colnames(cd)) {
                "SingleR_pruned.labels"
            } else {
                NULL
            },
            mapping_type = "reference_mapping"
        ),
        summary = list(n_labels = length(unique(cd$SingleR_labels)))
    )
}

#' Does this object carry the SingleR stand-in column?
#'
#' TRUE only when the caller named no id, or named that record's own id
#' ("singler"). A typo'd id is "no such record", not a SingleR record --
#' `has_annotation(sce, id = "typo")` used to be TRUE.
#'
#' @keywords internal
#' @noRd
sclet_singleR_column_present <- function(object, requested_id = NULL) {
    if (!is.null(requested_id) && !identical(requested_id, "singler")) {
        return(FALSE)
    }
    "SingleR_labels" %in% colnames(SummarizedExperiment::colData(object))
}

#' The integration record a batch correction used to stand in for
#' @keywords internal
#' @noRd
sclet_derive_integration_record <- function(object, id = NULL) {
    # Only a caller who named no id gets the batch-correction stand-in: naming
    # an id is a question about that record, and a stand-in is not an answer.
    batch <- get_batch(object)
    if (!is.null(id) || is.null(batch)) {
        return(NULL)
    }
    record <- sclet_normalize_analysis_record(
        type = "integration",
        id = "batchcorrect",
        analysis = batch,
        default_method = batch$method
    )
    record$type <- "integration"
    record$artifacts <- utils::modifyList(
        list(layer = "corrected", analysis_key = "batch"),
        record$artifacts
    )
    if (is.null(record$summary$n_hvg) && !is.null(batch$hvg_n)) {
        record$summary$n_hvg <- batch$hvg_n
    }
    record
}


#' Legacy flat `analyses` keys and the record type each one belongs to
#'
#' The flat table wrote the result at the top level of an arbitrary list, keyed
#' by an engine name (or `engine::id`); the typed record keeps the same content
#' under `artifacts`. One table says which is which, so the migration is a loop
#' rather than twenty special cases.
#'
#' @keywords internal
#' @noRd
sclet_upgrade_flat_keys <- function() {
    c(
        milo = "milo",
        supercell = "aggregation",
        cellchat = "communication",
        cellphonedb = "communication",
        nichenet = "communication",
        rare_cells = "rare_cells",
        augur = "priority",
        colocalization = "spatial",
        spatial_niche = "spatial",
        spatial_deconv = "spatial",
        celloracle = "perturbation",
        velocity = "velocity",
        regvelo = "velocity",
        scenic = "scenic",
        geneset_scoring = "geneset_scoring",
        malignant_cnv = "cnv",
        malignancy = "malignancy",
        phenotype_call = "phenotype",
        multimodal_adt = "multimodal",
        multimodal_atac = "multimodal",
        multimodal_workflow = "multimodal",
        batch = "integration",
        trajectory = "trajectory",
        mapping = "mapping",
        cellrank = "trajectory"
    )
}

#' Turn every legacy flat analysis into a typed record
#'
#' Idempotent: a key whose record already exists under the same id is skipped,
#' so a migrated object keeps answering from the record and never from the table.
#'
#' @keywords internal
#' @noRd
sclet_upgrade_flat_records <- function(object) {
    state <- sclet_get_state(object)
    analyses <- state$cache
    if (!length(analyses)) {
        return(object)
    }
    keys <- sclet_upgrade_flat_keys()
    for (key in names(analyses)) {
        value <- analyses[[key]]
        if (!is.list(value)) {
            next
        }
        engine <- sub("::.*$", "", key)
        # `keys` is a named atomic vector: `keys[[engine]]` raises "subscript
        # out of bounds" for a missing name instead of returning NULL, so test
        # membership first. Unmapped keys are routine (workflow summaries,
        # `state_priority`, `ai_plan_*`, …) and must be skipped, not fatal.
        type <- if (engine %in% names(keys)) keys[[engine]] else NULL
        if (is.null(type)) {
            next                      # a workflow summary, or a key we do not own
        }
        id <- if (grepl("::", key, fixed = TRUE)) sub("^.*::", "", key) else key
        id <- as.character(value$id %||% id)
        if (!is.null(sclet_get_state_record(object, type, id = id))) {
            next
        }
        artifacts <- value[setdiff(names(value), c("id", "method", "timestamp"))]
        # The flat key WAS the engine: record it, or a filtered read
        # (`get_milo()` asks for engine "milo") cannot find the migrated record
        # it was looking at a moment ago.
        if (is.null(artifacts$analysis_key)) {
            artifacts$analysis_key <- engine
        }
        object <- sclet_set_state_record(
            object, type,
            id = id,
            active = is.null(sclet_get_active_state(object, type)),
            value = list(
                method = value$method,
                artifacts = artifacts,
                summary = list()
            )
        )
    }
    object
}

#' Types whose pre-contract home was a `metadata` key rather than the table
#'
#' `metadata$slingshot_info`, `metadata$milo_results` and `metadata$SuperCell`
#' were the original result slots, read by the accessors through `legacy_key`.
#' `sclet_get_legacy_analysis_record()` already knows how to reshape each one.
#'
#' @keywords internal
#' @noRd
sclet_upgrade_legacy_types <- function() {
    c("trajectory", "milo", "aggregation", "batch")
}

#' Storage home for each legacy metadata slot
#'
#' `metadata$batch_correction` is not a `batch` record type (there is none):
#' `get_batch()` reads the `integration` record whose id is `batchcorrect`,
#' and the other three slots keep their own type under a `legacy_` id.
#' @keywords internal
#' @noRd
sclet_upgrade_legacy_targets <- function() {
    list(
        trajectory  = list(type = "trajectory",  id = "legacy_trajectory"),
        milo        = list(type = "milo",        id = "legacy_milo"),
        aggregation = list(type = "aggregation", id = "legacy_aggregation"),
        batch       = list(type = "integration", id = "batchcorrect")
    )
}

#' Turn each legacy metadata slot into a typed record
#' @keywords internal
#' @noRd
sclet_upgrade_legacy_metadata <- function(object) {
    targets <- sclet_upgrade_legacy_targets()
    for (slot in sclet_upgrade_legacy_types()) {
        target <- targets[[slot]]
        record <- tryCatch(
            sclet_get_legacy_analysis_record(object, slot),
            error = function(e) NULL
        )
        if (is.null(record)) {
            next
        }
        type <- target$type
        id <- target$id
        if (!is.null(sclet_get_state_record(object, type, id = id))) {
            next
        }
        artifact_keys <- setdiff(names(record), c("method"))
        object <- sclet_set_state_record(
            object, type,
            id = id,
            active = is.null(sclet_get_active_state(object, type)),
            value = list(
                method = record$method %||% "legacy",
                artifacts = record[artifact_keys],
                summary = list()
            )
        )
    }
    object
}

#' The preprocess record an HVG selection used to be a state key
#'
#' @keywords internal
#' @noRd
sclet_upgrade_hvg_key <- function(object) {
    state <- sclet_get_state(object)
    hvg <- state$features$hvg
    if (is.null(hvg)) {
        return(object)
    }
    object <- sclet_set_hvg_state(
        object,
        nfeatures = hvg$n,
        method = hvg$method,
        hvgcols = hvg$rowData_cols,
        selected = hvg$selected
    )
    state <- sclet_get_state(object)
    state$features$hvg <- NULL
    sclet_set_state(object, state)
}

#' Collapse the unbounded superseded history into one previous version per id
#'
#' @keywords internal
#' @noRd
sclet_upgrade_trim_history <- function(object) {
    state <- sclet_get_state(object)
    superseded <- state$states$superseded
    flat <- state$superseded_cache
    if (is.null(superseded) && is.null(flat)) {
        return(object)
    }
    if (!is.null(superseded)) {
        prior <- state$states$previous
        if (is.null(prior)) prior <- list()
        for (type in names(superseded)) {
            for (id in names(superseded[[type]])) {
                versions <- superseded[[type]][[id]]
                if (!length(versions)) next
                bucket <- prior[[type]]
                if (is.null(bucket)) bucket <- list()
                bucket[[id]] <- versions[[length(versions)]]   # the last one
                prior[[type]] <- bucket
            }
        }
        state$states$previous <- prior
        state$states$superseded <- NULL
    }
    if (!is.null(flat)) {
        state$previous_cache <- utils::modifyList(
            state$previous_cache %||% list(),
            lapply(flat, function(versions) versions[[length(versions)]])
        )
        state$superseded_cache <- NULL
    }
    sclet_set_state(object, state)
}

#' Upgrade an object to the current analysis-record contract
#'
#' Brings a `SingleCellExperiment` written by an older sclet up to date: results
#' that older readers used to synthesise on the fly (a `SingleR_labels` column
#' standing in for an annotation, a batch correction standing in for an
#' integration) become real records, an HVG selection stored in the state moves
#' into a record, and the unbounded re-run history collapses to one previous
#' version per record. Nothing is recomputed.
#'
#' Run it once after loading a saved object from an older release. It is
#' idempotent, and a no-op on an object that is already current.
#'
#' @param object a SingleCellExperiment
#' @param verbose report what was upgraded
#' @return the upgraded object
#' @export
#' @examples
#' sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
#' SummarizedExperiment::colData(sce)$SingleR_labels <- rep(c("a", "b"), 10)
#' sce <- upgrade_state(sce)
#' has_annotation(sce)
upgrade_state <- function(object, verbose = TRUE) {
    if (!inherits(object, "SingleCellExperiment")) {
        stop("`object` must be a SingleCellExperiment.", call. = FALSE)
    }
    before <- sclet_upgrade_count(object)
    object <- sclet_init_state(object)

    # History first: every record write below drops `states$superseded` on
    # purpose (it is unbounded and nothing reads it), so the one chance to keep
    # the last previous version per id is before the first write.
    object <- sclet_upgrade_trim_history(object)

    for (type in c("annotation", "mapping")) {
        derived <- switch(type,
            annotation = sclet_derive_annotation_record(object, NULL),
            mapping = sclet_derive_mapping_record(object, NULL)
        )
        if (!is.null(derived) &&
            is.null(sclet_get_state_record(object, type, id = derived$id))) {
            # Active only when nothing else is: a migration must not make an
            # object that already has an annotation start answering with the
            # colData stand-in instead.
            object <- sclet_set_state_record(
                object, type,
                id = derived$id,
                active = is.null(sclet_get_active_state(object, type)),
                value = derived
            )
        }
    }

    derived <- sclet_derive_integration_record(object, NULL)
    if (!is.null(derived) &&
        is.null(sclet_get_state_record(object, "integration", id = derived$id))) {
        object <- sclet_set_state_record(
            object, "integration",
            id = derived$id,
            active = is.null(sclet_get_active_state(object, "integration")),
            value = derived
        )
    }

    object <- sclet_upgrade_flat_records(object)
    object <- sclet_upgrade_legacy_metadata(object)
    object <- sclet_upgrade_hvg_key(object)

    state <- sclet_get_state(object)
    # Records written before the constructor existed are bare lists with no
    # class, no `schema` and no empty default fields. Complete them in place so
    # the first re-run after an upgrade compares like with like instead of
    # filing a spurious revision (sclet_set_state_record() compares unclassed
    # records, including `schema` and the filled defaults). Salvage the two
    # obvious omissions of bare legacy records (`type` from the outer list key,
    # a scalar `artifacts` field). Anything still uncompletable is left as-is
    # and the schema is NOT stamped, so the object knows it is not current and
    # a later upgrade can retry once the record is fixed.
    failed <- character()
    for (type in names(state$states$records)) {
        for (id in names(state$states$records[[type]])) {
            record <- state$states$records[[type]][[id]]
            if (is.list(record)) {
                if (is.null(record$type)) {
                    record$type <- type
                }
                if (!is.null(record$artifacts) && !is.list(record$artifacts)) {
                    record$artifacts <- stats::setNames(list(record$artifacts),
                        "legacy_artifact")
                }
            }
            completed <- tryCatch(
                sclet_complete_record(record),
                error = function(e) NULL
            )
            if (!is.null(completed)) {
                completed$revision <- as.integer(completed$revision %||% 1L)
                state$states$records[[type]][[id]] <- completed
            } else {
                failed <- c(failed, paste0(type, "/", id))
            }
        }
    }
    if (length(failed)) {
        warning("upgrade_state(): ", length(failed), " record(s) could not be ",
            "completed and were left as-is (", paste(failed, collapse = ", "),
            "); the schema was not stamped so the next upgrade can retry.",
            call. = FALSE)
    } else {
        state$schema <- sclet_record_schema()
    }
    object <- sclet_set_state(object, state)

    after <- sclet_upgrade_count(object)
    if (isTRUE(verbose) && after > before) {
        message("upgrade_state(): materialised ", after - before,
            " record(s); the object now carries ", after, ".")
    }
    object
}

#' How many records does this object carry?
#' @keywords internal
#' @noRd
sclet_upgrade_count <- function(object) {
    records <- sclet_get_state_records(object)
    sum(vapply(records, length, integer(1L)))
}
