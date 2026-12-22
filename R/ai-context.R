#' Build a stable AI-facing analysis ledger
#' Build a stable AI-facing analysis ledger
#'
#' `GetAnalysisLedger()` returns a bounded, versioned view of the current
#' `SingleCellExperiment` analysis state. It includes deterministic dataset
#' metadata, the active view, health flags from [Status()], analysis and state
#' records, and conservative read-only capability information. Expression
#' matrices and other large objects are represented by size/type references;
#' they are never copied into the ledger.
#'
#' @section The fingerprint:
#' `ledger$fingerprint` (`sclet-ai-<16 hex>`, xxhash64) identifies the object a
#' plan was validated against. It covers the ledger state -- which analyses,
#' records and reductions exist, so recording a round changes it by design --
#' **and** a data identity: a digest of the cell and feature names plus a
#' *sampled*, position-sensitive digest of the main assay (`counts` if present,
#' else the first assay). For a sparse matrix that is its dimensions and an
#' evenly strided sample of at most 200,000 entries each of the non-zero values,
#' their row indices and the column pointers; for a dense matrix a strided
#' sample of its cells. A disk-backed or delayed matrix is **not** read: its
#' `fingerprint_basis$data_digest` is `"unavailable: <class>"` and only its
#' dimensions and names are covered. The components are listed in
#' `ledger$fingerprint_basis`.
#'
#' The fingerprint is invariant to `include_artifacts` and `include_data` (they
#' change what the ledger renders, not the object). It is an *identity check,
#' not a tamper seal*: permuting cells, shuffling counts or swapping in another
#' dataset of the same shape changes it, but an edit confined to positions the
#' sample does not visit in a very large matrix is not guaranteed to. It also
#' does not cover `colData` values or reduced dimensions beyond what the
#' ledger records about them. Fingerprints made by earlier versions of sclet
#' (an 8-hex checksum of the ledger state alone) never match, so a plan
#' validated before upgrading must be validated again.
#'
#' @param object A `SingleCellExperiment` object.
#' @param detail Detail level. One of `"summary"` or `"full"`.
#' @param target Optional context target(s), such as `"status"`, `"qc"`,
#'   `"planning"`, `"markers"`, `"trajectory"`, `"velocity"`,
#'   `"perturbation"`, or `"report"`.
#' @param include_artifacts Logical. Include bounded artifact references in
#'   analysis records. Defaults to `FALSE`, which also hides the `findings` a
#'   recorded AI result keeps under `artifacts` -- read a result back with
#'   `include_artifacts = TRUE`, or its findings come back empty rather than
#'   absent (a silent-empty trap measured 2026-10-20).
#' @param include_data Logical. Include bounded metadata previews and assay
#'   dimensions. Complete expression matrices are never included. Defaults to
#'   `FALSE`.
#'   dimensions. Complete expression matrices are never included. Defaults to
#'   `FALSE`.
#' @return A versioned, bounded AI context list.
#' @examples
#' sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
#' ledger <- GetAnalysisLedger(sce)
#' ledger$dataset$n_cells
#' ledger$fingerprint
#' @export
GetAnalysisLedger <- function(
    object,
    detail = c("summary", "full"),
    target = NULL,
    include_artifacts = FALSE,
    include_data = FALSE
) {
    detail <- match.arg(detail)
    sclet_ai_build_context(
        object = object,
        target = target,
        detail = detail,
        include_artifacts = isTRUE(include_artifacts),
        include_data = isTRUE(include_data)
    )
}

sclet_ai_context <- function(
    object,
    target = c(
        "status", "qc", "planning", "markers", "trajectory",
        "velocity", "perturbation", "report"
    ),
    detail = c("summary", "full"),
    registry = NULL
) {
    detail <- match.arg(detail)
    sclet_ai_build_context(
        object = object,
        target = target,
        detail = detail,
        registry = registry,
        include_artifacts = FALSE,
        include_data = FALSE
    )
}

sclet_ai_build_context <- function(
    object,
    target = NULL,
    detail = c("summary", "full"),
    registry = NULL,
    include_artifacts = FALSE,
    include_data = FALSE
) {
    detail <- match.arg(detail)
    # The documented public door (GetAnalysisLedger) used to return an empty
    # available_actions list because only model-bound callers injected a
    # registry. Fill it for every ledger: an agent reading the ledger must see
    # the real action catalog (2026-12-11). The fingerprint projection drops
    # this field below, so a catalog refresh does not look like an object change.
    if (is.null(registry)) {
        # Through the hook, not the catalogue directly: the ledger must not
        # depend on the engine that runs the plans (stage 5). With no AI layer
        # installed this returns an empty catalogue and `capabilities` is empty;
        # everything else in the ledger still answers.
        registry <- sclet_ai_catalogue(object, include = "all")
    }
    status <- Status(object)
    state <- sclet_get_state(object)
    target <- sclet_ai_normalize_target(target)
    records <- sclet_ai_collect_records(
        object = object,
        state = state,
        detail = detail,
        target = target,
        include_artifacts = include_artifacts,
        include_data = include_data
    )

    dataset <- sclet_ai_dataset_summary(object, include_data = include_data)
    active_view <- status$active
    if (is.null(active_view)) {
        active_view <- list()
    }
    active_states <- tryCatch(
        sclet_get_active_state(object),
        error = function(e) list()
    )
    health <- status$health
    if (is.null(health)) {
        health <- list()
    }

    result <- list(
        schema_version = "1.0",
        # Which build produced this ledger. The package version alone is not
        # enough: during 2026-10-19/20 the installed tree sat two days behind
        # the source at the SAME version number, and only a schema difference
        # revealed it. `sclet_version` plus the install timestamp makes "which
        # code am I talking to" answerable from the ledger itself.
        sclet_version = tryCatch(
            as.character(utils::packageVersion("sclet")),
            error = function(e) NA_character_
        ),
        sclet_installed_at = tryCatch({
            path <- system.file("DESCRIPTION", package = "sclet")
            if (nzchar(path)) format(file.info(path)$mtime, "%Y-%m-%d %H:%M:%S") else NA_character_
        }, error = function(e) NA_character_),
        dataset = dataset,
        active_view = active_view,
        active_states = active_states,
        # The HVG selection is a result-shaping choice (`scran` and `seurat`
        # pick different genes) and it is stored only in the raw state, where
        # the ledger never looked: on PBMC 10k (2026-10-19) features$hvg held
        # n = 2000 / method = "scran" and nothing in the context said so, so a
        # next-round planner could not see, or reproduce, the choice in force.
        features = sclet_ai_hvg_features(object, state, include_data = include_data),
        health = health,
        analyses = records$analyses,
        state_records = records$state_records,
        workflows = records$workflows,
        lineage = records$lineage,
        analysis_story = sclet_ai_build_analysis_story(object, records, status),
        capabilities = sclet_ai_capabilities(status, records, object = object),
        blocked_actions = sclet_ai_blocked_actions(health),
        quality_checks = list(
            health = health,
            mainline_missing = sclet_ai_or(health$mainline_missing, character())
        ),
        available_actions = sclet_ai_describe_registry(registry),
        warnings = records$warnings
    )
    # The fingerprint is of the OBJECT: the ledger state (which analyses,
    # records and reductions exist) AND a data identity (dimnames digest plus a
    # sampled digest of the main assay, see `sclet_ai_object_identity()`). It is
    # still view-invariant -- `include_artifacts`/`include_data` change what the
    # ledger renders, not what the object is -- and a recorded round still
    # changes it, through the state half. The identity's components are listed
    # in `fingerprint_basis` so "why did this fingerprint change" is answerable.
    identity <- sclet_ai_object_identity(object)
    result$fingerprint <- sclet_ai_fingerprint(list(
        ledger = sclet_ai_fingerprint_projection(result),
        data = identity
    ))
    result$fingerprint_basis <- identity
    # Which package, R and backends produced these numbers. A ledger that cannot
    # answer that is not reproducible; it is left out of the fingerprint (an
    # upgrade is not a change to the object's state).
    result$runtime <- tryCatch(sclet_get_state(object)$runtime, error = function(e) NULL)
    result
}

sclet_ai_normalize_target <- function(target) {
    if (is.null(target)) {
        return(NULL)
    }
    target <- unique(tolower(trimws(as.character(target))))
    target[nzchar(target)]
}

sclet_ai_target_matches <- function(type, id, target) {
    if (is.null(target) || !length(target)) {
        return(TRUE)
    }
    known <- c(
        "status", "qc", "planning", "markers", "trajectory", "velocity",
        "perturbation", "report"
    )
    if (all(known %in% target) || "report" %in% target) {
        return(TRUE)
    }
    value <- tolower(paste(c(type, id), collapse = " "))
    aliases <- list(
        status = c("ai_evidence"),
        qc = c("qc", "preprocess", "clean", "doublet", "phenotype", "ai_evidence"),
        planning = c("workflow", "plan"),
        markers = c("marker", "enrichment", "detest", " da", "da ", "gene_set", "geneset"),
        trajectory = c("trajectory", "cellrank"),
        velocity = c("velocity", "regvelo"),
        perturbation = c("perturbation", "priority", "rare", "augur", "state_priority")
    )
    any(vapply(target, function(item) {
        if (item %in% names(aliases)) {
            if (!length(aliases[[item]])) {
                return(FALSE)
            }
            return(any(vapply(aliases[[item]], grepl, logical(1), x = value, fixed = TRUE)))
        }
        grepl(item, value, fixed = TRUE)
    }, logical(1)))
}

sclet_ai_evidence_record_is_completed <- function(record) {
    if (!is.list(record)) return(FALSE)
    record_status <- record$status
    if (is.character(record_status) && length(record_status) == 1L && record_status == "completed") {
        return(TRUE)
    }
    summary <- record$summary
    if (is.list(summary)) {
        summary_status <- summary$status
        if (is.character(summary_status) && length(summary_status) == 1L && summary_status == "completed") {
            return(TRUE)
        }
    }
    FALSE
}

sclet_ai_strip_evidence_for_interpretive <- function(normalized) {
    if (!is.list(normalized)) return(normalized)
    if (is.list(normalized$summary)) {
        keep <- c("id", "kind", "claim_level", "status")
        normalized$summary <- normalized$summary[intersect(names(normalized$summary), keep)]
    }
    normalized$artifacts <- NULL
    normalized$inputs <- NULL
    normalized
}

sclet_ai_target_exposes_full_evidence <- function(target) {
    # Internal ledger consumers call GetAnalysisLedger() without a target and
    # must see full evidence; only explicit interpretive targets are bounded.
    if (is.null(target) || !length(target)) return(TRUE)
    "report" %in% target
}

sclet_ai_collect_records <- function(
    object,
    state,
    detail,
    target,
    include_artifacts,
    include_data
) {
    entries <- list()
    keys <- character()
    warnings <- list()

    add_entry <- function(record, key, type, source) {
        if (is.null(record)) {
            return(invisible(NULL))
        }
        if (!is.list(record)) {
            record <- list(value = record)
        }
        id <- record$id
        if ((is.null(id) || !length(id)) && !identical(source, "legacy")) {
            id <- key
        }
        record_type <- record$type
        if (is.null(record_type) || !length(record_type)) {
            record_type <- type
        }
        if (identical(record_type, "ai_evidence") && !sclet_ai_evidence_record_is_completed(record)) {
            return(invisible(NULL))
        }
        entry_key <- as.character(key)
        if (!nzchar(entry_key)) {
            entry_key <- paste(record_type, id, sep = "::")
        }
        if (entry_key %in% keys) {
            entry_key <- paste(source, entry_key, sep = "::")
        }
        while (entry_key %in% keys) {
            entry_key <- paste0(entry_key, "_2")
        }
        match_id <- if (is.null(id)) key else id
        if (!sclet_ai_target_matches(record_type, match_id, target)) {
            return(invisible(NULL))
        }
        normalized <- sclet_ai_normalize_record(
            record = record,
            id = id,
            type = record_type,
            source = source,
            detail = detail,
            include_artifacts = include_artifacts,
            include_data = include_data
        )
        if (identical(record_type, "ai_evidence") && !sclet_ai_target_exposes_full_evidence(target)) {
            normalized <- sclet_ai_strip_evidence_for_interpretive(normalized)
        }
        entries[[entry_key]] <<- normalized
        keys <<- c(keys, entry_key)
        invisible(NULL)
    }

    registry <- state$cache
    if (!is.list(registry)) {
        registry <- list()
    }
    if (length(registry)) {
        registry_names <- names(registry)
        if (is.null(registry_names)) {
            registry_names <- paste0("analysis_", seq_along(registry))
        }
        for (i in seq_along(registry)) {
            record <- registry[[i]]
            fallback_type <- if (is.list(record)) record$type else NULL
            if (is.null(fallback_type)) {
                fallback_type <- registry_names[[i]]
            }
            add_entry(record, registry_names[[i]], fallback_type, "analysis")
        }
    }

    accessor_context <- tryCatch(get_analysis_context(object), error = function(e) NULL)
    accessor_records <- if (is.list(accessor_context)) accessor_context$records else NULL
    if (is.list(accessor_records) && length(accessor_records)) {
        for (nm in names(accessor_records)) {
            add_entry(accessor_records[[nm]], nm, nm, "accessor")
        }
    }

    legacy_types <- c("trajectory", "milo", "aggregation", "batch")
    for (type in legacy_types) {
        legacy_record <- tryCatch(
            sclet_get_legacy_analysis_record(object, type),
            error = function(e) NULL
        )
        if (!is.null(legacy_record)) {
            add_entry(legacy_record, paste0("legacy_", type), type, "legacy")
        }
    }

    state_records <- state$states$records
    if (!is.list(state_records)) {
        state_records <- list()
    }
    state_view <- list()
    if (length(state_records)) {
        for (type in names(state_records)) {
            type_records <- state_records[[type]]
            if (!is.list(type_records)) {
                next
            }
            type_view <- list()
            record_names <- names(type_records)
            if (is.null(record_names)) {
                record_names <- paste0(type, "_", seq_along(type_records))
            }
            for (i in seq_along(type_records)) {
                id <- if (is.list(type_records[[i]])) type_records[[i]]$id else NULL
                if (is.null(id)) {
                    id <- record_names[[i]]
                }
                if (identical(type, "ai_evidence") && !sclet_ai_evidence_record_is_completed(type_records[[i]])) {
                    next
                }
                if (sclet_ai_target_matches(type, id, target)) {
                    normalized <- sclet_ai_normalize_record(
                        record = type_records[[i]],
                        id = id,
                        type = type,
                        source = "state",
                        detail = detail,
                        include_artifacts = include_artifacts,
                        include_data = include_data
                    )
                    if (identical(type, "ai_evidence") && !sclet_ai_target_exposes_full_evidence(target)) {
                        normalized <- sclet_ai_strip_evidence_for_interpretive(normalized)
                    }
                    type_view[[record_names[[i]]]] <- normalized
                }
                add_entry(
                    record = type_records[[i]],
                    key = paste(type, id, sep = "::"),
                    type = type,
                    source = "state"
                )
            }
            if (length(type_view)) {
                state_view[[type]] <- type_view
            }
        }
    }

    workflow_view <- list()
    if (length(entries)) {
        for (nm in names(entries)) {
            record <- entries[[nm]]
            type <- record$type
            id <- record$id
            is_workflow <- grepl("workflow", tolower(paste(nm, type, id))) ||
                identical(tolower(as.character(type)), "state_priority")
            if (isTRUE(is_workflow)) {
                workflow_view[[nm]] <- record
            }
        }
    }

    lineage <- list()
    if (length(entries)) {
        for (nm in names(entries)) {
            record <- entries[[nm]]
            parents <- record$parents
            if (is.null(parents) && is.list(record$inputs)) {
                parents <- record$inputs$parents
            }
            lineage[[nm]] <- list(
                id = record$id,
                type = record$type,
                parents = if (is.null(parents)) NULL else parents
            )
        }
    }

    list(
        analyses = entries,
        state_records = state_view,
        workflows = workflow_view,
        lineage = lineage,
        warnings = warnings
    )
}

sclet_ai_build_analysis_story <- function(object, records, status) {
    analyses <- records$analyses
    if (!is.list(analyses)) {
        analyses <- list()
    }
    lineage <- records$state_records
    if (!is.list(records$lineage)) {
        lineage_map <- list()
    } else {
        lineage_map <- records$lineage
    }

    timeline <- list()
    unordered_keys <- character()
    analysis_keys <- names(analyses)

    for (key in analysis_keys) {
        record <- analyses[[key]]
        created_at <- record$created_at
        if (is.null(created_at) || !length(created_at)) {
            unordered_keys <- c(unordered_keys, key)
            created_at_str <- NULL
        } else {
            created_at_str <- as.character(created_at)
        }

        parents <- lineage_map[[key]]$parents
        if (is.null(parents)) {
            parents <- character()
        } else {
            parents <- as.character(parents)
        }
        parents <- intersect(parents, analysis_keys)

        timeline[[length(timeline) + 1L]] <- list(
            key = key,
            type = as.character(record$type %||% ""),
            id = if (is.null(record$id)) NULL else as.character(record$id),
            created_at = created_at_str,
            status = if (is.null(record$status)) NULL else as.character(record$status),
            method = if (is.null(record$method)) NULL else as.character(record$method),
            depends_on = parents
        )
    }

    if (length(timeline) > 1L) {
        has_time <- vapply(timeline, function(x) !is.null(x$created_at), logical(1L))
        if (any(has_time)) {
            parse_time <- function(x) {
                if (is.null(x$created_at)) return(NA_real_)
                t <- tryCatch(as.POSIXct(x$created_at, tryFormats = c(
                    "%Y-%m-%d %H:%M:%S", "%Y-%m-%d %H:%M:%OS",
                    "%Y/%m/%d %H:%M:%S", "%Y-%m-%dT%H:%M:%S",
                    "%Y-%m-%dT%H:%M:%OS"
                )), error = function(e) NA_real_)
                if (is.na(t)) NA_real_ else as.numeric(t)
            }
            times <- vapply(timeline, parse_time, numeric(1L))
            with_time <- which(!is.na(times))
            without_time <- which(is.na(times))
            if (length(with_time) > 1L) {
                ord <- order(times[with_time])
                with_time <- with_time[ord]
            }
            timeline <- timeline[c(with_time, without_time)]
        }
    }

    state_records <- records$state_records
    if (!is.list(state_records)) {
        state_records <- list()
    }

    user_decisions <- list()
    # Read user decisions from the object's raw state, not from the
    # target-filtered record list.
    #
    # The target filter decides which records a given context includes, and
    # `ai_evidence` is classified under the `status` target -- so a planning
    # context used to receive an EMPTY user_decisions list even when the user
    # had answered a clarification question. That made the clarification loop
    # cosmetic: the answer was recorded, and then the next planning round could
    # not see it, which is precisely the gap the structured-clarification work
    # was meant to close.
    #
    # Raw state, not sclet_ai_evidence_get_all(): the latter builds a full
    # ledger, which builds this story, which would call it again. Only the id,
    # a timestamp and a bounded summary string are copied, so this adds no
    # cell-level or free-form data to the context.
    #
    # The tryCatch stays, unlike the dozen other ones this package deleted
    # (2026-10-25): `sclet_get_state()` reads `metadata(object)$sclet` and
    # raises when the object is not a SingleCellExperiment or its metadata is
    # unreadable. Both are real inputs here -- `sclet_ai_context()` is reachable
    # from callers that hold a partially constructed object -- and the empty
    # list means "no decisions recorded", which is the truthful answer in that
    # case. Do not delete it for symmetry with the others.
    raw_state <- tryCatch(sclet_get_state(object), error = function(e) list())
    raw_evidence <- raw_state$states$records$ai_evidence %||% list()
    if (is.list(raw_evidence) && length(raw_evidence)) {
        for (nm in names(raw_evidence)) {
            rec <- raw_evidence[[nm]]
            summary <- if (is.list(rec)) rec$summary else NULL
            if (!is.list(summary)) summary <- list()
            if (!identical(summary$kind, "user_decision")) next
            decision_summary <- summary$summary
            if (is.null(decision_summary) || !is.character(decision_summary) || !length(decision_summary)) {
                decision_summary <- "user decision recorded"
            } else {
                decision_summary <- as.character(decision_summary)[1L]
            }
            user_decisions[[length(user_decisions) + 1L]] <- list(
                id = as.character(summary$id %||% nm),
                created_at = if (is.null(summary$created_at)) NULL else as.character(summary$created_at),
                summary = decision_summary
            )
        }
    }

    design_confirmations <- list()
    # Raw state for the same reason as user_decisions above: the target filter
    # files `ai_design_confirmation` under no planning alias, so a planning
    # context saw ZERO confirmations while the design gate (which reads the raw
    # state) saw the record (measured 2026-11-27). Only the role -> column map,
    # the id and a timestamp are copied -- design semantics, not results.
    design_records <- raw_state$states$records$ai_design_confirmation %||% list()
    if (is.list(design_records) && length(design_records)) {
        for (nm in names(design_records)) {
            rec <- design_records[[nm]]
            summary <- rec$summary
            if (!is.list(summary)) summary <- list()
            design <- summary$design
            if (!is.list(design)) next
            confirmed_at <- summary$confirmed_at
            design_confirmations[[length(design_confirmations) + 1L]] <- list(
                id = as.character(rec$id %||% nm),
                created_at = if (is.null(confirmed_at)) NULL else as.character(confirmed_at),
                design = design
            )
        }
    }

    evidence_gaps <- list()
    has_rare_cells <- "rare_cells" %in% analysis_keys ||
        any(vapply(names(state_records), function(type) {
            type_records <- state_records[[type]]
            if (!is.list(type_records)) return(FALSE)
            any(vapply(type_records, function(r) {
                is.list(r) && identical(as.character(r$type %||% ""), "rare_cells")
            }, logical(1L)))
        }, logical(1L)))
    if (has_rare_cells) {
        readiness <- tryCatch(
            check_rare_cell_readiness(object),
            error = function(e) NULL
        )
        if (!is.null(readiness)) {
            doublet_available <- readiness$checks$doublet_evidence_available
            if (isFALSE(doublet_available)) {
                notes <- readiness$notes
                if (is.character(notes) && length(notes)) {
                    note <- notes[1L]
                } else {
                    note <- "doublet evidence missing"
                }
                evidence_gaps[[1L]] <- list(
                    analysis_type = "rare_cells",
                    gap = "doublet_evidence_available",
                    reason = note
                )
            }
        }
    }

    conflicts <- list()
    # A "conflict" means several records compete for one active slot, so the
    # reader cannot tell which is in force. That is true of the computational
    # state types (two detest records, two clusterings). It is NOT true of the
    # append-only AI log types: one ai_execution record is written per round and
    # one ai_evidence node per measurement, by design. Flagging those made the
    # conflicts field fire on every analysis with more than one round -- a
    # warning that always fires teaches the reader to ignore it (observed on
    # the first multi-round run, 2026-10-19).
    append_only_types <- c("ai_execution", "ai_evidence", "ai_design_confirmation")
    type_to_keys <- list()
    for (key in analysis_keys) {
        record <- analyses[[key]]
        type <- as.character(record$type %||% "")
        if (!nzchar(type)) next
        if (type %in% append_only_types) next
        if (is.null(type_to_keys[[type]])) {
            type_to_keys[[type]] <- character()
        }
        type_to_keys[[type]] <- c(type_to_keys[[type]], key)
    }
    for (type in names(type_to_keys)) {
        keys <- type_to_keys[[type]]
        if (length(keys) > 1L) {
            conflicts[[length(conflicts) + 1L]] <- list(
                type = type,
                keys = keys,
                reason = paste0("multiple ", type, " records exist; only the active one (if any) is in active_states")
            )
        }
    }

    list(
        schema_version = "1.1",
        timeline = timeline,
        n_steps = length(timeline),
        unordered_steps = unordered_keys,
        user_decisions = user_decisions,
        design_confirmations = design_confirmations,
        # What the previous round's report said, bounded. NULL on a first round.
        previous_round = sclet_ai_previous_round_summary(raw_state),
        evidence_gaps = evidence_gaps,
        conflicts = conflicts,
        # M12-b: what the data can and cannot answer, and which analyses the
        # ledger has never run. Deterministic, no model call, no raw values.
        # `evidence_gaps` says "an analysis lacks evidence"; `data_support`
        # says what is available at all -- a planner needs both to choose a
        # next round instead of repeating the last one.
        #
        # `sclet.ai.omit_data_support` exists for ONE purpose: the M13-c control
        # arm, which has to measure what the planner does WITHOUT this block so
        # that "is it used" has something to compare against. It is not a
        # configuration knob for production -- a context without this block is a
        # worse context, and the option is named so that fact is visible at any
        # call site that sets it.
        data_support = if (isTRUE(getOption("sclet.ai.omit_data_support", FALSE))) {
            NULL
        } else {
            sclet_ai_build_data_support(object, records)
        },
        raw_values_included = FALSE
    )
}

# The previous round, as the next planner needs it: the newest `ai_report`
# record (written by RunAIAnalysis(), or by an external driver through
# RecordAIResult(task = "report")), reduced to its status, why it is blocked if
# it is, its warnings (truncated and counted), and how it answered the
# unexplored suggestions. Bounded on purpose -- the full record is a growing
# ledger, and this block exists so the planner reads ten lines instead.
#
# Read from the raw state, like user_decisions: the planning target filter does
# not keep `ai_report` records, and a filtered-out previous round is exactly the
# "first round every time" failure. Free text is limited to the warnings and the
# blocking reason, both of which the privacy layer bounds again downstream.
sclet_ai_previous_round_summary <- function(raw_state, max_warnings = 8L,
        max_chars = 120L) {
    analyses <- raw_state$cache %||% list()
    if (!is.list(analyses) || !length(analyses)) return(NULL)
    keys <- names(analyses)
    is_report <- vapply(seq_along(analyses), function(i) {
        rec <- analyses[[i]]
        is.list(rec) && (grepl("^ai_report", keys[[i]]) ||
            as.character(rec$type %||% "")[1L] %in% c("ai_report", "ai_ai_report"))
    }, logical(1L))
    if (!any(is_report)) return(NULL)
    key <- keys[is_report][[sum(is_report)]]
    rec <- analyses[[key]]
    params <- rec$params %||% list()
    clip <- function(x) {
        x <- as.character(x)
        long <- nchar(x) > max_chars
        x[long] <- paste0(substr(x[long], 1L, max_chars - 3L), "...")
        x
    }
    raw_warnings <- rec$artifacts$warnings %||% list()
    warnings <- unlist(lapply(raw_warnings, function(w) {
        if (is.list(w)) as.character(w$text %||% w$description %||% "") else as.character(w)
    }), use.names = FALSE)
    warnings <- warnings[!is.na(warnings) & nzchar(warnings)]
    shown <- utils::head(warnings, max_warnings)
    blocked <- as.character(params$continue_blocked %||% character())
    blocked <- blocked[!is.na(blocked) & nzchar(blocked)]
    bounded_actions <- function(x) {
        x <- as.character(x %||% character())
        utils::head(x[!is.na(x) & nzchar(x)], 12L)
    }
    # The answer, findings and citations live in artifacts, not params. A
    # resuming agent used to see only warnings and could not continue from what
    # the previous round concluded (2026-12-11).
    artifacts <- rec$artifacts %||% list()
    findings <- if (is.list(artifacts$findings)) artifacts$findings else list()
    cited <- unique(as.character(unlist(lapply(findings, function(f) {
        f$evidence_refs %||% f$evidence_ids %||% character()
    }), use.names = FALSE)))
    bounded_actions_with_count <- function(x) {
        x <- as.character(x %||% character())
        x <- x[!is.na(x) & nzchar(x)]
        list(values = utils::head(x, 12L), n_omitted = max(0L, length(x) - 12L))
    }
    list(
        report_id = key,
        execution_id = as.character(params$execution_id %||% NA_character_)[1L],
        status = as.character(params$round_status %||% "unknown")[1L],
        blocked = length(blocked) > 0L,
        reason = if (length(blocked)) clip(blocked[[1L]]) else NULL,
        answer = if (!is.null(artifacts$answer)) {
            clip(as.character(artifacts$answer)[[1L]])
        } else NULL,
        findings = lapply(utils::head(findings, 12L), function(f) {
            list(statement = if (!is.null(f$statement)) {
                clip(as.character(f$statement)[[1L]])
            } else "",
                claim_level = as.character(f$claim_level %||% "observed")[[1L]],
                evidence_refs = as.character(f$evidence_refs %||% character()))
        }),
        n_findings = length(findings),
        n_findings_omitted = max(0L, length(findings) - 12L),
        evidence_refs = cited,
        n_warnings = length(warnings),
        n_warnings_omitted = length(warnings) - length(shown),
        warnings = if (length(shown)) clip(shown) else character(),
        unexplored_planned = bounded_actions_with_count(params$unexplored_planned),
        unexplored_declined = bounded_actions_with_count(params$unexplored_declined),
        unexplored_unmentioned = bounded_actions_with_count(params$unexplored_unmentioned)
    )
}

sclet_ai_normalize_record <- function(
    record,
    id,
    type,
    source,
    detail,
    include_artifacts,
    include_data
) {
    if (!is.list(record)) {
        record <- list(value = record)
    }
    result <- list(
        id = id,
        type = type,
        source = source
    )
    fields <- c(
        "status", "method", "inputs", "summary", "parents", "created_at",
        "validation", "warnings", "software"
    )
    if (identical(detail, "full")) {
        fields <- c(fields, "params")
    }
    for (field in fields) {
        if (!is.null(record[[field]])) {
            result[[field]] <- sclet_ai_safe_value(
                record[[field]],
                include_data = include_data
            )
        }
    }
    if (isTRUE(include_artifacts) && !is.null(record$artifacts)) {
        result$artifacts <- sclet_ai_safe_value(
            record$artifacts,
            include_data = include_data
        )
    }
    if (identical(detail, "full")) {
        known <- c(
            "id", "type", "status", "method", "inputs", "summary", "parents",
            "created_at", "validation", "warnings", "software", "params",
            "artifacts"
        )
        extra <- setdiff(names(record), known)
        if (length(extra)) {
            for (field in sort(extra)) {
                result[[field]] <- sclet_ai_safe_value(
                    record[[field]],
                    include_data = include_data
                )
            }
        }
    }
    result
}

sclet_ai_dataset_summary <- function(object, include_data = FALSE) {
    col_data <- SummarizedExperiment::colData(object)
    row_data <- SummarizedExperiment::rowData(object)
    assay_names <- SummarizedExperiment::assayNames(object)
    modalities <- tryCatch(SingleCellExperiment::altExpNames(object), error = function(e) character())
    result <- list(
        n_cells = ncol(object),
        n_genes = nrow(object),
        assays = assay_names,
        layers = tryCatch(Layers(object), error = function(e) character()),
        reductions = SingleCellExperiment::reducedDimNames(object),
        modalities = modalities,
        columns = colnames(col_data),
        row_data_columns = colnames(row_data)
    )
    if (isTRUE(include_data)) {
        result$data <- list(
            included = TRUE,
            expression = lapply(assay_names, function(name) {
                value <- SummarizedExperiment::assay(object, name)
                list(
                    name = name,
                    class = class(value),
                    dimensions = dim(value),
                    values_included = FALSE
                )
            }),
            coldata_preview = sclet_ai_table_preview(col_data),
            rowdata_preview = sclet_ai_table_preview(row_data)
        )
        names(result$data$expression) <- assay_names
    }
    result
}

sclet_ai_table_preview <- function(value, max_rows = 10L, max_columns = 25L) {
    columns <- colnames(value)
    if (is.null(columns)) {
        columns <- character()
    }
    columns <- utils::head(columns, max_columns)
    preview <- list(
        class = class(value),
        n_rows = nrow(value),
        n_columns = ncol(value),
        columns = columns
    )
    if (length(columns) && nrow(value)) {
        row_ids <- seq_len(min(nrow(value), max_rows))
        preview$rows <- lapply(row_ids, function(i) {
            row <- lapply(columns, function(column) {
                sclet_ai_safe_value(value[[column]][[i]], include_data = TRUE)
            })
            names(row) <- columns
            row
        })
    }
    preview
}

#' The HVG selection as the planner sees it
#'
#' Reads the `preprocess`/`hvg` record, falling back to the legacy
#' `state$features` key. The value has the shape that key had, so the planner's
#' payload is unchanged; what changed is where it comes from (2026-12 redesign,
#' stage 4: the selection is a recorded analysis, so the ledger sees it).
#'
#' @keywords internal
#' @noRd
sclet_ai_hvg_features <- function(object, state = NULL, include_data = FALSE) {
    record <- tryCatch(sclet_hvg_record(object), error = function(e) NULL)
    hvg <- if (!is.null(record) && length(record$artifacts)) {
        list(
            n = record$artifacts$n,
            method = record$artifacts$method,
            rowData_cols = record$artifacts$rowData_cols,
            selected = record$artifacts$selected
        )
    } else {
        if (is.null(state)) {
            state <- sclet_get_state(object)
        }
        state$features$hvg
    }
    hvg <- hvg[!vapply(hvg, is.null, logical(1))]
    if (!length(hvg)) {
        return(list())
    }
    sclet_ai_safe_value(list(hvg = hvg), include_data = include_data)
}

sclet_ai_safe_value <- function(value, include_data = FALSE, depth = 0L) {
    if (is.null(value)) {
        return(NULL)
    }
    if (depth > 8L) {
        return(list(kind = "nested_value", class = class(value)))
    }
    if (is.matrix(value) || inherits(value, "Matrix") || inherits(value, "DelayedMatrix")) {
        return(list(
            kind = "matrix",
            class = class(value),
            dimensions = dim(value),
            values_included = FALSE
        ))
    }
    if (is.data.frame(value)) {
        return(sclet_ai_table_preview(value))
    }
    if (isS4(value)) {
        return(list(kind = "object", class = class(value)))
    }
    if (is.atomic(value)) {
        if (inherits(value, c("POSIXct", "POSIXlt", "Date"))) {
            return(as.character(value))
        }
        if (length(value) <= 100L) {
            return(value)
        }
        return(list(
            kind = "vector",
            class = class(value),
            length = length(value),
            values = if (isTRUE(include_data)) utils::head(value, 25L) else NULL
        ))
    }
    if (is.list(value)) {
        if (length(value) == 0L) {
            return(list())
        }
        result <- lapply(value, sclet_ai_safe_value, include_data = include_data, depth = depth + 1L)
        names(result) <- names(value)
        result
    } else {
        list(kind = "value", class = class(value))
    }
}

#' Describe an AIExecutionRegistry's action vocabulary for model-facing context
#'
#' Exposes only the fields a planning model needs to propose a valid,
#' correctly-parameterized action: `name`, `description`, `input_schema`,
#' `requires_confirmation`, `mutates_object`, `estimated_cost`. Deliberately
#' excludes `handler` and `prerequisites`, which are R closures and must
#' never be serialized into a prompt.
#'
#' @param registry An `sclet_ai_execution_registry`, or `NULL`.
#' @return A named list keyed by action name, or an empty list if `registry`
#'   is `NULL` or empty.
sclet_ai_describe_registry <- function(registry) {
    if (is.null(registry) || !length(registry)) {
        return(list())
    }
    # Actions marked `planner_visible = FALSE` need an input a model cannot
    # supply (a file path the privacy layer would redact anyway, an external
    # matrix, or the user's own gene set). They stay validatable and executable
    # for the driver path; offering them here would only produce plans whose
    # required parameters cannot be filled.
    registry <- Filter(function(descriptor) {
        !identical(descriptor$planner_visible, FALSE)
    }, registry)
    if (!length(registry)) {
        return(list())
    }
    actions <- lapply(registry, function(descriptor) {
        # `output_schema` is exposed because a planning model needs to know the
        # concrete names a step will *produce* -- e.g. that run_pca registers a
        # reduction called "PCA" -- in order to fill a downstream action's
        # `reduction`/`assay` parameter. Without it, a real model wrote the
        # descriptive phrase "PCA name from step_4" where the literal "PCA" was
        # required (measured: sclet-benchmark-ai results/ai_plan_repair.jsonl).
        #
        # `note` is stripped: every output_schema note is prose guidance, and
        # the privacy classifier hard-denies the field name `note`, so leaving
        # it in would redact it anyway and emit a spurious privacy warning on
        # every planning call (verified: all five actions that carry a note
        # produced 1 redaction + 1 warning each when it was included).
        output_schema <- descriptor$output_schema %||% list()
        output_schema[["note"]] <- NULL
        list(
            name = descriptor$name,
            description = descriptor$description,
            input_schema = descriptor$input_schema,
            output_schema = output_schema,
            requires_confirmation = isTRUE(descriptor$requires_confirmation),
            mutates_object = isTRUE(descriptor$mutates_object),
            estimated_cost = descriptor$estimated_cost %||% NA_character_
        )
    })
    names(actions) <- names(registry)
    actions
}

sclet_ai_capabilities <- function(status, records, object = NULL) {
    available <- status$available
    if (!is.list(available)) {
        available <- list()
    }
    result <- list(
        read_only_context = TRUE,
        assays = sclet_ai_or(available$assays, character()),
        layers = sclet_ai_or(available$layers, character()),
        reductions = sclet_ai_or(available$reductions, character()),
        graphs = sclet_ai_or(available$graphs, character()),
        recorded_analyses = names(records$analyses),
        recorded_workflows = names(records$workflows),
        execution = NA
    )
    if (!is.null(object)) {
        result$identity_levels <- sclet_ai_build_identity_levels(object)
        # Contrast levels for colData columns, separate from identity levels.
        #
        # Measured 2026-10-21 (M12-a batch, commit 5947e4b, the only failure in
        # 12 same-tree trials): a round-2 plan wrote `ident.1/ident.2` as levels
        # of `condition` that the object does not have, and died with
        # `contrast_invalid: ident.1/ident.2 must be levels of 'condition':
        # ctrl, stim`. The planning prompt told the model to take group-valued
        # parameters from `identity_levels$codes`, but that block describes the
        # ACTIVE IDENT (the clustering), not a design column -- and
        # `run_de_test(group = "condition")` contrasts levels of a colData
        # column, which had no representation in the context at all. So the
        # instruction pointed at the one place the answer could not be.
        result$contrast_levels <- sclet_ai_build_contrast_levels(object)
    }
    result
}

# Levels of the colData columns that a `group` contrast can name, for the
# planner to read rather than guess.
#
# Bounded on purpose: only low-cardinality columns are reported (a donor column
# with 16 levels is a design role, not a usable contrast on its own), and the
# count is reported even when the levels themselves are withheld, so "I did not
# show you these" and "there are none" stay distinguishable.
sclet_ai_build_contrast_levels <- function(object, max_levels = 12L) {
    coldata <- tryCatch(SummarizedExperiment::colData(object), error = function(e) NULL)
    if (is.null(coldata)) {
        return(list(columns = list(), note = "colData unavailable", raw_values_included = FALSE))
    }
    # The active identity column is the CLUSTERING, and its values are the
    # answer the analysis is supposed to discover -- `identity_levels` already
    # exposes them as anonymised codes precisely so they are not handed over as
    # text. Re-listing the same column here under its real labels would undo
    # that. A clustering is not a design role, so it is excluded.
    #
    # Excluding it BY NAME does not work, and that is not a detail. On the
    # ordinary path `FindClusters()` sets the identity to the special string
    # `"colLabels"` (R/clustering.R), while SingleCellExperiment stores the
    # labels in a colData column called `label`. So the comparison was
    # `identical("label", "colLabels")` -> FALSE, the exclusion never fired,
    # and the clustering was published verbatim (measured 2026-10-22 on
    # mockSCE -> NormalizeData -> RunPCA -> FindNeighbors -> FindClusters).
    # It was also ACTIONABLE: a plan asking for `run_de_test(group = "label",
    # ident.1 = "1", ident.2 = "2")` validated as `TRUE`.
    #
    # So the test is not the column's NAME but its PARTITION: a column is the
    # clustering when it splits the cells into the same groups. That catches
    # both the identity column itself and any renamed copy of it
    # (`cell_type`, a `seurat_clusters` duplicate, an annotation derived from
    # the clusters), which is a very common state on real data.
    #
    # The cost is deliberate and it is reported: a design column that happens
    # to partition the cells EXACTLY like the clustering is withheld too, and
    # `withheld` says so. Such a column cannot express a contrast the clusters
    # do not already express, so nothing is lost for planning -- but a user
    # should see that it happened rather than wonder where the column went.
    #
    # The same-partition rule above was too narrow (2026-11-28, backlog F5): a
    # COARSER column derived from the clusters -- clusters 1+2 merged and named
    # "T cell" by the user -- is not the same partition, so its levels were
    # listed verbatim, reached the sanitized payload, and `run_de_test(group =
    # "cell_type")` validated. What the clustering "determines" is the right
    # test: every active-identity level maps to exactly ONE level of the column
    # (see `sclet_ai_determined_by()`), which covers the same partition and every
    # coarsening of it. Two more things are withheld, with the reason named:
    #
    # - a column sclet itself recorded as analysis OUTPUT (annotation, mapping,
    #   malignancy call, doublet class, fate state): decided by PROVENANCE, from
    #   the columns the records name (`sclet_ai_analysis_output_columns()`), not
    #   by guessing from a column's look;
    # - and, in the opposite direction, a column the user CONFIRMED as a design
    #   column (`ConfirmAIDesignSemantics()`) is never withheld: an explicit
    #   designation wins. That is also what resolves the false positive of a
    #   design column (`condition`) that happens to be perfectly separated by
    #   cluster -- hidden, it would make a contrast unplannable.
    ident_column <- tryCatch(ActiveIdent(object), error = function(e) NULL)
    if (is.null(ident_column) || !nzchar(ident_column)) ident_column <- NULL
    ident_values <- tryCatch(as.character(Idents(object)), error = function(e) NULL)
    confirmed <- sclet_ai_confirmed_design_columns(object)
    outputs <- sclet_ai_analysis_output_columns(object)
    withheld <- character()
    withheld_reason <- character()
    entries <- list()
    for (column in colnames(coldata)) {
        values <- tryCatch(as.character(coldata[[column]]), error = function(e) NULL)
        if (is.null(values)) next
        if (!column %in% confirmed) {
            reason <- if (column %in% outputs) {
                "analysis_output"
            } else if (!is.null(ident_column) && identical(column, ident_column)) {
                "determined_by_active_identity"
            } else if (!is.null(ident_values) && length(ident_values) == length(values) &&
                sclet_ai_determined_by(values, ident_values)) {
                "determined_by_active_identity"
            } else {
                NULL
            }
            if (!is.null(reason)) {
                withheld <- c(withheld, column)
                withheld_reason <- c(withheld_reason, reason)
                next
            }
        }
        values <- values[!is.na(values)]
        levels <- sort(unique(values))
        n_levels <- length(levels)
        if (n_levels < 2L) next
        usable <- n_levels <= max_levels
        entries[[length(entries) + 1L]] <- list(
            column = column,
            n_levels = as.integer(n_levels),
            # A character VECTOR, not as.list(): the privacy layer redacts an
            # unnamed list of scalars as "unnamed nested values are not
            # bounded", which silently removed every level and left the block
            # useless. A vector is bounded by n_levels and passes as-is.
            levels = if (usable) levels else character(),
            levels_available = usable
        )
    }
    # The field is `guidance`, not `note`: `note` is on the privacy layer's deny
    # list (`|note|comment`), so text explaining the block was redacted as a
    # sensitive field while the block stayed.
    list(
        columns = entries,
        max_levels = as.integer(max_levels),
        # Named, not silent: a caller whose design column vanished because the
        # clustering determines it (or because sclet recorded it as an analysis
        # result) can see that here. Column NAMES are not results; their levels
        # are. `withheld` stays a character vector of names; the reason for each
        # is in `withheld_detail` (an unnamed list of `list(column, reason)`,
        # the shape the privacy layer already passes), reasons being
        # "determined_by_active_identity" or "analysis_output".
        withheld = withheld,
        withheld_detail = lapply(seq_along(withheld), function(i) {
            list(column = withheld[[i]], reason = withheld_reason[[i]])
        }),
        guidance = paste(
            "Use these for `group` contrasts (run_de_test with group = <column>",
            "and ident.1 / ident.2 as two of that column's levels).",
            "`identity_levels` is the clustering identity and is NOT what a",
            "condition contrast takes. `withheld` names colData columns that",
            "were not offered because the clustering determines them (each",
            "cluster falls inside one of their levels) or because they are the",
            "recorded result of an analysis; their levels are analysis results,",
            "not design. A contrast on a withheld column needs the user to",
            "confirm it as a design column first (ConfirmAIDesignSemantics);",
            "until then a contrast between its groups is a marker test, not a",
            "condition contrast."
        ),
        raw_values_included = FALSE
    )
}

# Does the identity DETERMINE the column? TRUE when every active-identity level
# maps to exactly one level of `values` (a coarsening of the clustering, or the
# clustering itself under another name), ignoring cells where either is NA.
#
# Two guards keep this from over-firing: a single identity level determines
# nothing (a constant "identity" is no clustering), and an identity with a
# level per cell (no cluster holds two cells) would "determine" EVERY column.
sclet_ai_determined_by <- function(values, ident) {
    if (length(values) != length(ident) || !length(values)) return(FALSE)
    keep <- !is.na(values) & !is.na(ident)
    if (!any(keep)) return(FALSE)
    values <- values[keep]
    ident <- ident[keep]
    n_ident <- length(unique(ident))
    if (n_ident < 2L || n_ident >= length(ident)) return(FALSE)
    if (length(unique(values)) < 2L) return(FALSE)
    length(unique(paste(ident, values, sep = "\r"))) == n_ident
}

# The colData columns a user has confirmed as design columns and that the
# confirmation still covers (it is void when the column's values were later
# reassigned or the object's shape changed -- the same test the design gates
# use). Explicit user designation is what separates `condition` from a
# clustering-derived annotation when the two look alike.
sclet_ai_confirmed_design_columns <- function(object) {
    records <- tryCatch(
        sclet_get_state_records(object, "ai_design_confirmation"),
        error = function(e) list()
    )
    columns <- character()
    for (record in records) {
        design <- record$summary$design %||% list()
        for (role in names(design)) {
            column <- as.character(design[[role]])
            if (length(column) != 1L || is.na(column) || column %in% columns) next
            live <- tryCatch(
                !is.null(sclet_ai_find_design_confirmation(
                    object, design = stats::setNames(list(column), role)
                )),
                error = function(e) FALSE
            )
            if (live) columns <- c(columns, column)
        }
    }
    columns
}

# The colData columns that sclet's own analyses WROTE, by provenance: the
# records name them. Only artifact fields that declare an OUTPUT column are
# read (the label/score/state/class columns of annotation, mapping, malignancy,
# doublet, fate and trajectory records); a record's `inputs` -- `sample_col`,
# `condition_col`, `group_col` -- are the user's design and are never read.
# Legacy analyses that carry `label_col` / `labels_col` count too.
sclet_ai_analysis_output_columns <- function(object) {
    fields <- c(
        "colData", "columns", "labels_col", "pruned_labels_col", "label_col",
        "score_col", "confidence_col", "terminal_state_col",
        "fate_probability_cols", "pseudotime_col"
    )
    pick <- function(container) {
        found <- character()
        if (!is.list(container)) return(found)
        for (field in fields) {
            value <- container[[field]]
            if (is.character(value)) found <- c(found, value)
        }
        found
    }
    state <- tryCatch(sclet_get_state(object), error = function(e) list())
    columns <- character()
    for (type_records in state$states$records %||% list()) {
        for (record in type_records) {
            columns <- c(columns, pick(record$artifacts))
        }
    }
    for (analysis in state$cache %||% list()) {
        columns <- c(columns, pick(analysis))
    }
    present <- tryCatch(
        colnames(SummarizedExperiment::colData(object)),
        error = function(e) character()
    )
    intersect(present, unique(columns[!is.na(columns) & nzchar(columns)]))
}

# Do two label vectors split the cells into the same groups?
#
# Compares the PARTITION, not the label text: `c("1","2","1","2")` and
# `c("T","B","T","B")` are the same partition, and so are
# `c("2","1","2","1")` and `c("B","T","B","T")`. Used to decide whether a
# colData column IS the clustering under another name.
sclet_ai_same_partition <- function(a, b) {
    if (length(a) != length(b) || !length(a)) return(FALSE)
    keep <- !is.na(a) & !is.na(b)
    if (!any(keep)) return(FALSE)
    a <- a[keep]
    b <- b[keep]
    n_a <- length(unique(a))
    n_b <- length(unique(b))
    if (n_a < 2L || n_a != n_b) return(FALSE)
    # Same partition iff the class of a cell under `a` determines its class
    # under `b` AND vice versa: each a-class maps to exactly one b-class and
    # that map is injective.
    pa <- match(a, unique(a))
    pb <- match(b, unique(b))
    a_to_b <- tapply(pb, pa, function(x) length(unique(x)))
    b_to_a <- tapply(pa, pb, function(x) length(unique(x)))
    all(a_to_b == 1L) && all(b_to_a == 1L)
}

sclet_ai_build_identity_levels <- function(object) {
    mapping <- sclet_ai_ident_group_codes(object)
    if (is.null(mapping) || is.null(mapping$codes) || !length(mapping$codes)) {
        return(list(
            column = NULL,
            n_levels = 0L,
            aggregation_threshold = 10L,
            codes = list(),
            omitted_below_threshold = 0L,
            all_levels_available = TRUE,
            raw_values_included = FALSE
        ))
    }
    threshold <- 10L
    keep <- mapping$sizes >= threshold
    n_omitted <- sum(!keep)
    codes_list <- lapply(which(keep), function(i) {
        list(code = mapping$codes[[i]], n_cells = as.integer(mapping$sizes[[i]]))
    })
    list(
        column = mapping$col,
        n_levels = as.integer(sum(keep)),
        aggregation_threshold = threshold,
        codes = codes_list,
        omitted_below_threshold = as.integer(n_omitted),
        all_levels_available = n_omitted == 0L,
        raw_values_included = FALSE
    )
}

sclet_ai_ident_group_codes <- function(object) {
    col <- tryCatch(ActiveIdent(object), error = function(e) NULL)
    if (is.null(col) || !nzchar(col)) {
        return(list(col = NULL, codes = character(), labels = character(), sizes = integer(), n_groups = 0L))
    }
    # NOTE: `col` may legitimately be "colLabels" -- that is what FindClusters()
    # sets, and it is the most common way an object acquires an identity.
    # Idents() already resolves the colLabels case (R/clustering.R), so do NOT
    # bail out here: an earlier version returned an empty mapping for
    # "colLabels", which silently made group codes unusable on the standard
    # clustering path while still working on objects with an explicit colData
    # ident column. A `colLabels`-identified object has a perfectly usable
    # identity, so it must produce a mapping like any other.
    labels <- tryCatch(as.character(Idents(object)), error = function(e) NULL)
    if (is.null(labels) || !length(labels)) {
        return(list(col = col, codes = character(), labels = character(), sizes = integer(), n_groups = 0L))
    }
    sorted_labels <- sort(unique(labels))
    sizes <- as.integer(table(factor(labels, levels = sorted_labels)))
    codes <- paste0("group_", seq_along(sorted_labels))
    list(
        col = col,
        codes = codes,
        labels = sorted_labels,
        sizes = sizes,
        n_groups = as.integer(length(sorted_labels))
    )
}

sclet_ai_resolve_ident_value <- function(object, value) {
    if (is.null(value) || !length(value)) {
        return(value)
    }
    if (!is.character(value)) {
        return(value)
    }
    if (!all(grepl("^group_[0-9]+$", value))) {
        return(value)
    }
    mapping <- sclet_ai_ident_group_codes(object)
    if (is.null(mapping) || !length(mapping$codes)) {
        return(value)
    }
    code_indices <- as.integer(sub("^group_", "", value))
    resolved <- vapply(seq_along(value), function(i) {
        idx <- code_indices[[i]]
        if (is.na(idx) || idx < 1L || idx > length(mapping$labels)) {
            return(value[[i]])
        }
        mapping$labels[[idx]]
    }, character(1L))
    resolved
}


# Resolve a value against an arbitrary colData column (condition, treatment).
#
# Cluster identity codes look like group_1 and are resolved against the active
# identity; a condition contrast must match that column's own values instead.
# Unknown values are returned untouched so validation reports them rather than
# silently dropping the request.
sclet_ai_resolve_group_value <- function(object, group, value) {
    if (is.null(value) || !length(value)) return(value)
    if (!is.character(value)) return(value)
    if (is.null(group) || !group %in% colnames(SummarizedExperiment::colData(object))) {
        return(sclet_ai_resolve_ident_value(object, value))
    }
    levels <- unique(as.character(SummarizedExperiment::colData(object)[[group]]))
    value[vapply(value, function(v) as.character(v) %in% levels, logical(1L))]
}

sclet_ai_blocked_actions <- function(health) {
    list(
        execute_analysis = list(
            blocked = NA,
            reason = "execution capability depends on the AIExecutionRegistry supplied at call time, not on this read-only context"
        ),
        missing_mainline_steps = sclet_ai_or(health$mainline_missing, character()),
        unavailable_prerequisites = sclet_ai_or(health$mainline_missing, character())
    )
}

sclet_ai_or <- function(value, fallback) {
    if (is.null(value)) fallback else value
}

# View-only content must not bind a plan: `include_artifacts` and
# `include_data` change what the ledger RENDERS, not what the object IS, so a
# fingerprint taken from one rendering has to validate against another.
# Recursion covers records nested under analyses/state_records.
sclet_ai_fingerprint_projection <- function(value) {
    if (!is.list(value)) {
        return(value)
    }
    value$artifacts <- NULL
    value$available_actions <- NULL
    if (identical(value[["kind"]], "vector")) {
        value$values <- NULL
    }
    if (is.list(value$dataset)) {
        value$dataset$data <- NULL
    }
    for (i in seq_along(value)) {
        value[i] <- list(sclet_ai_fingerprint_projection(value[[i]]))
    }
    value
}

# A hash of any R value, in the `sclet-ai-<16 hex>` shape.
#
# xxhash64 over the serialization with its 14-byte header removed: the header
# of a version-2 serialization carries the WRITER's R version, so hashing it
# made the same value fingerprint differently on R 4.4 and R 4.5. Until
# 2026-11-28 this was a 31-bit additive checksum (`sum((raw + 1) * weights) %%
# 2147483647`): two different objects collided at about one pair in two
# billion, and a sum is not a hash. 64 bits are not a security claim -- nobody
# is attacking this -- they are enough that an accidental collision between
# two real objects is not a thing to plan around.
sclet_ai_fingerprint <- function(value) {
    paste0("sclet-ai-", sclet_ai_hash(value))
}

sclet_ai_hash <- function(value, algo = "xxhash64") {
    raw <- serialize(value, connection = NULL, version = 2)
    digest::digest(raw[-seq_len(14L)], algo = algo, serialize = FALSE)
}

# Entries sampled per vector when the object's data is fingerprinted. A fixed
# budget keeps the cost independent of the object's size (measured on a
# 30000 x 43000 sparse matrix with 38.7M non-zeros: see the F4 entry in
# notes/backlog-ai-layer.md). Overridable with `options(sclet.ai.fingerprint_budget)`.
sclet_ai_fingerprint_budget <- function() {
    budget <- suppressWarnings(as.integer(getOption("sclet.ai.fingerprint_budget", 200000L)))
    if (length(budget) != 1L || is.na(budget) || budget < 16L) 200000L else budget
}

# Evenly strided, position-fixed indices into a vector of length `n`: all of
# them when `n` fits the budget, otherwise `budget` indices that always include
# the first and last position. Distinct because the step is >= 1.
sclet_ai_stride_index <- function(n, budget) {
    if (n <= budget) {
        return(seq_len(n))
    }
    floor(seq(1, n, length.out = budget))
}

# What the OBJECT is, as opposed to what its ledger says: a digest of the cell
# and feature names plus a sampled, position-sensitive digest of the main assay
# (`counts` if present, else the first one).
#
# - `dgCMatrix` (the usual case): dims, `length(@x)`, an evenly strided sample of
#   `@x` and `@i` (at most `budget` entries each), and `@p` (all of it when the
#   cell count fits the budget -- it is the per-cell non-zero layout, so a
#   permutation of cells always shows -- strided otherwise).
# - base matrix: dims and a strided sample of its cells.
# - anything else (DelayedArray, HDF5-backed, other sparse classes): the matrix
#   is NOT read -- reading it could mean materialising a file -- and
#   `data_digest` says so as `"unavailable: <class>"`; the identity then rests on
#   the dims and the dimnames.
#
# This is an identity check, not a tamper seal: a change confined to positions
# the sample does not visit (a single count in the unsampled ~99.5% of a
# 40M-entry matrix) is not guaranteed to change the digest. It exists to tell
# two different objects apart -- cells permuted, counts shuffled, another
# dataset of the same shape -- not to prove that nobody touched one entry.
sclet_ai_object_identity <- function(object, budget = sclet_ai_fingerprint_budget()) {
    dimnames_digest <- tryCatch(
        sclet_ai_hash(list(colnames(object), rownames(object))),
        error = function(e) "unavailable"
    )
    assay_name <- tryCatch({
        names_available <- SummarizedExperiment::assayNames(object)
        if (!length(names_available)) {
            NA_character_
        } else if ("counts" %in% names_available) {
            "counts"
        } else {
            names_available[[1L]]
        }
    }, error = function(e) NA_character_)
    if (is.na(assay_name)) {
        return(list(
            dimnames_digest = dimnames_digest,
            data_digest = "unavailable: no assay",
            data_assay = NA_character_,
            sample_budget = as.integer(budget)
        ))
    }
    mat <- tryCatch(
        SummarizedExperiment::assay(object, assay_name, withDimnames = FALSE),
        error = function(e) NULL
    )
    data_digest <- if (is.null(mat)) {
        "unavailable: unreadable assay"
    } else {
        tryCatch(
            sclet_ai_matrix_digest(mat, budget),
            error = function(e) paste0("unavailable: ", class(mat)[[1L]])
        )
    }
    list(
        dimnames_digest = dimnames_digest,
        data_digest = data_digest,
        data_assay = assay_name,
        sample_budget = as.integer(budget)
    )
}

sclet_ai_matrix_digest <- function(mat, budget) {
    if (is.matrix(mat) && (is.numeric(mat) || is.logical(mat))) {
        n <- length(mat)
        return(sclet_ai_hash(list(
            kind = "matrix", dim = dim(mat), n = n,
            sample = as.vector(mat[sclet_ai_stride_index(n, budget)])
        )))
    }
    if (methods::is(mat, "CsparseMatrix") && methods::.hasSlot(mat, "x")) {
        x <- mat@x
        i <- mat@i
        p <- mat@p
        nz <- length(x)
        at <- sclet_ai_stride_index(nz, budget)
        at_p <- sclet_ai_stride_index(length(p), budget)
        return(sclet_ai_hash(list(
            kind = "csparse", class = class(mat)[[1L]], dim = dim(mat), nnz = nz,
            x = x[at], i = i[at], p = p[at_p]
        )))
    }
    paste0("unavailable: ", class(mat)[[1L]])
}
