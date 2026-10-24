# sclet_ai_registry_spatial_multimodal(): built-in AI actions for spatial and multimodal analysis.
#
# Split out of AIDefaultExecutionRegistry() as a pure move: the action
# definitions below are unchanged from the original registry body. Nothing
# was reworded, reordered or re-parameterised.
# Spatial precedes multimodal, as before.
#
# Internal: called by AIDefaultExecutionRegistry() in ai-execution.R, never
# exported. `include` is already validated and normalised by the caller, and
# each block keeps its original `%in% include` guard, so group selection
# (including the composite confirm_design predicate) behaves as before.
sclet_ai_registry_spatial_multimodal <- function(object, include) {
    actions <- list()
    # Blocks are mutually exclusive by construction, so appending to an
    # initially empty list reproduces the old `actions <- c(actions, ...)`
    # and keeps registry order identical.
    if ("spatial" %in% include) {
    actions <- c(actions, list(
        check_spatial_readiness = AIAction(
            name = "check_spatial_readiness",
            description = paste(
                "Read-only readiness report for the spatial analyses recorded on this object.",
                "It reports which spatial state records exist and what their stored model estimates are,",
                "and it never runs a spatial algorithm, never ranks or recommends a spatial method, and",
                "never writes an evidence node or mutates the object."
            ),
            handler = function(object, params) {
                check_spatial_readiness(object, analysis = params$analysis)
            },
            input_schema = list(
                analysis = "character"
            ),
            prerequisites = function(object, params, planned = NULL) {
                records <- sclet_get_state_records(object, "spatial")
                if (!length(records)) {
                    return(paste0(
                        "no_spatial_record: no spatial state record is available on this object; ",
                        "no spatial analysis has been recorded yet."
                    ))
                }
                analysis <- params$analysis
                if (!is.null(analysis) && !analysis %in% names(records)) {
                    return(paste0(
                        "analysis_not_available: spatial analysis '", analysis,
                        "' is not a recorded spatial analysis. Available spatial records: ",
                        paste(names(records), collapse = ", ")
                    ))
                }
                TRUE
            },
            returns = "value",
            requires_confirmation = FALSE,
            output_schema = list(
                type = "object",
                required_states = list(spatial = "any"),
                note = paste(
                    "Read-only: reports spatial model estimates and record counts only. It does not rank",
                    "or recommend a spatial method, and no per-cell or per-spot value is included. No",
                    "evidence node is written and the object is not mutated."
                )
            ),
            mutates_object = FALSE,
            allowed_state_types = c("spatial"),
            estimated_cost = "low",
            idempotent = TRUE
        ),
        summarize_spatial_evidence = AIAction(
            name = "summarize_spatial_evidence",
            description = paste(
                "Read-only bounded summary of the stored evidence for one recorded spatial analysis.",
                "It reports aggregate model estimates and record counts only; it never ranks or recommends",
                "a spatial method, and it never writes an evidence node or mutates the object."
            ),
            handler = function(object, params) {
                summarize_spatial_evidence(object, analysis = params$analysis)
            },
            input_schema = list(
                analysis = "character"
            ),
            prerequisites = function(object, params, planned = NULL) {
                records <- sclet_get_state_records(object, "spatial")
                if (!length(records)) {
                    return(paste0(
                        "no_spatial_record: no spatial state record is available on this object; ",
                        "no spatial analysis has been recorded yet."
                    ))
                }
                analysis <- params$analysis
                if (!is.null(analysis) && !analysis %in% names(records)) {
                    return(paste0(
                        "analysis_not_available: spatial analysis '", analysis,
                        "' is not a recorded spatial analysis. Available spatial records: ",
                        paste(names(records), collapse = ", ")
                    ))
                }
                TRUE
            },
            returns = "value",
            requires_confirmation = FALSE,
            output_schema = list(
                type = "object",
                required_states = list(spatial = "any"),
                note = paste(
                    "Read-only: reports spatial model estimates and record counts only. It does not rank",
                    "or recommend a spatial method, and no per-cell or per-spot value is included. No",
                    "evidence node is written and the object is not mutated."
                )
            ),
            mutates_object = FALSE,
            allowed_state_types = c("spatial"),
            estimated_cost = "low",
            idempotent = TRUE
        ),
        compare_spatial_analyses = AIAction(
            name = "compare_spatial_analyses",
            description = paste(
                "Read-only comparison of the spatial analyses recorded on this object, side by side.",
                "It reports the stored estimates of each record so a difference can be seen; it does not",
                "rank or recommend a spatial method, never nominates a \"best\" analysis, and never writes",
                "an evidence node or mutates the object."
            ),
            handler = function(object, params) {
                compare_spatial_analyses(object)
            },
            input_schema = list(),
            prerequisites = function(object, params, planned = NULL) {
                records <- sclet_get_state_records(object, "spatial")
                if (!length(records)) {
                    return(paste0(
                        "no_spatial_record: no spatial state record is available on this object; ",
                        "no spatial analysis has been recorded yet."
                    ))
                }
                TRUE
            },
            returns = "value",
            requires_confirmation = FALSE,
            output_schema = list(
                type = "object",
                required_states = list(spatial = "any"),
                note = paste(
                    "Read-only: reports spatial model estimates and record counts only. It does not rank",
                    "or recommend a spatial method, and no per-cell or per-spot value is included. No",
                    "evidence node is written and the object is not mutated."
                )
            ),
            mutates_object = FALSE,
            allowed_state_types = c("spatial"),
            estimated_cost = "low",
            idempotent = TRUE
        )
    ))
    }

    if ("multimodal" %in% include) {
    actions <- c(actions, list(
        check_multimodal_readiness = AIAction(
            name = "check_multimodal_readiness",
            description = paste(
                "Read-only readiness report for the multimodal (assay-platform) records on this object.",
                "It reports which multimodal state records exist and what their stored estimates are, and",
                "it never registers a modality, never runs a multimodal workflow, never ranks or recommends",
                "a modality or method, and never writes an evidence node or mutates the object."
            ),
            handler = function(object, params) {
                check_multimodal_readiness(object, modalities = params$modalities)
            },
            input_schema = list(
                modalities = "character_vector"
            ),
            prerequisites = function(object, params, planned = NULL) {
                records <- sclet_get_state_records(object, "multimodal")
                if (length(records)) {
                    return(TRUE)
                }
                # Validation runs BEFORE execution, so a plan that registers a
                # modality in an earlier step has no record on the object yet.
                # The planned projection carries that promise: without reading
                # it, `run_multimodal_registration -> check_multimodal_readiness`
                # -- the only way this action can ever first fire -- is refused
                # at validation (measured 2026-10-24). Same defect class as the
                # identity gate in the mainline actions.
                promised <- (planned %||% list())$state_records$multimodal %||%
                    character()
                if (length(promised)) {
                    return(TRUE)
                }
                paste0(
                    "no_multimodal_record: no multimodal state record is available on this object; ",
                    "no multimodal analysis has been recorded yet. Run ",
                    "run_multimodal_registration first (it only registers that a ",
                    "modality EXISTS; it does not analyse it)."
                )
            },
            returns = "value",
            requires_confirmation = FALSE,
            output_schema = list(
                type = "object",
                required_states = list(multimodal = "any"),
                note = paste(
                    "Read-only: reports modality-platform labels, multimodal model estimates and record",
                    "counts only. It does not rank or recommend a modality or method, and no per-cell value,",
                    "barcode or feature name is included. No evidence node is written and the object is not",
                    "mutated."
                )
            ),
            mutates_object = FALSE,
            allowed_state_types = c("multimodal"),
            estimated_cost = "low",
            idempotent = TRUE
        ),
        summarize_multimodal_evidence = AIAction(
            name = "summarize_multimodal_evidence",
            description = paste(
                "Read-only bounded summary of the stored evidence for one recorded multimodal analysis.",
                "It reports aggregate model estimates and record counts only; it never ranks or recommends",
                "a modality or method, and it never writes an evidence node or mutates the object."
            ),
            handler = function(object, params) {
                summarize_multimodal_evidence(object, name = params$name)
            },
            input_schema = list(
                name = "character"
            ),
            prerequisites = function(object, params, planned = NULL) {
                records <- sclet_get_state_records(object, "multimodal")
                if (!length(records)) {
                    return(paste0(
                        "no_multimodal_record: no multimodal state record is available on this object; ",
                        "no multimodal analysis has been recorded yet."
                    ))
                }
                name <- params$name
                if (!is.null(name) && !name %in% names(records)) {
                    return(paste0(
                        "analysis_not_available: multimodal analysis '", name,
                        "' is not a recorded multimodal analysis. Available multimodal records: ",
                        paste(names(records), collapse = ", ")
                    ))
                }
                TRUE
            },
            returns = "value",
            requires_confirmation = FALSE,
            output_schema = list(
                type = "object",
                required_states = list(multimodal = "any"),
                note = paste(
                    "Read-only: reports modality-platform labels, multimodal model estimates and record",
                    "counts only. It does not rank or recommend a modality or method, and no per-cell value,",
                    "barcode or feature name is included. No evidence node is written and the object is not",
                    "mutated."
                )
            ),
            mutates_object = FALSE,
            allowed_state_types = c("multimodal"),
            estimated_cost = "low",
            idempotent = TRUE
        ),
        compare_multimodal_evidence = AIAction(
            name = "compare_multimodal_evidence",
            description = paste(
                "Read-only comparison of the multimodal analyses recorded on this object, side by side.",
                "It reports the stored estimates of each record so a difference can be seen; it does not",
                "rank or recommend a modality or method, never nominates a \"best\" analysis, and never",
                "writes an evidence node or mutates the object."
            ),
            handler = function(object, params) {
                compare_multimodal_evidence(object)
            },
            input_schema = list(),
            prerequisites = function(object, params, planned = NULL) {
                records <- sclet_get_state_records(object, "multimodal")
                if (length(records)) {
                    return(TRUE)
                }
                # Validation runs BEFORE execution, so a plan that registers a
                # modality in an earlier step has no record on the object yet.
                # The planned projection carries that promise: without reading
                # it, `run_multimodal_registration -> check_multimodal_readiness`
                # -- the only way this action can ever first fire -- is refused
                # at validation (measured 2026-10-24). Same defect class as the
                # identity gate in the mainline actions.
                promised <- (planned %||% list())$state_records$multimodal %||%
                    character()
                if (length(promised)) {
                    return(TRUE)
                }
                paste0(
                    "no_multimodal_record: no multimodal state record is available on this object; ",
                    "no multimodal analysis has been recorded yet. Run ",
                    "run_multimodal_registration first (it only registers that a ",
                    "modality EXISTS; it does not analyse it)."
                )
            },
            returns = "value",
            requires_confirmation = FALSE,
            output_schema = list(
                type = "object",
                required_states = list(multimodal = "any"),
                note = paste(
                    "Read-only: reports modality-platform labels, multimodal model estimates and record",
                    "counts only. It does not rank or recommend a modality or method, and no per-cell value,",
                    "barcode or feature name is included. No evidence node is written and the object is not",
                    "mutated."
                )
            ),
            mutates_object = FALSE,
            allowed_state_types = c("multimodal"),
            estimated_cost = "low",
            idempotent = TRUE
        ),
        # ---- registration -------------------------------------------------
        #
        # The one MUTATING action in this file, which breaks the file-level
        # property that everything here is read-only -- hence the description
        # saying so in its first sentence. It exists because without it the
        # three read-only actions above can never fire on an object that
        # carries an altExp: readiness stays a permanent refusal, which is the
        # state the coverage table has recorded since 2026-10-18.
        run_multimodal_registration = AIAction(
            name = "run_multimodal_registration",
            description = paste(
                "Registers the presence of a modality: it does NOT analyse it.",
                "Records that an ADT and/or ATAC altExp exists, with its feature and",
                "cell counts, so the readiness and summary actions have something to",
                "read. There is no multimodal analysis behind this action -- no WNN,",
                "no totalVI, no MOFA -- and a registered modality is not an analysed",
                "one. Use it only to unblock the readiness path."
            ),
            handler = function(object, params) {
                name <- params$name %||% "multimodal"
                result <- RunMultimodalWorkflow(
                    object,
                    register_adt = params$register_adt %||% TRUE,
                    register_atac = params$register_atac %||% TRUE,
                    name = name
                )
                # RunMultimodalWorkflow() registers ONE record per modality it
                # found. Each modality gets its own evidence node, keyed and
                # sourced on that modality: summing their feature counts under
                # a single source pointed at the first record would put a number
                # in a node that its own source cannot reproduce -- with ADT (5)
                # and ATAC (7) the node said 12 while `mm_ADT` holds 5
                # (measured 2026-10-24). A citable number that disagrees with
                # the record behind it is worse than a missing one.
                records <- tryCatch(sclet_get_state_records(result, "multimodal"),
                    error = function(e) list())
                if (!length(records)) {
                    sclet_ai_error(
                        "multimodal_registration_no_record",
                        paste0(
                            "run_multimodal_registration found no modality to ",
                            "register under '", name, "' -- the object carries no ",
                            "ADT or ATAC altExp, so nothing was recorded and there ",
                            "is no evidence to write."
                        )
                    )
                }
                for (modality_id in names(records)) {
                    record <- records[[modality_id]]
                    # `n_features` lives under artifacts (summary carries only
                    # the modality label); reading it from summary yields a
                    # silent zero (measured).
                    #
                    # The recorder RETURNS the updated object -- one node per
                    # loop iteration only accumulates if each result is
                    # assigned back. Dropping the assignment left zero evidence
                    # nodes and the step failed its own `required_states` check
                    # (measured 2026-10-24).
                    result <- sclet_ai_record_mainline_evidence(
                        result,
                        list(
                            id = paste0("ev:multimodal_register_",
                                sclet_ai_evidence_id_token(modality_id)),
                            kind = "deterministic_summary",
                            claim_level = "observed",
                            values = list(
                                n_features = as.integer(sclet_ai_mainline_number(
                                    record$artifacts$n_features, 0)),
                                n_cells = as.integer(ncol(result))
                            )
                        ),
                        source = modality_id
                    )
                }
                # No aggregate node: a total across modalities does not belong
                # to any single record, so there is nothing honest to cite it
                # from. The per-modality nodes above are the evidence; a reader
                # counting them gets the modality count.
                invisible(result)
            },
            input_schema = list(
                register_adt = "logical",
                register_atac = "logical",
                name = "character"
            ),
            prerequisites = function(object, params, planned = NULL) {
                has_adt <- tryCatch(has_multimodal_adt(object), error = function(e) FALSE)
                has_atac <- tryCatch(has_multimodal_atac(object), error = function(e) FALSE)
                want_adt <- isTRUE(params$register_adt %||% TRUE)
                want_atac <- isTRUE(params$register_atac %||% TRUE)
                if (want_adt && !has_adt && want_atac && !has_atac) {
                    return(paste(
                        "no_modality_present: the object has neither `altExp(sce, \"ADT\")`",
                        "nor `altExp(sce, \"ATAC\")`, so there is nothing to register;",
                        "attach a modality first"
                    ))
                }
                TRUE
            },
            returns = "sce",
            requires_confirmation = TRUE,
            output_schema = list(
                required_states = list(multimodal = "any", ai_evidence = "any"),
                note = paste(
                    "Registration only: the record states that a modality exists and",
                    "how many features it has. It makes no claim that the modality was",
                    "analysed, integrated or corrected, which is why the evidence is",
                    "`observed`."
                )
            ),
            mutates_object = TRUE,
            allowed_state_types = c("multimodal", "ai_evidence"),
            estimated_cost = "low",
            idempotent = TRUE,
            planner_visible = TRUE
        )
    ))
    }

    actions
}
