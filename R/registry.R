# The analysis registry: one row per kind of analysis the package can record.
#
# WHY THIS FILE EXISTS (2026-12 redesign, stage 0)
#
# Before it, "what kinds of analysis exist" was answered in five unrelated
# places: the literal vector inside `sclet_state_types()`, the 28 hand-written
# `get_*` functions, the 15 `check_*_readiness()` functions, the 12
# `ai-registry-*.R` action tables, and two hand-maintained documentation maps
# (`?sclet-api` and the book's function index). Adding one analysis meant
# editing five files, and nothing failed when you forgot one.
#
# The same question now has one answer, and every one of those surfaces is
# derived from it. `tests/testthat/test-registry-completeness.R` is what keeps
# the row set equal to the code: every record type, every accessor and every
# writer named here is checked against the installed namespace, and every
# exported accessor must be named by some row or by `sclet_non_record_accessors()`.
#
# Reading a row:
#   label            human name, used in printed output and readiness messages
#   accessor         the typed door a user should call; NULL where the result
#                    lives in a native slot instead of a record
#   extra_accessors  further doors onto the same type (one per engine family,
#                    e.g. get_cellrank under trajectory)
#   native           where the result actually lives when it has a native
#                    SingleCellExperiment home (`reducedDims`, `colData`,
#                    `assays`, `state$graphs`). A record for such a type is a
#                    provenance note pointing at the slot, not a second copy;
#                    NULL means the record is the only home the result has.
#   check            the readiness gate that names what is missing before this
#                    analysis can run, or NULL. The gate functions stay
#                    hand-written -- they carry the wording a user acts on
#                    ("Available colData columns: ...") -- but which gate belongs
#                    to which type is registry data, so a new type without a gate
#                    is visible rather than forgotten.
#   writers          functions that create records of this type
#   artifacts        artifact names those writers may store
#   status           "active" or "retired"; a retired type still validates so
#                    that old objects load, but nothing writes it any more
#
# A row is a contract, not documentation: the record validator rejects an
# artifact that no row declares, and the completeness test rejects a row that
# names a function the package does not install.

#' @keywords internal
#' @noRd
sclet_analysis_registry <- function() {
    list(
        preprocess = list(
            label = "preprocessing",
            accessor = NULL,
            extra_accessors = character(),
            native = "assays",
            check = NULL,
            predicates = character(),
            writers = c("NormalizeData", "RunDecontX", "RunDoubletFinder", "RunImputation"),
            # `hvg` is written by sclet_set_hvg_state(), which no Run* function
            # calls directly; the selection is recorded here so the ledger can
            # see it (it used to live in state$features, invisible to readers).
            artifacts = c("assay", "colData", "method", "n", "rowData_cols", "selected"),
            status = "active"
        ),
        reduction = list(
            label = "dimensionality reduction",
            accessor = NULL,
            extra_accessors = character(),
            native = "reducedDims",
            check = NULL,
            predicates = character(),
            writers = c("BatchRemover", "RunDiffusionMap", "RunIntegration", "RunPCA", "RunUMAP"),
            artifacts = c("reduction"),
            status = "active"
        ),
        graph = list(
            label = "neighbour graph",
            accessor = "get_graph",
            extra_accessors = character(),
            native = "state$graphs",
            check = NULL,
            predicates = character(),
            writers = c("FindNeighbors"),
            artifacts = c("graph"),
            status = "active"
        ),
        clustering = list(
            label = "clustering",
            accessor = NULL,
            extra_accessors = character(),
            native = "colData",
            check = NULL,
            predicates = character(),
            writers = c("FindClusters"),
            artifacts = c("ident"),
            status = "active"
        ),
        annotation = list(
            label = "cell-type annotation",
            accessor = "get_annotation",
            extra_accessors = character(),
            native = "colData",
            check = "check_annotation_readiness",
            predicates = character(),
            writers = character(),
            artifacts = character(),
            status = "retired"
        ),
        integration = list(
            label = "batch integration",
            accessor = "get_integration",
            extra_accessors = character(),
            native = NULL,
            check = "check_integration_readiness",
            predicates = character(),
            writers = c("sce_merge", "sclet_ai_record_integration_comparison", "sclet_ai_record_route_metrics", "sclet_ai_register_baseline_route", "sclet_ai_run_one_route"),
            artifacts = c("assays", "batch_col"),
            status = "active"
        ),
        trajectory = list(
            label = "trajectory inference",
            accessor = "get_trajectory",
            extra_accessors = c("get_cellrank"),
            native = NULL,
            check = "check_trajectory_readiness",
            predicates = character(),
            writers = c("RunCellRank", "RunSlingshot", "RunSlingshot_trajectory"),
            artifacts = c("analysis_key", "branch_col", "fate_probability_cols", "fate_probability_names", "has_lineage_drivers", "pseudotime_col", "pseudotime_cols", "terminal_state_col"),
            status = "active"
        ),
        aggregation = list(
            label = "metacell aggregation",
            accessor = "get_supercell",
            extra_accessors = character(),
            native = NULL,
            check = NULL,
            predicates = character(),
            writers = c("RunSuperCell"),
            artifacts = c("analysis_key", "size_col"),
            status = "active"
        ),
        milo = list(
            label = "differential abundance",
            accessor = "get_milo",
            extra_accessors = character(),
            native = NULL,
            check = "check_milo_readiness",
            predicates = character(),
            writers = c("RunMilo"),
            artifacts = c("analysis_key", "contrasts", "da_results", "design_df", "formula"),
            status = "active"
        ),
        sample_embedding = list(
            label = "sample embedding",
            accessor = "get_sample_embedding",
            extra_accessors = character(),
            native = NULL,
            check = NULL,
            predicates = character(),
            writers = c("RunSampleEmbedding"),
            artifacts = c("analysis_key", "embedding", "sample_design", "variance_explained"),
            status = "active"
        ),
        sample_embedding_stability = list(
            label = "sample embedding stability",
            accessor = "get_sample_embedding_stability",
            extra_accessors = character(),
            native = NULL,
            check = NULL,
            predicates = character(),
            writers = c("RunSampleEmbeddingStability"),
            artifacts = c("analysis_key", "runs"),
            status = "active"
        ),
        sample_trajectory = list(
            label = "sample-level trajectory",
            accessor = "get_sample_trajectory",
            extra_accessors = character(),
            native = NULL,
            check = NULL,
            predicates = character(),
            writers = c("RunSampleTrajectory"),
            artifacts = c("analysis_key", "lineages", "pseudotime", "pseudotime_by_lineage"),
            status = "active"
        ),
        sample_trajectory_association = list(
            label = "sample trajectory association",
            accessor = "get_sample_trajectory_association",
            extra_accessors = character(),
            native = NULL,
            check = NULL,
            predicates = character(),
            writers = c("RunSampleTrajectoryAssociation"),
            artifacts = c("analysis_key", "association"),
            status = "active"
        ),
        da = list(
            label = "differential abundance (legacy)",
            accessor = NULL,
            extra_accessors = character(),
            native = NULL,
            check = NULL,
            predicates = character(),
            writers = character(),
            artifacts = character(),
            status = "retired"
        ),
        communication = list(
            label = "cell-cell communication",
            accessor = "get_cci",
            extra_accessors = c("get_cellchat", "get_cellphonedb", "get_nichenet"),
            native = NULL,
            check = "check_communication_readiness",
            predicates = character(),
            writers = c("RunCellChat", "RunCellPhoneDB", "RunNicheNet"),
            artifacts = c("analysis_key", "interactions", "object"),
            status = "active"
        ),
        mapping = list(
            label = "reference mapping",
            accessor = "get_mapping",
            extra_accessors = character(),
            native = "colData",
            check = NULL,
            predicates = character(),
            writers = c("RunKNNPredict", "RunSingleR", "RunSymphonyMapping"),
            artifacts = c("analysis_key", "confidence_col", "label_col"),
            status = "active"
        ),
        detest = list(
            label = "differential expression",
            accessor = "get_detest",
            extra_accessors = character(),
            native = NULL,
            check = "check_de_readiness",
            predicates = character(),
            writers = c("RunDEtest", "sclet_run_condition_de"),
            artifacts = c("result"),
            status = "active"
        ),
        enrichment = list(
            label = "enrichment",
            accessor = "get_enrichment",
            extra_accessors = character(),
            native = NULL,
            check = "check_enrichment_readiness",
            predicates = character(),
            writers = c("RunEnrichment"),
            artifacts = c("result"),
            status = "active"
        ),
        velocity = list(
            label = "RNA velocity",
            accessor = "get_velocity",
            extra_accessors = character(),
            native = NULL,
            check = "check_velocity_readiness",
            predicates = character(),
            writers = c("RunRegVelo", "RunVelocity"),
            artifacts = c("analysis_key", "colData", "reductions", "rowData", "velocity_assay"),
            status = "active"
        ),
        scenic = list(
            label = "regulon inference",
            accessor = "get_scenic",
            extra_accessors = character(),
            native = NULL,
            check = NULL,
            predicates = character(),
            writers = c("RunSCENIC"),
            artifacts = c("altExp", "analysis_key", "assay", "output_dir"),
            status = "active"
        ),
        geneset_scoring = list(
            label = "gene-set scoring",
            accessor = "get_geneset_scoring",
            extra_accessors = character(),
            native = NULL,
            check = NULL,
            predicates = character(),
            writers = c("RunGeneSetScoring"),
            artifacts = character(),
            status = "active"
        ),
        spatial = list(
            label = "spatial analysis",
            accessor = "get_spatial",
            extra_accessors = c("get_colocalization", "get_spatial_niche"),
            native = NULL,
            check = "check_spatial_readiness",
            predicates = character(),
            writers = c("RunSpatialColocalization", "RunSpatialDeconvolution", "RunSpatialNiche"),
            artifacts = c("analysis_key", "columns", "features", "features_promoted", "n_features", "n_samples", "weight_method"),
            status = "active"
        ),
        perturbation = list(
            label = "in-silico perturbation",
            accessor = "get_perturbation",
            extra_accessors = character(),
            native = NULL,
            check = NULL,
            predicates = character(),
            writers = c("RunInSilicoPerturbation"),
            artifacts = c("shift_reduction"),
            status = "active"
        ),
        priority = list(
            label = "perturbation priority",
            accessor = "get_perturbation_priority",
            extra_accessors = character(),
            native = NULL,
            check = NULL,
            predicates = character(),
            writers = c("RunPerturbationPriority"),
            artifacts = c("AUC", "analysis_key"),
            status = "active"
        ),
        rare_cells = list(
            label = "rare-cell detection",
            accessor = "get_rare_cells",
            extra_accessors = character(),
            native = NULL,
            check = "check_rare_cell_readiness",
            predicates = character(),
            writers = c("RunRareCellDetection"),
            artifacts = c("analysis_key", "label_col"),
            status = "active"
        ),
        multimodal = list(
            label = "multimodal analysis",
            accessor = NULL,
            extra_accessors = character(),
            native = NULL,
            check = "check_multimodal_readiness",
            # Predicates without a getter twin: an ADT or ATAC altExp is either
            # registered or not, and there is no record to read back.
            predicates = c("has_multimodal_adt", "has_multimodal_atac"),
            writers = c("register_multimodal_adt", "register_multimodal_atac"),
            artifacts = c("analysis_key", "n_cells", "n_features"),
            status = "active"
        ),
        cnv = list(
            label = "copy-number inference",
            accessor = NULL,
            extra_accessors = character(),
            native = NULL,
            check = "check_cnv_readiness",
            predicates = character(),
            writers = c("RunCNVInference", "sclet_cnv_record_unavailable"),
            artifacts = c("columns", "metadata"),
            status = "active"
        ),
        malignancy = list(
            label = "malignant-cell calling",
            accessor = "get_malignancy",
            extra_accessors = character(),
            native = NULL,
            check = NULL,
            predicates = character(),
            writers = c("CallMalignantCells", "ClassifyMalignantEpithelium"),
            artifacts = c("columns", "metadata"),
            status = "active"
        ),
        phenotype = list(
            label = "phenotype association",
            accessor = NULL,
            extra_accessors = character(),
            native = NULL,
            check = "check_phenotype_provider",
            predicates = character(),
            writers = c("CallPhenotypeCells", "RunPhenotypeAssociation"),
            artifacts = c("colData", "columns"),
            status = "active"
        ),
        ai_evidence = list(
            label = "AI evidence",
            accessor = NULL,
            extra_accessors = character(),
            native = NULL,
            check = NULL,
            predicates = character(),
            writers = c("RecordAIEvidence"),
            artifacts = character(),
            status = "active"
        ),
        ai_design_confirmation = list(
            label = "AI design confirmation",
            accessor = NULL,
            extra_accessors = character(),
            native = NULL,
            check = NULL,
            predicates = character(),
            writers = c("ConfirmAIDesignSemantics"),
            artifacts = character(),
            status = "active"
        ),
        design_audit = list(
            label = "design audit",
            accessor = "GetDesignAudit",
            extra_accessors = character(),
            native = NULL,
            check = NULL,
            predicates = character(),
            writers = c("AuditDesign"),
            artifacts = c("audit"),
            status = "active"
        ),
        normalization_check = list(
            label = "normalization sensitivity",
            accessor = "GetNormalizationCheck",
            extra_accessors = character(),
            native = NULL,
            check = NULL,
            predicates = character(),
            writers = c("CheckNormalization"),
            artifacts = c("result"),
            status = "active"
        ),
        composition_check = list(
            label = "composition check",
            accessor = "GetCompositionCheck",
            extra_accessors = character(),
            native = NULL,
            check = NULL,
            predicates = character(),
            writers = c("CheckComposition"),
            artifacts = c("result"),
            status = "active"
        ),
        communication_compare = list(
            label = "communication comparison",
            accessor = "GetCommunicationComparison",
            extra_accessors = character(),
            native = NULL,
            check = NULL,
            predicates = character(),
            writers = c("CompareCommunication"),
            artifacts = c("result"),
            status = "active"
        )
    )
}

#' Rows of the analysis registry that are still written by the package
#' @keywords internal
#' @noRd
sclet_registry_types <- function(status = "active", registry = sclet_analysis_registry()) {
    keep <- vapply(registry, function(row) identical(row$status, status), logical(1))
    names(registry)[keep]
}

#' One registry row, or an error naming what is supported
#' @keywords internal
#' @noRd
sclet_registry_row <- function(type, registry = sclet_analysis_registry()) {
    row <- registry[[type]]
    if (is.null(row)) {
        stop(
            "Unsupported state type '", type, "'. Supported types are: ",
            paste(names(registry), collapse = ", "), ".",
            call. = FALSE
        )
    }
    row
}

#' Every accessor name the registry declares, mapped to the type it reads
#' @keywords internal
#' @noRd
sclet_registry_accessors <- function(registry = sclet_analysis_registry()) {
    out <- character()
    for (type in names(registry)) {
        row <- registry[[type]]
        named <- c(if (!is.null(row$accessor)) row$accessor, row$extra_accessors)
        if (length(named)) {
            out[named] <- type
        }
    }
    out
}

#' Artifact names declared for one type, or for the whole registry
#' @keywords internal
#' @noRd
sclet_registry_artifacts <- function(type = NULL, registry = sclet_analysis_registry()) {
    if (is.null(type)) {
        return(unique(unlist(lapply(registry, `[[`, "artifacts"), use.names = FALSE)))
    }
    sclet_registry_row(type, registry)$artifacts
}

#' Where a type's result lives, or NULL when the record is its only home
#' @keywords internal
#' @noRd
sclet_registry_native <- function(type, registry = sclet_analysis_registry()) {
    sclet_registry_row(type, registry)$native
}

#' The readiness gate declared for a type, or NULL
#' @keywords internal
#' @noRd
sclet_registry_check <- function(type, registry = sclet_analysis_registry()) {
    sclet_registry_row(type, registry)$check
}

#' The declared gate for each type, inversed: gate name -> type
#' @keywords internal
#' @noRd
sclet_registry_checks <- function(registry = sclet_analysis_registry()) {
    out <- character()
    for (type in names(registry)) {
        gate <- registry[[type]]$check
        if (!is.null(gate)) {
            out[gate] <- type
        }
    }
    out
}

#' Readiness gates that do not belong to one record type
#'
#' `check_fate_readiness()` and `check_fate_drivers_readiness()` gate an
#' analysis (CellRank fate mapping) that lives under the `trajectory` type with
#' its own engine, and `check_claim_ceiling()` grades a claim rather than
#' answering "can this run". Naming them here keeps the completeness test able
#' to say "every gate is accounted for" without pretending they own a type.
#'
#' @keywords internal
#' @noRd
sclet_ungrouped_readiness <- function() {
    c("check_fate_readiness", "check_fate_drivers_readiness", "check_claim_ceiling")
}

#' Exported accessors that are not record doors: they read a native slot, a
#' derived view, or several records at once.
#' @keywords internal
#' @noRd
sclet_non_record_accessors <- function() {
    c(
        # read a native slot (rowData / reducedDims / graphs), not a record
        "get_hvg", "get_hvg_method", "get_hvginfo",
        # read the legacy flat `analyses` table, not a typed record: the
        # "batch" key has no state type. Retired in stage 6.
        "get_batch",
        # derive an answer from more than one record
        "get_program", "get_analysis_context",
        # aggregate views over the whole object
        "GetAnalysisLedger", "GetAnalysisResult", "GetAIAgentPayload", "GetAIProfile"
    )
}
