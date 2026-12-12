# AI actions for the sample-level layer: the embedding built from Milo's
# neighbourhood counts, the trajectory through it, and its association with an
# external sample-level measurement.
#
# Internal: called by AIDefaultExecutionRegistry() in ai-execution.R, never
# exported. Guarded on the "milo" group because these actions consume what
# run_milo produces and are meaningless without it.
sclet_ai_registry_sample_level <- function(object, include) {
    actions <- list()
    if (!("milo" %in% include)) {
        return(actions)
    }

    actions <- c(actions, list(
        run_sample_embedding = AIAction(
            name = "run_sample_embedding",
            description = paste(
                "Place the SAMPLES of a completed Milo run into a low-dimensional space, so they can",
                "be clustered or ordered. Reads the neighbourhood x sample counts that RunMilo()",
                "stores; run_milo must therefore have run first. The default normalisation takes the",
                "residuals of a negative-binomial GLM with a library-size offset and per-neighbourhood",
                "dispersion, and `chi_square` is offered only to reproduce the scSLIDE normalisation",
                "for comparison. The coordinates alone say nothing about whether they are signal:",
                "pair this with the Milo result from the same object. Only counts and the first",
                "variance fraction reach the evidence layer; no coordinate and no sample label leaves."
            ),
            handler = function(object, params) {
                name <- params$name %||% "sample_embedding"
                before <- sclet_get_state_record(object, "sample_embedding", name)
                before_created <- before$created_at %||% NA_character_
                result <- RunSampleEmbedding(
                    object,
                    milo_id = params$milo_id,
                    sample_col = params$sample_col,
                    normalization = params$normalization %||% "nb_residual",
                    method = params$method %||% "pca",
                    ncomponents = sclet_ai_param(params, "n_pcs", "ncomponents") %||% 5L,
                    name = name
                )
                after <- sclet_get_state_record(result, "sample_embedding", name)
                if (is.null(after) ||
                        identical(after$created_at %||% NA_character_, before_created)) {
                    stop(paste0(
                        "sample_embedding_no_result: run_sample_embedding wrote no record for '",
                        name, "'. Check that the Milo record carries neighbourhood counts ",
                        "(re-run RunMilo() with this version) and that the sample column resolves."
                    ), call. = FALSE)
                }
                sclet_ai_record_sample_embedding_evidence(result, name = name)
            },
            input_schema = list(
                milo_id = "character",
                sample_col = "character",
                normalization = "character",
                method = "character",
                n_pcs = "integer",
                name = "character"
            ),
            prerequisites = function(object, params, planned = NULL) {
                if (!base::requireNamespace("miloR", quietly = TRUE)) {
                    return(paste0(
                        "milo_package_missing: run_sample_embedding needs miloR; ",
                        "install it via BiocManager::install('miloR')."
                    ))
                }
                record <- get_milo(object, milo_id = params$milo_id)
                promised <- length(planned$state_records[["milo"]] %||% character()) > 0L
                if (is.null(record)) {
                    # Deferred projection: run_milo earlier in this plan has
                    # not executed yet, so there is no record to read and no
                    # sample column to resolve from it. Accept the promise;
                    # execution stays the authority.
                    if (promised) {
                        return(TRUE)
                    }
                    return(paste0(
                        "milo_record_missing: run_sample_embedding reads the neighbourhood x ",
                        "sample counts that run_milo() records; run run_milo first, or put it ",
                        "earlier in the same plan."
                    ))
                }
                if (is.null(record$artifacts$nhood_counts)) {
                    return(paste0(
                        "milo_counts_missing: the Milo record on this object carries no ",
                        "neighbourhood counts, so the samples cannot be embedded from it. ",
                        "Re-run run_milo with this version of sclet."
                    ))
                }
                sample_col <- params$sample_col %||% record$inputs$sample_col
                columns <- colnames(SummarizedExperiment::colData(object))
                if (is.null(sample_col) || !sample_col %in% columns) {
                    return(paste0(
                        "sample_col_unresolved: no sample column on this object. Supply ",
                        "`sample_col` explicitly. Available colData columns: ",
                        paste(columns, collapse = ", "), "."
                    ))
                }
                TRUE
            },
            returns = "sce",
            output_schema = list(
                required_states = list(sample_embedding = "any", ai_evidence = "any"),
                note = paste(
                    "The sample coordinates are a deterministic summary of neighbourhood counts",
                    "under a chosen normalisation; they are not a test and carry no p-value.",
                    "A coordinate whose neighbourhoods show no significant difference, or that",
                    "moves between seeds, is a picture of noise -- check both before reading it."
                )
            ),
            allowed_state_types = c("milo", "sample_embedding", "ai_evidence"),
            estimated_cost = "low",
            idempotent = TRUE
        )
    ))

    actions <- c(actions, list(
        run_sample_trajectory = AIAction(
            name = "run_sample_trajectory",
            description = paste(
                "Fit a principal curve through the sample-level embedding and read a pseudotime per",
                "sample, which is how a cohort is ordered along a gradient. Requires a",
                "sample_embedding record from run_sample_embedding. The ordering is not a finding:",
                "the root is a biological claim, so pass `start_cluster`; when it is omitted the",
                "automatically chosen root is recorded as such. Cluster the samples explicitly with",
                "`group` or `n_clusters` -- the cluster count decides how many branches the",
                "trajectory may have and is never guessed. Only counts reach the evidence layer."
            ),
            handler = function(object, params) {
                name <- params$name %||% "sample_trajectory"
                before <- sclet_get_state_record(object, "sample_trajectory", name)
                before_created <- before$created_at %||% NA_character_
                result <- RunSampleTrajectory(
                    object,
                    embedding_id = params$embedding_id,
                    group = sclet_ai_param(params, "group_by", "group"),
                    n_clusters = params$n_clusters,
                    start_cluster = params$start_cluster,
                    name = name
                )
                after <- sclet_get_state_record(result, "sample_trajectory", name)
                if (is.null(after) ||
                        identical(after$created_at %||% NA_character_, before_created)) {
                    stop(paste0(
                        "sample_trajectory_no_result: run_sample_trajectory wrote no record for '",
                        name, "'. Check that a sample_embedding record exists and that the ",
                        "embedding is not degenerate."
                    ), call. = FALSE)
                }
                sclet_ai_record_sample_trajectory_evidence(result, name = name)
            },
            input_schema = list(
                embedding_id = "character",
                group_by = "character",
                n_clusters = "integer",
                start_cluster = "character",
                name = "character"
            ),
            prerequisites = function(object, params, planned = NULL) {
                if (!base::requireNamespace("slingshot", quietly = TRUE)) {
                    return(paste0(
                        "slingshot_package_missing: run_sample_trajectory needs slingshot; ",
                        "install it via BiocManager::install('slingshot')."
                    ))
                }
                promised <- length(
                    planned$state_records[["sample_embedding"]] %||% character()
                ) > 0L
                if (is.null(get_sample_embedding(object, id = params$embedding_id)) && !promised) {
                    return(paste0(
                        "sample_embedding_missing: run_sample_trajectory fits a curve through ",
                        "the sample embedding; run run_sample_embedding first, or put it ",
                        "earlier in the same plan."
                    ))
                }
                if (is.null(sclet_ai_param(params, "group_by", "group")) &&
                    is.null(params$n_clusters)) {
                    return(paste0(
                        "cluster_spec_missing: supply `group_by` (a sample-level label column) or ",
                        "`n_clusters`. The number of clusters decides how many branches the ",
                        "trajectory may have, so it is never guessed."
                    ))
                }
                TRUE
            },
            returns = "sce",
            output_schema = list(
                required_states = list(sample_trajectory = "any", ai_evidence = "any"),
                note = paste(
                    "A pseudotime is an ordering relative to a root, not an effect and not a",
                    "time. It does not become causal by correlating with anything; use",
                    "run_sample_trajectory_association to state an association, and read it",
                    "next to the stability of the embedding it was fitted to."
                )
            ),
            allowed_state_types = c("sample_embedding", "sample_trajectory", "ai_evidence"),
            estimated_cost = "low",
            idempotent = TRUE
        )
    ))

    actions <- c(actions, list(
        run_sample_trajectory_association = AIAction(
            name = "run_sample_trajectory_association",
            description = paste(
                "Correlate the sample pseudotime with an external sample-level measurement and report",
                "the correlation before and after adjusting for sample-level covariates. The pair of",
                "numbers is the point: a correlation that collapses once a nuisance covariate such as",
                "cells per sample is added was being carried by that covariate. The variable and every",
                "covariate must be the user's own sample-level measurements; nothing is chosen here.",
                "Only the coefficients, the sample count and the covariate count reach the evidence",
                "layer; no measurement value and no sample label leaves."
            ),
            handler = function(object, params) {
                name <- params$name %||% "sample_trajectory_association"
                before <- sclet_get_state_record(object, "sample_trajectory_association", name)
                before_created <- before$created_at %||% NA_character_
                result <- RunSampleTrajectoryAssociation(
                    object,
                    variable = params$variable,
                    covariates = params$covariates,
                    method = params$method %||% "spearman",
                    trajectory_id = params$trajectory_id,
                    name = name
                )
                after <- sclet_get_state_record(result, "sample_trajectory_association", name)
                if (is.null(after) ||
                        identical(after$created_at %||% NA_character_, before_created)) {
                    stop(paste0(
                        "sample_association_no_result: run_sample_trajectory_association wrote ",
                        "no record for '", name, "'. Check that a sample_trajectory record ",
                        "exists and that the variable is sample-level."
                    ), call. = FALSE)
                }
                sclet_ai_record_sample_association_evidence(result, name = name)
            },
            input_schema = list(
                variable = list(type = "character", required = TRUE),
                covariates = "character_vector",
                method = "character",
                trajectory_id = "character",
                name = "character"
            ),
            prerequisites = function(object, params, planned = NULL) {
                promised <- length(
                    planned$state_records[["sample_trajectory"]] %||% character()
                ) > 0L
                if (is.null(get_sample_trajectory(object, id = params$trajectory_id)) && !promised) {
                    return(paste0(
                        "sample_trajectory_missing: run_sample_trajectory_association correlates ",
                        "the pseudotime; run run_sample_trajectory first, or put it earlier in ",
                        "the same plan."
                    ))
                }
                variable <- params$variable
                if (is.null(variable) || !is.character(variable) || length(variable) != 1L ||
                        !nzchar(trimws(variable))) {
                    return(paste0(
                        "variable_missing: run_sample_trajectory_association needs an explicit ",
                        "sample-level colData column as `variable`. Available colData columns: ",
                        paste(colnames(SummarizedExperiment::colData(object)), collapse = ", "),
                        "."
                    ))
                }
                if (!variable %in% colnames(SummarizedExperiment::colData(object))) {
                    return(paste0(
                        "variable_not_in_colData: '", variable, "' is not a colData column. ",
                        "Available colData columns: ",
                        paste(colnames(SummarizedExperiment::colData(object)), collapse = ", "),
                        "."
                    ))
                }
                TRUE
            },
            returns = "sce",
            output_schema = list(
                required_states = list(
                    sample_trajectory_association = "any", ai_evidence = "any"
                ),
                note = paste(
                    "Both coefficients are associations between two measured orderings over the same",
                    "samples; nothing here is causal and nothing is a trajectory result. A large",
                    "drop from the raw to the adjusted coefficient is the finding, not the raw value."
                )
            ),
            allowed_state_types = c(
                "sample_trajectory", "sample_trajectory_association", "ai_evidence"
            ),
            estimated_cost = "low",
            idempotent = TRUE
        )
    ))

    actions
}

# --- bounded evidence for the three actions ------------------------------

sclet_ai_number_or_na <- function(value) {
    if (is.null(value) || !length(value)) return(NA_real_)
    number <- suppressWarnings(as.numeric(value[[1L]]))
    if (is.na(number) || !is.finite(number)) NA_real_ else number
}

# Sample-level nodes share the Milo dependency group: they are built from one
# neighbourhood graph over one design, so a second normalisation, a second root
# or a second endpoint is not a second independent line of support.
sclet_ai_sample_level_dependency_group <- function(object, milo_id = NULL) {
    # The Milo record the sample-level record was built from (`inputs$milo_id`),
    # not whichever Milo record happens to be active now.
    record <- get_milo(object, milo_id = milo_id)
    if (is.null(record)) return("sample_level")
    roles <- sclet_ai_milo_design_roles(object,
        sample_col = record$inputs$sample_col,
        condition_col = record$inputs$condition_col)
    sclet_ai_milo_dependency_group(object, roles)
}

sclet_ai_record_sample_embedding_evidence <- function(object, name, replace = FALSE) {
    record <- tryCatch(
        sclet_get_state_record(object, "sample_embedding", name),
        error = function(e) NULL
    )
    if (is.null(record)) return(object)
    summary <- record$summary %||% list()
    params <- record$params %||% list()
    evidence <- list(
        id = paste0("ev:sample_embedding_", name),
        kind = "deterministic_summary",
        values = list(
            n_samples = sclet_ai_milo_count_or_na(summary$n_samples),
            n_nhoods = sclet_ai_milo_count_or_na(summary$n_nhoods),
            n_components = sclet_ai_milo_count_or_na(summary$n_components),
            variance_explained_pc1 = sclet_ai_number_or_na(summary$variance_explained_pc1),
            normalisation_models_depth = identical(params$normalization, "nb_residual"),
            coordinates_are_tested = FALSE,
            raw_values_included = FALSE
        ),
        claim_level = "associated",
        dependency_group = sclet_ai_sample_level_dependency_group(
            object, milo_id = record$inputs$milo_id
        )
    )
    # `diffusionmap` has no variance fraction: NA is that method's legitimate
    # answer. Every count stays required, so a wrong read path still errors.
    sclet_ai_record_evidence_for_run(object, evidence, source = name,
        parents = character(), scope = NULL, replace = replace,
        optional = "variance_explained_pc1")
}

sclet_ai_record_sample_trajectory_evidence <- function(object, name, replace = FALSE) {
    record <- tryCatch(
        sclet_get_state_record(object, "sample_trajectory", name),
        error = function(e) NULL
    )
    if (is.null(record)) return(object)
    summary <- record$summary %||% list()
    params <- record$params %||% list()
    evidence <- list(
        id = paste0("ev:sample_trajectory_", name),
        kind = "deterministic_summary",
        values = list(
            n_samples = sclet_ai_milo_count_or_na(summary$n_samples),
            n_clusters = sclet_ai_milo_count_or_na(summary$n_clusters),
            n_lineages = sclet_ai_milo_count_or_na(summary$n_lineages),
            root_was_supplied = identical(params$root_source, "supplied"),
            pseudotime_is_not_time = TRUE,
            raw_values_included = FALSE
        ),
        claim_level = "associated",
        dependency_group = sclet_ai_sample_level_dependency_group(
            object, milo_id = record$inputs$milo_id
        )
    )
    sclet_ai_record_evidence_for_run(object, evidence, source = name,
        parents = character(), scope = NULL, replace = replace)
}

sclet_ai_record_sample_association_evidence <- function(object, name, replace = FALSE) {
    record <- tryCatch(
        sclet_get_state_record(object, "sample_trajectory_association", name),
        error = function(e) NULL
    )
    if (is.null(record)) return(object)
    summary <- record$summary %||% list()
    params <- record$params %||% list()
    evidence <- list(
        id = paste0("ev:sample_association_", name),
        kind = "deterministic_summary",
        values = list(
            n_samples = sclet_ai_milo_count_or_na(summary$n_samples),
            n_covariates = sclet_ai_milo_count_or_na(params$n_covariates),
            raw_correlation = sclet_ai_number_or_na(summary$raw_correlation),
            adjusted_correlation = sclet_ai_number_or_na(summary$adjusted_correlation),
            attenuation = sclet_ai_number_or_na(summary$attenuation),
            p_value = sclet_ai_number_or_na(summary$p_value),
            raw_values_included = FALSE
        ),
        claim_level = "associated",
        dependency_group = sclet_ai_sample_level_dependency_group(
            object, milo_id = record$inputs$milo_id
        )
    )
    # Without covariates there is no adjusted coefficient (so no attenuation),
    # and the p-value is undefined for a perfect correlation: NA is the honest
    # value there. The raw coefficient and the counts stay required.
    sclet_ai_record_evidence_for_run(object, evidence, source = name,
        parents = character(), scope = NULL, replace = replace,
        optional = c("adjusted_correlation", "attenuation", "p_value"))
}
