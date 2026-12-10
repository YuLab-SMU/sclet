# Render a recorded AI result as a Markdown report.
#
# Every report written so far (M1, M2) was assembled by the driver script that
# happened to produce the analysis, so each driver wrote its own renderer and
# the report could drift from the ledger it claimed to describe. This renders
# from the LEDGER ONLY and re-checks it: the citations are resolved, each
# recorded claim level is re-derived from the evidence, and any disagreement is
# printed instead of smoothed over. A report that cannot be checked is a
# narrative, not a record.

sclet_ai_report_record <- function(ledger, id = NULL) {
    records <- ledger$analyses %||% list()
    keys <- names(records)
    candidate <- vapply(keys, function(key) {
        # Execution and code-step records are the steps, not a result: they
        # have their own tables below and must never be picked as "the" record.
        grepl("^ai_", key) && !as.character(records[[key]]$type %||% "") %in%
            c("ai_execution", "ai_code")
    }, logical(1L))
    candidates <- keys[candidate]
    if (is.null(id)) {
        if (!length(candidates)) {
            return(NULL)
        }
        # Since 2026-11-28 every recorded RunAIAnalysis() round also writes an
        # `ai_report_<plan_id>` record (warnings for the next round, no
        # findings). By default the report shows the newest record that carries
        # the analysis -- the interpretation or plan -- and falls back to the
        # round record only when nothing else exists. Name the id to render it.
        is_round <- vapply(candidates, function(key) {
            identical(as.character(records[[key]]$type %||% ""), "ai_report")
        }, logical(1L))
        if (any(!is_round)) {
            candidates <- candidates[!is_round]
        }
        if (length(candidates) > 1L) {
            # Latest wins: a report is a record of one moment, and the caller
            # can always name an older one explicitly.
            stamps <- vapply(candidates, function(key) {
                as.character(records[[key]]$created_at %||% "")
            }, character(1L))
            candidates <- candidates[order(stamps, decreasing = TRUE)]
        }
        return(records[[candidates[[1L]]]])
    }
    record <- records[[id]] %||% NULL
    if (is.null(record)) {
        stop("no recorded AI result with id '", id, "' on this object.", call. = FALSE)
    }
    record
}

sclet_ai_report_refs <- function(findings) {
    refs <- unlist(lapply(findings, function(f) {
        as.character(f$evidence_refs %||% character())
    }), use.names = FALSE)
    unique(refs[nzchar(refs)])
}

# One table row per finding, with the engine's verdict beside it. The point of
# the "audit" column is that a reader never sees a claim level without seeing
# whether the engine moved it.
sclet_ai_report_finding_rows <- function(findings) {
    vapply(findings, function(f) {
        statement <- gsub("\\|", "/", as.character(f$statement %||% ""))
        refs <- as.character(f$evidence_refs %||% character())
        refs <- if (length(refs)) paste0("`", refs, "`", collapse = ", ") else "-"
        recorded <- as.character(f$claim_level %||% "hypothesis")
        requested <- as.character(f$requested_claim_level %||% recorded)
        audit <- if (identical(requested, recorded)) {
            "ok"
        } else {
            paste0(requested, " -> ", recorded)
        }
        sprintf("| %s | %s | %s | %s |", statement, refs, recorded, audit)
    }, character(1L))
}

sclet_ai_report_evidence_rows <- function(ledger, refs) {
    nodes <- ledger$state_records$ai_evidence %||% list()
    if (!length(refs)) {
        return(character())
    }
    vapply(refs, function(ref) {
        node <- nodes[[ref]]$summary %||% NULL
        if (is.null(node)) {
            return(sprintf("| `%s` | **unresolved** | - | - |", ref))
        }
        parents <- as.character(node$parents %||% character())
        group <- as.character(node$dependency_group %||% "")
        sprintf("| `%s` | %s | %s | %s |", ref,
            as.character(node$claim_level %||% "-"),
            if (length(parents)) paste0("`", parents, "`", collapse = ", ") else "-",
            if (nzchar(group)) substr(group, 1L, 12L) else "-")
    }, character(1L))
}

# The self-check: refs must resolve, and each recorded level must equal the
# level the engine derives today. Both are printed, pass or fail.
sclet_ai_report_checks <- function(object, ledger, record) {
    findings <- record$artifacts$findings %||% list()
    refs <- sclet_ai_report_refs(findings)
    records <- ledger$state_records$ai_evidence %||% list()
    unresolved <- setdiff(refs, names(records))
    mismatch <- character()
    for (finding in findings) {
        derived <- tryCatch(
            sclet_ai_derive_finding_claim_level(object, finding)$claim_level,
            error = function(e) NA_character_
        )
        recorded <- as.character(finding$claim_level %||% "hypothesis")
        if (!identical(as.character(derived), recorded)) {
            mismatch <- c(mismatch, paste0(recorded, " vs ", derived))
        }
    }
    # B20: what the planner was told about and what it did. The newest execution
    # record carries the unexplored snapshot taken at plan time (before this
    # round's evidence existed); the executed action names come from the same
    # record's steps. A suggestion that is neither executed nor mentioned in a
    # finding is reported verbatim -- "the run was told about X and stayed
    # silent" is a fact the ledger holds, and a report that cannot verify itself
    # must be able to print this one too.
    unexplored <- list(
        suggested = character(),
        executed = character(),
        unmentioned = character()
    )
    executions <- Filter(function(record) {
        identical(as.character(record$type %||% ""), "ai_execution")
    }, ledger$analyses %||% list())
    if (length(executions)) {
        latest <- executions[[length(executions)]]
        snapshot <- (latest$params %||% list())$unexplored_suggestions %||% list()
        if (length(snapshot)) {
            unexplored$suggested <- vapply(snapshot, function(x) {
                if (is.list(x)) as.character(x$action %||% "") else as.character(x)
            }, character(1))
            unexplored$suggested <- unexplored$suggested[nzchar(unexplored$suggested)]
            executed <- vapply((latest$params %||% list())$steps %||% list(),
                function(x) as.character(x$action %||% ""), character(1))
            unexplored$executed <- executed
            rationale <- paste(unlist(lapply(
                latest$artifacts$results %||% list(),
                function(r) as.character(r$rationale %||% "")
            )), collapse = " ")
            # Findings are the report's own voice; the rationale travels with the
            # execution record only when artifacts keep it, so also scan findings
            # text. Name-stem matching cannot be gamed: declining run_decontx
            # without writing "decont" is not possible.
            spoken <- paste(rationale, paste(vapply(findings, function(f) {
                paste(as.character(f$statement %||% ""), collapse = " ")
            }, character(1)), collapse = " "), collapse = " ")
            spoken_l <- tolower(spoken)
            unexplored$unmentioned <- unexplored$suggested[
                !unexplored$suggested %in% unexplored$executed &
                !vapply(unexplored$suggested, function(a) {
                    grepl(sub("^run_", "", a), spoken_l, fixed = TRUE)
                }, logical(1))
            ]
        }
    }
    list(
        refs = refs,
        unresolved = unresolved,
        level_mismatch = mismatch,
        n_findings = length(findings),
        unexplored = unexplored,
        ok = !length(unresolved) && !length(mismatch)
    )
}

#' Render a recorded AI result as a Markdown report
#'
#' Reads a result recorded by [RecordAIResult()] from the analysis ledger and
#' renders it as Markdown: the findings with their recorded claim levels, the
#' evidence each one cites, the claim ceiling for that evidence, the warnings
#' and recommendations, and the provenance of the run that produced it.
#'
#' The report is rendered from the ledger and nothing else, and it re-checks
#' itself: every cited evidence id must resolve, and every recorded claim level
#' is re-derived from the evidence. A disagreement is printed in the report's
#' verification section rather than smoothed over, so a report that cannot be
#' checked says so.
#'
#' No model is called and no raw values are included: evidence nodes carry
#' bounded aggregates, and the renderer prints what the ledger holds.
#'
#' @param object A `SingleCellExperiment`.
#' @param id Record id of the AI result to render. Defaults to the most
#'   recently recorded AI result on the object.
#' @param path Optional file path. When supplied the report is written there;
#'   the Markdown text is returned either way.
#' @return The report as a single string of Markdown.
#' @examples
#' sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
#' result <- list(
#'     task = "copilot",
#'     answer = "No analysis has been recorded on this object yet.",
#'     findings = list(),
#'     evidence = list(),
#'     warnings = list(),
#'     recommendations = list(),
#'     proposed_actions = list(),
#'     success_criteria = list(),
#'     stop_conditions = list(),
#'     context = list(fingerprint = "example"),
#'     metadata = list(provider = "example")
#' )
#' class(result) <- c("sclet_ai_result", "list")
#' sce <- RecordAIResult(sce, result, id = "ai_report_example")
#' report <- RenderAIReport(sce)
#' grepl("ai_report_example", report, fixed = TRUE)
#' @export
RenderAIReport <- function(object, id = NULL, path = NULL) {
    if (!inherits(object, "SingleCellExperiment")) {
        stop("`object` must be a SingleCellExperiment.", call. = FALSE)
    }
    ledger <- GetAnalysisLedger(object, detail = "full", include_artifacts = TRUE)
    record <- sclet_ai_report_record(ledger, id = id)
    if (is.null(record)) {
        stop("no recorded AI result on this object; record one with RecordAIResult() first.",
            call. = FALSE)
    }
    findings <- record$artifacts$findings %||% list()
    checks <- sclet_ai_report_checks(object, ledger, record)
    ceiling <- NULL
    if (length(checks$refs)) {
        ceiling <- tryCatch(
            check_claim_ceiling(object, evidence_ids = checks$refs),
            error = function(e) NULL
        )
    }
    dims <- dim(object)
    lines <- c(
        {
            label <- sub("^ai_", "", as.character(record$type %||% "ai_result"))
            if (identical(label, as.character(record$id))) {
                paste0("# ", label)
            } else {
                paste0("# ", label, " - ", as.character(record$id))
            }
        },
        "",
        sprintf("- Recorded: %s", as.character(record$created_at %||% "-")),
        sprintf("- Data: %s genes x %s cells", dims[1L], dims[2L]),
        sprintf("- Ledger fingerprint at record time: `%s`; now: `%s`",
            as.character(record$inputs$context_fingerprint %||% "-"),
            as.character(ledger$fingerprint %||% "-")),
        sprintf("- Findings: %s", checks$n_findings),
        "",
        if (nzchar(as.character(record$artifacts$answer %||% ""))) {
            c("## Summary", "", as.character(record$artifacts$answer), "")
        },
        "## Findings (claim levels derived by the engine)",
        "",
        "| Finding | Evidence cited | Recorded level | Engine audit |",
        "|---|---|---|---|",
        if (length(findings)) sclet_ai_report_finding_rows(findings) else "| (no findings) | - | - | - |",
        "",
        "## Evidence",
        "",
        "| Evidence | claim_level | parents | dependency_group |",
        "|---|---|---|---|",
        if (length(checks$refs)) sclet_ai_report_evidence_rows(ledger, checks$refs) else "| (none cited) | - | - | - |",
        ""
    )
    if (!is.null(ceiling)) {
        lines <- c(lines,
            "## Claim ceiling",
            "",
            sprintf("- Ceiling: `%s` (%s independent line(s) of support)",
                as.character(ceiling$ceiling_claim_level %||% "-"),
                as.character(ceiling$n_independent_groups %||% "-")),
            sprintf("- Reason: %s", as.character(ceiling$ceiling_reasons %||% "-")),
            ""
        )
    }
    raw_warnings <- record$artifacts$warnings %||% list()
    warnings <- if (is.list(raw_warnings)) {
        vapply(raw_warnings, function(x) {
            if (is.list(x)) as.character(x$text %||% x$description %||% "") else as.character(x)
        }, character(1L))
    } else {
        as.character(raw_warnings)
    }
    warnings <- warnings[nzchar(warnings)]
    recommendations <- record$artifacts$recommendations %||% list()
    if (length(warnings) || length(recommendations)) {
        lines <- c(lines, "## Warnings and recommendations", "")
        if (length(warnings)) {
            lines <- c(lines, paste0("- Warning: ", warnings))
        }
        if (length(recommendations)) {
            lines <- c(lines, paste0("- Recommendation: ", vapply(recommendations, function(x) {
                if (is.list(x)) as.character(x$text %||% x$description %||% "") else as.character(x)
            }, character(1L))))
        }
        lines <- c(lines, "")
    }
    limitations <- sclet_ai_report_limitations(findings)
    if (length(limitations)) {
        lines <- c(lines, "## Limitations stated in the findings", "", limitations, "")
    }
    primary <- sclet_ai_report_primary_contrast(ledger)
    if (nzchar(primary)) {
        lines <- c(lines, "## Primary contrast", "", primary, "")
    }
    sections <- sclet_ai_report_analysis_sections(ledger)
    if (length(sections)) {
        lines <- c(lines, "## Recorded analyses", "", sections)
    }
    steps <- sclet_ai_report_steps(ledger)
    if (length(steps)) {
        lines <- c(lines, "## Executed steps (from the execution records)", "", steps, "")
    }
    code_steps <- sclet_ai_report_code_steps(ledger)
    n_check_warnings <- 0L
    if (length(code_steps)) {
        checks_df <- CheckAnalysis(object)
        n_check_warnings <- sum(checks_df$status == "warn")
        lines <- c(lines, "## Code steps (recorded by the session)", "", code_steps, "",
            "## Checks", "",
            sprintf("- [%s] %s: %s", checks_df$status, checks_df$check, checks_df$detail), "")
    }
    lines <- c(lines,
        "## Verification",
        "",
        if (length(checks$refs)) {
            sprintf("- Citations resolve: %s of %s",
                if (length(checks$unresolved)) "FAIL" else "PASS",
                length(checks$refs))
        } else {
            "- Citations resolve: nothing cited"
        },
        if (length(checks$unresolved)) {
            paste0("  - unresolved: ", paste0("`", checks$unresolved, "`", collapse = ", "))
        },
        sprintf("- Claim levels re-derived: %s", if (length(checks$level_mismatch)) {
            paste0("FAIL (", paste(checks$level_mismatch, collapse = "; "), ")")
        } else {
            "every recorded level matches the engine"
        }),
        sprintf("- Result: %s%s", if (checks$ok) "all checks passed" else "**problems found, see above**",
            if (n_check_warnings) sprintf("; %d code-step check(s) warn, see Checks", n_check_warnings) else ""),
        if (length(checks$unexplored$suggested)) c(
            sprintf("- Data suggestions: %d suggested, %d executed, %d not mentioned",
                length(checks$unexplored$suggested),
                length(intersect(checks$unexplored$suggested, checks$unexplored$executed)),
                length(checks$unexplored$unmentioned)),
            if (length(checks$unexplored$unmentioned)) paste0(
                "  - suggested but neither executed nor mentioned: ",
                paste0("`", checks$unexplored$unmentioned, "`", collapse = ", "),
                " -- these were offered to the planner by `data_support$unexplored`",
                " and left silently unanswered; read the analysis with that in mind."
            ) else NULL
        ) else NULL,
        "",
        "> Rendered and re-checked from the ledger by `RenderAIReport()`; numbers and citations come from the records, not from a model."
    )
    text <- paste(lines, collapse = "\n")
    if (!is.null(path)) {
        writeLines(lines, path)
    }
    text
}

# The executed steps of every AI run on the object, newest run last. This is
# what makes "did a QC step run" answerable: a read-only action leaves no
# analysis record of its own, but the execution record keeps one row per step.
sclet_ai_report_steps <- function(ledger) {
    records <- ledger$analyses %||% list()
    executions <- Filter(function(record) {
        identical(as.character(record$type %||% ""), "ai_execution")
    }, records)
    if (!length(executions)) {
        return(character())
    }
    stamps <- vapply(executions, function(record) {
        as.character(record$created_at %||% "")
    }, character(1L))
    executions <- executions[order(stamps)]
    rows <- character()
    for (record in executions) {
        steps <- record$params$steps %||% list()
        if (!length(steps)) next
        rows <- c(rows, sprintf("### %s", as.character(record$id %||% "execution")))
        # A round that stopped on a condition shows that step as "completed" --
        # which it was -- so the reason has to be printed beneath the table, or
        # the reader sees a normal step list that simply ends early with no
        # explanation (measured 2026-10-25).
        stopped <- Filter(function(step) length(step$stopped_by_condition %||%
            character()), steps)
        rows <- c(rows, "", "| step | action | status | seconds |", "|---|---|---|---|")
        for (step in steps) {
            rows <- c(rows, sprintf("| %s | %s | %s | %s |",
                as.character(step$id %||% ""),
                as.character(step$action %||% ""),
                as.character(step$status %||% ""),
                format(round(as.numeric(step$duration_sec %||% NA_real_), 2L))))
        }
        if (length(stopped)) {
            reasons <- unlist(lapply(stopped, function(step) {
                as.character(step$stopped_reason %||%
                    step$stopped_by_condition %||% character())
            }))
            rows <- c(rows, "", paste0(
                "**Stopped by condition.** The round ended after step ",
                paste(vapply(stopped, function(step) as.character(step$id %||% ""),
                    character(1)), collapse = ", "),
                "; later steps did not run. ",
                paste(reasons, collapse = " ")))
        }
        rows <- c(rows, "")
    }
    rows
}

# Every code step the MCP session recorded (ServeMCP()'s run_r and jobs),
# oldest first: the parameters the agent declared and what the step did to the
# object, so a number in the summary can be traced to the step that made it.
sclet_ai_report_code_steps <- function(ledger) {
    records <- Filter(function(record) {
        identical(as.character(record$type %||% ""), "ai_code")
    }, ledger$analyses %||% list())
    if (!length(records)) {
        return(character())
    }
    stamps <- vapply(records, function(r) as.character(r$created_at %||% ""), character(1L))
    records <- records[order(stamps)]
    cell <- function(x) gsub("\\|", "/", as.character(x %||% ""))
    rows <- c("| step | status | seconds | cells | removed | columns added | params | rationale |",
        "|---|---|---|---|---|---|---|---|")
    for (r in records) {
        params <- r$params %||% list()
        rows <- c(rows, sprintf("| %s | %s | %s | %s -> %s | %s | %s | %s | %s |",
            cell(r$id), cell(r$summary$status), cell(r$summary$seconds),
            cell(r$summary$cells_before), cell(r$summary$cells_after),
            cell(r$summary$cells_removed), cell(r$summary$coldata_added),
            if (length(params)) cell(jsonlite::toJSON(params, auto_unbox = TRUE)) else "",
            cell(substr(as.character(r$artifacts$rationale %||% ""), 1L, 100L))))
    }
    rows
}

# Compact, deterministic renderings of the analysis records a reader needs in
# order to see WHERE the numbers in the findings came from. PCA and the graph
# are covered by the executed-step table; preprocessing and aggregation records
# are printed because they carry counts (cells kept, doublets, metacells) that
# the executed-step table does not.
sclet_ai_report_scalar <- function(value) {
    if (is.null(value) || !length(value) || is.list(value)) return(NULL)
    if (length(value) > 1L) {
        return(paste(utils::head(as.character(value), 5L), collapse = ", "))
    }
    if (is.logical(value)) return(if (isTRUE(value)) "TRUE" else "FALSE")
    as.character(value)
}

# Where each record type keeps the facts worth printing. The paths are the
# ones the writers actually use -- read from a real run of each, not from a
# hand-written record -- because a wrong path renders as nothing (or NA) and
# looks like a quiet result. `inputs`/`params`/`summary` are looked up in that
# order for each field named under `facts`; `derive` computes the few facts
# that live in an artifact table rather than a scalar.
#   preprocess   NormalizeData / RunDoubletFinder / RunDecontX / RunImputation
#   aggregation  RunSuperCell
#   cnv          RunCNVInference (completed and unavailable runs)
#   malignancy   ClassifyMalignantEpithelium and CallMalignantCells
#   priority     RunPerturbationPriority (Augur: no summary; AUC artifact)
#   sample_*     RunSampleEmbedding(Stability) / RunSampleTrajectory(Association)
sclet_ai_report_type_facts <- function() {
    list(
        preprocess = c("assay", "scale.factor", "n_cells", "n_features",
            "doublet_count", "singlet_count", "mean_contamination"),
        aggregation = c("assay", "gamma", "k.knn", "n_hvg", "parent_n_cells",
            "n_metacells", "mean_metacell_size"),
        cnv = c("assay", "gene_order_source", "n_cells", "n_cells_retained",
            "n_cells_dropped", "n_reference_cells", "burden_q", "n_issues"),
        malignancy = c("sample_col", "cnv_id", "cells", "n_malignant",
            "n_likely_malignant", "n_undetermined", "n_non_malignant",
            "malignant_fraction", "iterations", "converged", "stop_reason",
            "cnv_available", "identity_conflict", "n_signature_positive",
            "n_cnv_positive"),
        priority = c("condition_col", "group_col", "assay"),
        detest = c("n_markers", "role", "group", "covariates", "normalization", "gene_filter",
            "median_log2fc", "composition_suspected", "min.pct",
            "logfc.threshold", "min_cells"),
        sample_embedding = c("milo_id", "sample_col", "normalization",
            "n_samples", "n_nhoods", "n_components", "variance_explained_pc1"),
        sample_embedding_stability = c("milo_id", "normalization", "contrasts",
            "n_runs", "median_distance_correlation", "min_distance_correlation",
            "median_pc1_abs_correlation", "n_runs_no_significant"),
        sample_trajectory = c("embedding_id", "n_samples", "n_clusters",
            "n_lineages", "n_clusters_in_first_lineage", "root_source"),
        sample_trajectory_association = c("trajectory_id", "embedding_id",
            "n_samples", "n_covariates", "raw_correlation",
            "adjusted_correlation", "p_value", "attenuation")
    )
}

# A bounded rendering of one value: numbers to four significant digits, at most
# five elements, nothing nested.
sclet_ai_report_fact <- function(value) {
    if (is.null(value) || !length(value) || is.list(value)) return(NULL)
    if (is.double(value)) {
        value <- ifelse(is.na(value), "NA", format(signif(value, 4L), trim = TRUE))
    }
    sclet_ai_report_scalar(value)
}

# Facts that live in an artifact table rather than in a scalar field.
sclet_ai_report_derived_facts <- function(type, record) {
    if (identical(type, "priority")) {
        auc <- record$artifacts$AUC
        if (!is.list(auc)) return(character())
        out <- character()
        n <- auc$n_rows
        if (!is.null(n)) out <- c(out, sprintf("- n_groups_scored: %s", n))
        rows <- auc$rows %||% list()
        values <- suppressWarnings(as.numeric(vapply(rows, function(r) {
            as.character(r$auc %||% NA)
        }, character(1L))))
        # Only a complete table supports a maximum; a truncated preview would
        # print the maximum of the rows that happened to be kept.
        if (length(values) && !is.null(n) && length(values) == n &&
            any(is.finite(values))) {
            out <- c(out, sprintf("- max_auc: %s",
                format(signif(max(values, na.rm = TRUE), 4L))))
        }
        return(out)
    }
    character()
}

# Which contrast answers the question, and what the others are. A report with
# several DE runs and no primary cannot say what its conclusion is about.
sclet_ai_report_primary_contrast <- function(ledger) {
    records <- (ledger$state_records %||% list())$detest %||% list()
    if (!length(records)) return("")
    # The ledger's state_records view keeps `summary`, not `params`.
    roles <- vapply(records, function(rec) {
        as.character((rec$summary %||% list())$role %||%
            (rec$params %||% list())$role %||% "unknown")
    }, character(1L))
    primary <- names(roles)[roles == "primary"]
    if (!length(primary)) {
        return(paste0("No `detest` record is marked primary: ",
            length(records), " contrast(s) are on the record and none of them is ",
            "the answer. Tag one with `role = \"primary\"` (or `SetDERole()`) ",
            "before reading this as a conclusion."))
    }
    label <- function(kind) {
        ids <- names(roles)[roles == kind]
        if (length(ids)) sprintf("%s: %s", kind, paste0("`", ids, "`", collapse = ", ")) else NULL
    }
    parts <- c(paste0("Primary: `", primary[[1L]], "`"),
        label("sensitivity"), label("naive"), label("hypothesis"))
    paste(parts, collapse = "  \n")
}

sclet_ai_report_analysis_sections <- function(ledger) {
    state <- ledger$state_records %||% list()
    type_facts <- sclet_ai_report_type_facts()
    reportable <- c("preprocess", "aggregation", "clustering", "detest",
        "enrichment", "integration", "annotation", "trajectory", "velocity",
        "fate", "milo", "da", "communication", "rare_cells", "perturbation",
        "priority", "spatial", "multimodal", "geneset_scoring", "scenic",
        "cnv", "malignancy", "sample_embedding", "sample_embedding_stability",
        "sample_trajectory", "sample_trajectory_association")
    rows <- character()
    for (type in intersect(reportable, names(state))) {
        records <- state[[type]]
        for (id in names(records)) {
            record <- records[[id]]
            if (!is.list(record)) next
            summary <- record$summary %||% list()
            params <- record$params %||% list()
            inputs <- record$inputs %||% list()
            method <- as.character(record$method %||% "")
            rows <- c(rows, sprintf("### %s `%s`", type, id), "")
            if (nzchar(method)) {
                rows <- c(rows, sprintf("- Method: %s", method))
            }
            if (!is.null(type_facts[[type]])) {
                status <- as.character(record$status %||% summary$status %||% "")
                if (length(status) == 1L && nzchar(status) &&
                    !identical(status, "completed")) {
                    rows <- c(rows, sprintf("- Status: %s", status))
                }
                for (field in type_facts[[type]]) {
                    value <- sclet_ai_report_fact(
                        inputs[[field]] %||% params[[field]] %||% summary[[field]])
                    if (!is.null(value) && nzchar(value)) {
                        rows <- c(rows, sprintf("- %s: %s", field, value))
                    }
                }
                rows <- c(rows, sclet_ai_report_derived_facts(type, record), "")
                next
            }
            # A route comparison is the one record whose value IS a table.
            if (identical(type, "integration") &&
                identical(method, "sclet_ai_route_comparison")) {
                routes <- summary$routes %||% list()
                if (length(routes)) {
                    rows <- c(rows, "",
                        "| route | batch mixing (higher better) | biological preservation (higher better) | seconds | embedding | baseline |",
                        "|---|---|---|---|---|---|")
                    for (route in routes) {
                        rows <- c(rows, sprintf("| %s | %s | %s | %s | %s | %s |",
                            as.character(route$id %||% ""),
                            as.character(round(as.numeric(route$batch_mixing), 4L)),
                            as.character(round(as.numeric(route$biological_preservation), 4L)),
                            as.character(round(as.numeric(route$runtime_sec), 2L)),
                            as.character(route$reduction %||% "-"),
                            if (isTRUE(route$baseline)) "yes" else "no"))
                    }
                }
                rows <- c(rows, "",
                    sprintf("- Batch mixing improved: %s; best route kept the biological signal: %s; trade-off: %s",
                        as.character(summary$batch_mixing_improved %||% NA),
                        as.character(summary$biological_preservation_retained %||% NA),
                        as.character(summary$tradeoff_detected %||% NA)),
                    "")
                next
            }
            # The design and cutoffs are what make a result reproducible.
            for (field in c("design", "adjustment", "db", "ontology",
                "key_type", "reduction", "batch", "n_pseudobulk_samples")) {
                value <- sclet_ai_report_scalar(inputs[[field]] %||% params[[field]])
                if (!is.null(value) && nzchar(value)) {
                    rows <- c(rows, sprintf("- %s: %s", field, value))
                }
            }
            for (field in c("n_markers", "n_enriched", "n_clusters",
                "resolution", "seed", "min.pct", "logfc.threshold",
                "n_pseudobulk_samples", "n_cells_used")) {
                value <- sclet_ai_report_scalar(summary[[field]] %||% params[[field]])
                if (!is.null(value) && nzchar(value)) {
                    rows <- c(rows, sprintf("- %s: %s", field, value))
                }
            }
            rows <- c(rows, "")
        }
    }
    rows
}

# Limitations and uncertainty are part of a finding, not decoration: they are
# what keeps a claim from being read as more than it is. The report prints them
# next to the claim rather than burying them in the record.
sclet_ai_report_limitations <- function(findings) {
    rows <- character()
    for (finding in findings) {
        items <- c(
            as.character(unlist(finding$limitations %||% list(), use.names = FALSE)),
            as.character(unlist(finding$uncertainty %||% list(), use.names = FALSE))
        )
        items <- items[nzchar(items)]
        if (!length(items)) next
        rows <- c(rows, sprintf("- **%s**: %s",
            gsub("\\|", "/", as.character(finding$statement %||% "")),
            paste(items, collapse = "; ")))
    }
    rows
}
