# Is this evidence field name refused? The rules are the privacy layer's
# (`sclet_ai_privacy_deny_rule()`), with one evidence-specific difference: the
# substring "path"/"file" is refused outright (`n_pathways` was refused for
# years; the counts below are classified first, so it passes now).
sclet_ai_evidence_bad_field <- function(name) {
    !is.null(sclet_ai_privacy_deny_rule(name, evidence = TRUE))
}

# The FIRST reason an evidence value tree is refused, as one sentence naming the
# field path and the rule -- or NULL when it is acceptable. Values are never
# echoed: a refused string may itself be the barcode or patient id.
sclet_ai_evidence_value_problem <- function(value, path = "values") {
    if (is.null(value) || !length(value)) return(NULL)
    if (is.matrix(value) || inherits(value, "Matrix") || isS4(value) ||
        is.environment(value) || is.function(value)) {
        return(paste0("'", path, "' is a matrix, object or function; only bounded aggregates are accepted"))
    }
    if (is.list(value)) {
        if (is.null(names(value)) || any(!nzchar(names(value)))) {
            return(paste0("'", path, "' is an unnamed list; every element needs a field name"))
        }
        for (i in seq_along(value)) {
            nm <- names(value)[i]
            child <- paste(path, nm, sep = ".")
            hit <- sclet_ai_privacy_deny_rule(nm, evidence = TRUE)
            if (!is.null(hit)) {
                return(paste0(
                    "field '", child, "' is refused by the rule '", hit$rule,
                    "' (the name contains '", hit$token, "'). Aggregate counts named ",
                    "n_*, *_count or num_* are classified before the deny rules."
                ))
            }
            problem <- sclet_ai_evidence_value_problem(value[[i]], child)
            if (!is.null(problem)) return(problem)
        }
        return(NULL)
    }
    if (is.character(value)) {
        if (all(grepl("^(group|cluster|condition|sample|route)_[0-9]+$", value))) return(NULL)
        return(paste0(
            "'", path, "' holds free-text or identifier strings; only coded labels ",
            "(group_N, cluster_N, condition_N, sample_N, route_N) are accepted"
        ))
    }
    if (is.numeric(value) || is.logical(value)) return(NULL)
    paste0("'", path, "' has an unsupported type (", class(value)[[1L]], ")")
}

sclet_ai_evidence_value_ok <- function(value, path = "values") {
    is.null(sclet_ai_evidence_value_problem(value, path))
}

# Dotted paths of every numeric/logical leaf that is not finite. NA and NaN are
# "missing"; +-Inf is never a measurement.
sclet_ai_evidence_nonfinite <- function(value, path = "") {
    if (is.null(value) || !length(value)) return(character())
    if (is.list(value)) {
        nms <- names(value) %||% rep("", length(value))
        out <- lapply(seq_along(value), function(i) {
            child <- if (nzchar(path)) paste(path, nms[i], sep = ".") else nms[i]
            sclet_ai_evidence_nonfinite(value[[i]], child)
        })
        return(unlist(out, use.names = FALSE) %||% character())
    }
    if (is.numeric(value) || is.logical(value)) {
        bad <- if (is.logical(value)) is.na(value) else !is.finite(value)
        if (any(bad)) return(path)
    }
    character()
}

# Refuse non-finite evidence values unless the key is declared optional.
#
# Measured 2026-11-27 (probe4): a handler that read the wrong field passed
# `NA` and `RecordAIEvidence()` recorded it as a measured value. A missing
# number is not a measurement. `optional` names the keys (a top-level key of
# `values`, or its dotted path) where NA/NaN is a legitimate state -- a test
# that was not run, a quantile of an empty set. Infinity is refused even then.
sclet_ai_evidence_assert_finite <- function(evidence, optional = character()) {
    values <- evidence$values %||% list()
    bad <- sclet_ai_evidence_nonfinite(values)
    if (!length(bad)) return(invisible(TRUE))
    optional <- as.character(optional %||% character())
    top <- sub("\\..*$", "", bad)
    # Infinity is never optional.
    inf_paths <- bad[vapply(bad, function(p) {
        v <- tryCatch(Reduce(function(x, n) x[[n]], strsplit(p, ".", fixed = TRUE)[[1L]],
            values), error = function(e) NULL)
        is.numeric(v) && any(is.infinite(v))
    }, logical(1L))]
    declared <- bad %in% optional | top %in% optional
    offending <- unique(c(bad[!declared], inf_paths))
    if (!length(offending)) return(invisible(TRUE))
    sclet_ai_error(
        "sclet_ai_evidence_nonfinite",
        paste0(
            "evidence node '", as.character(evidence$id %||% "<no id>"),
            "': value", if (length(offending) > 1L) "s " else " ",
            paste0("'", offending, "'", collapse = ", "),
            if (length(offending) > 1L) " are " else " is ",
            "not finite (NA, NaN or Inf). A measured value must be a finite number: ",
            "check the read path -- a handler that reads the wrong field returns NA, ",
            "not an error. If the quantity is legitimately undefined (a test not run, ",
            "an empty set), declare it with `optional = c(\"", offending[[1L]], "\")`."
        )
    )
}

sclet_ai_evidence_source <- function(object, source) {
    if (is.null(source) || !length(source)) return(NULL)
    ledger <- GetAnalysisLedger(object, detail = "summary", include_artifacts = FALSE, include_data = FALSE)
    records <- ledger$analyses %||% list()
    state_records <- ledger$state_records %||% list()
    if (length(state_records)) {
        state_records <- unlist(state_records, recursive = FALSE, use.names = FALSE)
    }
    records <- c(records, state_records)
    if (!length(records)) return(NULL)
    matches <- records[vapply(records, function(record) {
        is.list(record) &&
            identical(as.character(record$id %||% ""), as.character(source)) &&
            identical(as.character(record$status %||% record$summary$status %||% ""), "completed")
    }, logical(1L))]
    if (!length(matches)) return(NULL)
    matches[[1L]]
}

sclet_ai_evidence_kind_is_ai_generated <- function(kind) {
    is.character(kind) && length(kind) == 1L &&
        kind %in% c("deterministic_summary", "plot", "test", "state")
}

sclet_ai_evidence_kind_is_user_decision <- function(kind) {
    is.character(kind) && length(kind) == 1L && identical(kind, "user_decision")
}

sclet_ai_evidence_get_all <- function(object) {
    ledger <- GetAnalysisLedger(object, detail = "summary", include_artifacts = FALSE, include_data = FALSE)
    records <- ledger$state_records$ai_evidence %||% list()
    out <- lapply(records, function(r) {
        s <- r$summary %||% r
        if (is.list(s)) s else list()
    })
    stats::setNames(out, vapply(out, function(s) as.character(s$id %||% ""), character(1L)))
}

sclet_ai_evidence_scope_string <- function(scope) {
    if (!is.list(scope) || !length(scope)) return("ledger")
    paste(sort(unique(as.character(unlist(scope, use.names = FALSE)))), collapse = "|")
}

# Record an evidence node, tolerating a RE-RUN of the same analysis.
#
# The problem this solves, measured 2026-10-21: a node id is derived from the
# analysis name (`ev:doublet_doublet_finder`), so running the same action twice
# reproduces it. `RecordAIEvidence()` refuses the duplicate, and every recorder
# wraps that call in `tryCatch(error = function(e) object)` -- so the second run
# returned the object with the FIRST run's numbers still in the ledger and no
# error anywhere. Measured: colData said 0 doublets, the node still said 150.
# A stale node is worse than a missing one: it is citable, it renders, and it
# looks like a measurement of the current object.
#
# Two honest outcomes are possible, and the caller must choose:
#
#   * the numbers are the same -> the re-run is a no-op, nothing to do;
#   * the numbers differ       -> either refresh (`replace = TRUE`, for a
#                                 derived summary of a run whose record is
#                                 unchanged) or refuse loudly (`replace = FALSE`,
#                                 so the caller knows two runs disagree).
#
# Never silently keep the old values.
sclet_ai_record_evidence_for_run <- function(object, evidence, source = NULL,
                                             parents = NULL, scope = NULL,
                                             replace = FALSE,
                                             optional = character()) {
    id <- as.character(evidence$id %||% "")
    # Refuse a non-finite value BEFORE the idempotence comparison below: an
    # NA that equals an earlier NA must not slip through as "the same run".
    sclet_ai_evidence_assert_finite(evidence, optional)
    existing <- tryCatch(sclet_ai_evidence_get_all(object)[[id]], error = function(e) NULL)
    if (is.null(existing)) {
        return(RecordAIEvidence(object, evidence, source = source,
            parents = parents, scope = scope, optional = optional))
    }
    same <- isTRUE(all.equal(existing$values %||% list(), evidence$values %||% list(),
        tolerance = 1e-8))
    if (same) {
        # Nothing changed: the record already describes this run.
        return(object)
    }
    if (!isTRUE(replace)) {
        stop(paste0(
            "evidence_id_conflict: evidence node '", id,
            "' already exists with DIFFERENT values, and this recorder was not asked ",
            "to replace it. The previous node describes an earlier run of the same ",
            "analysis; keeping it would cite stale numbers under the current object. ",
            "Re-run with replace = TRUE to refresh it, or use a different `name` so ",
            "the two runs are separately citable."
        ), call. = FALSE)
    }
    RecordAIEvidence(object, evidence, source = source, parents = parents,
        scope = scope, replace = TRUE, optional = optional)
}

#' Record a bounded deterministic evidence node in the analysis ledger
#'
#' These functions provide a bounded evidence contract for advanced AI
#' analysis. Evidence values must be aggregate: private identifiers and complete
#' matrices are rejected. Each evidence node carries a deterministic
#' `dependency_group` derived from its `parents` and `scope`, so downstream
#' comparisons can detect shared lineage.
#'
#' @param object A `SingleCellExperiment` object.
#' @param evidence A structured evidence node with a unique `id` and supported
#'   `kind`.
#' @param source Optional completed analysis id supporting the evidence.
#' @param parents Optional evidence ids or dependency ids used to derive the
#'   deterministic `dependency_group` hash together with `scope`.
#' @param scope Optional aggregate scope, such as anonymized groups.
#' @param replace Logical. When `TRUE`, re-record an existing node id instead of
#'   refusing it, for a DERIVED node whose summary changed (the node id and its
#'   source record stay the same, so citations keep working). Defaults to
#'   `FALSE`, which keeps the write-once refusal.
#' @param optional Character vector of keys in `evidence$values` (top-level
#'   names, or dotted paths for nested values) for which `NA`/`NaN` is a
#'   legitimate state, such as a test that was not run or a quantile of an empty
#'   set. Every other numeric or logical value must be finite: a non-finite
#'   value raises an error of class `sclet_ai_evidence_nonfinite` naming the
#'   node and the key, because a handler that reads the wrong field returns `NA`
#'   rather than failing. `Inf` is refused even for an optional key. Defaults to
#'   none.
#' @return The SCE with an `ai_evidence` state record, plus a deterministic
#'   `dependency_group` derived from `parents` + `scope`.
#' @examples
#' sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
#' sce <- RecordAIEvidence(sce, evidence = list(
#'     id = "ev:cell_counts",
#'     kind = "deterministic_summary",
#'     values = list(n_cells = 20L, n_features = 50L)
#' ))
#' names(GetAnalysisLedger(sce)$state_records$ai_evidence)
#' @export
RecordAIEvidence <- function(object, evidence, source = NULL, parents = NULL,
                             scope = NULL, replace = FALSE,
                             optional = character()) {
    if (!inherits(object, "SingleCellExperiment")) stop("object must be a SingleCellExperiment", call. = FALSE)
    if (!is.list(evidence) || length(evidence) == 0L) stop("evidence must be a non-empty list", call. = FALSE)
    id <- evidence$id %||% ""
    kind <- evidence$kind %||% ""
    if (!is.character(id) || length(id) != 1L || !nzchar(id)) stop("evidence$id must be a non-empty string", call. = FALSE)
    if (!is.character(kind) || length(kind) != 1L || !kind %in% c("deterministic_summary", "plot", "test", "state", "user_decision")) {
        stop("evidence$kind must be a supported deterministic kind", call. = FALSE)
    }
    ledger <- GetAnalysisLedger(object, detail = "summary", include_artifacts = FALSE, include_data = FALSE)
    existing <- ledger$analyses %||% list()
    existing_state <- ledger$state_records %||% list()
    if (length(existing_state)) existing_state <- unlist(existing_state, recursive = FALSE, use.names = FALSE)
    existing <- c(existing, existing_state)
    existing_ids <- if (length(existing)) vapply(existing, function(record) as.character(record$id %||% ""), character(1L)) else character()
    if (id %in% existing_ids && !isTRUE(replace)) {
        stop("evidence id already exists", call. = FALSE)
    }
    # `replace = TRUE` re-records a derived node whose SUMMARY CHANGED, without
    # re-running the analysis that produced it. It exists because a node's
    # fields are part of the product: the CNV node gained its operating point
    # (hmm, cutoff) after a user report, and re-running inferCNV to pick it up
    # costs about an hour. The node id and its source record stay the same, so
    # anything citing it keeps working; only the values are refreshed. Callers
    # that merely want idempotence keep the default and the refusal.
    source_record <- sclet_ai_evidence_source(object, source)
    if (!is.null(source) && is.null(source_record)) stop("source must identify a completed analysis", call. = FALSE)
    problem <- sclet_ai_evidence_value_problem(evidence$values %||% list(), "values")
    if (!is.null(problem)) {
        stop("evidence$values contains unbounded or private values: ", problem, call. = FALSE)
    }
    sclet_ai_evidence_assert_finite(evidence, optional)
    scope <- scope %||% evidence$scope %||% list()
    problem <- sclet_ai_evidence_value_problem(scope, "scope")
    if (!is.null(problem)) {
        stop("scope contains unbounded or private values: ", problem, call. = FALSE)
    }
    parents <- as.character(parents %||% evidence$parents %||% character())
    node <- evidence
    node$source <- source %||% node$source %||% NULL
    node$parents <- parents
    node$scope <- scope
    node$claim_level <- node$claim_level %||% "measured"
    if (!node$claim_level %in% c("observed", "measured", "associated", "consistent_with")) stop("unsupported evidence claim_level", call. = FALSE)
    node$object_fingerprint <- ledger$fingerprint
    node$status <- "completed"
    node$created_at <- as.character(Sys.time())
    if (is.null(node$dependency_group)) {
        canonical <- utils::capture.output(dput(list(
            parents = sort(unique(parents)),
            scope = node$scope %||% list()
        )))
        node$dependency_group <- digest::digest(canonical, algo = "sha256")
    }
    updated <- sclet_set_analysis_state(
        object,
        type = "ai_evidence",
        id = id,
        method = "sclet_ai_evidence",
        inputs = list(source = node$source, parents = node$parents),
        summary = node,
        active = FALSE
    )
    updated
}

#' Query whether two evidence ids are independent
#'
#' Two evidence nodes are independent if they do not share a dependency_group
#' and neither node is an ancestor of the other via the parents chain.
#'
#' @param object A `SingleCellExperiment` object.
#' @param evidence_ids Character vector of exactly two evidence ids.
#' @return A list with `independent` (logical) plus `shared_dependency_groups` and `lineage_paths` diagnostics.
#' @export
#' @examples
#' # Two nodes with different declared scopes are independent of each other.
#' sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
#' sce <- RecordAIEvidence(sce, evidence = list(
#'     id = "ev:first",
#'     kind = "deterministic_summary",
#'     values = list(n = 1L),
#'     scope = list(group = "group_1")
#' ))
#' sce <- RecordAIEvidence(sce, evidence = list(
#'     id = "ev:second",
#'     kind = "deterministic_summary",
#'     values = list(n = 2L),
#'     scope = list(group = "group_2")
#' ))
#' sclet_ai_evidence_independence(sce, c("ev:first", "ev:second"))$independent
#' # Two nodes over the SAME scope are not: a claim resting on both is one
#' # piece of evidence, not two, and the claim ceiling counts it as such.
#' sce <- RecordAIEvidence(sce, evidence = list(
#'     id = "ev:third",
#'     kind = "deterministic_summary",
#'     values = list(n = 3L),
#'     scope = list(group = "group_1")
#' ))
#' sclet_ai_evidence_independence(sce, c("ev:first", "ev:third"))$independent
sclet_ai_evidence_independence <- function(object, evidence_ids) {
    if (!inherits(object, "SingleCellExperiment")) stop("object must be a SingleCellExperiment", call. = FALSE)
    if (!is.character(evidence_ids) || length(evidence_ids) != 2L) stop("evidence_ids must be exactly two ids", call. = FALSE)
    all_ev <- sclet_ai_evidence_get_all(object)
    if (!all(evidence_ids %in% names(all_ev))) {
        return(list(
            independent = FALSE,
            shared_dependency_groups = character(),
            lineage_paths = character(),
            errors = paste0("missing evidence: ", paste(setdiff(evidence_ids, names(all_ev)), collapse = ", "))
        ))
    }
    a <- all_ev[[evidence_ids[[1L]]]]
    b <- all_ev[[evidence_ids[[2L]]]]
    shared <- character()
    if (!is.null(a$dependency_group) && !is.null(b$dependency_group) && identical(a$dependency_group, b$dependency_group)) {
        shared <- c(shared, a$dependency_group)
    }
    collect_ancestors <- function(id) {
        seen <- character()
        queue <- id
        while (length(queue)) {
            cur <- queue[[1L]]
            queue <- queue[-1L]
            if (cur %in% seen) next
            seen <- c(seen, cur)
            node <- all_ev[[cur]]
            pars <- as.character(node$parents %||% character())
            queue <- c(queue, setdiff(pars, seen))
        }
        seen
    }
    anc_a <- collect_ancestors(evidence_ids[[1L]])
    anc_b <- collect_ancestors(evidence_ids[[2L]])
    lineage_paths <- character()
    if (evidence_ids[[2L]] %in% setdiff(anc_a, evidence_ids[[1L]])) {
        lineage_paths <- c(lineage_paths, paste(evidence_ids[[1L]], "ancestor_chain_contains", evidence_ids[[2L]]))
    }
    if (evidence_ids[[1L]] %in% setdiff(anc_b, evidence_ids[[2L]])) {
        lineage_paths <- c(lineage_paths, paste(evidence_ids[[2L]], "ancestor_chain_contains", evidence_ids[[1L]]))
    }
    independent <- !length(shared) && !length(lineage_paths)
    list(
        independent = independent,
        shared_dependency_groups = shared,
        lineage_paths = lineage_paths
    )
}

#' Validate evidence references against the current analysis ledger
#'
#' @param object A `SingleCellExperiment` object.
#' @param refs Character evidence ids.
#' @param fingerprint Optional source fingerprint to require.
#' @param requesting_scope Optional aggregate scope of the referencing context; scope is bounded by the evidence's own scope.
#' @param requesting_kind Optional kind of the referencing context, used to enforce cross-kind rules.
#' @return A structured validation result with resolved evidence and errors.
#' @examples
#' sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
#' sce <- RecordAIEvidence(sce, evidence = list(
#'     id = "ev:cell_counts",
#'     kind = "deterministic_summary",
#'     values = list(n_cells = 20L)
#' ))
#' ValidateAIEvidenceRefs(sce, "ev:cell_counts")$valid
#' # An id that was never recorded does not resolve.
#' ValidateAIEvidenceRefs(sce, "ev:missing")$valid
#' @export
ValidateAIEvidenceRefs <- function(object, refs, fingerprint = NULL, requesting_scope = NULL, requesting_kind = NULL) {
    if (!inherits(object, "SingleCellExperiment")) stop("object must be a SingleCellExperiment", call. = FALSE)
    refs <- unique(as.character(refs %||% character()))
    refs <- refs[nzchar(refs)]
    ledger <- GetAnalysisLedger(object, detail = "summary", include_artifacts = FALSE, include_data = FALSE)
    records <- ledger$state_records$ai_evidence %||% list()
    resolved <- lapply(refs, function(id) {
        record <- records[[id]]
        if (is.null(record)) return(NULL)
        summary <- record$summary %||% record
        if (!identical(as.character(record$status %||% summary$status %||% ""), "completed")) return(NULL)
        if (!is.null(fingerprint) && !identical(as.character(summary$object_fingerprint %||% ""), as.character(fingerprint))) return(NULL)
        summary
    })
    names(resolved) <- refs
    errors <- character()
    req_scope_str <- sclet_ai_evidence_scope_string(requesting_scope)
    for (i in seq_along(refs)) {
        id <- refs[[i]]
        node <- resolved[[i]]
        if (is.null(node)) {
            errors <- c(errors, paste0("evidence ref not valid: ", id))
            next
        }
        node_scope_str <- sclet_ai_evidence_scope_string(node$scope)
        if (nzchar(req_scope_str) && nzchar(node_scope_str) && req_scope_str != "ledger") {
            req_tokens <- unique(strsplit(req_scope_str, "\\|")[[1L]])
            node_tokens <- unique(strsplit(node_scope_str, "\\|")[[1L]])
            if (!all(req_tokens %in% node_tokens)) {
                errors <- c(errors, paste0("evidence ref scope violation: ", id,
                    " scope=", node_scope_str, " but requesting_scope requires: ", req_scope_str))
            }
        }
        if (!is.null(requesting_kind) && sclet_ai_evidence_kind_is_ai_generated(requesting_kind) &&
            sclet_ai_evidence_kind_is_user_decision(node$kind %||% "")) {
            errors <- c(errors, paste0("evidence ref cross-kind: AI-generated claim ", id,
                " cannot cite a user_decision as evidence. Record a separate deterministic_state node as mediation."))
        }
        if (!is.null(requesting_kind) && sclet_ai_evidence_kind_is_user_decision(requesting_kind) &&
            identical(node$claim_level %||% "", "consistent_with")) {
            # user decisions may not cite weakest AI inferences as their sole evidence - require at least measured or stronger
            # Do not hard-error here; record a warning-level info via errors to keep validation strictness controllable later.
        }
    }
    list(
        valid = !length(errors),
        status = if (length(errors)) "invalid" else "valid",
        refs = refs,
        resolved = resolved,
        errors = errors,
        current_fingerprint = ledger$fingerprint,
        requesting_scope = requesting_scope %||% list(),
        requesting_kind = requesting_kind %||% NULL
    )
}
