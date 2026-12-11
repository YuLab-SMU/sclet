# Can this contrast be identified in this data, and at what unit?
#
# Two experiments on 2026-12-04 exposed the gap: sclet could run a contrast but
# never said whether the contrast was identifiable or what the replicate was.
# Agents happened to notice, and each noticed a different part (one the donor
# pairing, the other the library confounding). That judgement is enumerable from
# the design columns, so it belongs in the engine.
#
# Everything here reads contingency tables of colData. Column names are not
# trusted: a column called `sample` is not automatically the sampling unit.

#' Audit whether a contrast is identifiable, and at which unit
#'
#' Reads the design columns of `object` and answers three questions about a
#' group contrast: which independent unit the data offers (the replicate), which
#' other column the contrast is confounded with, and whether the contrast can be
#' estimated across the data or only inside one level of another column.
#'
#' The result is recorded on the object as a `design_audit` state bound to the
#' object's fingerprint, and read back with [GetDesignAudit()].
#'
#' @param object A SingleCellExperiment.
#' @param group_by colData column holding the contrast.
#' @param group Deprecated alias of `group_by`.
#' @param levels Optional character vector of length 2: the levels to compare.
#'   Defaults to all levels when there are exactly two.
#' @param exclude Character vector of colData columns to ignore.
#' @param name Record id. Defaults to `"design_audit_<group>"`.
#' @return The object with the audit in its ledger.
#' @seealso [GetDesignAudit()], [RunDEtest()]
#' @export
#' @examples
#' sce <- scuttle::mockSCE(ncells = 60, ngenes = 40)
#' colData(sce)$condition <- rep(c("ctrl", "stim"), each = 30)
#' colData(sce)$donor <- rep(rep(c("d1", "d2"), each = 15), 2)
#' sce <- NormalizeData(sce)
#' sce <- AuditDesign(sce, group_by = "condition")
#' GetDesignAudit(sce)$unit
AuditDesign <- function(object, group_by = NULL, levels = NULL, exclude = NULL,
                        name = NULL, group = NULL) {
    group_by <- sclet_resolve_arg_alias(group_by, group,
        "group", "group_by", "AuditDesign",
        missing(group_by), !missing(group))
    if (!inherits(object, "SingleCellExperiment")) {
        stop("`object` must be a SingleCellExperiment.", call. = FALSE)
    }
    if (is.null(group_by)) {
        stop("`group_by` must name a colData column.", call. = FALSE)
    }
    result <- sclet_design_audit_compute(SummarizedExperiment::colData(object),
        group = group_by, levels = levels, exclude = exclude,
        roles = sclet_design_roles(object))
    id <- name %||% paste0("design_audit_", group_by)
    sclet_set_analysis_state(
        object = object,
        type = "design_audit",
        id = id,
        method = "contingency tables of the design columns",
        inputs = list(group = group_by, levels = result$levels, exclude = exclude),
        artifacts = list(audit = result),
        params = list(unit = result$unit, verdict = result$verdict,
            within = result$within),
        summary = list(verdict = result$verdict,
            unit = result$unit %||% NA_character_,
            n_confounders = nrow(result$confounders)),
        active = TRUE
    )
}

# The computation, without recording: RunDEtest() asks it on every contrast, and
# asking must not write a state record.
# The roles the user declared, if any: a declaration outranks the heuristic,
# because a column that happens to vary with the group is not a replicate.
sclet_design_roles <- function(object) {
    state <- tryCatch(sclet_get_state(object), error = function(e) NULL)
    recs <- state$states$records$ai_design_confirmation %||% list()
    if (!length(recs)) return(NULL)
    conf <- recs[[length(recs)]]$summary$design
    if (is.list(conf) && length(conf)) conf else NULL
}

sclet_design_audit_compute <- function(cd, group, levels = NULL, exclude = NULL,
                                      roles = NULL) {
    if (!group %in% colnames(cd)) {
        stop("`group` is not a colData column: ", group, call. = FALSE)
    }
    g <- as.character(cd[[group]])
    values <- unique(g[!is.na(g)])
    if (!is.null(levels)) {
        if (length(levels) != 2L || !all(levels %in% values)) {
            stop("`levels` must be two of: ", paste(values, collapse = ", "),
                call. = FALSE)
        }
    } else {
        if (length(values) != 2L) {
            stop("`group` has ", length(values),
                " levels; name two with `levels`.", call. = FALSE)
        }
        levels <- values
    }
    keep <- !is.na(g) & g %in% levels
    g <- g[keep]
    result <- list(
        group = group, levels = levels, cells = sum(keep),
        unit = NA_character_, n_units = NULL, paired = NA,
        verdict = NA_character_, within = NA_character_, strata = NULL,
        confounders = data.frame(column = character(), level = character(),
            share = numeric(), minority_share = numeric(),
            stringsAsFactors = FALSE),
        nested = character(), notes = character()
    )
    candidates <- setdiff(colnames(cd), c(group, exclude))
    # Not design columns: results (a clustering, a label) and measurements of the
    # cell itself (a QC flag, a depth, a phase). `multiplets` was selected as the
    # independent unit on Kang IFNB until this line existed -- a QC label is not
    # a replicate (2026-12-05).
    candidates <- candidates[!grepl(paste0(
        "clust|cluster|label|annot|ident|cell_?type|^type$|",
        "multiplets|doublet|singlet|ambient|qc|ncount|nfeature|percent|mito|ribo|",
        "phase|cycle|size_?factor|is_"), candidates, ignore.case = TRUE)]
    candidates <- candidates[vapply(candidates, function(col) {
        x <- as.character(cd[[col]])[keep]
        !anyNA(x) && length(unique(x)) >= 2L && length(unique(x)) <= 200L
    }, logical(1L))]

    # 1. The scope. A column whose some levels carry both groups offers a usable
    #    stratum: the contrast is identifiable inside those levels and not
    #    across the others. Keep the stratum that retains the most cells; on a
    #    tie the coarser column wins, because "within batch2" describes the
    #    data's structure while "within these two donors" describes a subset.
    scope <- list(keep = keep, within = NA_character_, strata = NULL)
    for (col in candidates) {
        x <- as.character(cd[[col]])[keep]
        flags <- tapply(g, x, function(v) all(levels %in% v))
        usable <- names(flags)[flags %in% TRUE]
        if (!length(usable) || length(usable) == length(unique(x))) next
        idx <- x %in% usable
        better <- is.na(scope$within) || sum(idx) > sum(scope$keep) ||
            (sum(idx) == sum(scope$keep) &&
                length(usable) < length(scope$strata))
        if (better) {
            scope <- list(
                keep = keep & (as.character(cd[[col]]) %in% usable),
                within = col, strata = usable)
        }
    }
    result$within <- scope$within
    result$strata <- scope$strata
    in_scope <- scope$keep

    # 2. Nesting inside the scope: a column whose every level then carries one
    #    group level. A contrast cannot cross it.
    for (col in candidates) {
        x <- as.character(cd[[col]])[in_scope]
        if (length(unique(x)) < 2L) next
        per_level <- tapply(g[in_scope], x, function(v) length(unique(v)))
        if (all(per_level == 1L)) {
            result$nested <- c(result$nested, col)
        }
    }

    # 3. The replicate: the finest column in which the group varies within every
    #    level (a donor with both conditions). Cells inside one level of it are
    #    not replicates.
    declared_unit <- if (!is.null(roles)) {
        hit <- intersect(c("subject", "donor", "patient", "individual", "replicate"),
            names(roles))
        if (length(hit)) as.character(roles[[hit[[1L]]]]) else NULL
    } else NULL
    best <- NULL
    if (!is.null(declared_unit) && declared_unit %in% candidates) {
        x <- as.character(cd[[declared_unit]])[in_scope]
        if (length(unique(x)) >= 2L &&
            all(tapply(g[in_scope], x, function(v) all(levels %in% v)))) {
            best <- list(column = declared_unit, n = length(unique(x)))
        }
    }
    for (col in setdiff(candidates, c(result$nested, scope$within, declared_unit))) {
        x <- as.character(cd[[col]])[in_scope]
        if (length(unique(x)) < 2L) next
        pair_levels <- tapply(g[in_scope], x, function(v) all(levels %in% v))
        if (!all(pair_levels)) next
        # The unit is the FINEST grouping that still pairs every level: a
        # coarser column (3 QC classes) would win on a "fewest levels" rule and
        # answer nothing (2026-12-05).
        n <- length(unique(x))
        if (is.null(best) || n > best$n) {
            best <- list(column = col, n = n)
        }
    }
    if (!is.null(best)) {
        result$unit <- best$column
        gs <- g[in_scope]
        x <- as.character(cd[[best$column]])[in_scope]
        paired <- tapply(x, gs, function(v) length(unique(v)))
        result$n_units <- stats::setNames(as.integer(paired), names(paired))
        result$paired <- TRUE
    }

    # 4. Confounders, within the scope: a level holding a real share of the
    #    cells but almost none of one group is a batch difference wearing the
    #    contrast's clothes.
    reported <- list()
    for (col in candidates) {
        x <- as.character(cd[[col]])[in_scope]
        gg <- g[in_scope]
        tab <- table(x, gg)
        if (ncol(tab) < 2L) next
        share <- rowSums(tab) / sum(tab)
        minority <- apply(tab, 1L, function(row) min(row) / max(sum(row), 1))
        hit <- which(share >= 0.02 & minority < 0.02)
        if (!length(hit)) next
        if (any(vapply(reported, identical, logical(1L), x))) next
        reported[[length(reported) + 1L]] <- x
        result$confounders <- rbind(result$confounders, data.frame(
            column = rep(col, length(hit)), level = names(hit),
            share = as.numeric(share[hit]),
            minority_share = as.numeric(minority[hit]),
            stringsAsFactors = FALSE))
    }

    # 5. The verdict.
    if (!is.na(scope$within)) {
        result$verdict <- if (!is.na(result$unit)) {
            "identifiable_within"
        } else {
            "not_identifiable"
        }
        result$notes <- c(result$notes, sprintf(
            "`%s` is only identifiable inside `%s` (%s)%s",
            group, scope$within, paste(scope$strata, collapse = ", "),
            if (!is.na(result$unit)) {
                sprintf(" with `%s` as the unit", result$unit)
            } else {
                " and no paired unit inside those levels"
            }))
    } else if (!is.na(result$unit)) {
        result$verdict <- "identifiable"
        result$notes <- c(result$notes, sprintf(
            "the independent unit is `%s` (%d per group): cells inside one unit are not replicates",
            result$unit, result$n_units[[1L]]))
    } else {
        result$verdict <- "not_identifiable"
        result$notes <- c(result$notes,
            "no independent unit carries both groups: a per-cell test is pseudoreplicated and a between-unit test has nothing to compare")
    }
    if (nrow(result$confounders)) {
        result$notes <- c(result$notes, sprintf("confounded with: %s",
            paste(unique(result$confounders$column), collapse = ", ")))
    }
    result
}

#' Read a design audit back from the ledger
#'
#' @param object A SingleCellExperiment.
#' @param id Record id; defaults to the active design audit.
#' @return The audit list, or NULL.
#' @export
#' @examples
#' sce <- scuttle::mockSCE(ncells = 40, ngenes = 30)
#' colData(sce)$condition <- rep(c("ctrl", "stim"), each = 20)
#' colData(sce)$donor <- rep(rep(c("d1", "d2"), each = 10), 2)
#' sce <- NormalizeData(sce)
#' sce <- AuditDesign(sce, group_by = "condition")
#' GetDesignAudit(sce)$verdict
GetDesignAudit <- function(object, id = NULL) {
    if (is.null(id)) id <- sclet_get_active_state(object, "design_audit")
    if (is.null(id)) return(NULL)
    rec <- sclet_get_state_record(object, "design_audit", id)
    sclet_check_result(rec$artifacts$audit, "design")
}
