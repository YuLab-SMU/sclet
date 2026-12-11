# Two conditions, two communication runs: is the difference real?
#
# CellPhoneDB and CellChat each answer "which pairs interact" for ONE grouping.
# A plan that compares two conditions by running the engine twice and reading the
# two tables side by side has no between-condition test at all -- the engines'
# own p-values come from permutations over cells, and cells are not replicates
# (same defect as the DE contrast, one layer up).
#
# This runs the engine per condition, then tests the pairs at the donor level:
# for each ligand-receptor pair, the joint expression in the sender and receiver
# cell types per donor, paired across conditions.

#' Compare cell-cell communication between two conditions
#'
#' Runs a communication engine on each condition separately, then tests the union
#' of the inferred ligand-receptor pairs at the donor level: the per-donor joint
#' expression of the pair in the sender and receiver cell types, paired across
#' the two conditions. The engines' own p-values are cell-level permutations and
#' are not used for the between-condition claim.
#'
#' @param object A SingleCellExperiment.
#' @param cell_type_col colData column with the cell-type labels.
#' @param condition_col colData column with the two conditions.
#' @param donor_col colData column with the donor (the replicate).
#' @param method Communication engine: `"CellPhoneDB"` or `"CellChat"`.
#' @param levels Optional character vector of length 2: treated, reference.
#' @param name Record id; defaults to `"communication_compare"`.
#' @param alpha Adjusted p threshold for the donor-level tests.
#' @param min_cells Minimum cells per cell type per donor x condition group.
#' @param ... Passed to the engine.
#' @return The object with two `communication` records and one
#'   `communication_compare` record; read the comparison with
#'   [GetCommunicationComparison()].
#' @seealso [RunCellPhoneDB()], [RunCellChat()], [GetCommunicationComparison()]
#' @export
#' @examples
#' sce <- scuttle::mockSCE(ncells = 80, ngenes = 40)
#' colData(sce)$condition <- rep(c("ctrl", "stim"), each = 40)
#' colData(sce)$donor <- rep(rep(c("d1", "d2"), each = 20), 2)
#' colData(sce)$cell_type <- rep(c("T", "B"), length.out = 80)
#' \dontrun{
#' # needs the CellPhoneDB environment
#' sce <- NormalizeData(sce)
#' sce <- CompareCommunication(sce, cell_type_col = "cell_type",
#'     condition_col = "condition", donor_col = "donor", method = "CellPhoneDB")
#' }
CompareCommunication <- function(object, cell_type_col, condition_col, donor_col,
        method = c("CellPhoneDB", "CellChat"), levels = NULL, name = NULL,
        alpha = 0.05, min_cells = 10L, ...) {
    method <- match.arg(method)
    cd <- SummarizedExperiment::colData(object)
    for (col in c(cell_type_col, condition_col, donor_col)) {
        if (!col %in% colnames(cd)) {
            stop("`", col, "` is not a colData column.", call. = FALSE)
        }
    }
    conditions <- unique(as.character(cd[[condition_col]]))
    conditions <- conditions[!is.na(conditions)]
    if (length(conditions) != 2L) {
        stop("`", condition_col, "` must have two levels; got ",
            length(conditions), call. = FALSE)
    }
    if (!is.null(levels)) {
        if (length(levels) != 2L || !all(levels %in% conditions)) {
            stop("`levels` must name the two conditions.", call. = FALSE)
        }
        conditions <- levels
    }
    tags <- paste0(name %||% "communication_compare", "_", conditions)
    # Each engine runs on its own condition's cells, so its record lives on a
    # subset. Keep the full object and move the record across: the comparison
    # needs every cell of both conditions.
    run_one <- function(cond, tag) {
        cells <- which(!is.na(cd[[condition_col]]) &
            as.character(cd[[condition_col]]) == cond)
        sub <- object[, cells]
        if (method == "CellPhoneDB") {
            RunCellPhoneDB(sub, group = cell_type_col, name = tag, ...)
        } else {
            RunCellChat(sub, group_by = cell_type_col, name = tag, ...)
        }
    }
    analysis_keys <- paste0(if (method == "CellPhoneDB") "cellphonedb" else "cellchat",
        "_", tags)
    for (i in seq_along(conditions)) {
        sub <- run_one(conditions[[i]], tags[[i]])
        rec <- sclet_get_state(sub)$states$records$communication[[tags[[i]]]]
        object <- sclet_set_state_record(object, "communication", value = rec,
            id = tags[[i]], active = FALSE)
        # The interaction table lives in the analysis store, under one key per
        # engine; keep one per run so the two do not overwrite each other.
        stored <- sclet_get_analysis(sub,
            if (method == "CellPhoneDB") "cellphonedb" else "cellchat", engine = if (method == "CellPhoneDB") "cellphonedb" else "cellchat")
        if (!is.null(stored)) {
            object <- sclet_set_analysis(object, analysis_keys[[i]], stored)
        }
    }

    tables <- lapply(analysis_keys, function(k) {
        stored <- sclet_get_analysis(object, k)
        if (is.null(stored)) NULL else stored$interactions
    })
    if (is.null(tables[[1L]]) || is.null(tables[[2L]])) {
        stop("the engine did not store its interactions; nothing to compare.",
            call. = FALSE)
    }
    key <- function(tab) paste(tab$source_group, tab$target_group, tab$ligand,
        tab$receptor, sep = "|")
    keyed <- lapply(tables, function(tab) {
        tab$key <- key(tab)
        tab[!duplicated(tab$key), , drop = FALSE]
    })
    all_keys <- unique(c(keyed[[1L]]$key, keyed[[2L]]$key))
    present <- data.frame(
        key = all_keys,
        in_first = all_keys %in% keyed[[1L]]$key,
        in_second = all_keys %in% keyed[[2L]]$key,
        stringsAsFactors = FALSE)
    parsed <- do.call(rbind, strsplit(all_keys, "|", fixed = TRUE))
    present$source_group <- parsed[, 1L]
    present$target_group <- parsed[, 2L]
    present$ligand <- parsed[, 3L]
    present$receptor <- parsed[, 4L]

    # Donor-level test: per donor x condition, the joint expression of the pair
    # in its sender and receiver groups. Cells are not replicates.
    logcounts <- SummarizedExperiment::assay(object, "logcounts", withDimnames = FALSE)
    genes <- rownames(object)
    split_ligand <- strsplit(as.character(present$ligand), "_")
    pair_expr <- function(ligand_genes, receptor_genes) {
        ok_l <- ligand_genes %in% genes
        ok_r <- receptor_genes %in% genes
        if (!any(ok_l) || !any(ok_r)) return(NULL)
        list(l = ligand_genes[ok_l], r = receptor_genes[ok_r])
    }
    donors <- unique(as.character(cd[[donor_col]]))
    donors <- donors[!is.na(donors)]
    stat_rows <- lapply(seq_len(nrow(present)), function(i) {
        src <- present$source_group[[i]]
        tgt <- present$target_group[[i]]
        ligand_genes <- strsplit(as.character(present$ligand[[i]]), "_")[[1L]]
        receptor_genes <- strsplit(as.character(present$receptor[[i]]), "_")[[1L]]
        gl <- pair_expr(ligand_genes, receptor_genes)
        if (is.null(gl)) {
            # A complex name ("complex:...", "integrin:...") is not a gene, so
            # there is no per-gene expression to test at the donor level. Say so
            # rather than dropping the row silently.
            return(data.frame(key = present$key[[i]], n_donors = 0L,
                delta = NA_real_, p = NA_real_,
                testable = FALSE, why_not_tested = "the ligand or receptor is a complex, not a gene",
                stringsAsFactors = FALSE))
        }
        per_donor <- lapply(donors, function(d) {
            vals <- vapply(conditions, function(cond) {
                send <- which(!is.na(cd[[donor_col]]) & as.character(cd[[donor_col]]) == d &
                    !is.na(cd[[condition_col]]) & as.character(cd[[condition_col]]) == cond &
                    as.character(cd[[cell_type_col]]) == src)
                recv <- which(!is.na(cd[[donor_col]]) & as.character(cd[[donor_col]]) == d &
                    !is.na(cd[[condition_col]]) & as.character(cd[[condition_col]]) == cond &
                    as.character(cd[[cell_type_col]]) == tgt)
                if (length(send) < min_cells || length(recv) < min_cells) return(NA_real_)
                mean_l <- mean(logcounts[match(gl$l, genes), send, drop = FALSE])
                mean_r <- mean(logcounts[match(gl$r, genes), recv, drop = FALSE])
                mean_l * mean_r
            }, numeric(1L))
            data.frame(donor = d, first = vals[[1L]], second = vals[[2L]])
        })
        per_donor <- do.call(rbind, per_donor)
        per_donor <- per_donor[stats::complete.cases(per_donor), , drop = FALSE]
        if (nrow(per_donor) < 3L) {
            return(data.frame(key = present$key[[i]], n_donors = nrow(per_donor),
                delta = NA_real_, p = NA_real_, testable = FALSE,
                why_not_tested = "fewer than 3 donors carry both cell types in both conditions",
                stringsAsFactors = FALSE))
        }
        fit <- tryCatch(stats::t.test(per_donor$first, per_donor$second, paired = TRUE),
            error = function(e) tryCatch(
                stats::wilcox.test(per_donor$first, per_donor$second, paired = TRUE),
                error = function(e2) NULL))
        data.frame(key = present$key[[i]], n_donors = nrow(per_donor),
            delta = mean(per_donor$first) - mean(per_donor$second),
            p = if (is.null(fit)) NA_real_ else fit$p.value,
            testable = TRUE, why_not_tested = NA_character_,
            stringsAsFactors = FALSE)
    })
    stat_rows <- Filter(Negate(is.null), stat_rows)
    stats <- if (length(stat_rows)) do.call(rbind, stat_rows) else
        data.frame(key = character(), n_donors = integer(), delta = numeric(),
            p = numeric(), testable = logical(), why_not_tested = character())
    stats$padj <- stats::p.adjust(stats$p, "BH")
    out <- merge(present, stats, by = "key", all.x = TRUE, sort = FALSE)
    out <- out[order(out$padj, -abs(out$delta)), , drop = FALSE]

    n_tested <- sum(out$testable %in% TRUE, na.rm = TRUE)
    n_sig <- sum(out$padj < alpha, na.rm = TRUE)
    both <- sum(out$in_first & out$in_second)
    result <- list(
        method = method, conditions = conditions, cell_type_col = cell_type_col,
        condition_col = condition_col, donor_col = donor_col,
        n_pairs = nrow(out), n_in_both = both,
        n_first = sum(out$in_first), n_second = sum(out$in_second),
        n_tested = n_tested, n_significant = n_sig,
        n_untestable = sum(!(out$testable %in% TRUE), na.rm = TRUE), alpha = alpha,
        pairs = out,
        notes = c(
            sprintf("%s inferred %d and %d pairs, %d in both",
                method, sum(out$in_first), sum(out$in_second), both),
            sprintf("the engine's own p-values are cell-level permutations and are not used for the between-condition claim; %d pair(s) tested at the donor level, %d at padj < %.2f",
                n_tested, n_sig, alpha),
            "a pair absent from one condition is a description of the two runs, not a tested difference; read the delta and its padj first"
        )
    )
    rid <- name %||% "communication_compare"
    sclet_set_analysis_state(
        object = object,
        type = "communication_compare",
        id = rid,
        method = paste0(method, " per condition, donor-level paired test on joint expression"),
        inputs = list(cell_type_col = cell_type_col, condition_col = condition_col,
            donor_col = donor_col, runs = tags),
        artifacts = list(result = result),
        params = list(alpha = alpha, min_cells = as.integer(min_cells)),
        summary = list(n_pairs = nrow(out), n_tested = n_tested,
            n_significant = n_sig, n_in_both = both),
        active = TRUE
    )
}

#' Read a between-condition communication comparison
#'
#' @param object A SingleCellExperiment.
#' @param id Record id; defaults to the active comparison.
#' @return The comparison list, or NULL.
#' @export
#' @examples
#' # see CompareCommunication()
#' NULL
GetCommunicationComparison <- function(object, id = NULL) {
    if (is.null(id)) id <- sclet_get_active_state(object, "communication_compare")
    if (is.null(id)) return(NULL)
    rec <- sclet_get_state_record(object, "communication_compare", id)
    sclet_check_result(rec$artifacts$result, "communication")
}
