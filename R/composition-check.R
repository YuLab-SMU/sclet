# Expression change or composition change?
#
# A pseudobulk contrast sums every cell in a sample, so a gene can "change"
# because its cells changed their expression, because the mix of cell types
# changed, or both. On Kang IFNB the CD14+ monocyte fraction drops in every
# treated donor, and the genes that come out "down" (VCAN, IL1B, MMP9, CLEC5A)
# are exactly their markers -- a plain-R run had to notice that by hand
# (2026-12-05).
#
# The question is computable: test the per-sample proportions, then ask how much
# of the contrast's calls are markers of the types whose share moved the same
# way.

#' Check whether a contrast's calls follow a change in cell-type composition
#'
#' Tests each cell type's proportion across the paired samples of a recorded
#' `detest` contrast, then measures how much of the contrast's gene list consists
#' of markers of the types whose share moved in the same direction.
#'
#' @param object A SingleCellExperiment carrying a `detest` record produced by
#'   [RunDEtest()] with `covariates`.
#' @param id The `detest` record to check. Defaults to the active one.
#' @param cell_type_col colData column holding the cell-type label. Required:
#'   a composition check without a label would have to invent one.
#' @param name Record id; defaults to `paste0(id, "_composition")`.
#' @param alpha Adjusted p threshold for both the proportions and the genes.
#' @param lfc Absolute log2 fold-change threshold for the gene list.
#' @param marker_rule How a marker is defined: a gene detected in at least
#'   `detect_in` of one type's cells and at most `detect_out` of the others.
#' @param detect_in,detect_out Detection fractions for the marker rule.
#' @return The object, with a `composition_check` record in its ledger; read it
#'   back with [GetCompositionCheck()].
#' @seealso [RunDEtest()], [CheckNormalization()], [GetCompositionCheck()]
#' @export
#' @examples
#' sce <- scuttle::mockSCE(ncells = 80, ngenes = 60)
#' colData(sce)$condition <- rep(c("ctrl", "stim"), each = 40)
#' colData(sce)$donor <- rep(rep(c("d1", "d2"), each = 20), 2)
#' colData(sce)$cell_type <- rep(c("T", "Mono"), length.out = 80)
#' sce <- NormalizeData(sce)
#' sce <- RunDEtest(sce, group = "condition", ident.1 = "stim", ident.2 = "ctrl",
#'     covariates = "donor", name = "paired")
#' sce <- CheckComposition(sce, id = "paired", cell_type_col = "cell_type")
#' GetCompositionCheck(sce)$verdict
CheckComposition <- function(object, id = NULL, cell_type_col = NULL,
                             name = NULL, alpha = 0.05, lfc = 0.5,
                             marker_rule = c("detection", "none"),
                             detect_in = 0.5, detect_out = 0.1) {
    marker_rule <- match.arg(marker_rule)
    if (is.null(cell_type_col)) {
        stop("`cell_type_col` must name the colData column holding the ",
            "cell-type label: a composition check without a label would have ",
            "to invent one.", call. = FALSE)
    }
    if (is.null(id)) id <- sclet_get_active_state(object, "detest")
    if (is.null(id)) stop("no detest record to check.", call. = FALSE)
    rec <- sclet_get_state_record(object, "detest", id)
    if (is.null(rec)) stop("no detest record with id '", id, "'.", call. = FALSE)
    inputs <- rec$inputs
    covariates <- as.character(inputs$covariates %||% character())
    if (!length(covariates)) {
        stop("the detest record '", id, "' has no covariates: there is no ",
            "pseudobulk matrix to attribute.", call. = FALSE)
    }
    cd <- as.data.frame(SummarizedExperiment::colData(object))
    if (!cell_type_col %in% colnames(cd)) {
        stop("`", cell_type_col, "` is not a colData column.", call. = FALSE)
    }
    group <- inputs$group
    ident.1 <- inputs$ident.1
    ident.2 <- inputs$ident.2
    types <- as.character(cd[[cell_type_col]])
    if (anyNA(types)) {
        keep <- !is.na(types)
        object <- object[, keep]
        cd <- cd[keep, , drop = FALSE]
        types <- types[keep]
    }

    # (1) proportions per covariate x condition sample, and whether they move
    built <- sclet_pseudobulk_counts(object, group, ident.1, ident.2, covariates)
    meta <- built$meta
    # Only the samples the contrast actually used: the ctrl-only donors are not
    # part of a paired comparison, and pairing them with a treated sample that
    # does not exist yields NA p-values for every type (measured 2026-12-05).
    # The key must use EVERY covariate the DE paired on; using only the first
    # pooled distinct batches and tested samples that were not in the contrast.
    cell_combo <- do.call(paste, c(lapply(covariates, function(v) {
        as.character(cd[[v]])
    }), list(sep = "|")))
    cell_key <- paste(cell_combo, as.character(cd[[group]]), sep = "@")
    used_keys <- as.character(meta$sample)
    cell_types <- split(types, cell_key)[intersect(used_keys, unique(cell_key))]
    type_levels <- sort(unique(types))
    props <- do.call(rbind, lapply(names(cell_types), function(k) {
        tab <- table(factor(cell_types[[k]], levels = type_levels))
        as.numeric(tab) / sum(tab)
    }))
    rownames(props) <- names(cell_types)
    colnames(props) <- type_levels
    # paired test per type: condition is the contrast, the covariate is the block
    prop_rows <- lapply(type_levels, function(tp) {
        d <- data.frame(prop = props[, tp], sample = rownames(props),
            stringsAsFactors = FALSE)
        d$condition <- factor(sub("^.*@", "", d$sample))
        d$pair <- sub("@.*$", "", d$sample)
        d <- d[order(d$pair, d$condition), , drop = FALSE]
        if (length(unique(d$condition)) < 2L) return(NULL)
        # Pair by the covariate level, using the contrast's ACTUAL level names.
        # A hardcoded ctrl/stim pair silently called every other design
        # "composition_stable" (found 2026-12-10 with treated/untreated).
        by_pair <- split(d, d$pair)
        by_pair <- Filter(function(x) {
            all(c(ident.1, ident.2) %in% as.character(x$condition))
        }, by_pair)
        if (length(by_pair) < 2L) return(NULL)
        v1 <- vapply(by_pair, function(x) {
            x$prop[match(ident.1, as.character(x$condition))]
        }, numeric(1L))
        v2 <- vapply(by_pair, function(x) {
            x$prop[match(ident.2, as.character(x$condition))]
        }, numeric(1L))
        # Paired t, then a paired Wilcoxon when the differences are constant
        # (a 0% -> 100% shift has no variance and t.test() refuses it).
        fit <- tryCatch(stats::t.test(v1, v2, paired = TRUE), error = function(e) {
            tryCatch(stats::wilcox.test(v1, v2, paired = TRUE),
                error = function(e2) NULL)
        })
        delta <- mean(v1, na.rm = TRUE) - mean(v2, na.rm = TRUE)
        # Direction consistency per covariate, independent of the p-value: a
        # modest shift in the same direction in every donor is a hypothesis
        # worth reporting even when BH over the cell types does not pass.
        d2 <- v1 - v2
        d2 <- d2[is.finite(d2)]
        consistent <- if (length(d2)) max(mean(d2 > 0), mean(d2 < 0)) else NA_real_
        data.frame(type = tp, delta = delta,
            p = if (is.null(fit)) NA_real_ else fit$p.value,
            consistent = consistent,
            stringsAsFactors = FALSE)
    })
    prop_rows <- Filter(Negate(is.null), prop_rows)
    if (!length(prop_rows)) {
        stop("no cell type could be compared across both conditions at the ",
            "covariate level", call. = FALSE)
    }
    proportions <- do.call(rbind, prop_rows)
    proportions$padj <- stats::p.adjust(proportions$p, "BH")
    shifted <- proportions[!is.na(proportions$padj) & proportions$padj < alpha &
        abs(proportions$delta) >= 0.01, , drop = FALSE]
    # A shift that is consistent in at least 7 of 8 donors but does not survive
    # BH across the cell types is reported as suggestive, not as a finding.
    suggestive <- proportions[!proportions$type %in% shifted$type &
        !is.na(proportions$p) & proportions$p < alpha &
        abs(proportions$delta) >= 0.01 &
        !is.na(proportions$consistent) & proportions$consistent >= 0.8, , drop = FALSE]

    # (2) markers of each shifted type, and how many of the contrast's calls
    #     they are
    de <- rec$artifacts$result
    calls <- if (is.data.frame(de) && "gene" %in% colnames(de)) {
        de[de$padj < alpha & abs(de$avg_log2FC) >= lfc, , drop = FALSE]
    } else {
        data.frame(gene = character(), avg_log2FC = numeric())
    }
    detected <- function(type) {
        in_type <- types == type
        counts <- SummarizedExperiment::assay(object, "counts")
        frac_in <- Matrix::rowSums(counts[, in_type, drop = FALSE] > 0) / max(sum(in_type), 1)
        frac_out <- Matrix::rowSums(counts[, !in_type, drop = FALSE] > 0) /
            max(sum(!in_type), 1)
        rownames(counts)[frac_in >= detect_in & frac_out <= detect_out]
    }
    attributed <- character()
    marker_sets <- list()
    if (marker_rule == "detection" && nrow(shifted)) {
        for (i in seq_len(nrow(shifted))) {
            tp <- shifted$type[[i]]
            markers <- detected(tp)
            marker_sets[[tp]] <- markers
            direction <- sign(shifted$delta[[i]])
            hit <- calls$gene[calls$gene %in% markers & sign(calls$avg_log2FC) == direction]
            attributed <- union(attributed, hit)
        }
    }
    share <- if (nrow(calls)) length(attributed) / nrow(calls) else NA_real_
    verdict <- if (nrow(shifted) && !is.na(share) && share >= 0.2) {
        "composition_contributes"
    } else if (nrow(shifted) || nrow(suggestive)) {
        "composition_suggested"
    } else {
        "composition_stable"
    }
    notes <- c(
        sprintf("%d cell type(s) of %d change share at padj < %.2f%s",
            nrow(shifted), nrow(proportions), alpha,
            if (nrow(shifted)) paste0(": ", paste(sprintf("%s %+.1f pp (padj %.3g)",
                shifted$type, shifted$delta * 100, shifted$padj), collapse = "; ")) else ""),
        if (nrow(suggestive)) sprintf(
            "consistent but not significant after BH over %d types: %s",
            nrow(proportions), paste(sprintf("%s %+.1f pp (p %.3g, padj %.2g, %d%% of donors same direction)",
                suggestive$type, suggestive$delta * 100, suggestive$p,
                suggestive$padj, round(suggestive$consistent * 100)), collapse = "; ")) else NULL,
        sprintf("%d of %d calls (%s) are markers of a type whose share moved the same way",
            length(attributed), nrow(calls),
            if (is.na(share)) "n/a" else paste0(round(share * 100), "%")),
        "a marker of an expanded type going up (or a contracted one going down) may be composition, not regulation"
    )

    result <- list(
        detest = id, group = group, contrast = c(ident.1, ident.2),
        covariates = covariates, cell_type_col = cell_type_col,
        n_types = nrow(proportions), proportions = proportions,
        sample_keys = names(cell_types),
        shifted = shifted, suggestive = suggestive, marker_rule = marker_rule,
        n_calls = nrow(calls), n_attributed = length(attributed),
        attributed_share = share, attributed_genes = attributed,
        alpha = alpha, lfc = lfc, verdict = verdict, notes = notes
    )
    rid <- name %||% paste0(id, "_composition")
    sclet_set_analysis_state(
        object = object,
        type = "composition_check",
        id = rid,
        method = "cell-type proportions per paired sample, against the contrast's calls",
        inputs = list(detest = id, group = group, covariates = covariates,
            cell_type_col = cell_type_col),
        artifacts = list(result = result),
        params = list(alpha = alpha, lfc = lfc, marker_rule = marker_rule),
        summary = list(verdict = verdict, n_shifted = nrow(shifted),
            n_suggestive = nrow(suggestive),
            attributed_share = share),
        active = TRUE
    )
}

#' Read a composition check back from the ledger
#'
#' @param object A SingleCellExperiment.
#' @param id Record id; defaults to the active composition check.
#' @return The check list, or NULL.
#' @export
#' @examples
#' sce <- scuttle::mockSCE(ncells = 60, ngenes = 40)
#' colData(sce)$condition <- rep(c("ctrl", "stim"), each = 30)
#' colData(sce)$donor <- rep(rep(c("d1", "d2"), each = 15), 2)
#' colData(sce)$cell_type <- rep(c("T", "Mono"), length.out = 60)
#' sce <- NormalizeData(sce)
#' sce <- RunDEtest(sce, group = "condition", ident.1 = "stim", ident.2 = "ctrl",
#'     covariates = "donor", name = "paired")
#' sce <- CheckComposition(sce, id = "paired", cell_type_col = "cell_type")
#' GetCompositionCheck(sce)$verdict
GetCompositionCheck <- function(object, id = NULL) {
    if (is.null(id)) id <- sclet_get_active_state(object, "composition_check")
    if (is.null(id)) return(NULL)
    rec <- sclet_get_state_record(object, "composition_check", id)
    sclet_check_result(rec$artifacts$result, "composition")
}
