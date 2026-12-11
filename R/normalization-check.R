# Does the normalisation decide the answer?
#
# In the Kang IFNB experiment (2026-12-04) one arm reported 1,836 "down" genes
# against 850 "up". The cause was CPM: when a few hundred interferon-stimulated
# genes take 4% of the counts instead of 0.2%, every other gene is diluted, so
# ACTB and GAPDH read as "down 2-fold" without changing. Switching to TMM kept
# all 850 up genes and only 746 of the 1,836 down ones.
#
# That is a computable property of the pseudobulk matrix, so it is a check.

#' Check whether a normalisation choice drives a contrast's answer
#'
#' Recomputes the same pseudobulk contrast two ways -- the CPM/log-CPM scale the
#' DE record used, and TMM normalisation with \pkg{limma-voom} -- and reports how
#' much the answer depends on that choice, plus the signature of composition
#' dilution (a genome-wide shift in log fold change when a few genes take over
#' the library).
#'
#' @param object A SingleCellExperiment carrying a `detest` record produced by
#'   [RunDEtest()] with `covariates`.
#' @param id The `detest` record to check. Defaults to the active one.
#' @param name Record id for the check; defaults to `paste0(id, "_normalization")`.
#' @param alpha Adjusted p threshold. Defaults to 0.05.
#' @param lfc Absolute log2 fold-change threshold. Defaults to 0.5.
#' @return The object, with a `normalization_check` record in its ledger; read it
#'   back with [GetNormalizationCheck()].
#' @seealso [RunDEtest()], [GetNormalizationCheck()]
#' @export
#' @examples
#' sce <- scuttle::mockSCE(ncells = 80, ngenes = 60)
#' colData(sce)$condition <- rep(c("ctrl", "stim"), each = 40)
#' colData(sce)$donor <- rep(rep(c("d1", "d2"), each = 20), 2)
#' sce <- NormalizeData(sce)
#' sce <- RunDEtest(sce, group = "condition", ident.1 = "stim", ident.2 = "ctrl",
#'     covariates = "donor", name = "paired")
#' sce <- CheckNormalization(sce, id = "paired")
#' GetNormalizationCheck(sce)$composition_suspected
CheckNormalization <- function(object, id = NULL, name = NULL, alpha = 0.05,
                               lfc = 0.5) {
    if (is.null(id)) id <- sclet_get_active_state(object, "detest")
    if (is.null(id)) {
        stop("no detest record to check; run RunDEtest() with covariates first.",
            call. = FALSE)
    }
    rec <- sclet_get_state_record(object, "detest", id)
    if (is.null(rec)) {
        stop("no detest record with id '", id, "'.", call. = FALSE)
    }
    inputs <- rec$inputs
    covariates <- as.character(inputs$covariates %||% character())
    if (!length(covariates)) {
        stop("the detest record '", id, "' has no covariates: there is no ",
            "pseudobulk matrix to renormalise. Run the contrast with ",
            "covariates = <unit> first.", call. = FALSE)
    }
    group <- inputs$group
    ident.1 <- inputs$ident.1
    ident.2 <- inputs$ident.2
    recorded <- as.character(rec$params$normalization %||% "cpm")
    primary <- if (grepl("tmm", recorded, ignore.case = TRUE)) "tmm" else "cpm"
    built <- sclet_pseudobulk_counts(object, group, ident.1, ident.2, covariates)
    pb <- built$counts
    meta <- built$meta
    design <- stats::model.matrix(stats::reformulate(c("condition", covariates)),
        data = meta)
    coef_name <- paste0("condition", ident.1)
    if (!coef_name %in% colnames(design)) {
        stop("no coefficient '", coef_name, "' in the design", call. = FALSE)
    }

    # (1) the CPM scale the record used
    lib <- colSums(pb)
    cpm <- sweep(pb, 2L, lib, "/") * 1e6
    keep <- if (requireNamespace("edgeR", quietly = TRUE)) {
        edgeR::filterByExpr(pb, design = design)
    } else {
        rowSums(cpm >= 1) >= 2L
    }
    logcpm <- log2(sweep(pb[keep, , drop = FALSE] + 0.5, 2L, lib, "/") * 1e6)
    fit_cpm <- limma::eBayes(limma::lmFit(logcpm, design))
    tt_cpm <- limma::topTable(fit_cpm, coef = coef_name, number = Inf,
        sort.by = "none")

    # (2) TMM normalisation with voom: the same design, a different scale
    tmm_error <- NULL
    tmm <- tryCatch({
        if (!requireNamespace("edgeR", quietly = TRUE)) {
            stop("edgeR is required for the TMM + voom comparison; install it or ",
                "read the CPM result without this check.")
        }
        dge <- edgeR::DGEList(counts = pb[keep, , drop = FALSE])
        # edgeR renamed this in 5.0; the old name still works and warns.
        dge <- if ("normLibSizes" %in% getNamespaceExports("edgeR")) {
            edgeR::normLibSizes(dge)
        } else {
            edgeR::calcNormFactors(dge)
        }
        v <- suppressMessages(limma::voom(dge, design))
        fit <- limma::eBayes(limma::lmFit(v, design))
        limma::topTable(fit, coef = coef_name, number = Inf, sort.by = "none")
    }, error = function(e) {
        # A failed comparison is not evidence that no call survives: recording
        # 0% retained with no warning made a missing package look like a result.
        tmm_error <<- conditionMessage(e)
        NULL
    })
    if (!is.null(tmm_error)) {
        warning("TMM comparison could not run: ", tmm_error,
            ". Retained shares are NA, not 0.", call. = FALSE)
    }

    shared <- intersect(rownames(tt_cpm), if (is.null(tmm)) character() else rownames(tmm))
    vs <- if (length(shared) >= 10L) {
        stats::cor(tt_cpm[shared, "logFC"], tmm[shared, "logFC"], method = "spearman")
    } else NA_real_
    call_cpm <- rownames(tt_cpm)[tt_cpm$adj.P.Val < alpha & abs(tt_cpm$logFC) >= lfc]
    call_tmm <- if (is.null(tmm)) character() else
        rownames(tmm)[tmm$adj.P.Val < alpha & abs(tmm$logFC) >= lfc]
    union_n <- length(union(call_cpm, call_tmm))
    jaccard <- if (is.null(tmm_error) && union_n) {
        length(intersect(call_cpm, call_tmm)) / union_n
    } else NA_real_
    # Retained shares are asked of the scale the record used, whichever it is:
    # "does the other scale keep this call?" is a property of the call.
    primary_calls <- if (identical(primary, "tmm")) call_tmm else call_cpm
    other_calls <- if (identical(primary, "tmm")) call_cpm else call_tmm
    primary_fc <- if (identical(primary, "tmm")) tmm else tt_cpm
    up_primary <- primary_calls[primary_fc[primary_calls, "logFC"] > 0]
    down_primary <- primary_calls[primary_fc[primary_calls, "logFC"] < 0]
    retained <- function(genes) {
        if (!is.null(tmm_error) || !length(genes)) return(NA_real_)
        mean(genes %in% other_calls)
    }

    # (3) the dilution signature itself: a genome-wide shift in log2 FC, with a
    #     few genes carrying a large share of the library in one condition.
    median_lfc <- stats::median(tt_cpm$logFC, na.rm = TRUE)
    up_genes <- rownames(tt_cpm)[tt_cpm$logFC > 0]
    lib_up <- sum(pb[up_genes, meta$condition == levels(meta$condition)[2], drop = FALSE])
    total_up <- sum(pb[, meta$condition == levels(meta$condition)[2], drop = FALSE])
    up_share <- if (total_up > 0) lib_up / total_up else NA_real_
    # The takeover signature is a genome-wide shift in EITHER direction;
    # reversing ident.1/ident.2 flips the sign (2026-12-10).
    composition <- isTRUE(!is.na(median_lfc) && abs(median_lfc) >= 0.1)
    affected_side <- if (!composition) NA_character_ else if (median_lfc < 0) "down" else "up"

    notes <- c(
        if (is.null(tmm_error)) NULL else sprintf(
            "TMM comparison unavailable: %s", tmm_error),
        sprintf("CPM calls %d genes, TMM-voom calls %d, %d shared (Jaccard %s); the record used %s",
            length(call_cpm), length(call_tmm),
            length(intersect(call_cpm, call_tmm)),
            if (is.na(jaccard)) "n/a" else round(jaccard, 3), primary),
        sprintf("of the recorded scale's calls, up retained in the other scale: %s; down retained: %s",
            round(retained(up_primary), 3), round(retained(down_primary), 3)),
        sprintf("genome-wide median log2FC on the CPM scale: %.3f", round(median_lfc, 3)),
        if (composition) paste0(
            "composition signature: a genome-wide shift (median ", round(median_lfc, 3),
            ") means a few genes took over the libraries -- the '", affected_side,
            "' side of this contrast cannot be read literally (",
            round(up_share * 100), "% of the counts in ",
            levels(meta$condition)[2L], " sit in up genes)")
        else "no composition signature: the fold changes do not move genome-wide"
    )

    result <- list(
        detest = id, group = group, contrast = c(ident.1, ident.2),
        covariates = covariates, primary = primary, n_samples = nrow(meta),
        n_genes = sum(keep),
        alpha = alpha, lfc = lfc,
        spearman = vs,
        n_cpm = length(call_cpm), n_tmm = length(call_tmm),
        n_primary = length(primary_calls), n_other = length(other_calls),
        n_shared = length(intersect(call_cpm, call_tmm)),
        jaccard = jaccard,
        up_retained = retained(up_primary), down_retained = retained(down_primary),
        median_logfc = median_lfc, up_share = up_share,
        composition_suspected = composition,
        composition_direction = affected_side,
        tmm_status = if (is.null(tmm_error)) "ok" else paste0("unavailable: ", tmm_error),
        verdict = if (!is.null(tmm_error)) "comparison_unavailable" else if (composition) {
            "composition_effect"
        } else "scale_stable",
        notes = notes
    )
    rid <- name %||% paste0(id, "_normalization")
    sclet_set_analysis_state(
        object = object,
        type = "normalization_check",
        id = rid,
        method = "CPM versus TMM + limma-voom on the same pseudobulk matrix",
        inputs = list(detest = id, group = group, covariates = covariates),
        artifacts = list(result = result),
        params = list(alpha = alpha, lfc = lfc),
        summary = list(verdict = result$verdict, jaccard = jaccard,
            spearman = vs, composition = composition),
        active = TRUE
    )
}

#' Read a normalisation check back from the ledger
#'
#' @param object A SingleCellExperiment.
#' @param id Record id; defaults to the active normalisation check.
#' @return The check list, or NULL.
#' @export
#' @examples
#' sce <- scuttle::mockSCE(ncells = 60, ngenes = 40)
#' colData(sce)$condition <- rep(c("ctrl", "stim"), each = 30)
#' colData(sce)$donor <- rep(rep(c("d1", "d2"), each = 15), 2)
#' sce <- NormalizeData(sce)
#' sce <- RunDEtest(sce, group = "condition", ident.1 = "stim", ident.2 = "ctrl",
#'     covariates = "donor", name = "paired")
#' sce <- CheckNormalization(sce, id = "paired")
#' GetNormalizationCheck(sce)$verdict
GetNormalizationCheck <- function(object, id = NULL) {
    if (is.null(id)) id <- sclet_get_active_state(object, "normalization_check")
    if (is.null(id)) return(NULL)
    rec <- sclet_get_state_record(object, "normalization_check", id)
    sclet_check_result(rec$artifacts$result, "normalization")
}
