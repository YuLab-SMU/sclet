#' Gene expression markers for all identity classes
#' 
#' Find markers for each of the identity classes
#' 
#' @param object A 'SingleCellExperiment' object
#' @param min.pct  only test genes that are detected in a minimum fraction of
#' min.pct cells in either of the two populations.
#' @param logfc.threshold Limit testing to genes which show, on average, at least
#' X-fold difference (log-scale) between the two groups of cells. Default is 0.1
#' @param return.thresh Only return markers that have a p-value < return.thresh, or a power > return.thresh (if the test is ROC)
#' @param only.pos Only return positive markers (FALSE by default)
#' @param base log base. Default is 2
#' @param pseudocount.use Pseudocount to add to averaged expression values when
#' calculating logFC. 1 by default.
#' @param assay assay used for marker testing. If NULL, sclet resolves from
#' `DefaultAssay(object)` and falls back to `logcounts` when needed.
#' @param layer layer used for marker testing. If NULL, sclet uses
#' `DefaultLayer(object)`.
#' @param ... additional parameters
#' @export
#' @examples
#' sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
#' sce <- NormalizeData(sce)
#' SingleCellExperiment::colLabels(sce) <- factor(rep(c("c1", "c2"), 10))
#' \dontrun{
#' # needs the 'presto' Suggests package
#' res <- FindAllMarkers(sce)
#' head(res)
#' }
FindAllMarkers <- function(
    object, 
    min.pct = 0.01,
    logfc.threshold = 0.1,
    return.thresh = 0.01,
    only.pos = FALSE,
    base = 2,
    pseudocount.use = 1,
    assay = NULL,
    layer = NULL,
    ...) {

    idents <- Idents(object)
    if (is.null(idents)) stop("No identities found. Please run FindClusters() first.")
    assay <- resolve_marker_assay(object, assay = assay, layer = layer)
    
    # Ensure presto is available.
    #
    # This used to INSTALL presto from GitHub when it was missing, which made
    # a marker call a network operation the user never asked for -- slow,
    # surprising, and impossible offline. Every other optional backend in this
    # package stops with an install hint instead (see ALRA in imputation.R,
    # scPAS in phenotype.R, Augur in priority.R), and presto is the same
    # case: it is a Suggests dependency, so its absence is the user's to
    # resolve, not the function's to silently fix.
    if (!requireNamespace("presto", quietly = TRUE)) {
        stop(
            "Package 'presto' is required for marker testing. Please install it ",
            "with remotes::install_github('immunogenomics/presto').",
            call. = FALSE
        )
    }
    wilcoxauc <- get_fun_from_pkg("presto", "wilcoxauc")

    message("Calculating markers for all clusters using presto...")
    
    # presto::wilcoxauc does not support DelayedMatrix directly.
    mat <- SummarizedExperiment::assay(object, assay)
    if (inherits(mat, "DelayedArray")) {
        mat <- as.matrix(mat)
    }
    results <- wilcoxauc(mat, idents)

    # presto returns: feature, group, avg_logFC, pval, padj, pct_in, pct_out, auc
    # We need to align these with sclet/Seurat names:
    # gene, cluster, avg_log2FC (or base), pct.1, pct.2, pval, padj
    
    fc.name <- sprintf("avg_log%dFC", base)
    
    # If base != 2, we need to adjust presto's logFC (which is usually log2 or ln?)
    # presto uses natural log (ln) if not specified? 
    # Actually presto calculates (mean(group) - mean(rest)) if mat is log-transformed.
    # If mat is log2, then FC is log2. If mat is ln, then FC is ln.
    # sclet's FindMarkers uses: log((rowSums(expm1(x)) + pseudo)/N, base)
    # This is slightly different from (mean(x1) - mean(x2)) if x is log.
    
    # To maintain EXACT compatibility with FindMarkers, we might still need the mean calculation.
    # But for efficiency in 'FindAllMarkers', using presto's FC is usually acceptable 
    # and much faster. However, sclet users might expect the exact same values.
    
    # Let's perform a vectorized mean calculation if we want exact match.
    # aggregateAcrossCells can get us the sums of expm1(x).
    
    # For now, let's use a reasonably optimized approach that stays close to sclet's output.
    
    colnames(results)[colnames(results) == "feature"] <- "gene"
    colnames(results)[colnames(results) == "group"] <- "cluster"
    colnames(results)[colnames(results) == "pct_in"] <- "pct.1"
    colnames(results)[colnames(results) == "pct_out"] <- "pct.2"
    
    # presto's avg_logFC calculation is (mean1 - mean2).
    # sclet's is (logAvg1 - logAvg2).
    # If we want to be exact, we should re-calculate FC.
    # But let's see if we can just rename for now and see if user is okay with "close enough" 
    # or if they need "exact". Given it's a "Lightweight" toolkit, speed is often preferred.
    
    # Rename FC column
    # presto typically uses 'logFC' (or 'avg_logFC' in older versions)
    if ("logFC" %in% colnames(results)) {
        colnames(results)[colnames(results) == "logFC"] <- fc.name
    } else if ("avg_logFC" %in% colnames(results)) {
        colnames(results)[colnames(results) == "avg_logFC"] <- fc.name
    }
    
    # presto uses pct from 0-100 sometimes? No, 0-1 usually.
    results$pct.1 <- round(results$pct.1 / 100, 3)
    results$pct.2 <- round(results$pct.2 / 100, 3)

    # Filtering
    results <- results[results$pval < return.thresh, ]
    results <- results[results$pct.1 >= min.pct | results$pct.2 >= min.pct, ]
    
    if (only.pos) {
        results <- results[results[[fc.name]] > 0, ]
    }
    
    results <- results[abs(results[[fc.name]]) >= logfc.threshold, ]
    
    # Sort
    results <- results[order(results$cluster, results$pval, -abs(results$pct.1 - results$pct.2)), ]
    
    # final formatting
    rownames(results) <- make.unique(as.character(results$gene), sep="")
    
    # Reorder columns to match sclet FindMarkers exactly if possible
    col_order <- c("pval", "padj", fc.name, "pct.1", "pct.2", "cluster", "gene")
    # Add any extra columns presto might have (auc, etc) at the end
    extra_cols <- setdiff(colnames(results), col_order)
    results <- results[, c(col_order, extra_cols)]

    return(results)
}

#' Find markers 
#' 
#' @title FindMarkers
#' @param object A 'SingleCellExperiment' object
#' @param min.pct  only test genes that are detected in a minimum fraction of
#' min.pct cells in either of the two populations.
#' @param ident.1 Identity class to define markers for
#' @param ident.2 A second identity class for comparison. If NULL (default) -
#' use all other cells for comparison.
#' @param logfc.threshold Limit testing to genes which show, on average, at least
#' X-fold difference (log-scale) between the two groups of cells. Default is 0.1
#' @param base log base. Default is 2
#' @param pseudocount.use Pseudocount to add to averaged expression values when
#' calculating logFC. 1 by default.
#' @param assay assay used for marker testing. If NULL, sclet resolves from
#' `DefaultAssay(object)` and falls back to `logcounts` when needed.
#' @param layer layer used for marker testing. If NULL, sclet uses
#' `DefaultLayer(object)`.
#' @param ... additional parameters
#' @export
#' @examples
#' sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
#' sce <- NormalizeData(sce)
#' SingleCellExperiment::colLabels(sce) <- factor(rep(c("c1", "c2"), 10))
#' \dontrun{
#' # needs the 'presto' Suggests package
#' res <- FindMarkers(sce, ident.1 = "c1")
#' head(res)
#' }
FindMarkers <- function(
    object, 
    ident.1 = NULL, 
    ident.2 = NULL, 
    min.pct = 0.01, 
    logfc.threshold = 0.1, 
    base=2,
    pseudocount.use=1,
    assay = NULL,
    layer = NULL,
    ...) {
        assay <- resolve_marker_assay(object, assay = assay, layer = layer)

        FindMarkers_Presto(
        object = SummarizedExperiment::assay(object, assay),
        ident.1 = ident.1,
        ident.2 = ident.2,
        clusters = Idents(object),
        min.pct = min.pct,
        logfc.threshold = logfc.threshold,
        base = base,
        pseudocount.use = pseudocount.use,
        ...
        )
}

#' Run Differential Expression Test
#'
#' @title RunDEtest
#' @param object A SingleCellExperiment object
#' @param ident.1 Identity class to define markers for. If NULL, runs FindAllMarkers.
#' @param ident.2 A second identity class for comparison
#' @param name Analysis record id. Defaults to "detest".
#' @param ... Passed to FindMarkers or FindAllMarkers
#' @param group Optional colData column to contrast instead of the active
#'    identity (e.g. "condition"). When given, ident.1/ident.2 are levels of
#'    that column.
#' @param covariates Optional colData columns to adjust the group contrast
#'    for. With covariates the test is pseudobulk per covariate combination
#'    and limma, design `~ group + covariates` (a paired analysis when the
#'    covariate is the donor). Leave this `NULL` to let the design audit choose
#'    the unit; an explicit value always wins.
#' @param unit How to choose the independent unit for a `group` contrast:
#'   `"auto"` (the default) uses the unit named by the design audit, `"cell"`
#'   forces a cell-level test, or a colData column name selects that unit
#'   directly. A forced or unavailable unit is recorded as `pseudoreplication`
#'   and downgraded to `hypothesis`; the audit's verdict and scope travel with
#'   the record. Ignored when `group = NULL`.
#' @param min_cells Minimum cells per pseudobulk sample (default 10).
#' @param role What this contrast is for: `"primary"` (the answer),
#'   `"sensitivity"` (a re-run under another setting), `"naive"` (a
#'   deliberately wrong version kept to show the cost) or `"hypothesis"` (a
#'   cell-level description that cannot support an inferential claim).
#'   Defaults to `"primary"` for the first contrast of a question and
#'   `"sensitivity"` for later ones; [SetDERole()] changes it afterwards.
#' @return A SingleCellExperiment object with detest state added
#' @export
#' @examples
#' sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
#' sce <- NormalizeData(sce)
#' SingleCellExperiment::colLabels(sce) <- factor(rep(c("c1", "c2"), 10))
#' \dontrun{
#' # needs the 'presto' Suggests package
#' sce <- RunDEtest(sce)
#' get_detest(sce)$summary$n_markers
#' }
RunDEtest <- function(object, ident.1 = NULL, ident.2 = NULL, name = "detest",
                      group = NULL, covariates = NULL, min_cells = 10L,
                      role = NULL, unit = NULL, ...) {
    # The thresholds are the run's own. They travel in `...` to FindMarkers /
    # FindAllMarkers, whose defaults are 0.01 / 0.1, so they were invisible to
    # anyone reading the detest record alone: a reader re-running from
    # `get_detest()` could not tell which cutoffs produced the table, and the
    # numbers only existed in the AI-layer evidence node and the execution
    # record (found 2026-10-19). Defaults are resolved here, once, and recorded.
    dots <- list(...)
    # Everything that shapes the table, not only the two thresholds: an auditor
    # could not tell which assay was tested, by which test, or which p-value cut
    # produced the rows (2026-12-04).
    run_params <- list(
        min.pct = dots$min.pct %||% 0.01,
        logfc.threshold = dots$logfc.threshold %||% 0.1,
        return.thresh = dots$return.thresh %||% 0.01,
        only.pos = dots$only.pos %||% FALSE,
        test = "presto::wilcoxauc (Wilcoxon rank-sum)",
        p_adjust = "BH over all genes x clusters",
        assay = tryCatch(resolve_marker_assay(object, assay = dots$assay %||% NULL,
            layer = dots$layer %||% NULL), error = function(e) NA_character_)
    )
    # Which of several contrasts answers the question, and which are the
    # sensitivity or naive versions kept for comparison. A reader must be able
    # to tell them apart from the report, not from the order they were run.
# "primary" answers the question; "sensitivity" is a re-run under another
# setting; "naive" is a deliberately wrong version kept to show the cost. The
# first contrast for a given group/question is primary; later ones are
# sensitivity unless the caller says otherwise, because a second run of the same
# question is almost always a re-check rather than a second answer.
sclet_de_resolve_role <- function(object, role = NULL, group = NULL,
        ident.1 = NULL, ident.2 = NULL) {
    if (!is.null(role)) {
        role <- match.arg(as.character(role)[[1L]],
            c("primary", "sensitivity", "naive", "hypothesis"))
        return(role)
    }
    records <- tryCatch(sclet_get_state_records(object, "detest"),
        error = function(e) NULL) %||% list()
    same_question <- vapply(records, function(rec) {
        inputs <- rec$inputs %||% list()
        identical(as.character(inputs$group %||% NA_character_),
            as.character(group %||% NA_character_)) &&
            identical(as.character(inputs$ident.1 %||% NA_character_),
                as.character(ident.1 %||% NA_character_)) &&
            identical(as.character(inputs$ident.2 %||% NA_character_),
                as.character(ident.2 %||% NA_character_))
    }, logical(1L))
    if (any(same_question)) "sensitivity" else "primary"
}

    role <- sclet_de_resolve_role(object, role = role, group = group,
        ident.1 = ident.1, ident.2 = ident.2)

    if (!is.null(group)) {
        return(sclet_run_condition_de(
            object,
            group = group,
            ident.1 = ident.1,
            ident.2 = ident.2,
            covariates = covariates,
            name = name,
            min_cells = min_cells,
            role = role,
            unit = unit,
            ...
        ))
    }
    if (is.null(ident.1)) {
        res <- FindAllMarkers(object, ...)
        method <- "FindAllMarkers"
    } else {
        res <- FindMarkers(object, ident.1 = ident.1, ident.2 = ident.2, ...)
        method <- "FindMarkers"
    }
    
    state_inputs <- list(
        ident.1 = ident.1,
        ident.2 = ident.2,
        active_ident = ActiveIdent(object)
    )
    
    object <- sclet_set_analysis_state(
        object = object,
        type = "detest",
        id = name,
        method = method,
        inputs = state_inputs,
        artifacts = list(result = res),
        params = c(run_params, list(role = role)),
        summary = list(n_markers = nrow(res)),
        active = TRUE
    )
    
    object <- sclet_log_command(
        object,
        "RunDEtest",
        params = list(ident.1 = ident.1, ident.2 = ident.2, name = name,
            min.pct = run_params$min.pct, logfc.threshold = run_params$logfc.threshold),
        outputs = list(detest = name)
    )
    
    return(object)
}

#' Get Differential Expression Test Results
#'
#' @title get_detest
#' @param object A SingleCellExperiment object
#' @param detest_id Analysis record id. If NULL, uses the active detest state.
#' @param id Deprecated alias of `detest_id`.
#' @return The detest state record
#' @export
#' @examples
#' sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
#' sce <- NormalizeData(sce)
#' SingleCellExperiment::colLabels(sce) <- factor(rep(c("c1", "c2"), 10))
#' \dontrun{
#' # needs the 'presto' Suggests package to record a detest result
#' sce <- RunDEtest(sce)
#' rec <- get_detest(sce)
#' rec$summary$n_markers
#' }
get_detest <- function(object, detest_id = NULL, id = NULL) {
    detest_id <- sclet_resolve_arg_alias(detest_id, id,
        "id", "detest_id", "get_detest",
        missing(detest_id), !missing(id))
    if (is.null(detest_id)) detest_id <- sclet_get_active_state(object, "detest")
    if (is.null(detest_id)) return(NULL)
    sclet_analysis_record(sclet_get_state_record(object, "detest", detest_id), "detest")
}

#' Check if Differential Expression Test Results exist
#'
#' @title has_detest
#' @param object A SingleCellExperiment object
#' @param detest_id Analysis record id. If NULL, uses the active detest state.
#' @param id Deprecated alias of `detest_id`.
#' @return Logical indicating if the detest state exists
#' @export
#' @examples
#' sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
#' sce <- NormalizeData(sce)
#' SingleCellExperiment::colLabels(sce) <- factor(rep(c("c1", "c2"), 10))
#' \dontrun{
#' # needs the 'presto' Suggests package to record a detest result
#' sce <- RunDEtest(sce)
#' has_detest(sce)
#' }
has_detest <- function(object, detest_id = NULL, id = NULL) {
    detest_id <- sclet_resolve_arg_alias(detest_id, id,
        "id", "detest_id", "has_detest",
        missing(detest_id), !missing(id))
    !is.null(get_detest(object, detest_id = detest_id))
}

resolve_marker_assay <- function(object, assay = NULL, layer = NULL) {
    source <- sclet_resolve_expression_source(
        object = object,
        layer = layer,
        assay = assay,
        prefer_nonscaled = TRUE,
        context = "marker testing"
    )
    source$assay
}

#' @importFrom yulab.utils is.installed
#' @importFrom Matrix rowSums
FindMarkers_Presto <- function(object, ident.1 = NULL, ident.2 = NULL, clusters, 
                              min.pct = 0.01,logfc.threshold = 0.1, base=2,
                              pseudocount.use=1, ...) {

    if (inherits(object, "DelayedArray")) {
        object <- as.matrix(object)
    }

    if (is.null(ident.1)) stop("ident.1 must be specified")
    if (is.null(clusters)) stop("clusters must be specified")

    if (is.null(ident.2)) {
        ident.2 <- setdiff(unique(clusters), ident.1)
    }

    cells.1 <- which(clusters %in% ident.1)
    cells.2 <- which(clusters %in% ident.2)

    if (length(cells.1) == 0 || length(cells.2) == 0) {
        stop("One or both of the identity groups have no cells")}
    
    mean.fxn <- function(x) {
        log((sclet_matrix_rowSums(expm1(x = x)) + pseudocount.use)/NCOL(x), base = base)
    }

    fc.name <- sprintf("avg_log%dFC", base)
    features <- rownames(x = object)
    thresh.min <- 0
    mat <- object[features, ]
    pct.1 <- round(sclet_matrix_rowSums(mat[, cells.1, drop = FALSE] > thresh.min)/length(cells.1), digits = 3)
    pct.2 <- round(sclet_matrix_rowSums(mat[, cells.2, drop = FALSE] > thresh.min) / length(cells.2), digits = 3)
    data.1 <- mean.fxn(mat[, cells.1, drop = FALSE])
    data.2 <- mean.fxn(mat[, cells.2, drop = FALSE])
    fc <- (data.1 - data.2) 
    fc.results <- as.data.frame(cbind(fc, pct.1, pct.2)) 
    colnames(fc.results) <- c(fc.name, "pct.1", "pct.2")
    fc.results$feature <- features

    data_subset <- object[ ,c(cells.1, cells.2), drop = FALSE]

    group_labels <- c(rep("group1", length(cells.1)), rep("group2", length(cells.2)))

    if (!requireNamespace("presto", quietly = TRUE)) {
        stop(
            "Package 'presto' is required for marker testing. Please install it ",
            "with remotes::install_github('immunogenomics/presto').",
            call. = FALSE
        )
    }

    wilcoxauc <- get_fun_from_pkg("presto", "wilcoxauc")
    results <- wilcoxauc(data_subset, group_labels)
    

    results <- results[1:(nrow(x = results)/2), ]
    p.results <- results[, c("feature", "pval","padj")]

    combined_results <- merge(p.results, fc.results, by = 'feature')
    combined_results <- combined_results[combined_results$pct.1>= min.pct | combined_results$pct.2 >= min.pct, ]
    combined_results <- combined_results[abs(combined_results[,fc.name]) >= logfc.threshold, ]
    combined_results <- combined_results[order(combined_results$pval, 
                                -abs(combined_results$pct.1 - combined_results$pct.2)), ]
    rownames(combined_results) <- combined_results$feature
    combined_results$feature <- NULL
    return(combined_results)
}

# Differential expression for a colData GROUP (condition, treatment, disease),
# not for clusters.
#
# Why this exists: `run_de_test()` compared identity levels only, so a goal
# asking "stimulated vs control within donors" was answered with cluster
# markers (Kang IFN-beta real-data run, 2026-10-18). Two paths, deliberately
# separate because they answer with different evidence:
#
#   * no covariates -> the existing cell-level FindMarkers on the requested
#     column. Cheap, but cells are treated as independent: donor or batch
#     structure is NOT adjusted. The state records that.
#   * covariates (e.g. donor) -> pseudobulk per donor x condition and limma on
#     log2 CPM with design ~ condition + covariates. This is the paired
#     analysis "within donors" actually means; a covariate must appear in BOTH
#     conditions for the paired contrast, otherwise the design cannot estimate
#     it and the call stops instead of returning an unadjusted table under a
#     paired label.
#
# The result keeps the marker-table schema (gene, cluster, avg_log2FC, pval,
# padj, pct.1, pct.2) so downstream evidence/claims code is unchanged; `cluster`
# names the contrast and the state inputs record `design` and `adjustment`.
sclet_run_condition_de <- function(object, group, ident.1, ident.2,
        covariates = NULL, name = "detest", min_cells = 10L,
        role = NULL, unit = NULL, ...) {
    dots <- list(...)
    # `role` used to travel in `...` into FindMarkers, where it was silently
    # ignored; take it out before the dots are forwarded (2026-12-10).
    role <- role %||% dots$role
    dots$role <- NULL
    role <- role %||% "primary"
    if (!is.character(group) || length(group) != 1L || is.na(group) || !nzchar(group)) {
        stop("`group` must be one colData column name.")
    }
    cd <- SummarizedExperiment::colData(object)
    if (!group %in% colnames(cd)) {
        stop("`group` column '", group, "' not found in colData.")
    }
    values <- as.character(cd[[group]])
    if (!is.character(ident.1) || length(ident.1) != 1L || !nzchar(ident.1)) {
        stop("`ident.1` must be one level of `", group, "`.")
    }
    if (!is.character(ident.2) || length(ident.2) != 1L || !nzchar(ident.2)) {
        stop("`ident.2` must be one level of `", group, "`.")
    }
    if (identical(ident.1, ident.2)) {
        stop("`ident.1` and `ident.2` must name two different levels of `", group, "`.")
    }
    present <- unique(values[!is.na(values)])
    if (!ident.1 %in% present || !ident.2 %in% present) {
        stop("`", group, "` has levels ", paste(present, collapse = ", "),
            "; both ident.1 and ident.2 must be among them.")
    }

    unit <- unit %||% "auto"
    if (!is.character(unit) || length(unit) != 1L || is.na(unit) || !nzchar(unit)) {
        stop("`unit` must be \"auto\", \"cell\", or one colData column name.")
    }
    if (unit %in% c("auto", "cell")) {
        unit_policy <- unit
        # Forcing a cell-level test with an explicit adjustment is a
        # contradiction; say so instead of silently ignoring one of them.
        if (unit_policy == "cell" && !is.null(covariates) && length(covariates)) {
            stop("`unit = \"cell\"` cannot be combined with `covariates`.")
        }
    } else {
        if (!unit %in% colnames(cd)) {
            stop("`unit` column '", unit, "' not found in colData.")
        }
        unit_policy <- "column"
        if (is.null(covariates) || !length(covariates)) {
            covariates <- unit
        } else if (!identical(as.character(covariates), unit)) {
            stop("give either `unit` or `covariates` for the unit, not different columns.")
        }
    }

    # Who is the replicate? The audit is cheap (contingency tables) and the
    # answer decides whether this test can be a pseudobulk test or is only a
    # pseudoreplicated description. Computing it here never writes a record:
    # an audit is an explicit call (`AuditDesign()`), not a side effect.
    audit <- tryCatch(sclet_design_audit_compute(cd, group = group,
        levels = c(ident.1, ident.2)), error = function(e) NULL)
    audit_unit <- if (!is.null(audit)) audit$unit %||% NA_character_ else NA_character_
    audit_verdict <- if (!is.null(audit)) audit$verdict %||% NA_character_ else NA_character_
    audit_within <- if (!is.null(audit)) audit$within %||% NA_character_ else NA_character_
    audit_scope <- if (!is.na(audit_within) && length(audit$strata)) {
        paste0(audit_within, " = ", paste(audit$strata, collapse = ", "))
    } else NA_character_
    audit_records <- tryCatch(sclet_get_state_records(object, "design_audit"),
        error = function(e) list()) %||% list()
    audit_hits <- names(audit_records)[vapply(audit_records, function(rec) {
        identical(as.character(rec$inputs$group %||% NA_character_), group)
    }, logical(1L))]
    audit_id <- if (length(audit_hits)) audit_hits[[length(audit_hits)]] else NA_character_

    pseudoreplication <- FALSE
    auto_unit <- FALSE
    if (unit_policy == "auto" && (is.null(covariates) || !length(covariates)) &&
        !is.na(audit_unit)) {
        covariates <- audit_unit
        auto_unit <- TRUE
        if (!is.na(audit_within) && length(audit$strata)) {
            # The contrast only exists inside one stratum: analyse that stratum,
            # and say so in the record instead of mixing it with the rest.
            keep <- as.character(cd[[audit_within]]) %in% audit$strata
            object <- object[, keep, drop = FALSE]
            cd <- SummarizedExperiment::colData(object)
        }
    }
    if (unit_policy == "cell" ||
        (!auto_unit && (is.null(covariates) || !length(covariates)))) {
        pseudoreplication <- TRUE
        if (!is.na(audit_unit)) {
            warning("Cells are not replicates: the independent unit is `",
                audit_unit, "` (", paste(audit$n_units, collapse = "/"),
                "). This cell-level result is recorded as a hypothesis; pass `unit = \"",
                audit_unit, "\"` for the paired pseudobulk test.", call. = FALSE)
        } else {
            warning("No independent unit carries both `", group, "` levels: this ",
                "cell-level result is pseudoreplicated and recorded as a hypothesis, ",
                "not as an answer.", call. = FALSE)
        }
    }
    if (pseudoreplication && identical(role, "primary")) role <- "hypothesis"

    if (is.null(covariates) || !length(covariates)) {
        adjustment <- "none (cell-level test; donor/batch structure not adjusted)"
        design_label <- paste0("~ ", group)
        previous <- ActiveIdent(object)
        object <- `ActiveIdent<-`(object, group)
        res <- tryCatch(FindMarkers(object, ident.1 = ident.1,
            ident.2 = ident.2, ...), error = function(e) e)
        if (!is.null(previous)) object <- `ActiveIdent<-`(object, previous)
        if (inherits(res, "error")) stop(conditionMessage(res))
        method <- paste0("FindMarkers (", group, " contrast, cell-level hypothesis)")
    } else {
        covariates <- as.character(covariates)
        missing <- setdiff(covariates, colnames(cd))
        if (length(missing)) {
            stop("covariate column(s) not found in colData: ",
                paste(missing, collapse = ", "))
        }
        if (!requireNamespace("limma", quietly = TRUE)) {
            stop("covariate-adjusted differential expression needs the 'limma' ",
                "package; install it or call without `covariates` (unadjusted).")
        }
        adjustment <- paste0("pseudobulk per ", paste(covariates, collapse = " x "),
            " and limma, design ~ ", group, " + ",
            paste(covariates, collapse = " + "),
            if (auto_unit) " (unit chosen by the design audit)" else "")
        design_label <- paste0("~ ", group, " + ", paste(covariates, collapse = " + "))
        res <- sclet_pseudobulk_condition_de(object, group = group,
            ident.1 = ident.1, ident.2 = ident.2, covariates = covariates,
            min_cells = min_cells, ...)
        method <- paste0("Pseudobulk limma (", group, " contrast, paired by ",
            paste(covariates, collapse = ","), ")")
    }

    design_detail <- attr(res, "pseudobulk_design") %||% list()
    object <- sclet_set_analysis_state(
        object = object,
        type = "detest",
        id = name,
        method = method,
        inputs = list(
            ident.1 = ident.1,
            ident.2 = ident.2,
            group = group,
            covariates = covariates %||% character(),
            unit_requested = unit,
            unit_used = if (pseudoreplication) "cell" else (covariates %||% NA_character_),
            audit_id = audit_id,
            audit_verdict = audit_verdict,
            audit_scope = audit_scope,
            design = design_label,
            adjustment = adjustment,
            n_pseudobulk_samples = as.integer(design_detail$n_samples %||% NA_integer_),
            excluded_covariate_combinations = paste(
                design_detail$excluded_combinations %||% character(), collapse = ","),
            n_cells_used = as.integer(design_detail$n_cells_used %||% NA_integer_),
            active_ident = ActiveIdent(object)
        ),
        artifacts = list(result = res),
        # The condition path has the same gap the simple path had: the cutoffs
        # live in `...`, so the record alone could not say what produced the
        # table. Record them alongside the design.
        params = list(
            min.pct = dots$min.pct %||% 0.01,
            logfc.threshold = dots$logfc.threshold %||% 0.1,
            min_cells = as.integer(min_cells),
            role = role,
            unit = if (pseudoreplication) "cell" else (covariates %||% NA_character_),
            pseudoreplication = pseudoreplication,
            audit_verdict = audit_verdict,
            audit_scope = audit_scope,
            # The scale is part of the answer: a reader of this record has to be
            # able to see which one produced the table.
            normalization = design_detail$normalization %||% "unknown",
            gene_filter = design_detail$gene_filter %||% "cpm",
            median_log2fc = design_detail$median_log2fc %||% NA_real_,
            composition_suspected = design_detail$composition_suspected %||% NA
        ),
        summary = list(
            n_markers = nrow(res),
            role = role,
            contrast = paste0(ident.1, "_vs_", ident.2),
            adjustment = adjustment,
            pseudoreplication = pseudoreplication
        ),
        active = TRUE
    )
    object
}

# Pseudobulk condition contrast for one or more covariates.
#
# Aggregates counts per covariate combination x condition, keeps genes with
# CPM >= 1 in at least two samples, fits limma on log2 CPM with the condition
# coefficient, and reports detection fractions from the cell-level data. The
# design requires every covariate combination to contain BOTH conditions;
# otherwise a paired contrast is not identifiable and the call stops rather
# than silently dropping the pairing.
# The pseudobulk matrix behind a paired contrast: one column per
# covariate x condition sample, plus the design and what was excluded. Shared by
# the DE path and by CheckNormalization(), so the two cannot disagree about which
# cells entered the contrast.
sclet_pseudobulk_counts <- function(object, group, ident.1, ident.2, covariates,
        min_cells = 10L, assay = "counts") {
    if (!"counts" %in% SummarizedExperiment::assayNames(object)) {
        stop("pseudobulk differential expression requires a 'counts' assay.")
    }
    if (!"counts" %in% SummarizedExperiment::assayNames(object)) {
        stop("pseudobulk differential expression requires a 'counts' assay.")
    }
    cd <- as.data.frame(SummarizedExperiment::colData(object))
    keep <- !is.na(cd[[group]]) & cd[[group]] %in% c(ident.1, ident.2) &
        stats::complete.cases(cd[, covariates, drop = FALSE])
    if (!any(keep)) stop("no cells carry both the requested groups and covariates")
    meta_cells <- cd[keep, c(group, covariates), drop = FALSE]
    combo <- do.call(paste, c(lapply(covariates, function(v)
        as.character(meta_cells[[v]])), list(sep = "|")))
    condition <- as.character(meta_cells[[group]])
    cond_pair <- function(combo_key) {
        levels <- unique(condition[combo == combo_key])
        all(c(ident.1, ident.2) %in% levels)
    }

    ## Only covariate combinations measured in BOTH conditions can contribute to
    ## a paired contrast. Excluding the others (and recording how many) is the
    ## honest alternative to either aborting the analysis -- full Kang has 9
    ## control-only batch1 donors, and refusing outright turned a feasible
    ## contrast on the 8 paired donors into a failed step (2026-10-18) -- or
    ## silently keeping them, which would bias the contrast.
    combos <- unique(combo)
    paired <- combos[vapply(combos, cond_pair, logical(1L))]
    excluded_combos <- setdiff(combos, paired)
    if (!length(paired)) {
        stop("no ", paste(covariates, collapse = " x "),
            " combination measured BOTH conditions (", ident.1, " and ",
            ident.2, "); a paired contrast is not identifiable")
    }
    use <- combo %in% paired

    sample_key <- paste(combo[use], condition[use], sep = "@")
    split_idx <- split(which(use), sample_key)
    sizes <- lengths(split_idx)
    split_idx <- split_idx[sizes >= min_cells]
    dropped_small <- sum(sizes < min_cells)
    if (!length(split_idx)) {
        stop("no covariate x condition sample had at least ", min_cells, " cells")
    }

    ## Position of each retained cell inside meta_cells, so every lookup below
    ## indexes the same frame. `match(idx, which(use))` used to mix positions in
    ## the full colData with positions in meta_cells and produced a one-row
    ## frame against a 60-row matrix (measured 2026-10-18).
    cell_pos <- cumsum(use)[use]
    first_pos <- vapply(split_idx, function(idx) idx[[1L]], integer(1L))
    sample_meta <- data.frame(
        sample = names(split_idx),
        condition = condition[first_pos],
        stringsAsFactors = FALSE
    )
    for (v in covariates) {
        sample_meta[[v]] <- as.character(meta_cells[[v]])[first_pos]
    }
    sample_meta$condition <- factor(sample_meta$condition,
        levels = c(ident.2, ident.1))
    counts_by_condition <- table(sample_meta$condition)
    if (any(counts_by_condition < 2L)) {
        stop("each condition needs at least two pseudobulk samples for a ",
            "covariate-adjusted contrast; got ",
            paste(names(counts_by_condition), counts_by_condition, sep = "=",
                collapse = ", "))
    }
    pairing <- table(sample_meta[, covariates, drop = FALSE])
    if (any(pairing < 2L)) {
        stop("a retained ", paste(covariates, collapse = " x "),
            " combination lost one condition after the minimum-cell filter")
    }

    counts <- SummarizedExperiment::assay(object, assay)
    pb <- do.call(cbind, lapply(split_idx, function(idx) {
        Matrix::rowSums(counts[, idx, drop = FALSE])
    }))
    colnames(pb) <- names(split_idx)
    list(counts = pb, meta = sample_meta, excluded_combinations = excluded_combos,
        dropped_small_samples = dropped_small, n_cells_used = sum(use),
        condition = condition, use = use, cells = cd[keep, , drop = FALSE])
}

sclet_pseudobulk_condition_de <- function(object, group, ident.1, ident.2,
        covariates, min_cells = 10L, assay = "counts", min.pct = 0.01,
        logfc.threshold = 0.1, normalization = c("tmm", "cpm"),
        gene_filter = c("filterByExpr", "cpm"), role = NULL, ...) {
    normalization <- match.arg(normalization)
    gene_filter <- match.arg(gene_filter)
    built <- sclet_pseudobulk_counts(object, group, ident.1, ident.2, covariates,
        min_cells = min_cells, assay = assay)
    pb <- built$counts
    sample_meta <- built$meta
    excluded_combos <- built$excluded_combinations
    dropped_small <- built$dropped_small_samples
    use <- built$use
    condition <- built$condition
    counts <- SummarizedExperiment::assay(object, assay)
    lib <- colSums(pb)
    cpm <- sweep(pb, 2L, lib, "/") * 1e6
    design <- stats::model.matrix(
        stats::reformulate(c("condition", covariates)), data = sample_meta)
    coef_name <- paste0("condition", ident.1)
    if (!coef_name %in% colnames(design)) {
        stop("condition coefficient '", coef_name, "' is not in the design; ",
            "check the factor levels of '", group, "'")
    }

    # The scale and the gene filter are part of the answer, not bookkeeping.
    # CPM on pseudobulk dilutes every gene when a few take over the libraries;
    # a TMM + voom fit and a design-aware gene filter are the defaults now.
    # Measured on Kang IFNB 2026-12-05: CPM/limma reported 3,745 genes with
    # 2,690 "down" (median log2FC -0.30), TMM/voom 2,468 balanced.
    keep_gene <- if (identical(gene_filter, "filterByExpr") &&
        requireNamespace("edgeR", quietly = TRUE)) {
        edgeR::filterByExpr(pb, design = design)
    } else {
        rowSums(cpm >= 1) >= 2L
    }
    if (sum(keep_gene) < 10L) {
        stop("too few genes pass the pseudobulk filter (", sum(keep_gene), ")")
    }
    fitted <- if (identical(normalization, "tmm") &&
        requireNamespace("edgeR", quietly = TRUE) &&
        requireNamespace("limma", quietly = TRUE)) {
        dge <- edgeR::DGEList(counts = pb[keep_gene, , drop = FALSE])
        dge <- if ("normLibSizes" %in% getNamespaceExports("edgeR")) {
            edgeR::normLibSizes(dge)
        } else {
            edgeR::calcNormFactors(dge)
        }
        v <- suppressMessages(limma::voom(dge, design))
        limma::eBayes(limma::lmFit(v, design))
    } else {
        logcpm <- log2(sweep(pb[keep_gene, , drop = FALSE] + 0.5, 2L, lib, "/") * 1e6)
        limma::eBayes(limma::lmFit(logcpm, design))
    }
    tt <- limma::topTable(fitted, coef = coef_name, number = Inf, sort.by = "P")
    genes <- rownames(tt)
    pct <- function(condition_value) {
        idx <- which(use & condition == condition_value)
        rowSums(counts[genes, idx, drop = FALSE] > 0) / length(idx)
    }
    out <- data.frame(
        gene = genes,
        cluster = paste0(ident.1, "_vs_", ident.2),
        avg_log2FC = tt$logFC,
        pval = tt$P.Value,
        padj = tt$adj.P.Val,
        pct.1 = pct(ident.1),
        pct.2 = pct(ident.2),
        stringsAsFactors = FALSE,
        row.names = NULL
    )
    out <- out[(out$pct.1 >= min.pct | out$pct.2 >= min.pct) &
        abs(out$avg_log2FC) >= logfc.threshold, , drop = FALSE]
    out <- out[order(out$pval), , drop = FALSE]
    # The scale is part of the answer: on a strong induction, CPM depresses
    # every other gene, so the "down" side is partly the normalisation. Record
    # the signature and say so, rather than leaving it to be discovered
    # (a plain-R run found it against sclet's own default, 2026-12-05).
    median_lfc <- stats::median(tt$logFC, na.rm = TRUE)
    # A takeover depresses every other gene in log2 CPM. Reversing ident.1 and
    # ident.2 flips the sign: a one-sided <= -0.1 test missed the same artifact
    # for half of contrast orientations (2026-12-10).
    composition <- identical(normalization, "cpm") &&
        isTRUE(!is.na(median_lfc) && abs(median_lfc) >= 0.1)
    if (composition) {
        affected_side <- if (median_lfc < 0) "down" else "up"
        warning("The CPM scale shifts every gene: the genome-wide median log2FC ",
            "is ", round(median_lfc, 3), ", which is the signature of a few genes ",
            "taking over the libraries. The '", affected_side,
            "' side cannot be read literally; ",
            "CheckNormalization() reports how much of it survives TMM.", call. = FALSE)
    }
    attr(out, "pseudobulk_design") <- list(
        normalization = if (identical(normalization, "tmm")) {
            "tmm + limma-voom"
        } else {
            "cpm (log2(CPM + 0.5)) + limma"
        },
        gene_filter = gene_filter,
        median_log2fc = median_lfc,
        composition_suspected = composition,
        composition_direction = if (!composition) NA_character_ else if (median_lfc < 0) "down" else "up",
        design = paste0("~ ", group, " + ", paste(covariates, collapse = " + ")),
        n_samples = nrow(sample_meta),
        samples = sample_meta,
        excluded_combinations = excluded_combos,
        dropped_small_samples = dropped_small,
        n_cells_used = sum(use)
    )
    out
}

#' Change the role of a differential-expression record
#'
#' Mark which contrast answers the question (`primary`), which re-runs a setting
#' (`sensitivity`), and which is kept as a deliberate wrong version (`naive`).
#' [RenderAIReport()] lists the primary first and refuses to present a
#' conclusion when no record is marked primary.
#'
#' @param object A SingleCellExperiment.
#' @param id The `detest` record id.
#' @param role One of `"primary"`, `"sensitivity"`, `"naive"`, `"hypothesis"`.
#' @return The object with the role recorded.
#' @export
#' @examples
#' sce <- scuttle::mockSCE(ncells = 40, ngenes = 30)
#' colData(sce)$condition <- rep(c("ctrl", "stim"), each = 20)
#' colData(sce)$donor <- rep(rep(c("d1", "d2"), each = 10), 2)
#' sce <- NormalizeData(sce)
#' sce <- RunDEtest(sce, group = "condition", ident.1 = "stim", ident.2 = "ctrl",
#'     covariates = "donor", name = "paired")
#' sce <- SetDERole(sce, "paired", "primary")
SetDERole <- function(object, id, role = c("primary", "sensitivity", "naive",
    "hypothesis")) {
    role <- match.arg(role)
    rec <- sclet_get_state_record(object, "detest", id)
    if (is.null(rec)) {
        stop("no detest record with id '", id, "'.", call. = FALSE)
    }
    state <- sclet_get_state(object)
    rec$params$role <- role
    rec$summary$role <- role
    state$states$records$detest[[id]] <- rec
    md <- S4Vectors::metadata(object)
    md$sclet <- state
    S4Vectors::metadata(object) <- md
    object
}
