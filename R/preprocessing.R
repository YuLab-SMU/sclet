#' add QC metrics
#' 
#' @title QCMetrics
#' @param object a 'SingleCellExperiment' object
#' @return update object with two QC metrics ('nFeature_RNA' and 'nCount_RNA')
#' @export
#' @examples
#' sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
#' \dontrun{
#' # needs the 'scrapper' Suggests package
#' sce <- QCMetrics(sce)
#' head(colData(sce)$nCount_RNA)
#' }
QCMetrics <- function(object) {
    qc_metrics <- scrapper::computeRnaQcMetrics(
        SummarizedExperiment::assay(object, "counts"),
        subsets = list()
    )
    SummarizedExperiment::colData(object)$nFeature_RNA <- qc_metrics$detected
    SummarizedExperiment::colData(object)$nCount_RNA <- qc_metrics$sum
    return(object)
}

#' calculate percentage of genes that matched a pattern
#' 
#' @title PercentageFeatureSet
#' @param object a SingleCellExperiment object
#' @param pattern the pattern to search for
#' @param feature search pattern from feature of the object. If NULL, use the `rownames(object)`, otherwise, use `rowData(object)[[feature]]`
#' @return the percentage of each cell
#' @export
#' @examples
#' sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
#' pct <- PercentageFeatureSet(sce, pattern = "^Gene_000[1-5]$")
#' head(pct)
PercentageFeatureSet <- function(object, pattern = NULL, feature=NULL) {
    if (is.null(feature)) {
        features <- rownames(object)
    } else {
        features <- rowData(object)[[feature]]
    }

    has_pattern <- grep(pattern, features)
    counts_mat <- SummarizedExperiment::assay(object, "counts")
    total_counts <- MatrixGenerics::colSums(counts_mat)
    if (length(has_pattern) == 0) {
        return(rep(0, ncol(object)))
    }
    subset_counts <- MatrixGenerics::colSums(counts_mat[has_pattern, , drop = FALSE])
    percent <- (subset_counts / total_counts) * 100
    percent[is.na(percent)] <- 0
    return(percent)
}

#' normalize data
#' 
#' @title NormalizeData
#' @param object a SingleCellExperiment object
#' @param assay assay used as the normalization input. Defaults to `"counts"`.
#' @param scale.factor scale factor
#' @return a SingleCellExperiment object with 'logcounts' assay created/updated.
#' @importFrom SummarizedExperiment 'assay<-'
#' @importFrom yulab.utils get_fun_from_pkg
#' @importFrom SummarizedExperiment assay
#' @importFrom methods as
#' @export
#' @examples
#' sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
#' \dontrun{
#' # the DelayedArray-backed branch needs the 'DelayedArray' Suggests package
#' sce <- NormalizeData(sce)
#' SummarizedExperiment::assayNames(sce)
#' }
NormalizeData <- function(object, scale.factor = 10000, assay = "counts") {
    object <- sclet_ensure_gene_names(object)
    if (!assay %in% SummarizedExperiment::assayNames(object)) {
        stop(
            "Assay '", assay, "' not found in assays(object). ",
            "Supply an existing assay via `assay =`, e.g. `NormalizeData(object, assay = \"spliced\")`."
        )
    }
    libsize <- MatrixGenerics::colSums(SummarizedExperiment::assay(object, assay))
    # An empty cell gives libsize 0 -> size_factor 0 -> Inf/NaN logcounts,
    # which poisons PCA, clustering and DE without ever raising an error.
    # Keep such cells (they are real) and give them an all-zero log profile.
    zero_lib <- which(libsize == 0)
    if (length(zero_lib)) {
        warning("NormalizeData: ", length(zero_lib),
            " cell(s) have zero library size; their logcounts are all zero ",
            "rather than NaN.", call. = FALSE)
        libsize[zero_lib] <- 1
    }
    size_factors <- libsize / scale.factor
    prev_state <- sclet_get_state(object)
    counts_mat <- SummarizedExperiment::assay(object, assay)
    if (is.matrix(counts_mat) && !isS4(counts_mat)) {
        logcounts <- t(t(counts_mat) / size_factors)
    } else if (methods::is(counts_mat, "Matrix")) {
        logcounts <- counts_mat %*% Matrix::Diagonal(x = 1 / size_factors)
    } else {
        logcounts <- DelayedArray::sweep(
            DelayedArray::DelayedArray(counts_mat),
            MARGIN = 2L,
            STATS = size_factors,
            FUN = "/"
        )
    }
    logcounts <- log1p(logcounts)
    dimnames(logcounts) <- dimnames(object)
    SummarizedExperiment::assay(object, "logcounts") <- logcounts
    object <- sclet_restore_state(object, prev_state)
    object <- sclet_set_layer(object, name = assay, assay = assay, role = assay, active = FALSE)
    object <- sclet_set_layer(
        object,
        name = "logcounts",
        assay = "logcounts",
        role = "normalized",
        params = list(scale.factor = scale.factor)
    )
    object <- sclet_set_active_assay(object, "logcounts")
    object <- sclet_set_analysis_state(
        object = object,
        type = "preprocess",
        id = "normalize_logcounts",
        method = "scuttle::calculateCPM + log1p",
        inputs = list(
            assay = assay
        ),
        artifacts = list(
            assay = "logcounts"
        ),
        params = list(
            scale.factor = scale.factor
        ),
        summary = list(
            n_cells = ncol(object),
            n_features = nrow(object)
        )
    )
    object <- sclet_log_command(
        object,
        "NormalizeData",
        params = list(scale.factor = scale.factor, assay = assay)
    )
    
    return(object)
}

#' identify variable features
#' 
#' @title FindVariableFeatures
#' @param object a SingleCellExperiment object
#' @param n_features number of features to be selected as highly variable features
#' @param nfeatures Deprecated alias of `n_features`.
#' @param method one of 'scran' or 'scrapper'. The legacy value `'seurat'`
#'   is accepted for transition but is deprecated and redirected to `'scran'`.
#' @param ... additional parameters for variance modelling. For `method = "scran"`,
#'   they are passed to `scran::modelGeneVar()`. For `method = "scrapper"`,
#'   function-level arguments such as `block`, `num.threads`, `assay.type`,
#'   `include.per.block`, `more.var.args` and `more.choose.args` are supported;
#'   any remaining named arguments are forwarded into `more.var.args`.
#' @return an updated SingleCellExperiment object with identified highly variable features
#' @importFrom SingleCellExperiment counts
#' @importFrom SingleCellExperiment logcounts
#' @importFrom SummarizedExperiment 'rowData<-'
#' @importFrom stats loess
#' @importFrom scran modelGeneVar
#' @export
#' @examples
#' sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
#' sce <- NormalizeData(sce)
#' \dontrun{
#' # the 'scrapper' method needs the 'scrapper' Suggests package
#' sce <- FindVariableFeatures(sce, method = "scrapper", n_features = 20)
#' head(VariableFeatures(sce))
#' }
FindVariableFeatures <- function(object, n_features = 2000, method = "scran", ...,
                                 nfeatures = NULL) {
    n_features <- sclet_resolve_arg_alias(n_features, nfeatures,
        "nfeatures", "n_features", "FindVariableFeatures",
        missing(n_features), !missing(nfeatures))
    method <- match.arg(method, c("seurat", "scran", "scrapper"))
    if (identical(method, "seurat")) {
        warning(
            "'method = \"seurat\"' is deprecated in sclet and now redirects to 'scran'.",
            call. = FALSE
        )
        method <- "scran"
    }
    prev_state <- sclet_get_state(object)

    rn <- rownames(object)
    if (is.null(rn)) {
        rn <- as.character(seq_len(nrow(object)))
        rownames(object) <- rn
    }

    if (method == "scrapper") {
        if (!requireNamespace("scrapper", quietly = TRUE)) {
            warning("scrapper is not installed. Falling back to scran method.")
            hvf.info <- sclet_model_gene_var(object, ...)
            method <- "scran"
        } else {
            hvf.info <- sclet_choose_hvgs_scrapper(object, nfeatures = n_features, ...)
        }
    } else {
        hvf.info <- sclet_model_gene_var(object, ...)
    }

    hvf.info <- hvf.info[rn, , drop = FALSE]
    rd <- rowData(object)
    SummarizedExperiment::rowData(object) <- cbind(rd, hvf.info)
    object <- sclet_restore_state(object, prev_state)
    object <- sclet_set_hvg_state(
        object,
        nfeatures = n_features,
        method = method,
        hvgcols = names(hvf.info)
    )
    object <- sclet_log_command(
        object,
        "FindVariableFeatures",
        params = list(nfeatures = n_features, n_features = n_features, method = method)
    )

    return(object)
}


#' get variable features
#' 
#' @title VariableFeatures
#' @param object a SingleCellExperiment object
#' @param method one of 'scran' or 'scrapper'. The legacy value `'seurat'`
#'   remains available when requested explicitly for older objects, but default
#'   resolution prefers Bioconductor-native HVG metadata.
#' @param ... additional parameters for ranking the `method = "scran"` HVG table
#' @return highly variable features
#' @export
#' @examples
#' sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
#' sce <- NormalizeData(sce)
#' sce <- FindVariableFeatures(sce, method = "scran", n_features = 20)
#' head(VariableFeatures(sce))
VariableFeatures <- function(object, method = "scran", ...) {
    if (missing(method)) {
        method <- sclet_resolve_hvg_method(object)
    } else {
        method <- sclet_resolve_hvg_method(object, method = method, allow_legacy = TRUE)
    }
    if (is.null(method)) {
        stop(
            "No Bioconductor-native HVG statistics found. Re-run `FindVariableFeatures()` ",
            "with `method = \"scran\"` or `method = \"scrapper\"`, or request ",
            "`method = \"seurat\"` explicitly for legacy objects."
        )
    }

    nfeatures <- sclet_get_hvg_nfeatures(object)
    if (is.null(nfeatures)) {
        stop("You should run 'FindVariableFeatures' first.")
    }

    if (method == "scran") {
        # Pass rowData instead of object to avoid assay access issues 
        # when assays are missing (e.g. after BatchRemover)
        res <- choose_hvgs_by_variance(SummarizedExperiment::rowData(object), n = nfeatures, ...)
    } else if (method == "scrapper") {
        res <- getTopHVGs_scrapper(object, n = nfeatures)
    } else {
        res <- getTopHVGs_seurat(object, n=nfeatures)
    }

    return(res)
}

getTopHVGs_seurat <- function(object, n) {
    if (is(object, "SingleCellExperiment")) {
        d <- rowData(object)
        d <- d[rownames(d) %in% rownames(object), ]
    } else {
        d <- object
    }
    i <- order(d$variance.standardized, decreasing = TRUE)
    d <- d[i, ]
    res <- rownames(d)[1:n]
    return(res)
}

sclet_choose_hvgs_scrapper <- function(object, nfeatures, ...) {
    dots <- list(...)
    wrapper_args <- c("block", "num.threads", "more.var.args", "more.choose.args",
        "assay.type", "output.prefix", "include.per.block")
    direct <- dots[intersect(names(dots), wrapper_args)]
    passthrough <- dots[setdiff(names(dots), c(wrapper_args, "top"))]

    if (is.null(direct$more.var.args)) {
        direct$more.var.args <- list()
    }
    direct$more.var.args <- c(direct$more.var.args, passthrough)
    direct$top <- nfeatures

    choose_fun <- get_fun_from_pkg("scrapper", "chooseRnaHvgs.se")
    updated <- do.call(choose_fun, c(list(x = object), direct))
    info <- SummarizedExperiment::rowData(updated)

    output.prefix <- direct$output.prefix
    if (is.null(output.prefix)) {
        output.prefix <- ""
    }
    wanted <- paste0(output.prefix, c("means", "variances", "fitted", "residuals", "hvg", "per.block"))
    wanted <- intersect(wanted, colnames(info))
    if (!any(grepl("hvg$", wanted))) {
        stop("scrapper::chooseRnaHvgs.se() did not produce an HVG indicator column.")
    }

    info[, wanted, drop = FALSE]
}

choose_hvgs_by_variance <- function(stats, var.field = "bio", n = NULL, prop = NULL,
                                    var.threshold = 0, fdr.field = "FDR",
                                    fdr.threshold = NULL,
                                    row.names = !is.null(rownames(stats))) {
    survivors <- seq_len(nrow(stats))
    if (!is.null(fdr.threshold)) {
        fdr <- stats[[fdr.field]]
        keep <- !is.na(fdr) & fdr <= fdr.threshold
        survivors <- survivors[keep]
        stats <- stats[keep, , drop = FALSE]
    }
    if (!is.null(var.threshold)) {
        var <- stats[[var.field]]
        keep <- !is.na(var) & var > var.threshold
        survivors <- survivors[keep]
        stats <- stats[keep, , drop = FALSE]
    }
    o <- order(stats[[var.field]], decreasing = TRUE)
    if (!is.null(n) || !is.null(prop)) {
        n <- max(c(n, round(prop * nrow(stats))), na.rm = TRUE)
        o <- utils::head(o, n)
    }
    if (row.names) {
        return(rownames(stats)[o])
    }
    survivors[o]
}

sclet_find_hvg_column <- function(stats, suffix, hvg_cols = NULL) {
    if (is.null(hvg_cols) || !length(hvg_cols)) {
        hvg_cols <- colnames(stats)
    }
    matches <- hvg_cols[grepl(paste0(suffix, "$"), hvg_cols)]
    if (!length(matches)) {
        return("")
    }
    matches[[1]]
}

getTopHVGs_scrapper <- function(object, n) {
    if (is(object, "SingleCellExperiment")) {
        stats <- SummarizedExperiment::rowData(object)
        hvg_cols <- sclet_get_hvg_cols(object)
    } else {
        stats <- object
        hvg_cols <- colnames(stats)
    }
    hvg_col <- sclet_find_hvg_column(stats, "hvg", hvg_cols = hvg_cols)
    if (!nzchar(hvg_col)) {
        stop("scrapper HVG indicator column not found. Please run `FindVariableFeatures(method = \"scrapper\")` first.")
    }
    residual_col <- sclet_find_hvg_column(stats, "residuals", hvg_cols = hvg_cols)
    keep <- which(stats[[hvg_col]])
    if (!length(keep)) {
        return(character())
    }
    if (nzchar(residual_col)) {
        keep <- keep[order(stats[[residual_col]][keep], decreasing = TRUE)]
    }
    rownames(stats)[utils::head(keep, n)]
}

#' @importFrom utils getFromNamespace
sclet_fit_trend_var <- function(means, vars, min.mean = 0.1, parametric = TRUE,
                                lowess = TRUE, density.weights = TRUE,
                                nls.args = list(), ...) {
    inverse_density_weights <- getFromNamespace(".inverse_density_weights", "scran")
    setup_nls_args <- getFromNamespace(".setup_nls_args", "scran")
    correct_logged_expectation <- getFromNamespace(".correct_logged_expectation", "scran")
    weighted_lowess <- getFromNamespace("weightedLowess", "limma")

    is.okay <- !is.na(vars) & vars > 1e-08 & means >= min.mean
    v <- vars[is.okay]
    m <- means[is.okay]

    if (density.weights) {
        w <- inverse_density_weights(m, adjust = 1)
    } else {
        w <- rep(1, length(m))
    }

    if (length(v) < 2L) {
        stop("need at least 2 points for non-parametric curve fitting")
    }

    to.fit <- log(v)
    left.edge <- min(m)
    param_fun <- function(x) {
        pmin(1, x / left.edge)
    }

    if (parametric) {
        if (length(v) <= 3L) {
            stop("need at least 4 points for non-linear curve fitting")
        }

        nls.args <- setup_nls_args(nls.args, start.args = list(vars = v, means = m))
        nls.args$formula <- v ~ (exp(A) * m)/(m^(1 + exp(N)) + exp(B))
        nls.args$weights <- w
        nls.args$control$warnOnly <- FALSE

        init.fit <- try(do.call(stats::nls, nls.args), silent = TRUE)
        if (is(init.fit, "try-error")) {
            aest <- exp(nls.args$start$A)
            best <- exp(nls.args$start$B)
            nest <- exp(nls.args$start$N) + 1
            param_fun <- function(x) {
                aest * x / (x^nest + best)
            }
            to.fit <- to.fit - log(param_fun(m))
        } else {
            to.fit <- to.fit - log(stats::fitted(init.fit))
            param_fun <- function(x) {
                stats::predict(init.fit, data.frame(m = x))
            }
        }
    } else if (!lowess) {
        stop("at least one of 'lowess' or 'parametric' must be 'TRUE'")
    }

    if (lowess) {
        lfit <- weighted_lowess(m, to.fit, weights = w, ...)
        lowess_fun <- stats::approxfun(m, lfit$fitted, rule = 2)
        unscaled_fun <- function(x) {
            exp(lowess_fun(x)) * param_fun(x)
        }
    } else {
        unscaled_fun <- param_fun
    }

    correct_logged_expectation(m, v, w, unscaled_fun)
}

sclet_combine_blocks <- function(blocks, ave.fields, pval.field, method,
                                 geometric, equiweight, weights, valid) {
    combine_parallel_pvalues <- getFromNamespace("combineParallelPValues", "metapod")

    if (length(blocks) == 1L) {
        return(blocks[[1]])
    }

    rn <- unique(lapply(blocks, rownames))
    if (length(rn) != 1L) {
        stop("gene identities should be the same")
    }

    if (equiweight) {
        weights <- rep(1, length(blocks))
    } else if (is.null(weights)) {
        stop("'weights' must be specified if 'equiweight=FALSE'")
    }

    original <- blocks
    if (length(unique(vapply(original, nrow, 0L))) != 1L) {
        stop("not all 'blocks' have the same number of rows")
    }
    if (!any(valid)) {
        stop("no entry of 'blocks' has positive weights")
    }

    blocks <- blocks[valid]
    weights <- weights[valid]
    combined <- list()

    for (field in ave.fields) {
        extracted <- lapply(blocks, "[[", i = field)
        if (geometric) {
            extracted <- lapply(extracted, log)
        }
        extracted <- mapply(
            "*",
            extracted,
            weights,
            SIMPLIFY = FALSE,
            USE.NAMES = FALSE
        )
        averaged <- Reduce("+", extracted) / sum(weights)
        if (geometric) {
            averaged <- exp(averaged)
        }
        combined[[field]] <- averaged
    }

    extracted <- lapply(blocks, "[[", i = pval.field)
    if (identical(method, "z")) {
        method <- "stouffer"
    } else if (identical(method, "holm-middle")) {
        method <- "holm-min"
    }

    combined$p.value <- combine_parallel_pvalues(
        extracted,
        method = method,
        weights = weights
    )$p.value
    combined$FDR <- stats::p.adjust(combined$p.value, method = "BH")

    output <- S4Vectors::DataFrame(combined, row.names = rn[[1]])
    S4Vectors::metadata(output)$per.block <- original
    output
}

sclet_combine_blocked_statistics <- function(collected, method, equiweight, ncells,
                                             geometric = FALSE,
                                             fields = c("mean", "total", "tech", "bio"),
                                             pval = "p.value") {
    sclet_combine_blocks(
        collected,
        method = method,
        equiweight = equiweight,
        weights = ncells,
        valid = ncells >= 2L,
        geometric = geometric,
        ave.fields = fields,
        pval.field = pval
    )
}

sclet_combine_var <- function(..., method = "fisher", pval.field = "p.value",
                              other.fields = NULL, equiweight = TRUE,
                              ncells = NULL) {
    unpack_lists <- getFromNamespace(".unpackLists", "scuttle")
    find_other_fields <- getFromNamespace(".find_other_fields", "scran")

    collected <- unpack_lists(...)
    if (is.null(ncells)) {
        ncells <- rep(10L, length(collected))
    }
    if (is.null(other.fields)) {
        other.fields <- find_other_fields(collected, c(pval.field, "FDR"))
    }

    sclet_combine_blocked_statistics(
        collected,
        method = method,
        equiweight = equiweight,
        ncells = ncells,
        geometric = FALSE,
        fields = other.fields,
        pval = pval.field
    )
}

sclet_subset2index <- function(subset.row, x) {
    if (is.null(subset.row)) {
        return(seq_len(nrow(x)))
    }
    if (is.logical(subset.row)) {
        if (length(subset.row) != nrow(x)) {
            stop("logical 'subset.row' should have length equal to nrow(x)")
        }
        return(which(subset.row))
    }
    if (is.numeric(subset.row)) {
        return(as.integer(subset.row))
    }
    if (is.character(subset.row)) {
        rn <- rownames(x)
        if (is.null(rn)) {
            stop("cannot resolve character 'subset.row' without rownames")
        }
        idx <- match(subset.row, rn)
        if (anyNA(idx)) {
            stop("some entries of 'subset.row' are not present in rownames(x)")
        }
        return(idx)
    }
    stop("unsupported 'subset.row' type")
}

sclet_muffle_known_warnings <- function(expr, patterns) {
    withCallingHandlers(
        expr,
        warning = function(w) {
            msg <- conditionMessage(w)
            if (any(vapply(patterns, grepl, logical(1), x = msg, fixed = TRUE))) {
                invokeRestart("muffleWarning")
            }
        }
    )
}

sclet_decompose_log_exprs <- function(x.means, x.vars, fit.means, fit.vars,
                                      ncells, ...) {
    dummy_trend_fit <- getFromNamespace("dummy.trend.fit", "scran")

    collected <- vector("list", ncol(x.means))
    for (i in seq_along(collected)) {
        fm <- fit.means[, i]
        fv <- fit.vars[, i]
        if (ncells[i] >= 2L) {
            fit <- sclet_fit_trend_var(fm, fv, ...)
        } else {
            fit <- dummy_trend_fit
        }

        xm <- unname(x.means[, i])
        xv <- unname(x.vars[, i])
        output <- S4Vectors::DataFrame(mean = xm, total = xv, tech = fit$trend(xm))
        output$bio <- output$total - output$tech
        output$p.value <- stats::pnorm(
            output$bio / output$tech,
            sd = fit$std.dev,
            lower.tail = FALSE
        )
        output$FDR <- stats::p.adjust(output$p.value, method = "BH")
        rownames(output) <- rownames(x.means)
        S4Vectors::metadata(output) <- c(list(mean = fm, var = fv), fit)
        collected[[i]] <- output
    }

    names(collected) <- colnames(x.means)
    collected
}

sclet_model_gene_var <- function(object, ..., assay.type = "logcounts",
                                 block = NULL, design = NULL,
                                 subset.row = NULL, subset.fit = NULL,
                                 equiweight = TRUE, method = "fisher",
                                 BPPARAM = NULL) {
    compute_mean_var <- getFromNamespace(".compute_mean_var", "scran")
    compute_blocked_stats_none <- getFromNamespace("compute_blocked_stats_none", "scran")
    compute_residual_stats_none <- getFromNamespace("compute_residual_stats_none", "scran")

    if (is.null(BPPARAM)) {
        BPPARAM <- getFromNamespace("SerialParam", "BiocParallel")()
    }

    mat <- SummarizedExperiment::assay(object, i = assay.type)
    dots <- list(...)

    compute_stats <- function(selected_rows) {
        do.call(
            compute_mean_var,
            c(
                list(
                    x = mat,
                    block = block,
                    design = design,
                    subset.row = selected_rows,
                    block.FUN = compute_blocked_stats_none,
                    residual.FUN = compute_residual_stats_none,
                    BPPARAM = BPPARAM
                ),
                dots
            )
        )
    }

    x.stats <- tryCatch(
        compute_stats(subset.row),
        error = function(e) {
            if (!grepl("no residual d\\.f\\.", conditionMessage(e))) {
                stop(e)
            }

            warning(
                "scran variance modelling failed for this dataset; falling back to simple logcounts variance ranking.",
                call. = FALSE
            )

            idx <- sclet_subset2index(subset.row, mat)
            submat <- mat[idx, , drop = FALSE]
            means <- sclet_matrix_rowMeans(submat)
            vars <- MatrixGenerics::rowVars(submat, center = means)
            out <- S4Vectors::DataFrame(
                mean = means,
                total = vars,
                tech = NA_real_,
                bio = vars,
                p.value = NA_real_,
                FDR = NA_real_
            )
            rownames(out) <- rownames(mat)[idx]
            return(out)
        }
    )
    if (inherits(x.stats, "DFrame")) {
        return(x.stats)
    }
    if (is.null(subset.fit)) {
        fit.stats <- x.stats
    } else {
        fit.stats <- compute_stats(subset.fit)
    }

    collected <- do.call(
        sclet_decompose_log_exprs,
        c(
            list(
                x.means = x.stats$means,
                x.vars = x.stats$vars,
                fit.means = fit.stats$means,
                fit.vars = fit.stats$vars,
                ncells = x.stats$ncells
            ),
            dots
        )
    )

    output <- sclet_combine_blocked_statistics(
        collected,
        method = method,
        equiweight = equiweight,
        ncells = x.stats$ncells
    )

    rownames(output) <- rownames(mat)[sclet_subset2index(subset.row, mat)]
    output
}

#' scale data
#' 
#' @title ScaleData
#' @param object a SingleCellExperiment object
#' @param features selected features to be scaled, default is all features
#' @param assay selected assay to be scaled
#' @return an updated SingleCellExperiment object with 'scaled' assay
#' @export
#' @importFrom stats sd
#' @examples
#' sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
#' sce <- NormalizeData(sce)
#' sce <- ScaleData(sce)
#' SummarizedExperiment::assayNames(sce)
ScaleData <- function(object, features = NULL, assay = "logcounts") {
    prev_state <- sclet_get_state(object)
    if (is.null(features)) {
        # all genes
        features <- rownames(object)
    } 

    # For DelayedArray, we must avoid densifying the matrix.
    # scater::logNormCounts already provides logcounts.
    # Standard scaling (subtract mean, divide sd) on sparse/HDF5 matrix results in a DENSE matrix.
    # This is bad for memory.
    # However, 'scaled' slot in Seurat is typically dense. 
    # If we want to support big data, we should use DelayedMatrix to represent the scaled matrix lazily.
    
    mat <- assay(object, assay)[features, , drop=FALSE]
    
    # Calculate row means and sds efficiently
    # DelayedMatrixStats or MatrixGenerics should be used
    if (is(mat, "DelayedMatrix")) {
        # DelayedArray logic
        rm <- MatrixGenerics::rowMeans(mat)
        # DelayedMatrixStats::rowSds is used explicitly: MatrixGenerics::rowSds is
        # ambiguous (SparseArray / matrixStats / DelayedMatrixStats) and, when the
        # `conflicted` package is loaded, its masking can break the generic's
        # method lookup for DelayedMatrix objects.
        rs <- DelayedMatrixStats::rowSds(mat)
    } else {
        # In-memory logic (could be sparse or dense)
        if (is(mat, "dgCMatrix")) {
             rm <- sclet_matrix_rowMeans(mat)
             # Row-wise sd for a sparse matrix. The previous code used
             # `sd(as.numeric(mat))` -- a SINGLE scalar over the whole
             # flattened matrix -- so every row was divided by the same
             # global sd and the "scaled" layer was scaled by nothing
             # row-specific. Uncovered until the row-splice fix let this
             # branch finish at all: the first correct run showed scaled
             # row sds of 2.25 against a true 1.90. Sparse row variance via
             # E[x^2] - E[x]^2, only touching nonzeros, matches
             # matrixStats::rowSds on the densified rows.
             n_cells <- ncol(mat)
             ex2 <- Matrix::rowSums(mat^2) / n_cells
             rs <- sqrt(pmax(ex2 - rm^2, 0) * n_cells / (n_cells - 1L))
        } else {
             rm <- rowMeans(mat)
             rs <- apply(mat, 1, stats::sd)
        }
    }
    
    rs[rs == 0] <- 0.01
    
    # Create a DelayedMatrix that represents the scaled data
    # (mat - rm) / rs
    # In DelayedArray, we can do arithmetic directly.
    
    if (is(mat, "DelayedMatrix")) {
        # This creates a DelayedMatrix (lazy evaluation)
        # We need to broadcast the subtraction and division.
        # DelayedArray supports standard broadcasting for vector-matrix ops if dimensions match?
        # Usually it matches on columns? No, R matrices match on columns (recycling).
        # mat is genes x cells. rm is genes.
        # (mat - rm) needs rm to be repeated for each cell.
        
        # DelayedArray arithmetic:
        # We can use sweep-like operations or just rely on broadcasting if implemented correctly.
        # Alternatively, create a DelayedMatrix backend.
        
        scaled <- (mat - rm) / rs
        
    } else {
        # For memory matrices, we might still want to return a DelayedMatrix if it's too big?
        # But if it's in memory, maybe just compute it.
        # NOTE: Seurat ScaleData forces dense. 
        # Here we try to keep it compatible but lazy if possible.
        
        # If the user explicitly wants HDF5/BigData, they should have used Read10X(backend="HDF5").
        # So here, if input is DelayedMatrix, output is DelayedMatrix.
        # If input is memory, output is memory (dense, as scaling destroys sparsity).
        
        scaled <- (mat - rm) / rs
    }
    
    if (length(features) == nrow(object)) {
        scaled_assay <- scaled
    } else {
        # Splice the scaled rows into a copy of the source matrix. The
        # previous implementation did `sparse[features, ] <- scaled`, and a
        # row-subset assignment on a dgCMatrix with a dense block is
        # pathological: each assignment re-compresses the whole matrix, so a
        # 2000-row HVG subset on a 32738 x 2700 object burned >20 minutes of
        # pure CPU with no I/O -- the "spin" behind three lost benchmark runs
        # (2026-10-14/16/17), every one of them a model-written plan carrying
        # features = the HVG reference. Rebuilding through rbind of two
        # sparse matrices (unscaled rows kept, scaled rows as sparse) is
        # linear in nonzeros and finishes in seconds.
        source_mat <- SummarizedExperiment::assay(object, assay)
        if (is(source_mat, "dgCMatrix") && !is(scaled, "dgCMatrix")) {
            scaled_sparse <- Matrix::Matrix(as.matrix(scaled),
                sparse = TRUE)
        } else {
            scaled_sparse <- scaled
        }
        all_rows <- rownames(source_mat)
        in_features <- all_rows %in% features
        scaled_assay <- if (all(in_features)) {
            scaled_sparse
        } else {
            keep_rows <- all_rows[!in_features]
            unscaled <- source_mat[keep_rows, , drop = FALSE]
            full <- Matrix::rbind2(unscaled, scaled_sparse)
            # rbind2 put the kept rows first; restore the original order.
            full[match(all_rows, c(keep_rows, features)), , drop = FALSE]
        }
    }
    SummarizedExperiment::assay(object, "scaled") <- scaled_assay
    object <- sclet_restore_state(object, prev_state)
    object <- sclet_set_layer(object, name = assay, assay = assay, role = assay, active = FALSE)
    object <- sclet_set_layer(
        object,
        name = "scaled",
        assay = "scaled",
        role = "scaled",
        params = list(
            source = assay,
            features = features
        )
    )
    object <- sclet_set_active_assay(object, "scaled")
    object <- sclet_log_command(
        object,
        "ScaleData",
        params = list(
            features = features,
            assay = assay
        )
    )
    return(object)
}

# A real object can arrive with empty row names and the symbols in rowData: the
# 10x Visium fixtures and several published objects do exactly that, and every
# step that keys on gene names then fails somewhere unrelated (2026-12-06).
sclet_ensure_gene_names <- function(object) {
    genes <- rownames(object)
    if (!is.null(genes) && length(genes) && any(nzchar(genes))) {
        return(object)
    }
    rd <- SummarizedExperiment::rowData(object)
    candidates <- intersect(c("gene_name", "symbol", "Symbol", "gene_symbol",
        "SYMBOL", "gene_names"), colnames(rd))
    if (!length(candidates)) {
        # An object without names can still be normalised; only steps that key on
        # gene names need them, and each of those says so in its own terms.
        return(object)
    }
    symbols <- as.character(rd[[candidates[[1L]]]])
    keep <- !is.na(symbols) & nzchar(symbols)
    if (!any(keep)) {
        return(object)
    }
    rownames(object) <- make.unique(ifelse(keep, symbols, paste0("gene_", seq_along(symbols))))
    object
}

## Resolve plotted features against the row names, falling back to the symbol
## columns of rowData. An object read with Ensembl row names (`Read10X()` on a
## 10X matrix, or a cached PBMC object) keeps symbols in rowData, so
## `FeatureDimPlot(sce, "CD3D")` found nothing and ggsc returned NULL, which
## surfaced as "'data' must be of a vector type, was 'NULL'" -- an error that
## names neither the gene nor the object (measured 2026-12-15 on pbmc3k).
sclet_resolve_features <- function(object, features) {
    features <- as.character(features)
    genes <- rownames(object)
    missing <- setdiff(features, genes)
    if (!length(missing)) {
        return(features)
    }
    rd <- SummarizedExperiment::rowData(object)
    candidates <- intersect(c("gene_name", "symbol", "Symbol", "gene_symbol",
        "SYMBOL", "gene_names"), colnames(rd))
    for (column in candidates) {
        values <- as.character(rd[[column]])
        hit <- match(missing, values)
        if (all(!is.na(hit))) {
            features[match(missing, features)] <- genes[hit]
            return(features)
        }
    }
    stop("Feature(s) not found in row names: ", paste(missing, collapse = ", "),
        if (length(candidates)) {
            paste0(". They are also absent from rowData column(s) ",
                paste(candidates, collapse = ", "), ".")
        } else {
            paste0(". The object has no symbol column in rowData; pass row names ",
                "such as ", paste(utils::head(genes, 2L), collapse = ", "), ".")
        },
        call. = FALSE)
}
