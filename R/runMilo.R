# Translate a level-based contrast into the coefficient names limma needs.
#
# The action's own error message and the skill tell the caller to write
# "stim - ctrl" (condition levels). That string is then handed to
# miloR::testNhoods(), which parses it against the design matrix's coefficient
# names -- and with the design RunMilo builds (`~ 0 + condition + covariates`)
# those coefficients are `conditionctrl`, `conditionstim`, ... so the documented
# form failed at execution with `object 'stim' not found` (measured on Kang,
# 2026-10-20). The vocabulary the caller sees is condition levels, so the
# translation lives here, once, next to the design that decides it. A contrast
# already written in coefficient names is left untouched.
sclet_milo_translate_contrast <- function(contrast, condition_levels, condition_col) {
    if (!is.character(contrast) || length(contrast) != 1L || is.na(contrast)) {
        return(contrast)
    }
    parts <- trimws(strsplit(contrast, "\\s*-\\s*")[[1L]])
    if (length(parts) != 2L) {
        return(contrast)
    }
    levels <- as.character(condition_levels)
    if (!all(parts %in% levels)) {
        # Not level names -- assume the caller already wrote coefficients.
        return(contrast)
    }
    paste0(condition_col, parts[[1L]], " - ", condition_col, parts[[2L]])
}

#' Run Milo Differential Abundance Analysis
#'
#' @param sce A SingleCellExperiment object containing single-cell data. Must have PCA in \code{reducedDims}.
#' @param sample_col The column name in \code{colData(sce)} that indicates the sample label.
#' @param condition_col The column name in \code{colData(sce)} that indicates the experimental condition to test.
#' @param covariates Optional character vector of additional columns as covariates in \code{colData(sce)}.
#' @param contrasts Character vector of contrast expressions. With `glmm = FALSE`
#'   the level form (`"treat2 - treat1"`) is translated to the model's
#'   coefficient names. With `glmm = TRUE` the design has an intercept, so name
#'   the coefficient itself (`"Treatmenttreat2"`, i.e. `paste0(condition_col,
#'   level)`): the level form asks for a `Treatmenttreat1` column the GLMM design
#'   does not have, and miloR stops with `solve(): solution not found`.
#' @param k1 Number of neighbors used in \code{buildGraph()}, default = 10.
#' @param k2 Number of neighbors used in \code{makeNhoods()}, default = 10.
#' @param d1 Number of PCA dimensions used in \code{buildGraph()}, default = 30.
#' @param d2 Number of PCA dimensions used in \code{makeNhoods()}, default = 30.
#' @param d3 Number of PCA dimensions used in \code{calcNhoodDistance()}, default = 30.
#' @param prop Proportion of cells to sample as neighborhood centers, default = 0.1.
#' @param overlap Integer, minimum percentage of overlap between neighbourhoods to draw an edge. Default = 1.
#' @param per_contrast Logical; test contrasts separately (\code{TRUE}) or jointly (\code{FALSE}).
#' @param is_refined Logical; whether to apply refinement algorithm when sampling neighborhoods.
#' @param refinement_scheme Refinement scheme passed to \code{makeNhoods}.
#' @param adjustment Method for multiple testing correction within neighborhoods.
#' @param glmm Logical; use NB-GLMM with a random intercept.
#' @param random_effect Character; column in colData(sce) for the random intercept (GLMM only).
#' @param glmm_solver Solver for GLMM variance components: "Fisher", "HE", or "HE-NNLS".
#' @param REML Logical; restricted ML for GLMM variance components (GLMM only).
#' @param max.iters Integer; maximum iterations for GLMM fitting.
#' @param fail.on.error Logical; GLMM continues on errors if FALSE.
#' @param BPPARAM BiocParallel param for fitting.
#' @param seed Random seed for the graph and the neighbourhood sampling. It does
#'   not make the GLMM fit reproducible: miloR starts its solver from random
#'   values and its Fisher step falls back to NNLS on a knife edge, so re-running
#'   `glmm = TRUE` inside a session gives slightly different `logFC` and
#'   `PValue`. Two fresh processes agreed bit for bit only at a fixed OpenMP
#'   thread count (`OMP_NUM_THREADS = 1`) in the runs measured -- a reduced
#'   version of the book's Milo chunk and a synthetic fixture; the full-size
#'   chunk was not re-run at one thread. The neighbourhoods and the nhood counts
#'   reproduce on every run.
#' @param name milo record id. Defaults to `"milo"`.
#' @param ... Additional arguments passed to underlying miloR functions.
#'
#' @return A list with:
#' \item{sce}{Input \code{SingleCellExperiment} with DA results stored in metadata.}
#' \item{milo}{Milo object with graph, neighborhoods, and DA results.}
#' \item{da_results}{Data.frame of DA testing results.}
#'
#' @importFrom SingleCellExperiment 'reducedDim<-'
#' @export
#' @examples
#' sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
#' SummarizedExperiment::colData(sce)$sample <- rep(c("s1", "s2"), each = 10)
#' \dontrun{
#' # needs the miloR package
#' res <- RunMilo(sce, sample_col = "sample", condition_col = "Treatment",
#'                contrasts = "treat2 - treat1")
#' }
RunMilo <- function(
    sce,
    sample_col,
    condition_col,
    covariates = NULL,
    contrasts = NULL,
    k1 = 10,
    k2 = 10,
    d1 = 30,
    d2 = 30,
    d3 = 30,
    prop = 0.1,
    overlap = 1,
    per_contrast = TRUE,
    is_refined = TRUE,
    refinement_scheme = "graph",
    adjustment = "BH",
    glmm = FALSE,
    random_effect = NULL,
    glmm_solver = "Fisher",
    REML = TRUE,
    max.iters = 50,
    fail.on.error = FALSE,
    BPPARAM = NULL,
    seed = 2025,
    name = "milo",
    ...
) {
    if (!requireNamespace("miloR", quietly = TRUE)) {
        stop("Package 'miloR' is needed for this function to work. Please install it.")
    }

    if (!is(sce, "SingleCellExperiment")) {
        stop("The input must be a SingleCellExperiment object.")
    }

    saved_rng <- sclet_save_rng()
    on.exit(sclet_restore_rng(saved_rng), add = TRUE)
    set.seed(seed)

    if (!("PCA" %in% reducedDimNames(sce))) stop("PCA not found in reducedDims(sce).")
    if (!(sample_col %in% colnames(colData(sce)))) stop("`sample_col` not found in colData(sce).")
    if (!(condition_col %in% colnames(colData(sce)))) stop("`condition_col` not found in colData(sce).")

    if (!is.null(covariates) && length(covariates) > 0) {
        miss <- setdiff(covariates, colnames(colData(sce)))
        if (length(miss) > 0) stop("`covariates` not found in colData(sce): ", paste(miss, collapse = ", "))
    }

    if (is.null(contrasts) || length(contrasts) == 0) {
        stop("A valid contrasts vector should be supplied, e.g. 'ConditionB - ConditionA'.")
    }

    if (glmm) {
        if (is.null(random_effect)) stop("For GLMM, `random_effect` must be provided.")
        if (!(random_effect %in% colnames(colData(sce)))) stop("`random_effect` not found in colData(sce).")
    }

    milo <- miloR::Milo(sce)
    if ("UMAP" %in% reducedDimNames(sce)) {
        reducedDim(milo, "UMAP") <- reducedDim(sce, "UMAP")
    }

    milo <- miloR::buildGraph(milo, k = k1, d = d1, ...)
    milo <- miloR::makeNhoods(
        milo,
        prop = prop,
        k = k2,
        d = d2,
        refined = is_refined,
        refinement_scheme = refinement_scheme,
        ...
    )

    milo <- miloR::countCells(milo, meta.data = data.frame(colData(milo)), samples = sample_col, ...)
    milo <- miloR::calcNhoodDistance(milo, d = d3, ...)
    milo <- miloR::buildNhoodGraph(milo, overlap = overlap, ...)

    need_cols <- unique(c(sample_col, condition_col, covariates, if (glmm) random_effect))
    design_df <- data.frame(colData(milo))[, need_cols, drop = FALSE]

    by_sample <- split(design_df, design_df[[sample_col]])
    var_ok <- vapply(by_sample, function(x) {
        cols <- setdiff(colnames(x), sample_col)
        all(vapply(cols, function(colnm) {
            length(unique(x[[colnm]])) == 1
        }, logical(1)))
    }, logical(1))
    if (!all(var_ok)) {
        bad <- names(var_ok)[!var_ok]
        stop("Non-unique condition/covariates within sample: ", paste(bad, collapse = ", "))
    }

    design_df <- design_df[!duplicated(design_df[[sample_col]]), , drop = FALSE]
    rownames(design_df) <- design_df[[sample_col]]
    design_df <- design_df[colnames(miloR::nhoodCounts(milo)), , drop = FALSE]

    design_df[[condition_col]] <- droplevels(factor(design_df[[condition_col]]))
    if (glmm) design_df[[random_effect]] <- droplevels(factor(design_df[[random_effect]]))

    if (!is.null(covariates) && length(covariates) > 0) {
        for (cv in covariates) {
            if (is.character(design_df[[cv]]) || is.logical(design_df[[cv]])) {
                design_df[[cv]] <- factor(design_df[[cv]])
            }
        }
    }

    # The caller writes condition levels ("stim - ctrl"); the model needs
    # coefficient names. Translate here, where the design is known.
    contrasts_model <- vapply(contrasts, function(ct) {
        sclet_milo_translate_contrast(ct, design_df[[condition_col]], condition_col)
    }, character(1L))
    contrasts_model <- unname(contrasts_model)

    if (!glmm) {
        rhs <- c(paste0("0 + ", condition_col), covariates)
        fml <- stats::as.formula(paste("~", paste(rhs, collapse = " + ")))
    } else {
        rhs <- c(condition_col, covariates, paste0("(1|", random_effect, ")"))
        fml <- stats::as.formula(paste("~", paste(rhs, collapse = " + ")))
    }

    test_args <- list(
        x = milo,
        design = fml,
        design.df = design_df,
        fdr.weighting = "graph-overlap",
        norm.method = "TMM",
        ...
    )
    if (!is.null(BPPARAM)) test_args$BPPARAM <- BPPARAM
    if (glmm) {
        test_args$glmm.solver <- glmm_solver
        test_args$REML <- REML
        test_args$max.iters <- max.iters
        test_args$fail.on.error <- fail.on.error
        test_args$force <- TRUE # Override the small N warning
    }

    milo_started <- sclet_progress_start("testing Milo neighbourhoods",
        paste0(length(contrasts_model), " contrast(s); glmm = ", isTRUE(glmm)))
    if (!per_contrast) {
        test_args$model.contrasts <- contrasts_model
        da_results <- do.call(miloR::testNhoods, test_args)
    } else {
        res_list <- lapply(contrasts_model, function(ct) {
            test_args$model.contrasts <- ct
            r <- do.call(miloR::testNhoods, test_args)
            r$contrast <- ct
            r
        })
        da_results <- do.call(rbind, res_list)

        if ("PValue" %in% colnames(da_results)) {
            da_results$PValue_adj_withinNhood <- ave(
                da_results$PValue,
                da_results$Nhood,
                FUN = function(x) stats::p.adjust(x, method = adjustment)
            )
        }
    }
    sclet_progress("Milo testing finished", name, milo_started)

    sce <- sclet_set_analysis(
        sce,
        "milo",
        list(
            id = name,
            da_results = da_results,
            design_df = design_df,
            formula = deparse(fml),
            contrasts = contrasts,
            contrasts_model = contrasts_model,
            params = list(
                k1 = k1,
                k2 = k2,
                d1 = d1,
                d2 = d2,
                d3 = d3,
                prop = prop,
                overlap = overlap,
                is_refined = is_refined,
                seed = seed,
                glmm = glmm,
                random_effect = random_effect,
                glmm_solver = glmm_solver,
                REML = REML,
                max.iters = max.iters,
                fail.on.error = fail.on.error
            )
        )
    )
    sce <- sclet_set_analysis_state(
        object = sce,
        type = "milo",
        id = name,
        method = "miloR",
        inputs = list(
            reduction = "PCA",
            sample_col = sample_col,
            condition_col = condition_col,
            covariates = covariates
        ),
        artifacts = list(
            analysis_key = "milo",
            da_results = da_results,
            design_df = design_df,
            formula = deparse(fml),
            contrasts = contrasts,
            # The contrasts as the model needs them (coefficient names). The
            # sample-level code (RunSampleEmbeddingStability()) re-tests with
            # exactly these, and reads them from this record rather than from
            # the legacy `analyses` slot.
            contrasts_model = contrasts_model,
            # The neighbourhood x sample counts are kept so that downstream
            # sample-level work (RunSampleEmbedding(), and the AI action that
            # calls it) does not need the Milo object itself in hand -- the
            # graph is what is expensive to rebuild, and this matrix is the
            # only part of it a sample-level embedding reads. Sparse: a
            # neighbourhood x sample table is mostly empty.
            nhood_counts = methods::as(miloR::nhoodCounts(milo), "CsparseMatrix")
        ),
        params = list(
            k1 = k1,
            k2 = k2,
            d1 = d1,
            d2 = d2,
            d3 = d3,
            prop = prop,
            overlap = overlap,
            per_contrast = per_contrast,
            is_refined = is_refined,
            refinement_scheme = refinement_scheme,
            adjustment = adjustment,
            glmm = glmm,
            random_effect = random_effect,
            glmm_solver = glmm_solver,
            REML = REML,
            max.iters = max.iters,
            fail.on.error = fail.on.error,
            seed = seed
        ),
        summary = list(
            n_nhood_results = nrow(da_results),
            n_samples = nrow(design_df)
        ),
        active = TRUE
    )
    sce <- sclet_log_command(
        sce,
        "RunMilo",
        params = list(
            sample_col = sample_col,
            condition_col = condition_col,
            contrasts = contrasts,
            contrasts_model = contrasts_model,
            glmm = glmm,
            seed = seed,
            name = name
        ),
        outputs = list(
            analysis = "milo",
            milo = name
        )
    )

    return(list(
        sce = sce,
        milo = milo,
        da_results = da_results
    ))
}
