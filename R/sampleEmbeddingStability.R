## How much of a sample embedding is the neighbourhood sampling?
##
## `RunMilo()` draws its reference points at random (`makeNhoods(prop = ...)`),
## so two runs of the same analysis on the same object differ unless the seed
## is identical. On a null dataset that difference is the whole coordinate:
## measured on simulated data (2026-11-14), two seeds gave PC1 correlating at
## 0.24 while `testNhoods()` reported no significant neighbourhood, and the
## same axis on a dataset with a real composition difference correlated at
## 0.96. A single run cannot tell the two apart, so the number to report next
## to a sample embedding is how far it moves when the sampler moves.
##
## `SampleEmbeddingStability()` rebuilds the neighbourhoods over a small grid of
## seeds / `prop` / `k`, re-embeds each time, and reports how much the sample
## geometry and the top coordinate moved, alongside the number of significant
## neighbourhoods each run produced.

# Spearman correlation between the two samples' distance matrices.
#
# Distances, not coordinates: a PCA axes can rotate or swap between runs
# without the geometry changing, and the question here is whether the geometry
# changed -- whether the samples still sit in the same relative places.
sclet_embedding_distance_correlation <- function(a, b) {
    da <- stats::dist(a)
    db <- stats::dist(b)
    if (length(da) < 3L) {
        return(NA_real_)
    }
    stats::cor(as.vector(da), as.vector(db), method = "spearman")
}

#' Test how stable a sample-level embedding is
#'
#' `RunMilo()` places its neighbourhood centres by random sampling, so a
#' sample embedding built from those neighbourhoods inherits that randomness.
#' This function re-draws them over a grid of seeds, `prop` and `k`, re-embeds
#' the samples each time, and reports how far the result moved.
#'
#' Two numbers matter:
#'
#' * the **distance correlation** between runs (Spearman, on the sample-by-
#'   sample distances of the first `ncomponents` coordinates). Distances rather
#'   than coordinates, because PCA axes may rotate or swap between runs without
#'   the sample geometry changing.
#' * the number of **significant neighbourhoods** each run reports, when
#'   `contrasts` is given.
#'
#' On a dataset with no real difference between conditions, the distance
#' correlation across seeds collapses (measured: PC1 correlated at 0.24 between
#' two seeds) while the significant-neighbourhood count goes to zero. Both
#' numbers falling together means the coordinate is a picture of noise; both
#' surviving means the coordinate is worth reading.
#'
#' @param object A `SingleCellExperiment` carrying the Milo run.
#' @param milo The Milo object returned by [RunMilo()] (`res$milo`). Its graph
#'   is reused; only the neighbourhood sampling is redrawn.
#' @param sample_col Column naming the sample. Taken from the Milo record when
#'   `NULL`.
#' @param seeds Integer vector of seeds, one per run.
#' @param prop Numeric vector of `makeNhoods(prop = ...)` values; defaults to
#'   the value the recorded Milo run used.
#' @param k Integer vector of `makeNhoods(k = ...)` values; defaults to the
#'   recorded `k2`.
#' @param contrasts Contrast written in condition levels, as in [RunMilo()].
#'   When `NULL`, the contrast the recorded Milo run tested is reused; when the
#'   record carries none, the significant-neighbourhood count is not computed
#'   and that column is `NA`. Only the first contrast is used, to keep the grid
#'   readable.
#' @param normalization Passed to [RunSampleEmbedding()].
#' @param ncomponents Number of coordinates compared.
#' @param adjust Optional sample-level covariates, as in
#'   [RunSampleEmbedding()].
#' @param name Record id.
#'
#' @return The `SingleCellExperiment` with a `sample_embedding_stability`
#'   record. Read it with [get_sample_embedding_stability()].
#'
#' @seealso [RunSampleEmbedding()], [RunMilo()]
#' @examples
#' sce <- scuttle::mockSCE(ncells = 200, ngenes = 100)
#' SummarizedExperiment::colData(sce)$sample <- rep(c("s1", "s2", "s3"), length.out = 200)
#' SummarizedExperiment::colData(sce)$condition <- rep(c("a", "b"), each = 100)
#' \dontrun{
#' # needs the miloR package
#' res <- RunMilo(sce, sample_col = "sample", condition_col = "condition",
#'                contrasts = "b - a")
#' sce <- SampleEmbeddingStability(res$sce, milo = res$milo, seeds = 1:5)
#' get_sample_embedding_stability(sce)$artifacts$runs
#' }
#'
#' @export
SampleEmbeddingStability <- function(object,
                                     milo,
                                     sample_col = NULL,
                                     seeds = 1:5,
                                     prop = NULL,
                                     k = NULL,
                                     contrasts = NULL,
                                     normalization = c("nb_residual", "log_cpm", "chi_square"),
                                     ncomponents = 5L,
                                     adjust = NULL,
                                     name = "sample_embedding_stability") {
    if (!is(object, "SingleCellExperiment")) {
        stop("The input `object` must be a SingleCellExperiment.", call. = FALSE)
    }
    if (!requireNamespace("miloR", quietly = TRUE)) {
        stop("Package 'miloR' is needed for this function to work. Please install it.",
            call. = FALSE)
    }
    if (!is(milo, "Milo")) {
        stop("`milo` must be a Milo object, e.g. `RunMilo(...)$milo`.", call. = FALSE)
    }
    normalization <- match.arg(normalization)

    if (!is.numeric(seeds) || !length(seeds) || anyNA(seeds)) {
        stop("`seeds` must be a non-empty numeric vector.", call. = FALSE)
    }
    if (length(seeds) < 2L) {
        stop("`seeds` must contain at least two values: a stability estimate ",
            "needs two runs to compare.", call. = FALSE)
    }

    milo_record <- get_milo(object)
    record_params <- milo_record$params %||% list()

    if (is.null(sample_col)) {
        sample_col <- milo_record$inputs$sample_col
        if (is.null(sample_col)) {
            stop("`sample_col` was not given and the object carries no Milo record ",
                "to take it from.", call. = FALSE)
        }
    }
    if (!sample_col %in% colnames(colData(object))) {
        stop("`sample_col` '", sample_col, "' not found in colData(object).",
            call. = FALSE)
    }

    props <- as.numeric(prop %||% record_params$prop %||% 0.1)
    ks <- as.integer(k %||% record_params$k2 %||% 10L)
    d_nhoods <- as.integer(record_params$d2 %||% 30L)
    is_refined <- record_params$is_refined %||% TRUE
    refinement_scheme <- record_params$refinement_scheme %||% "graph"

    grid <- expand.grid(
        seed = as.integer(seeds), prop = props, k = ks,
        KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE
    )

    # The design the recorded Milo run already validated. Its absence only
    # means significance is not reported -- the stability of the coordinates
    # does not need it.
    design_df <- milo_record$design_df
    formula <- milo_record$formula

    # `testNhoods()` parses a contrast against the coefficients of the design
    # RunMilo builds (`~ 0 + condition`), so it needs `conditioncase -
    # conditionctrl`, not the level names the caller writes. The record keeps
    # the translated form; a contrast supplied here goes through the same
    # translation, once, next to the design that decides it.
    condition_col <- milo_record$inputs$condition_col
    if (is.null(contrasts)) {
        contrasts_model <- milo_record$contrasts_model
    } else if (!is.null(condition_col) && !is.null(design_df)) {
        contrasts_model <- unname(vapply(contrasts, function(ct) {
            sclet_milo_translate_contrast(
                ct, design_df[[condition_col]], condition_col
            )
        }, character(1L)))
    } else {
        contrasts_model <- NULL
    }
    if (length(contrasts_model)) {
        # One contrast keeps the grid readable; the per-neighbourhood FDR is
        # not what this function compares across runs.
        contrasts_model <- contrasts_model[[1L]]
    }
    can_test <- !is.null(contrasts_model) && !is.null(design_df) && !is.null(formula)

    runs <- vector("list", nrow(grid))
    coords_list <- vector("list", nrow(grid))

    for (i in seq_len(nrow(grid))) {
        seed <- grid$seed[[i]]
        prop_i <- grid$prop[[i]]
        k_i <- grid$k[[i]]

        nh <- sclet_with_seed(seed, miloR::makeNhoods(
            milo,
            prop = prop_i, k = k_i, d = d_nhoods,
            refined = is_refined, refinement_scheme = refinement_scheme
        ))
        nh <- miloR::countCells(
            nh,
            meta.data = data.frame(colData(nh)),
            samples = sample_col
        )
        counts <- miloR::nhoodCounts(nh)

        residuals <- sclet_sample_residuals(counts, normalization = normalization)
        n_dropped <- as.integer(attr(residuals, "n_dropped_empty") %||% 0L)
        residuals <- sclet_adjust_sample_residuals(residuals, adjust)
        embedded <- sclet_sample_coordinates(
            residuals,
            method = "pca", ncomponents = ncomponents
        )
        coords_list[[i]] <- embedded$coordinates

        n_sig <- NA_integer_
        if (can_test) {
            tested <- miloR::testNhoods(
                nh,
                design = stats::as.formula(formula),
                design.df = design_df,
                model.contrasts = contrasts_model,
                fdr.weighting = "graph-overlap",
                norm.method = "TMM"
            )
            n_sig <- sum(tested$SpatialFDR < 0.1, na.rm = TRUE)
        }

        runs[[i]] <- data.frame(
            seed = seed, prop = prop_i, k = k_i,
            n_nhoods = nrow(residuals),
            n_nhoods_dropped = n_dropped,
            n_significant = n_sig,
            stringsAsFactors = FALSE
        )
    }

    runs <- do.call(rbind, runs)
    reference <- coords_list[[1L]]

    runs$distance_correlation <- vapply(
        coords_list, sclet_embedding_distance_correlation,
        numeric(1), b = reference
    )
    # Sign is not part of a PCA axis, so the absolute correlation is the
    # interpretable one here.
    runs$pc1_abs_correlation <- vapply(
        coords_list,
        function(co) abs(stats::cor(co[[1L]], reference[[1L]])),
        numeric(1)
    )

    object <- sclet_set_analysis(
        object,
        "sample_embedding_stability",
        list(
            id = name,
            runs = runs,
            reference_seed = grid$seed[[1L]],
            normalization = normalization
        )
    )
    object <- sclet_set_analysis_state(
        object = object,
        type = "sample_embedding_stability",
        id = name,
        method = "miloR::makeNhoods/resample",
        inputs = list(
            source = "milo",
            sample_col = sample_col,
            normalization = normalization,
            contrasts = contrasts_model
        ),
        artifacts = list(
            analysis_key = "sample_embedding_stability",
            runs = runs
        ),
        params = list(
            n_runs = nrow(runs),
            seeds = as.integer(seeds),
            prop = props,
            k = ks,
            ncomponents = as.integer(ncomponents),
            adjusted = !is.null(adjust),
            tested = can_test
        ),
        summary = list(
            n_runs = as.integer(nrow(runs)),
            median_distance_correlation =
                stats::median(runs$distance_correlation, na.rm = TRUE),
            min_distance_correlation =
                min(runs$distance_correlation, na.rm = TRUE),
            median_pc1_abs_correlation =
                stats::median(runs$pc1_abs_correlation, na.rm = TRUE),
            n_runs_no_significant =
                if (can_test) sum(runs$n_significant == 0L, na.rm = TRUE) else NA_integer_
        ),
        active = TRUE
    )
    object <- sclet_log_command(
        object,
        "SampleEmbeddingStability",
        params = list(
            n_runs = nrow(runs),
            normalization = normalization,
            tested = can_test,
            name = name
        ),
        outputs = list(
            analysis = "sample_embedding_stability",
            runs = name
        )
    )

    object
}
