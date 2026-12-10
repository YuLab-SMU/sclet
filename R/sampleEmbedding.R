## Sample-level embedding built on Milo's neighbourhood x sample counts.
##
## WHY THIS EXISTS: miloR already produces the one matrix a sample-level
## embedding needs -- `nhoodCounts()` is neighbourhoods x samples, the same
## table scSLIDE builds from landmarks. What Milo does not do is put the
## SAMPLES into a space; it tests each neighbourhood instead. The functions
## below add that missing step and deliberately keep Milo's test next to it:
## on a null dataset the sample coordinates move almost completely between
## seeds (PC1 correlation 0.24 between two seeds, measured 2026-11-14 on
## simulated data), while `testNhoods()` reports zero significant
## neighbourhoods. A coordinate without a test cannot tell signal from noise,
## so `RunSampleEmbedding()` records the Milo run it came from.

## --- pure layer: counts in, coordinates out -----------------------------

# Residuals of the neighbourhood x sample count matrix.
#
# `normalization`:
#   "nb_residual" -- Pearson residual of a negative-binomial GLM carrying a
#       library-size offset and an intercept only, i.e. the null model.
#       Dispersion is estimated per neighbourhood, so over-dispersion is
#       modelled instead of being read as structure. This is the closest
#       analogue of what `testNhoods()` fits and is the default.
#   "log_cpm" -- log2 CPM, centred per neighbourhood.
#   "chi_square" -- (O - E) / sqrt(E) on the contingency table. This is the
#       scSLIDE normalisation; it has no null and no depth offset, and is kept
#       only so the two can be compared on one dataset.
#
# Neighbourhoods with no cells in any sample are dropped: they carry no
# information and would otherwise dominate the dispersion fit.
sclet_sample_residuals <- function(counts, normalization = "nb_residual",
                                   norm_method = "TMM") {
    counts <- as.matrix(counts)
    if (!is.numeric(counts) || anyNA(counts)) {
        stop("`counts` must be a numeric matrix without NA.", call. = FALSE)
    }
    if (any(counts < 0)) {
        stop("`counts` must be non-negative.", call. = FALSE)
    }
    if (ncol(counts) < 3L) {
        stop("A sample-level embedding needs at least 3 samples; got ",
            ncol(counts), ".", call. = FALSE)
    }

    keep <- rowSums(counts) > 0
    if (!any(keep)) {
        stop("Every neighbourhood is empty; nothing to embed.", call. = FALSE)
    }
    dropped <- sum(!keep)
    counts <- counts[keep, , drop = FALSE]

    lib <- colSums(counts)
    if (any(lib <= 0)) {
        bad <- colnames(counts)[lib <= 0]
        stop("Sample(s) with no cells in any neighbourhood: ",
            paste(bad, collapse = ", "), call. = FALSE)
    }

    res <- switch(
        normalization,
        nb_residual = {
            if (!requireNamespace("edgeR", quietly = TRUE)) {
                stop("Package 'edgeR' is needed for `normalization = \"nb_residual\"`. ",
                    "Install it via BiocManager::install('edgeR'), or use ",
                    "`normalization = \"log_cpm\"`.", call. = FALSE)
            }
            y <- edgeR::DGEList(counts = counts, lib.size = lib)
            y <- edgeR::calcNormFactors(y, method = norm_method)
            # `model.matrix(~1)` with no data returns a 1x1 matrix, and glmFit
            # then refuses it with "nrow(design) disagrees with ncol(y)".
            design <- stats::model.matrix(
                ~1, data = data.frame(row.names = colnames(counts))
            )
            y <- edgeR::estimateDisp(y, design)
            fit <- edgeR::glmFit(y, design)
            mu <- fit$fitted.values
            phi <- y$tagwise.dispersion
            (counts - mu) / sqrt(mu + phi * mu^2)
        },
        log_cpm = {
            lcpm <- log2(sweep(counts, 2, lib, "/") * 1e6 + 1)
            lcpm - rowMeans(lcpm)
        },
        chi_square = {
            expected <- outer(rowSums(counts), colSums(counts)) / sum(counts)
            (counts - expected) / sqrt(expected)
        },
        stop("Unknown `normalization`: ", normalization,
            ". Use \"nb_residual\", \"log_cpm\" or \"chi_square\".",
            call. = FALSE)
    )

    rownames(res) <- rownames(counts)
    colnames(res) <- colnames(counts)
    attr(res, "normalization") <- normalization
    attr(res, "n_dropped_empty") <- dropped

    # A single non-finite residual poisons the whole embedding: PCA carries the
    # NaN into every component, and downstream the first thing that notices is
    # slingshot, which reports "adjacency matrix contains NAs" and names
    # nothing. On real data edgeR does produce NA dispersions for a few
    # neighbourhoods (measured on SEA-AD, 2026-11-15), so drop those rows here
    # and say how many.
    finite <- rowSums(!is.finite(res)) == 0L
    if (!all(finite)) {
        res <- res[finite, , drop = FALSE]
        attr(res, "n_dropped_nonfinite") <- sum(!finite)
    } else {
        attr(res, "n_dropped_nonfinite") <- 0L
    }
    if (!nrow(res)) {
        stop("Every neighbourhood produced a non-finite residual; nothing to embed.",
            call. = FALSE)
    }
    res
}

# A classed error, so a caller (or a test) can tell "the design is not
# alignable" from any other failure without matching on the message.
sclet_sample_error <- function(class, message, ...) {
    stop(structure(
        class = c(class, "sclet_sample_error", "error", "condition"),
        list(message = message, call = NULL, ...)
    ))
}

# Put a sample-level covariate table in the order of `samples`, matching ROWS BY
# NAME.
#
# WHY NAMES: `adjust` used to be matched by row position. The same covariate
# with its rows reordered by sample name ran without an error and moved PC1 to
# |cor| = 0.861 of what it should have been (2026-11-27), because a silently
# misaligned covariate is projected out of the wrong samples. The association
# function (`sclet_sample_variable()`) already aligns by name; this is the same
# rule.
#
# Rules:
#   * row names that are neither absent nor the automatic "1".."n" are sample
#     names. They must name every sample exactly once, and nothing else;
#     otherwise the error names the offending rows.
#   * no row names, or the automatic "1".."n" that an inline
#     `data.frame(x = ...)` carries, is the caller saying "these are in order".
#     That was the documented behaviour (rows follow the count matrix), so it
#     is kept, with a message that says which order was assumed.
#   * a table whose automatic row names happen to equal the sample names
#     ("1".."n" samples) is matched by name.
sclet_align_sample_adjust <- function(adjust, samples, quiet = FALSE) {
    if (is.null(adjust) || !length(adjust)) {
        return(NULL)
    }
    adjust <- as.matrix(adjust)
    if (!is.numeric(adjust)) {
        stop("`adjust` must be numeric: one column per sample-level covariate.",
            call. = FALSE)
    }
    if (anyNA(adjust)) {
        stop("`adjust` contains NA.", call. = FALSE)
    }
    if (is.null(samples)) {
        samples <- as.character(seq_len(nrow(adjust)))
    }
    samples <- as.character(samples)
    n <- length(samples)
    rn <- rownames(adjust)
    named <- !is.null(rn)
    if (named && (anyNA(rn) || any(!nzchar(rn)))) {
        sclet_sample_error("sclet_sample_adjust_misaligned",
            "`adjust` has blank or NA row names; name every row by its sample.")
    }
    automatic <- named && identical(rn, as.character(seq_len(nrow(adjust))))
    by_name <- named && (!automatic || setequal(rn, samples))

    if (by_name) {
        dup <- unique(rn[duplicated(rn)])
        if (length(dup)) {
            sclet_sample_error("sclet_sample_adjust_misaligned",
                paste0("`adjust` has duplicated row names: ",
                    paste(dup, collapse = ", "), "."),
                rows = dup)
        }
        missing <- setdiff(samples, rn)
        extra <- setdiff(rn, samples)
        if (length(missing) || length(extra)) {
            sclet_sample_error("sclet_sample_adjust_misaligned",
                paste0("`adjust` must have one row per sample (", n,
                    "), named by sample.",
                    if (length(missing)) paste0(" No row for: ",
                        paste(missing, collapse = ", "), "."),
                    if (length(extra)) paste0(" Not a sample: ",
                        paste(extra, collapse = ", "), ".")),
                missing = missing, extra = extra)
        }
        out <- adjust[samples, , drop = FALSE]
        attr(out, "alignment") <- "rownames"
        return(out)
    }

    if (nrow(adjust) != n) {
        stop("`adjust` must have one row per sample (", n, "); got ",
            nrow(adjust), ".", call. = FALSE)
    }
    if (!quiet) {
        message("`adjust` has no sample row names; its rows are taken to follow ",
            "the sample order (", paste(utils::head(samples, 3L), collapse = ", "),
            if (n > 3L) ", ..." else "",
            "). Name the rows by sample to make the alignment explicit.")
    }
    out <- adjust
    rownames(out) <- samples
    attr(out, "alignment") <- "positional"
    out
}

# Remove sample-level covariates (e.g. the number of cells per sample) from the
# residual matrix before the embedding is built.
#
# This is a linear projection on the residual scale, applied identically to all
# three normalisations, so "regress out library size and see whether the
# coordinate survives" is one argument rather than three code paths. Rows of
# `adjust` are matched to samples by name (see `sclet_align_sample_adjust()`).
sclet_adjust_sample_residuals <- function(residuals, adjust, quiet = FALSE) {
    if (is.null(adjust) || !length(adjust)) {
        return(residuals)
    }
    aligned <- sclet_align_sample_adjust(adjust, colnames(residuals), quiet = quiet)
    x <- cbind(1, aligned)
    fit <- stats::lm.fit(x, t(residuals))
    out <- t(fit$residuals)
    colnames(out) <- colnames(residuals)
    rownames(out) <- rownames(residuals)
    # The counts of dropped neighbourhoods are a property of the residuals the
    # caller already holds; carry them across the projection explicitly rather
    # than relying on what `t()` happens to keep.
    for (a in c("normalization", "n_dropped_empty", "n_dropped_nonfinite")) {
        if (!is.null(attr(residuals, a))) attr(out, a) <- attr(residuals, a)
    }
    attr(out, "adjust_alignment") <- attr(aligned, "alignment")
    out
}

# The Milo record a sample-level call reads its design from, and the check that
# the `milo` object in hand is that run.
#
# WHY: `RunSampleEmbeddingStability()` took a Milo object from the caller but
# read the design (formula, design table, contrast) from the ACTIVE Milo record
# of the SCE. Nothing tied the two together, so a Milo object from one run
# was silently tested against the design of another. `milo_id` selects the
# record; when a Milo object is also given, its neighbourhood x sample counts
# must be the ones that record stored (RunMilo() keeps them), or -- for a
# record that predates that -- its samples must be the record's samples.
sclet_sample_resolve_milo <- function(sce, milo = NULL, milo_id = NULL) {
    record <- get_milo(sce, milo_id = milo_id)
    if (is.null(record) && !is.null(milo_id)) {
        have <- names(sclet_get_state_records(sce, "milo"))
        sclet_sample_error("sclet_sample_milo_record_missing",
            paste0("No Milo record '", milo_id, "' on this object.",
                if (length(have)) paste0(" Available: ",
                    paste(have, collapse = ", "), "."),
                " Run RunMilo() first, or check `milo_id`."),
            milo_id = milo_id)
    }
    if (is.null(record) || is.null(milo)) {
        return(record)
    }
    object_counts <- miloR::nhoodCounts(milo)
    record_counts <- record$artifacts$nhood_counts
    if (!is.null(record_counts) && !is.null(object_counts)) {
        same <- identical(dim(object_counts), dim(record_counts)) &&
            identical(dimnames(object_counts), dimnames(record_counts)) &&
            isTRUE(all.equal(as.matrix(object_counts), as.matrix(record_counts),
                check.attributes = FALSE))
        what <- "its neighbourhood counts differ from the ones that record stored"
    } else {
        design <- record$artifacts$design_df
        same <- is.null(design) || is.null(object_counts) ||
            setequal(colnames(object_counts), rownames(design))
        what <- "its samples are not the samples of that record's design"
    }
    if (!same) {
        sclet_sample_error("sclet_sample_milo_mismatch",
            paste0("The `milo` object is not the Milo run recorded as '",
                record$id, "': ", what, ". Pass the object that RunMilo() ",
                "returned for that record, or select the record it came from ",
                "with `milo_id =`."),
            milo_id = record$id)
    }
    record
}

# Put the samples into a low-dimensional space.
#
# `method = "diffusionmap"` is what scSLIDE uses on the sample table; it is
# offered for comparability, but with a handful of samples PCA is the stabler
# of the two.
sclet_sample_coordinates <- function(residuals, method = "pca",
                                     ncomponents = 5L) {
    n_samples <- ncol(residuals)
    ncomponents <- min(as.integer(ncomponents), n_samples - 1L)
    if (is.na(ncomponents) || ncomponents < 1L) {
        stop("`ncomponents` must be at least 1 after capping at n_samples - 1.",
            call. = FALSE)
    }

    data <- t(residuals)
    if (method == "pca") {
        pca <- stats::prcomp(data, center = TRUE, scale. = FALSE)
        coords <- pca$x[, seq_len(ncomponents), drop = FALSE]
        variance <- pca$sdev^2 / sum(pca$sdev^2)
        variance <- variance[seq_len(ncomponents)]
    } else if (method == "diffusionmap") {
        if (!requireNamespace("destiny", quietly = TRUE)) {
            stop("Package 'destiny' is needed for `method = \"diffusionmap\"`. ",
                "Install it via BiocManager::install('destiny'), or use ",
                "`method = \"pca\"`.", call. = FALSE)
        }
        dm <- destiny::DiffusionMap(data)
        eigenvectors <- destiny::eigenvectors(dm)
        coords <- eigenvectors[, seq_len(min(ncomponents, ncol(eigenvectors))),
            drop = FALSE]
        variance <- rep(NA_real_, ncol(coords))
    } else {
        stop("Unknown `method`: ", method,
            ". Use \"pca\" or \"diffusionmap\".", call. = FALSE)
    }

    prefix <- if (identical(method, "pca")) "PC" else "DC"
    colnames(coords) <- paste0(prefix, seq_len(ncol(coords)))
    list(
        coordinates = as.data.frame(coords),
        variance_explained = variance,
        method = method
    )
}

## --- the exported entry point -------------------------------------------

#' Embed samples from Milo's neighbourhood counts
#'
#' `RunMilo()` produces a neighbourhood x sample count matrix and tests it
#' neighbourhood by neighbourhood. This function does what Milo does not: it
#' puts the *samples* into a low-dimensional space, so that samples can be
#' clustered, ordered, or fitted as a trajectory.
#'
#' The matrix is the same one scSLIDE builds from landmarks; the difference is
#' the normalisation. The default (`"nb_residual"`) takes the residuals of a
#' negative-binomial GLM with a library-size offset and per-neighbourhood
#' dispersion -- the same model `testNhoods()` fits -- rather than the
#' chi-square residuals scSLIDE uses, which have no null and no offset.
#' `"chi_square"` is kept so the two can be compared on one dataset.
#'
#' **A coordinate without a test cannot tell signal from noise.** On a null
#' dataset the top coordinate is essentially noise: measured on simulated data
#' the PC1 of two runs differing only in seed correlated at 0.24, while
#' `testNhoods()` reported no significant neighbourhood. Read the coordinates
#' next to the Milo result from the same object, and treat a coordinate with
#' no significant neighbourhood as a picture of noise.
#'
#' The record stores the Milo record it was built from as `inputs$milo_id`.
#'
#' @param sce A `SingleCellExperiment` that carries the Milo run, used to
#'   write the analysis record.
#' @param milo The Milo object returned by [RunMilo()] (`res$milo`), or `NULL`
#'   to read the neighbourhood counts that [RunMilo()] stores in its record.
#'   When both a Milo object and a Milo record are present they must be the
#'   same run: the object's neighbourhood counts have to equal the ones the
#'   record stored, otherwise the call stops with a condition of class
#'   `sclet_sample_milo_mismatch`.
#' @param milo_id Id of the Milo record to read (the `name` given to
#'   [RunMilo()]). Defaults to the active Milo record.
#' @param sample_col Column in `colData(sce)` naming the sample. When
#'   `NULL`, taken from the Milo record.
#' @param normalization One of `"nb_residual"` (default), `"log_cpm"` or
#'   `"chi_square"`. See Details.
#' @param method `"pca"` (default) or `"diffusionmap"`.
#' @param ncomponents Number of coordinates to keep, capped at
#'   `n_samples - 1`.
#' @param adjust Optional data.frame or matrix of sample-level covariates to
#'   regress out of the residuals before embedding (e.g. the number of cells
#'   per sample), one row per sample. Rows are matched to samples **by row
#'   name**, so the order does not matter; a row name that is not a sample, a
#'   sample without a row, or a duplicated row name is an error of class
#'   `sclet_sample_adjust_misaligned` that names the offending rows. A table
#'   without row names (or with the automatic `"1"`, `"2"`, ... of an inline
#'   `data.frame()`) is taken to follow `colnames(miloR::nhoodCounts(milo))`
#'   and a message says so; the record notes which alignment was used in
#'   `inputs$adjust_alignment`.
#' @param name Record id of the OUTPUT record. Defaults to
#'   `"sample_embedding"`.
#'
#' @return The `SingleCellExperiment` with a `sample_embedding` record. Read it
#'   with [get_sample_embedding()].
#'
#' @seealso [RunMilo()], [get_sample_embedding()],
#'   [RunSampleEmbeddingStability()], [RunSampleTrajectory()]
#' @family sample-level analysis
#' @examples
#' sce <- scuttle::mockSCE(ncells = 200, ngenes = 100)
#' SummarizedExperiment::colData(sce)$sample <- rep(c("s1", "s2", "s3"), length.out = 200)
#' SummarizedExperiment::colData(sce)$condition <- rep(c("a", "b"), each = 100)
#' \dontrun{
#' # needs the miloR package
#' res <- RunMilo(sce, sample_col = "sample", condition_col = "condition",
#'                contrasts = "b - a")
#' sce <- RunSampleEmbedding(res$sce, milo = res$milo)
#' # or, since RunMilo() stores the neighbourhood counts:
#' sce <- RunSampleEmbedding(res$sce)
#' get_sample_embedding(sce)$artifacts$embedding
#' }
#'
#' @export
RunSampleEmbedding <- function(sce,
                               milo = NULL,
                               milo_id = NULL,
                               sample_col = NULL,
                               normalization = c("nb_residual", "log_cpm", "chi_square"),
                               method = c("pca", "diffusionmap"),
                               ncomponents = 5L,
                               adjust = NULL,
                               name = "sample_embedding") {
    if (!is(sce, "SingleCellExperiment")) {
        stop("The input `sce` must be a SingleCellExperiment.", call. = FALSE)
    }
    if (!requireNamespace("miloR", quietly = TRUE)) {
        stop("Package 'miloR' is needed for this function to work. Please install it.",
            call. = FALSE)
    }
    if (!is.null(milo) && !is(milo, "Milo")) {
        stop("`milo` must be a Milo object, e.g. `RunMilo(...)$milo`, or NULL ",
            "to use the neighbourhood counts stored by RunMilo().", call. = FALSE)
    }

    normalization <- match.arg(normalization)
    method <- match.arg(method)

    milo_record <- sclet_sample_resolve_milo(sce, milo = milo, milo_id = milo_id)
    counts <- if (is.null(milo)) {
        milo_record$artifacts$nhood_counts
    } else {
        miloR::nhoodCounts(milo)
    }
    if (is.null(counts)) {
        stop("No neighbourhood counts available: pass `milo = RunMilo(...)$milo`, ",
            "or re-run RunMilo() with this version so that it stores them.",
            call. = FALSE)
    }
    sample_names <- colnames(counts)

    if (is.null(sample_col)) {
        sample_col <- milo_record$inputs$sample_col
        if (is.null(sample_col)) {
            stop("`sample_col` was not given and the object carries no Milo record ",
                "to take it from.", call. = FALSE)
        }
    }
    if (!sample_col %in% colnames(colData(sce))) {
        stop("`sample_col` '", sample_col, "' not found in colData(sce).",
            call. = FALSE)
    }

    # Sample-level metadata, taken once per sample and put in the order of the
    # count matrix -- the coordinates and the design must line up by position,
    # not by a join.
    design_cols <- unique(c(
        sample_col,
        milo_record$inputs$condition_col,
        milo_record$inputs$covariates
    ))
    design_cols <- design_cols[!is.na(design_cols) & design_cols %in% colnames(colData(sce))]
    sample_design <- unique(
        as.data.frame(colData(sce))[, design_cols, drop = FALSE]
    )
    rownames(sample_design) <- sample_design[[sample_col]]
    missing_samples <- setdiff(sample_names, rownames(sample_design))
    if (length(missing_samples)) {
        stop("Sample(s) in the Milo counts are absent from colData(sce): ",
            paste(missing_samples, collapse = ", "), call. = FALSE)
    }
    sample_design <- sample_design[sample_names, , drop = FALSE]

    residuals <- sclet_sample_residuals(counts, normalization = normalization)
    # Read the dropped-neighbourhood counts before adjustment so that nothing
    # below depends on what the projection carries forward.
    n_nhoods <- as.integer(nrow(residuals))
    n_dropped_empty <- as.integer(attr(residuals, "n_dropped_empty") %||% 0L)
    n_dropped_nonfinite <- as.integer(attr(residuals, "n_dropped_nonfinite") %||% 0L)
    residuals <- sclet_adjust_sample_residuals(residuals, adjust)
    adjust_alignment <- attr(residuals, "adjust_alignment")
    embedded <- sclet_sample_coordinates(
        residuals,
        method = method, ncomponents = ncomponents
    )

    embedding <- cbind(
        data.frame(sample = rownames(embedded$coordinates),
            stringsAsFactors = FALSE),
        embedded$coordinates
    )
    rownames(embedding) <- embedding$sample

    variance_explained <- embedded$variance_explained
    names(variance_explained) <- colnames(embedded$coordinates)

    sce <- sclet_set_analysis_state(
        object = sce,
        type = "sample_embedding",
        id = name,
        method = paste0("miloR::nhoodCounts/", method),
        inputs = list(
            source = "milo",
            milo_id = milo_record$id,
            sample_col = sample_col,
            normalization = normalization,
            adjust = if (is.null(adjust)) NULL else colnames(as.matrix(adjust)),
            adjust_alignment = adjust_alignment
        ),
        artifacts = list(
            analysis_key = "sample_embedding",
            embedding = embedding,
            sample_design = sample_design,
            variance_explained = variance_explained
        ),
        params = list(
            normalization = normalization,
            method = method,
            ncomponents = as.integer(ncomponents),
            n_components = as.integer(ncol(embedded$coordinates)),
            n_nhoods = n_nhoods,
            n_nhoods_dropped = n_dropped_empty + n_dropped_nonfinite,
            adjusted = !is.null(adjust)
        ),
        summary = list(
            n_samples = as.integer(length(sample_names)),
            n_nhoods = n_nhoods,
            n_nhoods_dropped_nonfinite = n_dropped_nonfinite,
            n_components = as.integer(ncol(embedded$coordinates)),
            variance_explained_pc1 = as.numeric(variance_explained[[1L]])
        ),
        active = TRUE
    )
    sce <- sclet_log_command(
        sce,
        "RunSampleEmbedding",
        params = list(
            milo_id = milo_record$id,
            normalization = normalization,
            method = method,
            ncomponents = as.integer(ncomponents),
            adjusted = !is.null(adjust),
            name = name
        ),
        outputs = list(
            analysis = "sample_embedding",
            embedding = name
        )
    )

    sce
}
