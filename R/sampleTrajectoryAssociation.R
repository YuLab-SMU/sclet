## Does an external sample-level measurement line up with the ordering?
##
## scSLIDE's headline evidence is a trajectory correlating with an independent
## neuropathology score (CPS, r = 0.67) that never entered the fit. The useful
## part of that check is not the coefficient, it is whether the coefficient
## survives the technical gradient the same paper reports but does not adjust
## for: its own supplementary material shows DC1 correlating with cells per
## sample, and the CPS correlating with cells per sample too. When two things
## correlate with the same nuisance variable, they correlate with each other,
## and the fix is the one a reviewer would ask for -- put cells per sample on
## the right-hand side and report what is left.
##
## `RunSampleTrajectoryAssociation()` reports the raw and the adjusted
## correlation side by side, because the difference between the two IS the
## answer. A correlation that collapses when a covariate is added was being
## carried by the covariate.

# Pull one numeric value per sample from colData, or align a named vector to
# the trajectory's sample order. Anything else is refused rather than guessed:
# a silently misaligned vector would produce a confident number for the wrong
# question.
sclet_sample_variable <- function(object, variable, samples, sample_col,
                                  what = "variable", numeric_only = TRUE) {
    if (is.character(variable) && length(variable) == 1L) {
        if (!variable %in% colnames(colData(object))) {
            stop("`", what, "` names a column that is not in colData(object): ",
                variable, call. = FALSE)
        }
        if (!sample_col %in% colnames(colData(object))) {
            stop("The sample column '", sample_col, "' is not in colData(object).",
                call. = FALSE)
        }
        values <- colData(object)[[variable]]
        # Check the type here rather than letting the per-sample extraction
        # fail: `vapply(..., numeric(1))` on a factor or character column
        # reports "values must be type 'double'", which says nothing about
        # what the caller did wrong. A categorical column is a grouping, not
        # a measurement to correlate.
        if (numeric_only && !is.numeric(values)) {
            stop("`", what, "` ('", variable, "') is not numeric: ",
                class(values)[[1L]], ". A correlation needs a measured ",
                "quantity; a categorical column belongs in `group`.", call. = FALSE)
        }
        by_sample <- split(values, as.character(colData(object)[[sample_col]]))
        constant <- vapply(by_sample, function(v) length(unique(v)) == 1L, logical(1))
        if (!all(constant)) {
            stop("`", what, "` ('", variable, "') varies within a sample: ",
                paste(names(constant)[!constant], collapse = ", "),
                ". An association is a sample-level statement, so the variable ",
                "must be a sample-level measurement.", call. = FALSE)
        }
        out <- vapply(by_sample, function(v) v[[1L]], numeric(1))
        missing <- setdiff(samples, names(out))
        if (length(missing)) {
            stop("Sample(s) missing from colData(object): ",
                paste(missing, collapse = ", "), call. = FALSE)
        }
        out <- out[samples]
    } else if (is.numeric(variable) && length(variable) == length(samples)) {
        if (!is.null(names(variable))) {
            missing <- setdiff(samples, names(variable))
            if (length(missing)) {
                stop("`", what, "` is a named vector that does not cover every ",
                    "sample: ", paste(missing, collapse = ", "), ".",
                    call. = FALSE)
            }
            out <- stats::setNames(as.numeric(variable[samples]), samples)
        } else {
            out <- stats::setNames(as.numeric(variable), samples)
        }
    } else {
        stop("`", what, "` must be a colData column name or a numeric vector ",
            "with one value per sample (", length(samples), ").", call. = FALSE)
    }

    if (numeric_only && !is.numeric(out)) {
        stop("`", what, "` must be numeric; a categorical variable belongs in ",
            "`group`, not here.", call. = FALSE)
    }
    out
}

#' Associate a sample trajectory with an external measurement
#'
#' Correlates the sample pseudotime from [RunSampleTrajectory()] with an
#' external sample-level measurement -- a pathology score, a clinical endpoint,
#' a severity index -- and reports the correlation **before and after**
#' adjusting for sample-level covariates.
#'
#' The two numbers together are the point. scSLIDE's independent validation
#' reports a trajectory correlating with a neuropathology score at r = 0.67,
#' but its own supplementary material shows both the sample coordinate and the
#' score correlating with cells per sample, and never regresses that out. Two
#' quantities that each track a nuisance variable will track each other. Pass
#' the nuisance variable as a covariate and see how much survives; a
#' correlation that collapses was being carried by it.
#'
#' Adjustment is a linear projection on the analysis scale: with
#' `method = "spearman"` the values are rank-transformed first, so the
#' adjusted coefficient is a partial Spearman correlation.
#'
#' This is an association between two measured orderings. It is not a
#' trajectory result and it does not make the ordering causal.
#'
#' The record stores the trajectory it used as `inputs$trajectory_id`, the
#' embedding that trajectory was fitted to as `inputs$embedding_id` (read from
#' the trajectory record, never from whichever embedding is active), and the
#' Milo record behind it as `inputs$milo_id`.
#'
#' @param sce A `SingleCellExperiment` carrying a `sample_trajectory` record.
#' @param variable Either the name of a `colData` column holding a sample-level
#'   measurement, or a numeric vector with one value per sample. A named vector
#'   is matched to samples by name; an unnamed one is taken to follow the
#'   trajectory's own sample order.
#' @param covariates Optional character vector of `colData` column names, or a
#'   data.frame with one row per sample, to adjust for. Cells per sample is the
#'   one this exists for.
#' @param method `"spearman"` (default) or `"pearson"`.
#' @param trajectory_id Optional `sample_trajectory` record id (the `name`
#'   given to [RunSampleTrajectory()]). Defaults to the active one.
#' @param name Record id of the OUTPUT record. Defaults to
#'   `"sample_trajectory_association"`.
#'
#' @return The `SingleCellExperiment` with a `sample_trajectory_association`
#'   record. Read it with [get_sample_trajectory_association()].
#'
#' @seealso [RunSampleTrajectory()], [RunSampleEmbeddingStability()]
#' @family sample-level analysis
#' @examples
#' sce <- scuttle::mockSCE(ncells = 30, ngenes = 50)
#' pseudotime <- data.frame(sample = paste0("s", 1:6),
#'     cluster = c("a", "a", "b", "b", "c", "c"),
#'     pseudotime = c(0, 1, 2, 3, 4, 5))
#' record <- list(id = "tr", type = "sample_trajectory",
#'     method = "slingshot::slingshot",
#'     artifacts = list(pseudotime = pseudotime))
#' state <- list(states = list(active = list(sample_trajectory = "tr"),
#'     records = list(sample_trajectory = list(tr = record))))
#' S4Vectors::metadata(sce)$sclet <- state
#' score <- list(0.1, 0.2, 0.4, 0.5, 0.8, 0.9)
#' \dontrun{
#' sce <- RunSampleTrajectoryAssociation(sce, variable = unlist(score))
#' get_sample_trajectory_association(sce)$artifacts$association
#' }
#'
#' @export
RunSampleTrajectoryAssociation <- function(sce,
                                           variable,
                                           covariates = NULL,
                                           method = c("spearman", "pearson"),
                                           trajectory_id = NULL,
                                           name = "sample_trajectory_association") {
    if (!is(sce, "SingleCellExperiment")) {
        stop("The input `sce` must be a SingleCellExperiment.", call. = FALSE)
    }
    method <- match.arg(method)

    trajectory <- get_sample_trajectory(sce, id = trajectory_id)
    if (is.null(trajectory)) {
        stop("No `sample_trajectory` record",
            if (!is.null(trajectory_id)) paste0(" '", trajectory_id, "'"),
            " found. Run RunSampleTrajectory() first.",
            call. = FALSE)
    }
    ordering <- trajectory$artifacts$pseudotime
    if (is.null(ordering) || !nrow(ordering)) {
        stop("The `sample_trajectory` record carries no pseudotime.", call. = FALSE)
    }

    # The embedding the trajectory was fitted to is recorded under `inputs`.
    # Falling back to the ACTIVE embedding when it is missing would read the
    # sample column of a different run without saying so.
    embedding_id <- trajectory$inputs$embedding_id
    if (is.null(embedding_id)) {
        stop("The `sample_trajectory` record '", trajectory$id, "' does not say ",
            "which embedding it was fitted to (inputs$embedding_id). ",
            "Re-run RunSampleTrajectory().", call. = FALSE)
    }
    embedding <- get_sample_embedding(sce, id = embedding_id)
    if (is.null(embedding)) {
        stop("The `sample_embedding` record '", embedding_id, "' that trajectory '",
            trajectory$id, "' was fitted to is not on this object.", call. = FALSE)
    }
    sample_col <- embedding$inputs$sample_col %||% "sample"
    samples <- as.character(ordering$sample)

    pseudotime <- ordering$pseudotime
    usable <- !is.na(pseudotime)
    if (sum(usable) < 3L) {
        stop("Fewer than 3 samples carry a pseudotime; nothing to correlate.",
            call. = FALSE)
    }
    if (any(!usable)) {
        samples <- samples[usable]
        pseudotime <- pseudotime[usable]
    }

    response <- sclet_sample_variable(sce, variable, samples, sample_col,
        what = "variable")

    covariate_matrix <- NULL
    if (!is.null(covariates) && length(covariates)) {
        if (is.character(covariates)) {
            covariate_matrix <- vapply(covariates, function(cv) {
                sclet_sample_variable(sce, cv, samples, sample_col, what = "covariate")
            }, numeric(length(samples)))
            colnames(covariate_matrix) <- covariates
            rownames(covariate_matrix) <- samples
        } else if (is.data.frame(covariates) || is.matrix(covariates)) {
            covariate_matrix <- as.matrix(covariates)
            if (nrow(covariate_matrix) != length(samples)) {
                stop("`covariates` must have one row per sample (",
                    length(samples), "); got ", nrow(covariate_matrix), ".",
                    call. = FALSE)
            }
            # A data.frame built inline carries row names "1".."n"; that is
            # the caller saying "these are in order", not naming the samples.
            positional <- is.null(rownames(covariate_matrix)) ||
                identical(rownames(covariate_matrix),
                    as.character(seq_len(nrow(covariate_matrix))))
            if (positional) {
                rownames(covariate_matrix) <- samples
            } else if (!all(samples %in% rownames(covariate_matrix))) {
                stop("`covariates` must have one row per sample, named by ",
                    "sample.", call. = FALSE)
            }
            covariate_matrix <- covariate_matrix[samples, , drop = FALSE]
        } else {
            stop("`covariates` must be column names or a data.frame with one ",
                "row per sample.", call. = FALSE)
        }
        if (!is.numeric(covariate_matrix)) {
            stop("`covariates` must be numeric.", call. = FALSE)
        }
        if (anyNA(covariate_matrix)) {
            stop("`covariates` contains NA.", call. = FALSE)
        }
        # A covariate with no spread cannot absorb anything, and it would be
        # reported as if it had been adjusted for.
        spread <- apply(covariate_matrix, 2L, stats::sd)
        if (any(spread == 0)) {
            stop("Covariate(s) with no spread: ",
                paste(colnames(covariate_matrix)[spread == 0], collapse = ", "),
                ".", call. = FALSE)
        }
    }

    # Rank first for Spearman, so the adjusted coefficient is a partial
    # Spearman correlation rather than a Pearson one in disguise.
    x <- pseudotime
    y <- response
    if (method == "spearman") {
        x <- base::rank(x)
        y <- base::rank(y)
    }

    raw <- stats::cor(x, y)
    adjusted <- NA_real_
    p_value <- NA_real_
    df <- length(x) - 2L
    if (!is.null(covariate_matrix)) {
        design <- cbind(1, covariate_matrix)
        rx <- stats::lm.fit(design, x)$residuals
        ry <- stats::lm.fit(design, y)$residuals
        adjusted <- stats::cor(rx, ry)
        df <- length(x) - 2L - ncol(covariate_matrix)
        if (df > 0L && abs(adjusted) < 1) {
            t_value <- adjusted * sqrt(df / (1 - adjusted^2))
            p_value <- 2 * stats::pt(-abs(t_value), df)
        }
    } else if (abs(raw) < 1) {
        t_value <- raw * sqrt(df / (1 - raw^2))
        p_value <- 2 * stats::pt(-abs(t_value), df)
    }

    association <- data.frame(
        method = method,
        n_samples = as.integer(length(x)),
        raw_correlation = as.numeric(raw),
        adjusted_correlation = as.numeric(adjusted),
        degrees_of_freedom = as.integer(df),
        p_value = as.numeric(p_value),
        covariates = if (is.null(covariate_matrix)) NA_character_ else
            paste(colnames(covariate_matrix), collapse = ","),
        stringsAsFactors = FALSE
    )

    sce <- sclet_set_analysis_state(
        object = sce,
        type = "sample_trajectory_association",
        id = name,
        method = paste0("partial.", method, ".correlation"),
        inputs = list(
            source = "sample_trajectory",
            trajectory_id = trajectory$id,
            embedding_id = embedding_id,
            milo_id = embedding$inputs$milo_id,
            variable = if (is.character(variable)) variable else NULL,
            covariates = if (is.character(covariates)) covariates else NULL
        ),
        artifacts = list(
            analysis_key = "sample_trajectory_association",
            association = association
        ),
        params = list(
            method = method,
            n_samples = as.integer(length(x)),
            n_covariates = if (is.null(covariate_matrix)) 0L else
                as.integer(ncol(covariate_matrix))
        ),
        summary = list(
            n_samples = as.integer(length(x)),
            raw_correlation = as.numeric(raw),
            adjusted_correlation = as.numeric(adjusted),
            p_value = as.numeric(p_value),
            attenuation = as.numeric(abs(raw) - abs(adjusted))
        ),
        active = TRUE
    )
    sce <- sclet_log_command(
        sce,
        "RunSampleTrajectoryAssociation",
        params = list(
            trajectory_id = trajectory$id,
            method = method,
            n_covariates = if (is.null(covariate_matrix)) 0L else
                as.integer(ncol(covariate_matrix)),
            name = name
        ),
        outputs = list(
            analysis = "sample_trajectory_association",
            association = name
        )
    )

    sce
}
