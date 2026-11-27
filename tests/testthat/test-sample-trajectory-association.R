## Association between a sample trajectory and an external measurement.
##
## The point of the function is the difference between the raw and the
## adjusted coefficient, so the tests build the case scSLIDE's supplementary
## material describes: a variable that tracks the trajectory only because both
## track a technical covariate.

make_trajectory_sce <- function(pseudotime, sample, extra = NULL) {
    # `sample` is one value per SAMPLE (the ordering); `extra$sample`, when
    # given, is the per-CELL assignment and decides how many cells the object
    # gets.
    ncells <- if (!is.null(extra) && !is.null(extra$sample)) {
        length(extra$sample)
    } else {
        20L
    }
    sce <- scuttle::mockSCE(ncells = ncells, ngenes = 50)
    ordering <- data.frame(
        sample = sample,
        cluster = rep("c1", length(sample)),
        pseudotime = pseudotime,
        stringsAsFactors = FALSE
    )
    state <- list(states = list(
        active = list(
            sample_trajectory = "tr",
            sample_embedding = "se"
        ),
        records = list(
            sample_trajectory = list(tr = list(
                id = "tr", type = "sample_trajectory",
                method = "slingshot::slingshot",
                # Where RunSampleTrajectory() really records it. The fixture
                # used to put it at the top level -- the shape the legacy slot
                # produced and the association function (wrongly) read.
                inputs = list(embedding_id = "se"),
                artifacts = list(pseudotime = ordering)
            )),
            sample_embedding = list(se = list(
                id = "se", type = "sample_embedding",
                method = "miloR::nhoodCounts/pca",
                inputs = list(sample_col = "sample"),
                artifacts = list(embedding = data.frame(
                    sample = sample, PC1 = pseudotime
                ))
            ))
        )
    ))
    S4Vectors::metadata(sce)$sclet <- state
    if (!is.null(extra)) {
        for (nm in names(extra)) {
            SummarizedExperiment::colData(sce)[[nm]] <- extra[[nm]]
        }
    }
    sce
}

test_that("the raw coefficient is reported when nothing is adjusted", {
    pt <- seq_len(10)
    sce <- make_trajectory_sce(pt, paste0("s", pt))
    out <- RunSampleTrajectoryAssociation(sce, variable = rev(pt))

    expect_true(has_sample_trajectory_association(out))
    association <- get_sample_trajectory_association(out)$artifacts$association
    expect_equal(association$raw_correlation, -1, tolerance = 1e-8)
    expect_true(is.na(association$adjusted_correlation))
    expect_equal(association$n_samples, 10L)
})

test_that("a correlation carried by a covariate collapses when adjusted", {
    set.seed(2)
    n <- 24L
    pt <- seq_len(n)
    covariate <- pt + stats::rnorm(n, 0, 2)
    # Tracks the pseudotime only through the covariate.
    variable <- covariate + stats::rnorm(n, 0, 2)
    samples <- paste0("s", pt)
    sce <- make_trajectory_sce(pt, samples)

    raw <- RunSampleTrajectoryAssociation(sce, variable = variable)
    adjusted <- RunSampleTrajectoryAssociation(sce, variable = variable,
        covariates = data.frame(cells = covariate))

    a_raw <- get_sample_trajectory_association(raw)$artifacts$association
    a_adj <- get_sample_trajectory_association(adjusted)$artifacts$association

    expect_gt(abs(a_raw$raw_correlation), 0.5)
    expect_lt(abs(a_adj$adjusted_correlation), abs(a_raw$raw_correlation) / 2)
    expect_equal(a_adj$covariates, "cells")
    expect_true(a_adj$degrees_of_freedom < a_raw$degrees_of_freedom)
})

test_that("a variable carried by colData is read once per sample", {
    pt <- seq_len(8)
    samples <- paste0("s", pt)
    cells <- 4L
    # Each sample has several cells; the measurement is constant within it.
    sce <- make_trajectory_sce(pt, samples,
        extra = list(sample = rep(samples, each = cells),
                     score = rep(pt * 2, each = cells)))
    out <- RunSampleTrajectoryAssociation(sce, variable = "score")
    association <- get_sample_trajectory_association(out)$artifacts$association
    expect_equal(association$raw_correlation, 1, tolerance = 1e-8)
    expect_equal(
        get_sample_trajectory_association(out)$inputs$variable, "score"
    )
})

test_that("a variable that varies within a sample is refused", {
    pt <- seq_len(6)
    samples <- paste0("s", pt)
    cells <- 5L
    sce <- make_trajectory_sce(pt, samples,
        extra = list(sample = rep(samples, each = cells),
                     score = stats::rnorm(length(samples) * cells)))
    expect_error(
        RunSampleTrajectoryAssociation(sce, variable = "score"),
        "varies within a sample"
    )
})

test_that("a covariate with no spread is refused", {
    pt <- seq_len(8)
    sce <- make_trajectory_sce(pt, paste0("s", pt))
    expect_error(
        RunSampleTrajectoryAssociation(sce, variable = pt,
            covariates = data.frame(flat = rep(1, 8))),
        "no spread"
    )
})

test_that("the association refuses what it cannot honour", {
    sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
    expect_error(RunSampleTrajectoryAssociation(sce, variable = 1:5),
        "Run RunSampleTrajectory\\(\\) first")

    pt <- seq_len(6)
    with_trajectory <- make_trajectory_sce(pt, paste0("s", pt))
    expect_error(
        RunSampleTrajectoryAssociation(with_trajectory, variable = 1:3),
        "one value per sample"
    )
    expect_error(
        RunSampleTrajectoryAssociation(with_trajectory, variable = "nope"),
        "not in colData"
    )
})
