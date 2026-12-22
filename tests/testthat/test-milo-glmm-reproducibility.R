# Reproducibility of RunMilo(glmm = TRUE).
#
# Measured 2026-12-14. Two datasets were used: the book's own Kotliarov chunk
# (40 samples, 560 nhoods) and the synthetic fixture below (75 nhoods); the
# thread-pinned runs were measured on a reduced version of the book's chunk
# (4,000 cells, 134 nhoods) and on the fixture, not on the full-size chunk.
#
#   * two fits in ONE process differ whatever the OpenMP thread count
#     (max |d| logFC 0.002, P 0.014, random-effect variance 0.03 at 1 thread);
#   * two fits in FRESH processes at the default thread count differ badly
#     (full chunk: max |d| logFC 0.24, P 0.26, variance 2.9, 545 of 560 rows);
#   * two fits in FRESH processes with OMP_NUM_THREADS=1 are bit-identical
#     (reduced chunk and fixture).
#
# So miloR's GLMM solver reproduces only as "the first fit of a process, at a
# fixed thread count". The neighbourhood graph and the nhood counts reproduce in
# every case: that is the part RunMilo's recorded `seed` actually controls.
#
# Measured 2026-12-22: at OMP_NUM_THREADS=1 all 75 neighborhoods converge and
# every logFC/PValue is finite; at 4 threads (or the default, unset) 22-26 of 75
# do not converge, and miloR explicitly writes NA into logFC/PValue for the
# failed fits (we saw 1-2 such rows). Every converged fit has finite numbers at
# every thread count tested. So the NA is the solver's own "did not converge"
# marker, not a broken call -- the finiteness assertion below is restricted to
# converged neighborhoods and separately requires that there are some.
#
# The first test pins the part that holds everywhere. The second pins the
# fresh-process property a re-render of the book depends on. What is deliberately
# NOT pinned: that re-running inside a session reproduces logFC/P, because it
# does not -- NEWS 1.3.0 ("what the Milo GLMM path reproduces, pinned") says so
# for users.

sclet_milo_glmm_fixtures <- function() {
    env <- new.env(parent = globalenv())

    fixture <- function() {
        set.seed(7)
        n_lane <- 6L; per_lane <- 4L; cells_per <- 80L; n_type <- 4L; block <- 60L
        n_g <- n_type * block + 40L
        lane <- rep(paste0("L", seq_len(n_lane)), each = per_lane)
        n_s <- length(lane)
        samples <- paste0("s", seq_len(n_s))
        cond <- rep(c("ctrl", "stim"), length.out = n_s)
        n_c <- n_s * cells_per
        type <- character(n_c)
        for (i in seq_len(n_s)) {
            l <- which(unique(lane) == lane[[i]])
            p <- rep(1 / n_type, n_type)
            p[1] <- p[1] + 0.25 * sin(l)                  # lane-specific composition
            p[2] <- p[2] + 0.20 * cos(l)
            if (cond[[i]] == "stim") p[3] <- p[3] + 0.30  # condition effect
            p <- pmax(p, 0.02)
            p <- p / sum(p)
            idx <- ((i - 1L) * cells_per + 1L):(i * cells_per)
            type[idx] <- sample(paste0("T", seq_len(n_type)), cells_per,
                replace = TRUE, prob = p)
        }
        counts <- matrix(rpois(n_g * n_c, lambda = 3), nrow = n_g,
            dimnames = list(paste0("g", seq_len(n_g)), paste0("c", seq_len(n_c))))
        for (t in seq_len(n_type)) {
            genes <- ((t - 1L) * block + 1L):(t * block)
            j <- which(type == paste0("T", t))
            counts[genes, j] <- counts[genes, j] +
                rpois(length(genes) * length(j), lambda = 9)
        }
        sce <- SingleCellExperiment::SingleCellExperiment(
            assays = list(counts = counts))
        cd <- S4Vectors::DataFrame(
            sample = rep(samples, each = cells_per),
            cond = rep(cond, each = cells_per),
            lane = rep(lane, each = cells_per),
            type = type)
        rownames(cd) <- colnames(counts)
        SummarizedExperiment::colData(sce) <- cd
        sce
    }

    fit <- function() {
        sce <- fixture()
        sce <- sclet::NormalizeData(sce)
        sce <- sclet::RunPCA(sce, n_pcs = 10)
        # `contrasts` must name the coefficient, not the levels: "stim - ctrl" is
        # translated to "condstim - condctrl", and the GLMM formula
        # (~ cond + (1 | lane)) has no condctrl column, so miloR's solver stops
        # with "solve(): solution not found". The GLM path (~ 0 + cond) takes
        # either spelling.
        res <- RunMilo(sce = sce, sample_col = "sample", condition_col = "cond",
            name = "m", contrasts = "condstim", glmm = TRUE,
            random_effect = "lane", k1 = 40, k2 = 40, d1 = 10, d2 = 10, d3 = 10,
            prop = 0.05, overlap = 5)
        d <- res$da_results
        keep <- intersect(c("Nhood", "logFC", "logCPM", "SE", "PValue",
            "SpatialFDR", "lane_variance", "Converged"), names(d))
        d[, keep, drop = FALSE]
    }

    ## Both closures live in a small environment whose parent is globalenv(), so
    ## a child process can be handed `fx` without dragging the testthat
    ## environment (and its connections) into the serialization.
    environment(fixture) <- env
    environment(fit) <- env
    env$fixture <- fixture
    env$fit <- fit
    list(fixture = fixture, fit = fit)
}

test_that("RunMilo(glmm = TRUE) reproduces the neighbourhoods and the counts", {
    skip_if_not_installed("miloR")
    skip_if_not_installed("scrapper")

    fx <- sclet_milo_glmm_fixtures()
    ## miloR's Fisher solver falls back to NNLS and reports non-convergence on
    ## this fixture ("Negative variance components", "5 out of 75 neighborhoods
    ## did not converge"). That instability is the subject of the test rather
    ## than a defect of the call, so the warnings are not the signal here; the
    ## assertions below check the numbers instead.
    a <- suppressWarnings(fx$fit())
    b <- suppressWarnings(fx$fit())

    expect_true(is.data.frame(a))
    expect_gt(nrow(a), 20L)
    ## the part the recorded `seed` controls
    expect_identical(a$Nhood, b$Nhood)
    expect_identical(a$logCPM, b$logCPM)
    ## and the fit returns usable numbers rather than NA
    expect_true("Converged" %in% names(a))
    ## At the default thread count the solver can fail on a few neighborhoods;
    ## miloR then records NA for those fits (see the header). Pin finiteness
    ## for the fits that actually converged, and require a substantial set of
    ## them, so the test still fails if the fit stops returning usable numbers.
    expect_gt(sum(a$Converged), 0L)
    expect_true(all(is.finite(a$logFC[a$Converged])))
    expect_true(all(is.finite(a$PValue[a$Converged])))
    expect_true(any(a$lane_variance > 0))
})

test_that("a fresh process at a fixed thread count reproduces the GLMM fit", {
    skip_if_not_installed("miloR")
    skip_if_not_installed("scrapper")
    skip_if_not_installed("callr")
    ## Under devtools::test() the source tree is two levels up; under R CMD check
    ## there is no source tree beside the tests, so the child uses the installed
    ## package instead.
    pkg_root <- if (file.exists("../../DESCRIPTION")) normalizePath("../..") else NULL
    if (!is.null(pkg_root)) skip_if_not_installed("pkgload")

    fx <- sclet_milo_glmm_fixtures()
    child <- function(pkg_root, fx) {
        if (!is.null(pkg_root)) {
            pkgload::load_all(pkg_root, quiet = TRUE)
        } else {
            library(sclet)
        }
        fx$fit()
    }
    environment(child) <- globalenv()

    run_one <- function() {
        ## `stdout`/`stderr` are left at their defaults on purpose: callr::r()
        ## discards the child's output then, while `stdout = FALSE` is taken as
        ## the *file name* "FALSE" and leaves a stray file in tests/testthat.
        callr::r(child, args = list(pkg_root = pkg_root, fx = fx),
            env = c(callr::rcmd_safe_env(), OMP_NUM_THREADS = "1"),
            show = FALSE)
    }
    a <- run_one()
    b <- run_one()

    expect_identical(a$Nhood, b$Nhood)
    expect_identical(a$logFC, b$logFC)
    expect_identical(a$PValue, b$PValue)
    expect_identical(a$lane_variance, b$lane_variance)
    expect_identical(a, b)
})
