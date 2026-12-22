# Does the normalisation choice decide the answer?
#
# Kang IFNB reported 1,836 "down" genes against 850 "up" on the CPM scale; under
# TMM the up side survived and the down side mostly did not (2026-12-04). The
# signature is a genome-wide downward shift in log2 FC when a few genes take over
# the libraries, and it is computable, so it is pinned here.

dilution_fixture <- function(takeover = TRUE, n_genes = 200, n_donors = 4, n_cells = 15) {
    set.seed(1)
    cd <- data.frame(
        condition = factor(rep(c("ctrl", "stim"), each = n_donors * n_cells),
            levels = c("ctrl", "stim")),
        donor = rep(rep(paste0("d", seq_len(n_donors)), each = n_cells), 2))
    m <- matrix(stats::rpois(n_genes * nrow(cd), lambda = 20), n_genes, nrow(cd),
        dimnames = list(paste0("g", seq_len(n_genes)), paste0("c", seq_len(nrow(cd)))))
    if (takeover) {
        m[paste0("g", 1:10), cd$condition == "stim"] <- 4000
    }
    sce <- SingleCellExperiment::SingleCellExperiment(list(counts = m))
    SummarizedExperiment::colData(sce) <- S4Vectors::DataFrame(cd)
    sce <- sclet::NormalizeData(sce)
    sclet::RunDEtest(sce, group = "condition", ident.1 = "stim", ident.2 = "ctrl",
        covariates = "donor", name = "paired")
}

test_that("a few genes taking over the libraries is reported as a composition effect", {
    sce <- CheckNormalization(dilution_fixture(takeover = TRUE), id = "paired")
    check <- GetNormalizationCheck(sce)
    expect_identical(check$verdict, "composition_effect")
    expect_true(check$composition_suspected)
    expect_lt(check$median_logfc, -0.1)
    expect_gt(check$up_share, 0.5)
    # The record used TMM (the default), which calls only the ten genes that
    # really changed; CPM calls the whole diluted genome.
    expect_identical(check$primary, "tmm")
    expect_lt(check$n_primary, check$n_other)
    expect_match(paste(check$notes, collapse = " "), "cannot be read literally")
})

test_that("a failed TMM comparison is reported, not 0% retained", {
    sce <- dilution_fixture(takeover = TRUE)
    expect_warning(
        out <- testthat::with_mocked_bindings(
            CheckNormalization(sce, id = "paired", name = "no_edgeR"),
            requireNamespace = function(package, quietly = FALSE) {
                if (identical(package, "edgeR")) FALSE else {
                    base::requireNamespace(package, quietly = quietly)
                }
            },
            .package = "base"
        ),
        "TMM comparison could not run")
    check <- GetNormalizationCheck(out, id = "no_edgeR")
    expect_identical(check$verdict, "comparison_unavailable")
    expect_match(check$tmm_status, "^unavailable:")
    expect_true(is.na(check$up_retained))
    expect_true(is.na(check$down_retained))
})

test_that("a reversed contrast still reports the dilution signature", {
    # Reversing ident.1/ident.2 flips the median log2FC sign; the one-sided
    # <= -0.1 test used to call the same dilution "scale_stable".
    sce <- suppressWarnings(sclet::RunDEtest(dilution_fixture(takeover = TRUE),
        group = "condition", ident.1 = "ctrl", ident.2 = "stim",
        covariates = "donor", normalization = "cpm", name = "reversed"))
    sce <- CheckNormalization(sce, id = "reversed", name = "reversed_norm")
    check <- GetNormalizationCheck(sce, id = "reversed_norm")
    expect_true(check$composition_suspected)
    expect_identical(check$composition_direction, "up")
    expect_identical(check$verdict, "composition_effect")
})

test_that("a contrast without a takeover is stable across the scale", {
    sce <- CheckNormalization(dilution_fixture(takeover = FALSE), id = "paired")
    check <- GetNormalizationCheck(sce)
    expect_identical(check$verdict, "scale_stable")
    expect_false(check$composition_suspected)
    expect_gt(check$median_logfc, -0.1)
    expect_match(paste(check$notes, collapse = " "), "no composition signature")
})

test_that("the DE call itself reports the dilution signature", {
    # The default statistic is CPM/limma: when a few genes take over, the call
    # must say so instead of leaving the down side to be discovered.
    # The default scale is TMM; ask for CPM to exercise the warning.
    expect_warning(
        sclet::RunDEtest(dilution_fixture(takeover = TRUE), group = "condition",
            ident.1 = "stim", ident.2 = "ctrl", covariates = "donor",
            normalization = "cpm", name = "p"),
        "genome-wide median log2FC")
    sce <- suppressWarnings(sclet::RunDEtest(dilution_fixture(takeover = TRUE),
        group = "condition", ident.1 = "stim", ident.2 = "ctrl",
        covariates = "donor", normalization = "cpm", name = "p"))
    rec <- get_detest(sce, detest_id = "p")
    design <- attr(rec$artifacts$result, "pseudobulk_design")
    expect_true(design$composition_suspected)
    expect_true(is.numeric(design$median_log2fc))
})

test_that("the check refuses a contrast that has no pseudobulk matrix", {
    sce <- scuttle::mockSCE(ncells = 60, ngenes = 40)
    SummarizedExperiment::colData(sce)$condition <- rep(c("ctrl", "stim"), each = 30)
    sce <- sclet::NormalizeData(sce)
    sce <- suppressWarnings(sclet::RunDEtest(sce, group = "condition", ident.1 = "stim",
        ident.2 = "ctrl", unit = "cell", name = "cells"))
    expect_true(isTRUE(get_detest(sce, detest_id = "cells")$params$pseudoreplication))
    expect_error(CheckNormalization(sce, id = "cells"), "no covariates")
})

test_that("the check is recorded beside the contrast it checks", {
    sce <- CheckNormalization(dilution_fixture(takeover = TRUE), id = "paired")
    ledger <- GetAnalysisLedger(sce)
    expect_true("normalization_check::paired_normalization" %in% names(ledger$analyses))
    rec <- sclet_get_state(sce)$states$records$normalization_check[["paired_normalization"]]
    expect_identical(rec$summary$verdict, "composition_effect")
    expect_identical(rec$inputs$detest, "paired")
    expect_identical(GetNormalizationCheck(sce)$detest, "paired")
})
