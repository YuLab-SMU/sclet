# Which contrast is the answer?
#
# A run can hold a primary contrast, a sensitivity re-run and a deliberately
# naive one; a reader has to be able to tell them apart from the record, not from
# the order they were run (2026-12-05).

testthat::skip_if_not_installed("sclet.ai")
role_fixture <- function() {
    set.seed(2)
    ng <- 60; nd <- 3; n <- 12
    cd <- data.frame(
        condition = factor(rep(c("ctrl", "stim"), each = nd * n),
            levels = c("ctrl", "stim")),
        donor = rep(rep(paste0("d", seq_len(nd)), each = n), 2))
    m <- matrix(stats::rpois(ng * nrow(cd), 30), ng, nrow(cd),
        dimnames = list(paste0("g", seq_len(ng)), paste0("c", seq_len(nrow(cd)))))
    m[paste0("g", 1:5), cd$condition == "stim"] <-
        m[paste0("g", 1:5), cd$condition == "stim"] + 300
    sce <- SingleCellExperiment::SingleCellExperiment(list(counts = m))
    SummarizedExperiment::colData(sce) <- S4Vectors::DataFrame(cd)
    sclet::NormalizeData(sce)
}

test_that("the first contrast of a question is primary, a re-run is sensitivity", {
    sce <- role_fixture()
    sce <- sclet::RunDEtest(sce, group = "condition", ident.1 = "stim", ident.2 = "ctrl",
        covariates = "donor", name = "paired")
    sce <- suppressWarnings(sclet::RunDEtest(sce, group = "condition", ident.1 = "stim",
        ident.2 = "ctrl", name = "naive_run"))
    expect_identical(get_detest(sce, detest_id = "paired")$params$role, "primary")
    expect_identical(get_detest(sce, detest_id = "naive_run")$params$role, "sensitivity")
    # An explicit role wins.
    sce <- sclet::RunDEtest(sce, group = "condition", ident.1 = "stim", ident.2 = "ctrl",
        covariates = "donor", normalization = "cpm", name = "cpm_check",
        role = "sensitivity")
    expect_identical(get_detest(sce, detest_id = "cpm_check")$params$role, "sensitivity")
})

test_that("SetDERole re-tags a record and the report follows", {
    sce <- role_fixture()
    sce <- sclet::RunDEtest(sce, group = "condition", ident.1 = "stim", ident.2 = "ctrl",
        covariates = "donor", name = "paired")
    sce <- suppressWarnings(sclet::RunDEtest(sce, group = "condition", ident.1 = "stim",
        ident.2 = "ctrl", name = "naive_run"))
    sce <- SetDERole(sce, "naive_run", "naive")
    sce <- SetDERole(sce, "paired", "sensitivity")
    expect_identical(get_detest(sce, detest_id = "naive_run")$params$role, "naive")
    expect_identical(get_detest(sce, detest_id = "paired")$params$role, "sensitivity")
    # With nothing primary the report says so rather than presenting a conclusion.
    line <- sclet.ai:::sclet_ai_report_primary_contrast(GetAnalysisLedger(sce))
    expect_match(line, "No `detest` record is marked primary")
    sce <- SetDERole(sce, "paired", "primary")
    line <- sclet.ai:::sclet_ai_report_primary_contrast(GetAnalysisLedger(sce))
    expect_match(line, "Primary: `paired`")
    expect_match(line, "naive: `naive_run`")
})

test_that("SetDERole refuses an unknown record", {
    expect_error(SetDERole(role_fixture(), "nope", "primary"), "no detest record")
})
