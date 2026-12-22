# The naming debt is paid one argument at a time (2026-12-10).
#
# A canonical spelling keeps its position in the formals; a legacy spelling is
# named-only and warns once per function and name per session. Two spellings at
# once are an error: a silent winner would make the record describe a different
# analysis. These cases pin the mechanism before more functions are bridged.

alias_fixture <- function() {
    set.seed(11)
    sce <- scuttle::mockSCE(ncells = 40, ngenes = 40)
    sclet::NormalizeData(sce)
}

test_that("a legacy argument warns once and both spellings are never accepted", {
    sclet:::sclet_reset_arg_deprecation()
    expect_warning(
        first <- sclet:::sclet_resolve_arg_alias(50, 5, "npcs", "n_pcs", "f", TRUE, TRUE),
        "deprecated")
    expect_warning(
        second <- sclet:::sclet_resolve_arg_alias(50, 5, "npcs", "n_pcs", "f", TRUE, TRUE),
        NA)
    expect_identical(first, 5)
    expect_identical(second, 5)
    expect_identical(
        sclet:::sclet_resolve_arg_alias(50, 5, "npcs", "n_pcs", "f", TRUE, FALSE),
        50)
    expect_error(
        sclet:::sclet_resolve_arg_alias(50, 5, "npcs", "n_pcs", "f", FALSE, TRUE),
        "Use only one")
})

test_that("RunStandardPipeline accepts nfeatures/npcs as deprecated aliases", {
    sclet:::sclet_reset_arg_deprecation()
    canonical <- RunStandardPipeline(alias_fixture(), n_features = 20, n_pcs = 5,
        dims = 1:5)
    expect_warning(
        legacy <- RunStandardPipeline(alias_fixture(), nfeatures = 20, npcs = 5,
            dims = 1:5),
        "nfeatures.*deprecated")
    expect_setequal(SingleCellExperiment::reducedDimNames(legacy),
        SingleCellExperiment::reducedDimNames(canonical))
    expect_error(
        RunStandardPipeline(alias_fixture(), n_features = 20, nfeatures = 20),
        "Use only one")
})

test_that("AggregateExpression accepts assay.type as a deprecated alias", {
    sclet:::sclet_reset_arg_deprecation()
    sce <- alias_fixture()
    SummarizedExperiment::colData(sce)$sample <- rep(c("a", "b"), length.out = ncol(sce))
    canonical <- sclet::AggregateExpression(sce, group_by = "sample")
    expect_warning(
        legacy <- sclet::AggregateExpression(sce, group_by = "sample", assay.type = "counts"),
        "assay.type.*deprecated")
    expect_identical(SummarizedExperiment::assayNames(legacy),
        SummarizedExperiment::assayNames(canonical))
    expect_identical(dim(legacy), dim(canonical))
})

test_that("RunDiffusionMap accepts n_components as a deprecated alias", {
    skip_if_not_installed("destiny")
    sclet:::sclet_reset_arg_deprecation()
    sce <- sclet::RunPCA(alias_fixture(), n_pcs = 5)
    canonical <- sclet::RunDiffusionMap(sce, n_pcs = 3)
    expect_warning(legacy <- sclet::RunDiffusionMap(sce, n_components = 3),
        "n_components.*deprecated")
    expect_identical(dim(SingleCellExperiment::reducedDim(legacy, "DM")),
        dim(SingleCellExperiment::reducedDim(canonical, "DM")))
})

test_that("assay and group aliases resolve to the canonical spelling", {
    sclet:::sclet_reset_arg_deprecation()
    expect_identical(
        sclet:::sclet_resolve_arg_alias(NULL, "logcounts", "assay_name", "assay",
            "RunCellChat", TRUE, TRUE), "logcounts")
    expect_warning(
        sclet:::sclet_resolve_arg_alias(NULL, "Treatment", "group", "group_by",
            "RunCellChat", TRUE, TRUE), "deprecated")
    expect_identical(
        sclet:::sclet_resolve_arg_alias("logcounts", NULL, "assay.type", "assay",
            "RunSingleR", FALSE, FALSE), "logcounts")
})

test_that("FindVariableFeatures accepts nfeatures as a deprecated alias", {
    sclet:::sclet_reset_arg_deprecation()
    canonical <- sclet::FindVariableFeatures(sclet::NormalizeData(alias_fixture()), n_features = 10L)
    expect_warning(
        legacy <- sclet::FindVariableFeatures(sclet::NormalizeData(alias_fixture()), nfeatures = 10L),
        "nfeatures.*deprecated")
    expect_identical(sclet::VariableFeatures(canonical), sclet::VariableFeatures(legacy))
    expect_error(
        sclet::FindVariableFeatures(sclet::NormalizeData(alias_fixture()),
            n_features = 10L, nfeatures = 10L),
        "Use only one")
})

test_that("RunPCA accepts ncomponents as a deprecated alias", {
    sclet:::sclet_reset_arg_deprecation()
    canonical <- sclet::RunPCA(alias_fixture(), n_pcs = 3L)
    expect_warning(legacy <- sclet::RunPCA(alias_fixture(), ncomponents = 3L),
        "ncomponents.*deprecated")
    expect_identical(dim(SingleCellExperiment::reducedDim(canonical, "PCA")),
        dim(SingleCellExperiment::reducedDim(legacy, "PCA")))
    expect_error(sclet::RunPCA(alias_fixture(), n_pcs = 3L, ncomponents = 3L),
        "Use only one")
})

test_that("getters accept typed record selectors instead of a bare id", {
    sclet:::sclet_reset_arg_deprecation()
    sce <- alias_fixture()
    rec <- list(id = "run1", type = "detest", method = "test")
    md <- S4Vectors::metadata(sce)
    md$sclet <- list(states = list(active = list(detest = "run1"),
        records = list(detest = list(run1 = rec))))
    S4Vectors::metadata(sce) <- md
    expect_warning(via_id <- get_detest(sce, id = "run1"), "id.*deprecated")
    via_typed <- get_detest(sce, detest_id = "run1")
    expect_identical(via_id$method, via_typed$method)
    expect_error(get_detest(sce, detest_id = "run1", id = "run1"), "Use only one")
})

test_that("AuditDesign accepts group_by and warns on the old group spelling", {
    sclet:::sclet_reset_arg_deprecation()
    sce <- alias_fixture()
    SummarizedExperiment::colData(sce)$condition <- rep(c("ctrl", "stim"),
        length.out = ncol(sce))
    canonical <- AuditDesign(sce, group_by = "condition")
    expect_warning(legacy <- AuditDesign(sce, group = "condition"),
        "group.*deprecated")
    expect_identical(GetDesignAudit(legacy)$group, GetDesignAudit(canonical)$group)
})
