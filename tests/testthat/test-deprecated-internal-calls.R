# Shipped workflows must not call a deprecated spelling themselves: an
# ordinary RunTrajectoryWorkflow()/CompareCommunication() call would otherwise
# emit a warning and fail under options(warn = 2) (2026-12-10).
# Each mock records the arguments and stops with a sentinel before the heavy
# downstream work, so this pins the call shape, not the backend.

test_that("RunTrajectoryWorkflow passes n_pcs to RunDiffusionMap", {
    set.seed(1)
    sce <- scuttle::mockSCE(ncells = 30, ngenes = 40)
    sce <- sclet::NormalizeData(sce)
    sce <- sclet::RunPCA(sce, n_pcs = 3)
    SummarizedExperiment::colData(sce)$group <- rep(c("a", "b"), 15)
    seen <- NULL
    expect_error(
        testthat::with_mocked_bindings(
            RunTrajectoryWorkflow(sce, group = "group", reduction = NULL,
                run_diffusion_map = TRUE, run_slingshot = FALSE,
                run_velocity = "never", run_fate = "never",
                diffusion_components = 3),
            RunDiffusionMap = function(object, ...) {
                seen <<- list(...)
                stop("sentinel_diffusion")
            },
            .package = "sclet"
        ),
        "sentinel_diffusion")
    expect_true("n_pcs" %in% names(seen))
    expect_false("n_components" %in% names(seen))
})

test_that("CompareCommunication passes group_by to RunCellChat", {
    sce <- scuttle::mockSCE(ncells = 20, ngenes = 30)
    SummarizedExperiment::colData(sce)$cell_type <- rep(c("T", "B"), 10)
    SummarizedExperiment::colData(sce)$condition <- rep(c("ctrl", "stim"), 10)
    SummarizedExperiment::colData(sce)$donor <- rep(c("d1", "d2"), 10)
    seen <- NULL
    expect_error(
        testthat::with_mocked_bindings(
            CompareCommunication(sce, cell_type_col = "cell_type",
                condition_col = "condition", donor_col = "donor",
                method = "CellChat"),
            RunCellChat = function(object, ...) {
                seen <<- list(...)
                stop("sentinel_cellchat")
            },
            .package = "sclet"
        ),
        "sentinel_cellchat")
    expect_true("group_by" %in% names(seen))
    expect_false("group" %in% names(seen))
})
