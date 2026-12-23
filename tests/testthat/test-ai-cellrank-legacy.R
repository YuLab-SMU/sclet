# An un-upgraded bare "trajectory" record has no `status` field. The CellRank
# record resolver must default it to "completed" rather than failing with
# `subscript out of bounds` on `as.character(NULL)[[1L]]`.

test_that("sclet_ai_resolve_cellrank_record handles a bare legacy trajectory record", {
    sce <- SingleCellExperiment::SingleCellExperiment(
        assays = list(counts = matrix(1L, nrow = 4L, ncol = 3L))
    )
    state <- sclet:::sclet_get_state(sce)
    state$states$records$trajectory <- list(
        legacy_cr = list(method = "CellRank", artifacts = list(analysis_key = "cellrank"))
    )
    S4Vectors::metadata(sce)$sclet <- state

    resolved <- sclet:::sclet_ai_resolve_cellrank_record(sce)
    expect_identical(resolved$id, "legacy_cr")
    expect_null(resolved$message)
    expect_identical(resolved$record$method, "CellRank")
    expect_null(resolved$record$status)

    # An explicit non-completed status is still excluded.
    state$states$records$trajectory$failed_cr <- list(
        method = "CellRank", status = "failed"
    )
    S4Vectors::metadata(sce)$sclet <- state
    expect_identical(sclet:::sclet_ai_resolve_cellrank_record(sce, "failed_cr")$id, NULL)
})
