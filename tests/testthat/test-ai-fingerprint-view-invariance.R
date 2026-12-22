## GetAnalysisLedger()$fingerprint identifies object STATE, not the rendered
## view. `include_artifacts` / `include_data` only change what is rendered, so a
## plan validated against one rendering must still validate against another.

testthat::skip_if_not_installed("sclet.ai")
sclet_ai_test_fingerprint_sce <- function() {
    sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
    sclet.ai::RecordAIResult(
        sce,
        sclet:::new_sclet_ai_result(task = "fp_view", answer = "recorded"),
        id = "ai_fp_view"
    )
}

test_that("fingerprint is invariant to include_artifacts and include_data", {
    sce <- sclet_ai_test_fingerprint_sce()
    plain <- GetAnalysisLedger(sce)$fingerprint
    with_artifacts <- GetAnalysisLedger(sce, include_artifacts = TRUE)$fingerprint
    with_data <- GetAnalysisLedger(sce, include_data = TRUE)$fingerprint
    expect_identical(plain, with_artifacts)
    expect_identical(plain, with_data)
})

test_that("fingerprint still changes when the object state changes", {
    sce <- sclet_ai_test_fingerprint_sce()
    before <- GetAnalysisLedger(sce)$fingerprint
    sce <- sclet:::sclet_set_analysis_state(
        object = sce,
        type = "preprocess",
        id = "preprocess_fp_view",
        method = "test",
        summary = list(n_cells = ncol(sce))
    )
    after <- GetAnalysisLedger(sce)$fingerprint
    expect_false(identical(before, after))
})

test_that("a plan fingerprinted from include_artifacts = TRUE validates", {
    sce <- sclet_ai_test_fingerprint_sce()
    registry <- sclet.ai::AIDefaultExecutionRegistry(sce, include = "read")
    plan <- sclet:::new_sclet_ai_plan(
        task = "fp_view_plan",
        context_fingerprint = GetAnalysisLedger(sce, include_artifacts = TRUE)$fingerprint,
        actions = list(list(id = "status", action = "inspect_status", params = list()))
    )
    validation <- sclet.ai::ValidateAIPlan(plan, object = sce, registry = registry)
    expect_true(validation$valid)
})
