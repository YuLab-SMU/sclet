# AI action schemas publish the same vocabulary as the README (2026-12-12).

testthat::skip_if_not_installed("sclet.ai")
test_that("action schemas use canonical parameter names", {
    sce <- scuttle::mockSCE(ncells = 20, ngenes = 30)
    payload <- sclet.ai::GetAIAgentPayload(sce, what = "registry")$payload
    get <- function(action) Filter(function(a) identical(a$action, action), payload$actions)[[1L]]
    expect_true("n_features" %in% names(get("find_variable_features")$input_schema))
    expect_true("n_pcs" %in% names(get("run_pca")$input_schema))
    expect_true("group_by" %in% names(get("run_de_test")$input_schema))
    expect_true("group_by" %in% names(get("run_cci")$input_schema))
    keys <- unlist(lapply(payload$actions, function(a) names(a$input_schema)))
    expect_false(any(c("nfeatures", "ncomponents") %in% keys))
})

test_that("legacy plan parameters are normalized before validation", {
    norm <- sclet:::sclet_ai_normalize_plan_actions(list(list(
        id = "s1", action = "find_variable_features",
        params = list(nfeatures = 10L))))
    expect_true("n_features" %in% names(norm[[1L]]$params))
    expect_false("nfeatures" %in% names(norm[[1L]]$params))
})
