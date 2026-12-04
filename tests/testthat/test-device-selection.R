# A machine with a card should use it. `device` defaults to "auto"; which
# environment can see a card is asked per environment, because the tool
# environments differ (scvi carries the CUDA build of torch, cellrank does not).

test_that("device defaults to auto, and auto resolves against the environments", {
    expect_identical(sclet:::sclet_ai_device("auto"), sclet:::sclet_ai_device(NULL))
    local_mocked_bindings(sclet_gpu_scan = function() list(usable = TRUE, first = "sclet_gpu_env",
        environments = c(sclet_gpu_env = TRUE)), .package = "sclet")
    expect_identical(sclet:::sclet_ai_device(NULL), "cuda")
    expect_identical(sclet:::sclet_ai_device("cpu"), "cpu")
    expect_identical(sclet:::sclet_ai_device("cuda"), "cuda")
})

test_that("auto falls back to the CPU when nothing can see a card", {
    local_mocked_bindings(sclet_gpu_scan = function() list(usable = FALSE,
        first = NA_character_, environments = c()), .package = "sclet")
    expect_identical(sclet:::sclet_ai_device(NULL), "cpu")
})

test_that("an unusable requested device is refused, not silently downgraded", {
    expect_error(sclet:::sclet_ai_device("tpu"), class = "sclet_ai_invalid_device")
})

test_that("the device an environment runs on is reported per environment", {
    local_mocked_bindings(sclet_env_gpu_available = function(envname) {
        identical(envname, "sclet_scvi_env")
    }, .package = "sclet")
    expect_identical(sclet:::sclet_env_device("sclet_scvi_env"), "cuda")
    expect_identical(sclet:::sclet_env_device("sclet_cellrank_env"), "cpu")
})

test_that("an environment that is not there cannot see a card", {
    expect_error(sclet:::sclet_env_gpu_available("sclet_gpu_env_not_built_at_all"),
        class = "sclet_unknown_env")
})
