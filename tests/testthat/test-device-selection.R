# A machine with a card should use it. `device` defaults to "auto"; which
# environment can see a card is asked per environment, because the tool
# environments differ (scvi carries the CUDA build of torch, cellrank does not).

testthat::skip_if_not_installed("sclet.backends")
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
