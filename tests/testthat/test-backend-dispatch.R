# The Python environment API is provided by pywork directly; the legacy
# sclet.backends hook registry is a no-op kept for compatibility.

test_that("sclet_backend_register is a no-op and env helpers use pywork", {
    expect_null(sclet_backend_register(list(run = function(...) NULL)))
    expect_null(sclet_backend_register(NULL))
    expect_identical(sclet:::sclet_env_device("sclet_gpu_env"), "cuda")
    expect_identical(sclet:::sclet_env_device("sclet_scvi_env"), "cpu")
    expect_true("scvi" %in% sclet:::sclet_env_entry("sclet_scvi_env")$modules)
    expect_error(sclet:::sclet_env_entry("no_such_env"),
                 class = "sclet_unknown_env")
})

test_that("sclet_env_check reports every environment without erroring", {
    x <- sclet_env_check()
    expect_true(is.data.frame(x))
    expect_true(all(c("env", "path", "exists", "importable", "failed_modules",
                      "message") %in% colnames(x)))
    expect_equal(nrow(x), length(sclet:::sclet_env_names()))
    expect_error(sclet_env_check("no_such_env"), class = "sclet_unknown_env")
})
