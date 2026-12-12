# Progress messages are short, consistent and suppressible.

test_that("sclet_progress emits a stage and honours quiet mode", {
    msgs <- testthat::capture_messages(
        sclet:::sclet_progress("building Python environment", "sclet_scvi_env")
    )
    expect_true(any(grepl("sclet: building Python environment", msgs, fixed = TRUE)))
    withr::with_options(list(sclet.quiet_progress = TRUE), {
        quiet <- testthat::capture_messages(
            sclet:::sclet_progress("should not appear"))
        expect_length(quiet, 0L)
    })
})
