# Next(sce) is the aggregate navigator a newcomer can call first.

test_that("Next collects status, checks, gates and a print brief", {
    sce <- scuttle::mockSCE(ncells = 20, ngenes = 30)
    n <- Next(sce)
    expect_s3_class(n, "sclet_next_summary")
    expect_true(is.data.frame(n$checks))
    expect_gt(length(n$gates), 0L)
    expect_true(length(n$recommendations) > 0L)
    out <- capture.output(print(n))
    expect_true(any(grepl("sclet:", out, fixed = TRUE)))
    expect_true(any(grepl("Next:", out, fixed = TRUE)))
    expect_true(any(grepl("Full detail: str(x)", out, fixed = TRUE)))
})

test_that("Doctor is an alias for Next", {
    expect_identical(Doctor, Next)
})
