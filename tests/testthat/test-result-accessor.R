# Result(sce, task) is the task-oriented door to stored results.

test_that("Result lists supported tasks and dispatches to existing getters", {
    sce <- scuttle::mockSCE(ncells = 20, ngenes = 30)
    tasks <- Result(sce)
    expect_true(all(c("de", "enrichment", "ledger", "evidence") %in% tasks))
    expect_identical(Result(sce, "ledger")$schema_version,
        GetAnalysisLedger(sce)$schema_version)
    expect_true(is.data.frame(Result(sce, "commands")))
    missing <- Result(sce, "de")
    expect_s3_class(missing, "sclet_missing_result")
    expect_false(missing$found)
    out <- capture.output(print(missing))
    expect_true(any(grepl("No differential expression result yet", out, fixed = TRUE)))
    expect_true(any(grepl("RunDEtest", out, fixed = TRUE)))
})

test_that("Result rejects an unknown task", {
    sce <- scuttle::mockSCE(ncells = 20, ngenes = 30)
    expect_error(Result(sce, "not_a_task"), "arg")
})
