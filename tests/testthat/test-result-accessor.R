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

test_that("every Run* result hint names an exported function", {
    hints <- unique(sclet_result_hints)
    for (h in hints) {
        if (grepl("^[A-Za-z][A-Za-z0-9_]*\\(sce\\)$", h)) {
            fn <- sub("\\(sce\\)$", "", h)
            expect_true(fn %in% getNamespaceExports("sclet"), info = h)
        }
    }
    expect_match(sclet_result_hints[["trajectory"]], "RunSlingshot\\(sce\\)")
})

test_that("Result rejects an unknown task", {
    sce <- scuttle::mockSCE(ncells = 20, ngenes = 30)
    expect_error(Result(sce, "not_a_task"), "arg")
})

test_that("Result() checks which tasks have results without changing the value", {
    sce <- scuttle::mockSCE(ncells = 20, ngenes = 30)
    tasks <- Result(sce)
    ## the return value is still a plain character vector of task names
    expect_true(is.character(tasks))
    expect_length(tasks, 20L)
    expect_true(all(c("de", "enrichment", "ledger", "commands") %in% tasks))
    expect_true("de" %in% tasks)  # %in% and match.arg keep working

    out <- capture.output(print(tasks))
    line <- paste(out, collapse = "\n")
    expect_match(line, "of 20 tasks have a result", fixed = TRUE)
    ## ledger is always present; commands are unchecked on a fresh mock
    expect_true(any(grepl("\u2713 ledger", out, fixed = TRUE)))
    expect_true(any(grepl("\u00b7 commands", out, fixed = TRUE)))
    ## unchecked analysis tasks carry a hint, never "NA"
    expect_true(any(grepl("\u00b7 de", out, fixed = TRUE)))
    expect_true(any(grepl("RunDEtest", out, fixed = TRUE)))
    expect_false(any(grepl("not run \u2014 NA", out, fixed = TRUE)))
})
