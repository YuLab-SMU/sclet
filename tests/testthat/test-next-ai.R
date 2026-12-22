# NextAI is an explicit opt-in AI layer over the deterministic Next().

testthat::skip_if_not_installed("sclet.ai")
test_that("NextAI hands the navigator result to the AI adapter", {
    sce <- scuttle::mockSCE(ncells = 20, ngenes = 30)
    nav <- Next(sce)
    seen <- NULL
    withr::with_options(list(sclet.ai.call = function(task, context, ...) {
        seen <<- list(task = task, context = context)
        list(answer = "Run RunBasicWorkflow(sce) first.", findings = list())
    }), {
        out <- sclet.ai::NextAI(sce, "What first?", navigation = nav)
    })
    expect_identical(seen$task, "What first?")
    # The adapter sees a privacy-sanitized copy: long gate questions are
    # bounded, but the navigator's aggregate facts must still be present.
    expect_identical(seen$context$interface, "NextAI")
    expect_false(is.null(seen$context$navigation))
    expect_identical(seen$context$navigation$object_summary$n_cells, 20L)
    expect_true(length(seen$context$navigation$gates) > 0L)
    expect_identical(out$navigation, nav)
    expect_identical(out$metadata$interface, "NextAI")
    expect_false(isTRUE(out$metadata$actions_executed))
})

test_that("NextAI requires an SCE", {
    expect_error(sclet.ai::NextAI(1), "SingleCellExperiment")
})
