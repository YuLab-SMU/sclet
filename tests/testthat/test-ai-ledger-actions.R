# The public ledger door must show the real action catalog (2026-12-11).

test_that("GetAnalysisLedger exposes available actions", {
    sce <- scuttle::mockSCE(ncells = 20, ngenes = 30)
    ledger <- GetAnalysisLedger(sce)
    expect_gt(length(ledger$available_actions), 0L)
    expect_true(any(vapply(ledger$available_actions,
        function(a) identical(a$action %||% a$name %||% "", "run_de_test"),
        logical(1L))))
})

test_that("populating the catalog does not change the object fingerprint", {
    sce <- scuttle::mockSCE(ncells = 20, ngenes = 30)
    with_registry <- sclet:::sclet_ai_build_context(sce,
        registry = AIDefaultExecutionRegistry(sce, include = "all"))
    without <- sclet:::sclet_ai_build_context(sce,
        registry = AIExecutionRegistry(list()))
    expect_identical(with_registry$fingerprint, without$fingerprint)
})
