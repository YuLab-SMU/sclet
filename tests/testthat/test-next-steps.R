# Next(sce) is the aggregate navigator a newcomer can call first.

test_that("Next collects status, checks, gates and a print brief", {
    sce <- scuttle::mockSCE(ncells = 20, ngenes = 30)
    n <- Next(sce)
    expect_s3_class(n, "sclet_next_summary")
    expect_true(is.data.frame(n$checks))
    expect_gt(length(n$gates), 0L)
    expect_true(length(n$recommendations_all) > 0L)
    expect_identical(n$recommendations_all, n$recommendations_all)
    expect_true(n$n_recommendations_omitted > 0L)
    out <- capture.output(print(n))
    expect_true(any(grepl("sclet:", out, fixed = TRUE)))
    expect_true(any(grepl("Start here:", out, fixed = TRUE)))
    expect_true(any(grepl("Ready to run:", out, fixed = TRUE)))
    expect_true(any(grepl("More: str(x) or ?sclet-api", out, fixed = TRUE)))
    expect_false(any(grepl("Run RunBasicWorkflow.*\n  - Build a neighbour graph", out)))
    expect_true(sum(grepl("^  - ", out)) <= 5L)
    expect_false(any(grepl("Resolve de:", out, fixed = TRUE)))
    expect_true(any(grepl("Can wait: ", out, fixed = TRUE)))
    expect_false(any(grepl("Milo neighbourhoods", out, fixed = TRUE)))
})

test_that("Next prints a recorded design audit in plain language", {
    sce <- scuttle::mockSCE(ncells = 20, ngenes = 30)
    colData(sce)$grp <- rep(c("A", "B"), length.out = ncol(sce))
    sce <- AuditDesign(sce, group_by = "grp")
    n <- Next(sce)
    expect_false(is.null(n$design))
    out <- capture.output(print(n))
    expect_true(any(grepl("Design: ", out, fixed = TRUE)))
    expect_true(any(grepl("unit:", out, fixed = TRUE)))
})

test_that("gate labels are human-readable", {
    sce <- scuttle::mockSCE(ncells = 20, ngenes = 30)
    n <- Next(sce)
    expect_identical(n$gates$de$label, "differential expression")
    expect_identical(n$gates$fate_drivers$label, "fate drivers")
    expect_false(is.null(n$gates$de$gate))
})

test_that("quick depth defers backend-loading gates; full runs them", {
    sce <- scuttle::mockSCE(ncells = 20, ngenes = 30)
    quick <- Next(sce, depth = "quick")
    full <- Next(sce, depth = "full")
    expect_identical(length(quick$gates), length(full$gates))
    deferred <- vapply(quick$gates, function(g) {
        identical(g$status, "deferred_quick_mode")
    }, logical(1L))
    expect_true(any(deferred))
    expect_true(all(names(quick$gates)[deferred] %in% c("spatial", "cnv")))
    expect_false(any(vapply(full$gates, function(g) {
        identical(g$status, "deferred_quick_mode")
    }, logical(1L))))
})

test_that("Doctor is an alias for Next", {
    expect_identical(Doctor, Next)
})
