# Clarification questions are chosen by the refusing gate's NAME, not by a
# substring of the error. Substring matching turned `logcounts_assay_missing`
# into the counts-assay question ("read raw data with sclet::Read10X()"), which is the
# wrong advice for an object that has counts but was never normalised.

testthat::skip_if_not_installed("sclet.ai")
test_that("a gate is matched by its exact name, not as a substring of a longer one", {
    f <- sclet.ai:::sclet_ai_format_clarification
    logc <- f("prerequisites not met for action s1: logcounts_assay_missing: logcounts assay is required; run normalize_data first")
    expect_false(identical(logc$questions[[1]]$id, "counts_assay"))
    expect_identical(logc$questions[[1]]$id, "unclassified")

    cnt <- f("prerequisites not met for action s2: counts_assay_missing: no counts assay")
    expect_identical(cnt$questions[[1]]$id, "counts_assay")

    red <- f("prerequisites not met for action u1: reduction_missing: a valid source reduction is required")
    expect_identical(red$questions[[1]]$id, "reduction")
})

test_that("the gate parser reads the step form and the bare form", {
    g <- sclet.ai:::sclet_ai_error_gate
    expect_identical(g("prerequisites not met for action s1: graph_missing: run find_neighbors first"),
        "graph_missing")
    expect_identical(g("design_semantics_not_confirmed: confirm the batch role"),
        "design_semantics_not_confirmed")
    expect_true(is.na(g("invalid params for action t1: missing required parameter(s): start_cluster")))
})

test_that("an error without a gate prefix still matches whole tokens only", {
    f <- sclet.ai:::sclet_ai_format_clarification
    expect_identical(f("start_cluster_missing")$questions[[1]]$id, "trajectory_root")
    expect_identical(f("something about my_reduction_missing_flag")$questions[[1]]$id, "unclassified")
})

test_that("the blocked action comes from the refused step when the plan is given", {
    sce <- scuttle::mockSCE(ncells = 40, ngenes = 60)
    registry <- sclet.ai::AIDefaultExecutionRegistry(sce, include = "all")
    plan <- list(plan_id = "x", task = "x",
        actions = list(list(id = "u1", action = "run_umap")))
    v <- sclet.ai::ValidateAIPlan(plan, object = sce, registry = registry, strict = FALSE)
    out <- sclet.ai:::sclet_ai_format_clarification(v$errors, plan = plan)
    q <- out$questions[[1]]
    expect_identical(q$id, "reduction")
    # Without the plan the catalog default named run_trajectory, which is not
    # the step that was refused.
    expect_identical(q$blocked_action, "run_umap")
    expect_identical(q$related_function, "run_pca")
})
