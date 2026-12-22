# The SNN weighting is not a detail: with rank weights (0 .. k - 0.5) the same
# `resolution` means different things at different k -- on pbmc3k, res 0.8 gave 9
# clusters at k = 5, 9 at k = 10 and 5 at k = 20 (measured 2026-11-28). Jaccard
# weights are bounded in [0, 1], so resolution means the same thing at any k and
# lands on Seurat's scale. The default is Jaccard and the type is recorded.

testthat::skip_if_not_installed("sclet.ai")
graph_sce <- function() {
    sce <- scuttle::mockSCE(ncells = 80, ngenes = 200)
    sce <- scuttle::logNormCounts(sce)
    sclet::RunPCA(sce, n_pcs = 10)
}

test_that("the default graph is Jaccard, and its weights are bounded", {
    sce <- graph_sce()
    out <- sclet::FindNeighbors(sce, dims = 1:5, k = 10)
    graph <- sclet:::get_graph(out, "knn_graph", "object")
    weights <- igraph::E(graph)$weight
    expect_true(igraph::is_weighted(graph))
    expect_gte(min(weights), 0)
    expect_lte(max(weights), 1)
    expect_identical(sclet_get_state_record(out, "graph", "knn_graph")$params$type,
        "jaccard")
})

test_that("rank weights are still available and are recorded as such", {
    sce <- graph_sce()
    out <- sclet::FindNeighbors(sce, dims = 1:5, k = 10, snn_type = "rank")
    weights <- igraph::E(sclet:::get_graph(out, "knn_graph", "object"))$weight
    # Rank weights run to k - 0.5, which is exactly why they were the problem.
    expect_gt(max(weights), 1)
    expect_identical(sclet_get_state_record(out, "graph", "knn_graph")$params$type,
        "rank")
})

test_that("an unknown snn_type is refused", {
    sce <- graph_sce()
    expect_error(sclet::FindNeighbors(sce, dims = 1:5, snn_type = "cosine"), "arg")
})

test_that("the graph type reaches the plan schema", {
    sce <- graph_sce()
    registry <- sclet.ai::AIDefaultExecutionRegistry(sce, include = "all")
    expect_true("snn_type" %in% names(registry[["find_neighbors"]]$input_schema))
})
