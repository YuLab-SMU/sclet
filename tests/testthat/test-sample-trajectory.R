## Trajectory through the sample embedding.
##
## The embedding record is written by hand here so the tests exercise the
## ordering itself, without miloR or a real dataset.

# An SCE carrying only a `sample_embedding` record with known coordinates.
make_embedding_sce <- function(coords, sample_design = NULL) {
    sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
    embedding <- data.frame(
        sample = rownames(coords),
        as.data.frame(coords),
        stringsAsFactors = FALSE
    )
    rownames(embedding) <- embedding$sample
    sclet_set_analysis_state(
        object = sce,
        type = "sample_embedding",
        id = "se",
        method = "miloR::nhoodCounts/pca",
        artifacts = list(
            analysis_key = "sample_embedding",
            embedding = embedding,
            sample_design = sample_design
        )
    )
}

# Twelve samples along a curve, two dimensions with real spread in both.
# A one-dimensional fixture is not enough: `TrajectoryUtils` inverts the
# between-cluster covariance, so a straight line with a flat second axis dies
# inside `solve()` (measured 2026-11-15).
line_coords <- function(n = 12L) {
    t <- seq(0, 1, length.out = n)
    matrix(
        c(t * 4 - 2, sin(t * pi)),
        nrow = n,
        dimnames = list(paste0("s", seq_len(n)), c("PC1", "PC2"))
    )
}

test_that("the pseudotime reproduces a known ordering", {
    skip_if_not_installed("slingshot")
    coords <- line_coords()
    sce <- make_embedding_sce(coords)

    out <- RunSampleTrajectory(sce,
        group = rep(c("a", "b", "c"), each = 4),
        start_cluster = "a"
    )

    expect_true(has_sample_trajectory(out))
    record <- get_sample_trajectory(out)
    expect_identical(record$method, "slingshot::slingshot")
    # `root_source` lives in the state record's params; the top level only
    # carried it through the legacy `analyses` slot, which is no longer written.
    expect_identical(record$params$root_source, "supplied")
    expect_identical(record$inputs$start_cluster, "a")

    ordering <- record$artifacts$pseudotime
    expect_equal(nrow(ordering), nrow(coords))
    expect_identical(ordering$sample, rownames(coords))
    # Samples start at the root, so pseudotime must rise along the line.
    expect_gt(abs(stats::cor(ordering$pseudotime, coords[, "PC1"])), 0.95)
    expect_equal(min(ordering$pseudotime, na.rm = TRUE), 0,
        tolerance = 1e-8)
})

test_that("one column per lineage is kept", {
    skip_if_not_installed("slingshot")
    sce <- make_embedding_sce(line_coords())
    out <- RunSampleTrajectory(sce,
        group = rep(c("a", "b", "c"), each = 4),
        start_cluster = "a"
    )
    record <- get_sample_trajectory(out)
    expect_equal(record$summary$n_lineages, 1L)
    expect_true("lineage1" %in% colnames(record$artifacts$pseudotime_by_lineage))
})

test_that("clusters can be cut from the sample dendrogram", {
    skip_if_not_installed("slingshot")
    sce <- make_embedding_sce(line_coords())
    out <- RunSampleTrajectory(sce, n_clusters = 3, start_cluster = "c1")
    record <- get_sample_trajectory(out)
    expect_equal(record$summary$n_clusters, 3L)
    expect_equal(length(unique(record$artifacts$pseudotime$cluster)), 3L)
})

test_that("a design column can supply the clusters", {
    skip_if_not_installed("slingshot")
    coords <- line_coords()
    design <- data.frame(
        sample = rownames(coords),
        condition = rep(c("low", "mid", "high"), each = 4),
        stringsAsFactors = FALSE
    )
    rownames(design) <- design$sample
    sce <- make_embedding_sce(coords, sample_design = design)

    out <- RunSampleTrajectory(sce, group = "condition", start_cluster = "low")
    record <- get_sample_trajectory(out)
    expect_setequal(
        unique(record$artifacts$pseudotime$cluster),
        c("low", "mid", "high")
    )
})

test_that("an automatic root is labelled as automatic", {
    skip_if_not_installed("slingshot")
    sce <- make_embedding_sce(line_coords())
    out <- RunSampleTrajectory(sce, group = rep(c("a", "b", "c"), each = 4))
    expect_identical(get_sample_trajectory(out)$params$root_source, "automatic")
})

test_that("the trajectory refuses what it cannot honour", {
    skip_if_not_installed("slingshot")
    sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
    expect_error(RunSampleTrajectory(sce), "Run RunSampleEmbedding\\(\\) first")

    with_embedding <- make_embedding_sce(line_coords())
    expect_error(RunSampleTrajectory(with_embedding),
        "Supply `group`")
    expect_error(RunSampleTrajectory(with_embedding, n_clusters = 1),
        "between 2 and n_samples - 1")
    expect_error(
        RunSampleTrajectory(with_embedding, n_clusters = 3, start_cluster = "nope"),
        "is not one of the clusters"
    )
    expect_error(
        RunSampleTrajectory(with_embedding, group = rep("a", 12)),
        "at least two clusters"
    )
})

test_that("constant coordinates are dropped, not handed to solve()", {
    skip_if_not_installed("slingshot")
    coords <- cbind(line_coords(), PC3 = 0)
    sce <- make_embedding_sce(coords)
    out <- RunSampleTrajectory(sce, n_clusters = 3, start_cluster = "c1")
    expect_identical(
        get_sample_trajectory(out)$params$coordinates_used,
        c("PC1", "PC2")
    )

    # With only one coordinate carrying spread there is nothing to fit a curve
    # in, and the message says which call to change.
    flat <- cbind(PC1 = seq(-2, 2, length.out = 12), PC2 = 0)
    rownames(flat) <- paste0("s", seq_len(12))
    sce2 <- make_embedding_sce(flat)
    expect_error(
        RunSampleTrajectory(sce2, n_clusters = 3, start_cluster = "c1"),
        "at least two coordinates with non-zero spread"
    )
})

test_that("a degenerate cluster is named when slingshot cannot fit", {
    skip_if_not_installed("slingshot")
    # Every sample on one line: each cluster's covariance is rank 1, so
    # `slingshot` fails inside solve(). Before the diagnostic this surfaced as
    # "Lapack routine dgesv: system is exactly singular" and named nothing.
    coords <- cbind(PC1 = as.numeric(1:9), PC2 = as.numeric(1:9))
    rownames(coords) <- paste0("s", 1:9)
    sce <- make_embedding_sce(coords)

    err <- tryCatch(
        RunSampleTrajectory(sce, group = rep(c("a", "b", "c"), each = 3),
                            start_cluster = "a"),
        error = function(e) conditionMessage(e)
    )
    expect_match(err, "Cluster geometry")
    expect_match(err, "condition number")
    expect_match(err, "most degenerate cluster")
    expect_match(err, "n=3")
})

test_that("a single-sample cluster is refused before slingshot runs", {
    skip_if_not_installed("slingshot")
    coords <- cbind(PC1 = as.numeric(seq(-2, 2, length.out = 9)),
                    PC2 = as.numeric(sin(seq(0, pi, length.out = 9))))
    rownames(coords) <- paste0("s", 1:9)
    sce <- make_embedding_sce(coords)
    err <- tryCatch(
        RunSampleTrajectory(sce, group = c(rep("a", 4), rep("b", 4), "c")),
        error = function(e) conditionMessage(e)
    )
    expect_match(err, "fewer than 2 samples")
    expect_match(err, "c=1")
})
