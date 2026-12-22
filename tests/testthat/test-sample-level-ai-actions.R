## The sample-level AI actions: registration, gates, deferred projection and
## the bounded evidence node.

# An SCE carrying a Milo record with neighbourhood counts, which is what the
# actions consume. Written by hand so the tests do not need miloR.
testthat::skip_if_not_installed("sclet.ai")
with_milo_counts <- function(n_samples = 4L, n_nhoods = 3L) {
    cells_per_sample <- 5L
    sce <- scuttle::mockSCE(
        ncells = n_samples * cells_per_sample, ngenes = 50
    )
    samples <- paste0("s", seq_len(n_samples))
    SummarizedExperiment::colData(sce)$sample <- rep(samples, each = cells_per_sample)
    SummarizedExperiment::colData(sce)$condition <-
        rep(rep(c("a", "b"), length.out = n_samples), each = cells_per_sample)
    # A numeric sample-level measurement, constant within a sample: the
    # association action needs a measured quantity, not a label.
    SummarizedExperiment::colData(sce)$severity <-
        rep(seq_len(n_samples) / n_samples, each = cells_per_sample)
    # Structured rather than hand-written: an arbitrary 3 x 4 table can put
    # the sample embedding in a degenerate place and slingshot then fails for
    # reasons that have nothing to do with the action under test (measured
    # 2026-11-15).
    counts <- outer(
        seq_len(n_nhoods), seq_len(n_samples),
        function(i, j) 10 + (i * 3) %% 7 + j
    )
    dimnames(counts) <- list(paste0("n", seq_len(n_nhoods)), samples)
    sclet_set_analysis_state(
        object = sce, type = "milo", id = "milo",
        method = "miloR",
        inputs = list(sample_col = "sample", condition_col = "condition"),
        artifacts = list(nhood_counts = counts)
    )
}

test_that("the sample-level actions belong to the milo group", {
    sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
    registry <- sclet.ai::AIDefaultExecutionRegistry(sce, include = "milo")
    expected <- c("run_sample_embedding", "run_sample_trajectory",
        "run_sample_trajectory_association")
    expect_true(all(expected %in% names(registry)))

    read_only <- sclet.ai::AIDefaultExecutionRegistry(sce, include = "read")
    expect_false(any(expected %in% names(read_only)))
})

test_that("the gates name what is missing", {
    sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
    registry <- sclet.ai::AIDefaultExecutionRegistry(sce, include = "milo")

    expect_match(
        registry$run_sample_embedding$prerequisites(sce, list(), planned = list()),
        "milo_record_missing"
    )
    expect_match(
        registry$run_sample_trajectory$prerequisites(sce, list(), planned = list()),
        "sample_embedding_missing"
    )
    expect_match(
        registry$run_sample_trajectory_association$prerequisites(sce, list(),
            planned = list()),
        "sample_trajectory_missing"
    )

    # A trajectory with no cluster specification is refused rather than given
    # a default branch count.
    with_embedding <- with_milo_counts()
    with_embedding <- RunSampleEmbedding(with_embedding)
    expect_match(
        registry$run_sample_trajectory$prerequisites(with_embedding, list(),
            planned = list()),
        "cluster_spec_missing"
    )
})

test_that("a sample-level chain validates before anything has run", {
    cd <- SummarizedExperiment::colData(scuttle::mockSCE(ncells = 12, ngenes = 60))
    sce <- scuttle::mockSCE(ncells = 120, ngenes = 200)
    cd <- SummarizedExperiment::colData(sce)
    cd$donor <- rep(paste0("d", 1:4), each = 30)
    cd$condition <- rep(c("ctrl", "ctrl", "stim", "stim"), each = 30)
    SummarizedExperiment::colData(sce) <- cd
    sce <- sclet::RunPCA(sce, n_pcs = 10)

    registry <- sclet.ai::AIDefaultExecutionRegistry(sce, include = "all")
    plan <- list(plan_id = "sample_level", task = "sample level structure",
        actions = list(
            list(id = "s1", action = "run_pca", params = list()),
            list(id = "s2", action = "confirm_design",
                params = list(specimen = "donor", condition = "condition")),
            list(id = "s3", action = "run_milo",
                params = list(sample_col = "donor", condition_col = "condition",
                    contrasts = "stim - ctrl"), depends_on = "s2"),
            list(id = "s4", action = "run_sample_embedding", params = list(),
                depends_on = "s3"),
            list(id = "s5", action = "run_sample_trajectory",
                params = list(n_clusters = 2L), depends_on = "s4")))

    validation <- sclet.ai::ValidateAIPlan(plan, object = sce, registry = registry,
        strict = TRUE)
    expect_true(validation$valid)
})

test_that("the embedding handler writes a bounded evidence node", {
    skip_if_not_installed("miloR")
    registry <- sclet.ai::AIDefaultExecutionRegistry(
        scuttle::mockSCE(ncells = 20, ngenes = 50), include = "milo"
    )
    sce <- with_milo_counts()
    result <- registry$run_sample_embedding$handler(sce, list())

    expect_true(has_sample_embedding(result))
    nodes <- sclet_ai_evidence_get_all(result)
    expect_true("ev:sample_embedding_sample_embedding" %in% names(nodes))

    node <- nodes[["ev:sample_embedding_sample_embedding"]]
    expect_equal(node$values$n_samples, 4L)
    expect_identical(node$values$normalisation_models_depth, TRUE)
    # Bounded: no coordinate and no sample label reaches the evidence layer.
    expect_false(any(c("s1", "s2", "s3", "s4") %in% unlist(node$values)))
})

test_that("the association gate refuses a variable outside colData", {
    sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
    registry <- sclet.ai::AIDefaultExecutionRegistry(sce, include = "milo")
    msg <- registry$run_sample_trajectory_association$prerequisites(
        sce, list(variable = "nope"), planned = list()
    )
    expect_match(msg, "sample_trajectory_missing|variable_not_in_colData")
})

test_that("the sample-level chain runs end to end and records three nodes", {
    skip_if_not_installed("miloR")
    skip_if_not_installed("slingshot")
    registry <- sclet.ai::AIDefaultExecutionRegistry(
        scuttle::mockSCE(ncells = 20, ngenes = 50), include = "milo"
    )
    sce <- with_milo_counts(n_samples = 6L, n_nhoods = 5L)

    sce <- registry$run_sample_embedding$handler(sce, list())
    sce <- registry$run_sample_trajectory$handler(sce, list(n_clusters = 2L))
    sce <- registry$run_sample_trajectory_association$handler(
        sce, list(variable = "severity")
    )

    expect_true(has_sample_embedding(sce))
    expect_true(has_sample_trajectory(sce))
    expect_true(has_sample_trajectory_association(sce))

    nodes <- names(sclet_ai_evidence_get_all(sce))
    expect_true(all(c(
        "ev:sample_embedding_sample_embedding",
        "ev:sample_trajectory_sample_trajectory",
        "ev:sample_association_sample_trajectory_association"
    ) %in% nodes))
})

test_that("a categorical association variable is refused in words", {
    skip_if_not_installed("miloR")
    skip_if_not_installed("slingshot")
    registry <- sclet.ai::AIDefaultExecutionRegistry(
        scuttle::mockSCE(ncells = 20, ngenes = 50), include = "milo"
    )
    sce <- with_milo_counts(n_samples = 6L, n_nhoods = 5L)
    sce <- registry$run_sample_embedding$handler(sce, list())
    sce <- registry$run_sample_trajectory$handler(sce, list(n_clusters = 2L))

    expect_error(
        RunSampleTrajectoryAssociation(sce, variable = "condition"),
        "belongs in `group`"
    )
})

test_that("the actions pass input record selectors through and gate on them", {
    skip_if_not_installed("miloR")
    skip_if_not_installed("slingshot")
    registry <- sclet.ai::AIDefaultExecutionRegistry(
        scuttle::mockSCE(ncells = 20, ngenes = 50), include = "milo"
    )
    sce <- with_milo_counts(n_samples = 6L, n_nhoods = 5L)
    sce <- registry$run_sample_embedding$handler(
        sce, list(name = "embA", milo_id = "milo", normalization = "log_cpm")
    )
    sce <- registry$run_sample_embedding$handler(
        sce, list(name = "embB", normalization = "chi_square")
    )
    expect_identical(get_sample_embedding(sce, id = "embA")$inputs$milo_id, "milo")

    # embB is the active embedding; the trajectory is asked for embA.
    gate <- registry$run_sample_trajectory$prerequisites(
        sce, list(embedding_id = "nope", n_clusters = 2L), planned = list()
    )
    expect_match(gate, "sample_embedding_missing")
    sce <- registry$run_sample_trajectory$handler(
        sce, list(embedding_id = "embA", n_clusters = 2L, name = "trA")
    )
    expect_identical(
        get_sample_trajectory(sce, id = "trA")$inputs$embedding_id, "embA"
    )
    expect_match(
        registry$run_sample_trajectory_association$prerequisites(
            sce, list(variable = "severity", trajectory_id = "nope"),
            planned = list()
        ),
        "sample_trajectory_missing"
    )
    sce <- registry$run_sample_trajectory_association$handler(
        sce, list(variable = "severity", trajectory_id = "trA")
    )
    expect_identical(
        get_sample_trajectory_association(sce)$inputs$embedding_id, "embA"
    )
})
