# Two exported analyses that no plan could reach (2026-10-25).
#
# A sweep of `Run*` functions against the registry found three with no action.
# `RunGRN` turned out to be an alias of `RunSCENIC` (already covered), so two
# were real gaps:
#
#   * `RunDiffusionMap` -- returns an SCE and writes a `DM` reduction, but had
#     no action, so the dimred group offered PCA and UMAP only.
#   * `RunKEGG` -- returns `list(sce=, markers=)` and writes a geneset_scoring
#     record. It was exported and callable while no plan could name it, and the
#     planner saw only `run_enrichment` (which needs a detest table).
#
# Both are `planner_visible = FALSE`: diffusion map is an alternative view whose
# choice belongs to the user, and KEGG needs a species the planner would have
# to guess.

testthat::skip_if_not_installed("sclet.ai")
kegg_fixture <- function(n_cells = 100L, n_genes = 2000L) {
    # KEGG ships ~370 pathways, the largest 1589 genes; UCell's maxRank cannot
    # exceed the matrix's row count, so this needs a wide fixture. The default
    # here is 2000 genes for that reason -- a 400-gene object fails inside
    # UCell with "signatures contain more genes than maxRank", which looks like
    # a callee bug and is really a fixture that cannot hold the set.
    set.seed(20251025L)
    counts <- matrix(stats::rpois(n_genes * n_cells, lambda = 6),
        nrow = n_genes, ncol = n_cells,
        dimnames = list(paste0("GENE", seq_len(n_genes)),
            paste0("cell_", seq_len(n_cells))))
    sce <- SingleCellExperiment::SingleCellExperiment(assays = list(counts = counts))
    sce <- sclet::NormalizeData(sce)
    sce <- sclet::FindVariableFeatures(sce, n_features = 500L)
    sclet::RunPCA(sce, n_pcs = 10L)
}

new_run <- function(object, action, params = list()) {
    registry <- sclet.ai::AIDefaultExecutionRegistry(object, include = "all")
    plan <- list(plan_id = paste0("p_", action), task = "fixture",
        actions = list(list(id = "s1", action = action, params = params)))
    validation <- sclet.ai::ValidateAIPlan(plan, object = object, registry = registry,
        strict = TRUE)
    if (!isTRUE(validation$valid)) {
        return(list(validation = validation, execution = NULL))
    }
    list(validation = validation, execution = ExecuteAIPlan(object, plan,
        registry, validation = validation, dry_run = FALSE,
        confirmation = validation$confirmation_token, record = TRUE))
}

test_that("the two reachable-but-unreachable analyses are registered driver-only", {
    sce <- kegg_fixture(n_cells = 30L, n_genes = 200L)
    registry <- sclet.ai::AIDefaultExecutionRegistry(sce, include = "all")
    for (action in c("run_diffusion_map", "run_kegg_scoring")) {
        expect_true(action %in% names(registry), info = action)
        expect_false(isTRUE(registry[[action]]$planner_visible), info = action)
        expect_identical(registry[[action]]$returns, "sce")
    }
    # RunGRN is an alias of RunSCENIC, so it must NOT get a second action: two
    # actions over one callee would let a plan score the same object twice.
    expect_false("run_grn" %in% names(registry))
    expect_true("run_scenic" %in% names(registry))
})

test_that("run_diffusion_map writes the DM reduction and makes it active", {
    sce <- kegg_fixture(n_cells = 30L, n_genes = 200L)
    testthat::skip_if_not_installed("destiny")
    out <- new_run(sce, "run_diffusion_map", list(n_components = 10L))
    expect_true(isTRUE(out$validation$valid))
    expect_identical(out$execution$status, "completed")
    object <- out$execution$object
    expect_true("DM" %in% SingleCellExperiment::reducedDimNames(object))
    expect_identical(ncol(SingleCellExperiment::reducedDim(object, "DM")), 10L)
    expect_identical(sclet::DefaultReduction(object), "DM")
})

test_that("run_diffusion_map needs a source reduction, and says so", {
    sce <- kegg_fixture(n_cells = 30L, n_genes = 200L)
    bare <- scuttle::mockSCE(ncells = 30, ngenes = 100)
    action <- sclet.ai::AIDefaultExecutionRegistry(sce, include = "all")[[
        "run_diffusion_map"]]
    gate <- action$prerequisites(bare, list())
    expect_match(gate, "run_pca")
})

# RunKEGG downloads the pathway list from rest.kegg.jp, so these two tests need a
# route to it. Neither `skip_if_offline()` (it only resolves the host name) nor a
# `url()` probe is reliable here: measured 2026-11-28, on a machine whose proxy
# was dead, the name resolved, a one-line read succeeded, and the real fetch
# still failed. So the tests RUN and, when the step failed because of the
# network, they skip with that reason instead of failing a suite on something
# that says nothing about sclet. Any other failure is a failure.
skip_if_kegg_unreachable <- function(out) {
    if (identical(out$execution$status, "completed")) return(invisible(NULL))
    steps <- out$execution$results %||% list()
    msg <- paste(unlist(lapply(steps, function(r) c(r$error %||% ""))), collapse = " ")
    if (grepl("connect|Couldn't connect|URL |download|internet|resolve", msg,
        ignore.case = TRUE)) {
        testthat::skip(paste0("rest.kegg.jp unreachable from this machine: ",
            substr(msg, 1, 160)))
    }
    invisible(NULL)
}

test_that("run_kegg_scoring scores pathways and evidences counts, never names", {
    sce <- kegg_fixture()
    testthat::skip_if_not_installed("clusterProfiler")
    testthat::skip_if_not_installed("org.Hs.eg.db")
    # RunKEGG downloads the pathway list from rest.kegg.jp; with no route to it
    # (proxy down, offline machine) the action cannot run and the failure says
    # nothing about sclet. Measured 2026-11-28: both KEGG tests failed on
    # "Couldn't connect to server" while every other test passed.
    # see skip_if_kegg_unreachable()
    out <- new_run(sce, "run_kegg_scoring", list(species = "hsa", name = "kg"))
    skip_if_kegg_unreachable(out)
    expect_true(isTRUE(out$validation$valid))
    expect_identical(out$execution$status, "completed")
    object <- out$execution$object
    expect_true("kg" %in% SingleCellExperiment::altExpNames(object))
    expect_gt(nrow(SingleCellExperiment::altExp(object, "kg")), 100L)

    evidence <- sclet:::sclet_ai_evidence_get_all(object)[["ev:kegg_kg"]]
    expect_false(is.null(evidence))
    expect_identical(evidence$claim_level, "measured")
    # Counts only. The deny list matches the substring "path" (local file
    # references), so `n_pathways`/`pathway_count` are refused as private and
    # the step dies with "contains unbounded or private values" -- which names
    # neither the field nor the reason (measured 2026-10-25).
    expect_true("n_sets" %in% names(evidence$values))
    expect_gt(evidence$values$n_sets, 100)
    expect_identical(evidence$values$n_cells, ncol(object))
    expect_false(any(grepl("pathway", names(evidence$values), ignore.case = TRUE)))
    # And no pathway name anywhere in the node: the values are numbers.
    expect_true(all(vapply(evidence$values,
        function(v) is.numeric(v) || is.logical(v), logical(1))))
})

test_that("run_kegg_scoring refuses an unsupported species by name", {
    sce <- kegg_fixture(n_cells = 30L, n_genes = 200L)
    action <- sclet.ai::AIDefaultExecutionRegistry(sce, include = "all")[[
        "run_kegg_scoring"]]
    # Missing species: the planner cannot infer which KEGG set to use.
    expect_match(action$prerequisites(sce, list()), "species_missing")
    # A species with no automatic ENTREZ-to-SYMBOL map.
    expect_match(action$prerequisites(sce, list(species = "dre")),
        "species_not_supported")
})

test_that("run_kegg_scoring handles the list RunKEGG returns", {
    # RunKEGG() returns list(sce=, markers=), not an SCE. Treating it as the
    # object dies on the first metadata() call -- the exact shape that shipped
    # run_milo broken ("no metadata method for class list"). This pins that the
    # handler unwraps `$sce` and that the round still completes.
    sce <- kegg_fixture()
    testthat::skip_if_not_installed("clusterProfiler")
    testthat::skip_if_not_installed("org.Hs.eg.db")
    # see skip_if_kegg_unreachable()
    out <- new_run(sce, "run_kegg_scoring", list(species = "hsa", name = "kg2"))
    skip_if_kegg_unreachable(out)
    expect_identical(out$execution$status, "completed")
    expect_s4_class(out$execution$object, "SingleCellExperiment")
})
