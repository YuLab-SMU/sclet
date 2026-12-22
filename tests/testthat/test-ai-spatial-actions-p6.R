# The spatial and multimodal actions P6 adds (M3, M4).
#
# Three actions, and each pins the thing that was measured to be wrong while it
# was built rather than the happy path alone:
#   * both SVP actions read their record's counts from `summary`/`artifacts`,
#     which is where they actually live -- reading them off the top level gives
#     NA and a silent zero, which is the failure this file exists to catch;
#   * `run_spatial_colocalization` refuses a single feature set that cannot be
#     correlated;
#   * `run_multimodal_registration` must be able to unblock
#     `check_multimodal_readiness` inside ONE plan, which is the only way the
#     readiness action can ever first fire.

testthat::skip_if_not_installed("sclet.ai")
sar_fixture <- function(n_spots = 200L, n_genes = 40L) {
    set.seed(20251024L)
    counts <- matrix(stats::rpois(n_genes * n_spots, lambda = 8),
        nrow = n_genes, ncol = n_spots,
        dimnames = list(paste0("gene_", seq_len(n_genes)),
            paste0("spot_", seq_len(n_spots))))
    coldata <- S4Vectors::DataFrame(
        x = stats::runif(n_spots), y = stats::runif(n_spots),
        celltype_A = stats::runif(n_spots), celltype_B = stats::runif(n_spots))
    SpatialExperiment::SpatialExperiment(
        assays = list(counts = counts, logcounts = log1p(counts)),
        colData = coldata,
        spatialCoords = cbind(coldata$x, coldata$y))
}

sar_cite_fixture <- function(n_cells = 40L, n_genes = 30L, n_adt = 5L) {
    sce <- scuttle::mockSCE(ncells = n_cells, ngenes = n_genes)
    adt <- SingleCellExperiment::SingleCellExperiment(
        assays = list(counts = matrix(1, nrow = n_adt, ncol = n_cells,
            dimnames = list(paste0("ADT", seq_len(n_adt)), colnames(sce)))))
    SingleCellExperiment::altExp(sce, "ADT") <- adt
    sce
}

sar_run <- function(object, action, params = list()) {
    registry <- sclet.ai::AIDefaultExecutionRegistry(object, include = "all")
    plan <- list(
        plan_id = paste0("p_", action), task = "fixture",
        actions = list(list(id = "s1", action = action, params = params)))
    validation <- sclet.ai::ValidateAIPlan(plan, object = object, registry = registry,
        strict = TRUE)
    if (!isTRUE(validation$valid)) {
        return(list(validation = validation, execution = NULL))
    }
    execution <- ExecuteAIPlan(object, plan, registry, validation = validation,
        dry_run = FALSE, confirmation = validation$confirmation_token,
        record = TRUE)
    list(validation = validation, execution = execution)
}

skip_without_svp <- function() {
    testthat::skip_if_not_installed("SVP")
    testthat::skip_if_not_installed("SpatialExperiment")
}

test_that("the two SVP actions are registered driver-only in the spatial group", {
    sce <- sar_fixture()
    registry <- sclet.ai::AIDefaultExecutionRegistry(sce, include = "all")
    for (action in c("run_spatial_colocalization", "run_spatial_niche")) {
        expect_true(action %in% names(registry), info = action)
        descriptor <- registry[[action]]
        expect_false(isTRUE(descriptor$planner_visible), info = action)
        expect_identical(descriptor$returns, "sce")
        expect_true(descriptor$mutates_object)
        expect_identical(descriptor$estimated_cost, "medium")
    }
    # The planner's catalog is the planner's view: a user-owned feature set
    # cannot be invented, so neither action may appear there.
    catalog <- sclet:::sclet_ai_describe_registry(registry)
    expect_false("run_spatial_colocalization" %in% names(catalog))
    expect_false("run_spatial_niche" %in% names(catalog))
})

test_that("colocalization records counts where they actually live", {
    skip_without_svp()
    sce <- sar_fixture()
    out <- sar_run(sce, "run_spatial_colocalization",
        list(features = c("celltype_A", "celltype_B"), permutation = 5L,
            name = "coloc_fixture"))
    expect_true(isTRUE(out$validation$valid))
    expect_identical(out$execution$status, "completed")
    evidence <- sclet:::sclet_ai_evidence_get_all(out$execution$object)[[
        "ev:spatial_coloc_coloc_fixture"]]
    expect_false(is.null(evidence))
    # `associated`, not `measured`: SVP's Lee is a permutation statistic.
    expect_identical(evidence$claim_level, "associated")
    # The counts come from summary/artifacts. A NA here is the exact defect
    # this test is for: the record nests them, and reading the top level
    # yields NA (n_features) or a silent zero (features_promoted).
    expect_identical(evidence$values$n_features, 2)
    expect_identical(evidence$values$n_spots, 200L)
    expect_true(isTRUE(evidence$values$features_promoted))
    # Evidence values stay in the numeric/logical domain: no Lee matrix.
    expect_true(all(vapply(evidence$values,
        function(v) is.numeric(v) || is.logical(v), logical(1))))
})

test_that("niche records the feature set it actually tested", {
    skip_without_svp()
    sce <- sar_fixture()
    out <- sar_run(sce, "run_spatial_niche",
        list(features = c("celltype_A", "celltype_B"), name = "niche_fixture"))
    expect_identical(out$execution$status, "completed")
    evidence <- sclet:::sclet_ai_evidence_get_all(out$execution$object)[[
        "ev:spatial_niche_niche_fixture"]]
    expect_identical(evidence$values$n_features, 2)
    expect_true(isTRUE(evidence$values$features_promoted))
    expect_identical(evidence$claim_level, "associated")
})

test_that("colocalization refuses a feature set of one", {
    sce <- sar_fixture()
    action <- sclet.ai::AIDefaultExecutionRegistry(sce, include = "all")[[
        "run_spatial_colocalization"]]
    gate <- action$prerequisites(sce, list(features = "celltype_A"))
    expect_match(gate, "features_insufficient")
})

test_that("the SVP gates name what to add, not the action", {
    testthat::skip_if_not_installed("SVP")
    # No coordinates on either path: SVP cannot build a neighbour graph.
    no_coords <- sp_bare_object <- SingleCellExperiment::SingleCellExperiment(
        assays = list(counts = matrix(1, nrow = 3, ncol = 12),
            logcounts = matrix(1, nrow = 3, ncol = 12)))
    action <- sclet.ai::AIDefaultExecutionRegistry(no_coords, include = "all")[[
        "run_spatial_colocalization"]]
    expect_match(action$prerequisites(no_coords, list(features = c("a", "b"))),
        "spatial_coords_missing")
})

test_that("multimodal registration unblocks readiness inside one plan", {
    # Before this action existed, `check_multimodal_readiness` could only ever
    # return a refusal: nothing on an object ever created the record it reads.
    # A two-step plan is the only way it can first fire, and it only validates
    # because the gate reads the plan's own promise.
    sce <- sar_cite_fixture()
    registry <- sclet.ai::AIDefaultExecutionRegistry(sce, include = "all")
    plan <- list(
        plan_id = "p_mm_chain", task = "register then check readiness",
        actions = list(
            list(id = "s1", action = "run_multimodal_registration",
                params = list(name = "mm")),
            list(id = "s2", action = "check_multimodal_readiness",
                params = list(), depends_on = "s1")))
    validation <- sclet.ai::ValidateAIPlan(plan, object = sce, registry = registry,
        strict = TRUE)
    expect_true(isTRUE(validation$valid))
    execution <- ExecuteAIPlan(sce, plan, registry, validation = validation,
        dry_run = FALSE, confirmation = validation$confirmation_token,
        record = TRUE)
    expect_identical(execution$status, "completed")
    statuses <- vapply(execution$results,
        function(r) as.character(r$status %||% ""), character(1))
    expect_true(all(statuses == "completed"))
})

test_that("multimodal registration says it is not an analysis, and evidences 'observed'", {
    sce <- sar_cite_fixture()
    action <- sclet.ai::AIDefaultExecutionRegistry(sce, include = "all")[[
        "run_multimodal_registration"]]
    # The first sentence is the contract: a reader must not take a registered
    # modality for an analysed one.
    expect_match(action$description, "does NOT analyse it")
    out <- sar_run(sce, "run_multimodal_registration", list(name = "mm"))
    expect_identical(out$execution$status, "completed")
    # ONE node per modality, named and sourced on that modality. A single
    # aggregate node carried the SUM under the first record's id, so with two
    # modalities the node said 12 while its own source held 5 -- a citable
    # number the record behind it cannot reproduce (measured 2026-10-24).
    evidence <- sclet:::sclet_ai_evidence_get_all(out$execution$object)[[
        "ev:multimodal_register_mm_ADT"]]
    expect_false(is.null(evidence))
    expect_identical(evidence$claim_level, "observed")
    expect_identical(evidence$source, "mm_ADT")
    # n_features comes from the modality record's `artifacts`; `summary` holds
    # only the modality label, so the wrong path reports 0.
    expect_identical(evidence$values$n_features, 5L)
})

test_that("each modality's evidence matches the record it cites", {
    # The check above passes for one modality; this is the case that failed:
    # two modalities, two nodes, and every number reproducible from its source.
    sce <- scuttle::mockSCE(ncells = 40, ngenes = 30)
    add_modality <- function(object, name, n_features, prefix) {
        SingleCellExperiment::altExp(object, name) <-
            SingleCellExperiment::SingleCellExperiment(assays = list(counts =
                matrix(1, nrow = n_features, ncol = ncol(object),
                    dimnames = list(paste0(prefix, seq_len(n_features)),
                        colnames(object)))))
        object
    }
    sce <- add_modality(sce, "ADT", 5L, "ADT")
    sce <- add_modality(sce, "ATAC", 7L, "ATAC")
    out <- sar_run(sce, "run_multimodal_registration", list(name = "mm"))
    expect_identical(out$execution$status, "completed")
    object <- out$execution$object
    evidence <- sclet:::sclet_ai_evidence_get_all(object)
    records <- sclet:::sclet_get_state_records(object, "multimodal")
    modality_nodes <- grep("^ev:multimodal_register_mm_", names(evidence),
        value = TRUE)
    expect_setequal(
        sub("^ev:multimodal_register_", "", modality_nodes),
        names(records))
    for (node in modality_nodes) {
        source <- evidence[[node]]$source
        expect_true(source %in% names(records), info = node)
        expect_identical(evidence[[node]]$values$n_features,
            as.integer(records[[source]]$artifacts$n_features), info = node)
    }
    # No aggregate node: a total across modalities belongs to no single record,
    # so there is nothing honest to cite it from.
    expect_false("ev:multimodal_register_mm" %in% names(evidence))
})

test_that("registration refuses an object with no modality attached", {
    sce <- scuttle::mockSCE(ncells = 20, ngenes = 20)
    action <- sclet.ai::AIDefaultExecutionRegistry(sce, include = "all")[[
        "run_multimodal_registration"]]
    expect_match(action$prerequisites(sce, list()),
        "no_modality_present")
})
