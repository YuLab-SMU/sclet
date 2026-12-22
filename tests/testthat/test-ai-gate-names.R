## Every refusal of these eight actions starts with a snake_case gate name.
##
## The engine reads the gate as the prefix before the first colon
## (sclet.ai:::sclet_ai_execution_gate_problem()); a prose refusal ("knn_graph is
## required; ...") was reported as the catch-all gate "prerequisites", so an
## execution failure on find_clusters and one on run_integration were
## indistinguishable to anything reading `gate`. The assertions call the live
## prerequisites and the live engine -- nothing reads source text -- and keep
## the human explanation after the colon.

testthat::skip_if_not_installed("sclet.ai")
gn_pattern <- "^[a-z_]+: \\S"

# The gate as the engine extracts it, from the verdict an action returns.
gn_gate <- function(registry, action, object, params) {
    sclet.ai:::sclet_ai_execution_gate_problem(registry[[action]], object, params)$gate
}

# `validate = FALSE` where the schema check refuses the literal params first
# (a length-2 `reduction`): the prerequisite path is then reached only through
# a projected `${step.output.*}` reference, and plan validation reports the
# schema error and skips the prerequisite by design.
gn_expect_gate <- function(object, action, params, gate, explanation = NULL,
                           validate = TRUE) {
    registry <- sclet.ai::AIDefaultExecutionRegistry(object, include = "all")
    verdict <- registry[[action]]$prerequisites(object, params)
    expect_type(verdict, "character")
    expect_match(verdict, gn_pattern, info = action)
    expect_identical(sub(":.*$", "", verdict), gate, info = action)
    if (!is.null(explanation)) {
        expect_match(verdict, explanation, fixed = TRUE, info = action)
    }
    expect_identical(gn_gate(registry, action, object, params), gate, info = action)
    if (!validate) return(invisible(verdict))
    # ...and plan validation carries the name through to its error text.
    plan <- list(plan_id = "gates", task = "gates",
        actions = list(list(id = "s1", action = action, params = params)))
    validation <- sclet.ai::ValidateAIPlan(plan, object = object, registry = registry,
        strict = FALSE)
    expect_false(isTRUE(validation$valid), info = action)
    expect_true(any(startsWith(validation$errors,
        paste0("prerequisites not met for action s1: ", gate, ": "))),
        info = paste(action, paste(validation$errors, collapse = " | ")))
    invisible(verdict)
}

gn_bare <- function() scuttle::mockSCE(ncells = 40, ngenes = 50)

gn_pca <- function() {
    sce <- suppressMessages(sclet::NormalizeData(gn_bare()))
    suppressMessages(sclet::RunPCA(sce, n_pcs = 10))
}

test_that("each of the eight actions refuses a bare mockSCE with a named gate", {
    sce <- gn_bare()
    gn_expect_gate(sce, "find_variable_features", list(), "logcounts_assay_missing",
        "run normalize_data first")
    gn_expect_gate(sce, "scale_data", list(), "assay_missing",
        "assay is not available: logcounts")
    gn_expect_gate(sce, "run_umap", list(), "reduction_missing",
        "a valid source reduction is required")
    skip_if_not_installed("destiny")
    gn_expect_gate(sce, "run_diffusion_map", list(), "reduction_missing",
        "a valid source reduction is required")
})

test_that("graph, integration and DE gates are named on a bare mockSCE", {
    sce <- gn_bare()
    gn_expect_gate(sce, "find_neighbors", list(), "reduction_missing",
        "reduction is not available: PCA")
    gn_expect_gate(sce, "find_clusters", list(), "graph_missing",
        "run find_neighbors first")
    gn_expect_gate(sce, "run_integration", list(), "batch_missing",
        "missing required parameter: batch")
    gn_expect_gate(sce, "run_integration", list(batch = "no_such_column"),
        "batch_column_missing", "batch column is not available in colData: no_such_column")
    gn_expect_gate(sce, "run_de_test", list(), "cluster_identity_missing",
        "cluster identity is not set")
})

test_that("the reduction and dims paths of run_umap / find_neighbors are named", {
    sce <- gn_pca()
    gn_expect_gate(sce, "run_umap", list(reduction = c("PCA", "UMAP")),
        "reduction_invalid", "single reduction name", validate = FALSE)
    gn_expect_gate(sce, "find_neighbors", list(reduction = c("PCA", "UMAP"), dims = 1:5),
        "reduction_invalid", "single reduction name", validate = FALSE)
    gn_expect_gate(sce, "run_umap", list(dims = c(1L, 10L)),
        "dims_range_ambiguous", "is two dimensions (1 and 10)")
    gn_expect_gate(sce, "find_neighbors", list(dims = c(1L, 10L)),
        "dims_range_ambiguous", "is two dimensions (1 and 10)")
    gn_expect_gate(sce, "find_neighbors", list(), "dims_missing",
        "dims must be within the selected reduction")
    gn_expect_gate(sce, "find_neighbors", list(dims = 1:50), "dims_out_of_range",
        "dims must be within the selected reduction (1..10)")
    gn_expect_gate(sce, "scale_data", list(features = c("no_such_gene_1", "no_such_gene_2")),
        "features_invalid")
    # Controls: the same actions pass when the condition holds.
    registry <- sclet.ai::AIDefaultExecutionRegistry(sce, include = "all")
    expect_true(isTRUE(registry$run_umap$prerequisites(sce, list(dims = 1:5))))
    expect_true(isTRUE(registry$find_neighbors$prerequisites(sce, list(dims = 1:5))))
    expect_true(isTRUE(registry$find_variable_features$prerequisites(sce, list())))
    expect_true(isTRUE(registry$scale_data$prerequisites(sce, list())))
})

test_that("run_de_test's identity paths are named", {
    sce <- gn_bare()
    sce$cl <- rep(c("k1", "k2"), length.out = ncol(sce))
    sclet::ActiveIdent(sce) <- "cl"
    gn_expect_gate(sce, "run_de_test", list(ident.1 = "nope"), "ident_unknown",
        "ident.1 contains unknown group labels: nope")
    gn_expect_gate(sce, "run_de_test", list(ident.1 = "k1", ident.2 = "nope"),
        "ident_unknown", "ident.2 contains unknown group labels: nope")
    gn_expect_gate(sce, "run_de_test", list(ident.1 = "k1", ident.2 = c("k1", "k2")),
        "contrast_invalid", "overlap")

    one <- gn_bare()
    one$cl <- "k1"
    sclet::ActiveIdent(one) <- "cl"
    gn_expect_gate(one, "run_de_test", list(), "identity_levels_insufficient",
        "at least two distinct identity groups")

    tiny <- gn_bare()
    tiny$cl <- c("k1", rep("k2", ncol(tiny) - 1L))
    sclet::ActiveIdent(tiny) <- "cl"
    gn_expect_gate(tiny, "run_de_test", list(), "group_too_small",
        "minimum required per group: 2")

    registry <- sclet.ai::AIDefaultExecutionRegistry(sce, include = "all")
    expect_true(isTRUE(registry$run_de_test$prerequisites(sce,
        list(ident.1 = "k1", ident.2 = "k2"))))
})
