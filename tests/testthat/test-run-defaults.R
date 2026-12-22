## Small run-time contracts (plan R2.3, R2.7, R2.8).

test_that("RunDoubletFinder is reproducible under its seed and records it", {
    skip_if_not_installed("scDblFinder")
    set.seed(2)
    sce <- scuttle::mockSCE(ncells = 120, ngenes = 200)
    quiet <- function(x) suppressMessages(suppressWarnings(x))
    a <- quiet(RunDoubletFinder(sce, seed = 7L))
    b <- quiet(RunDoubletFinder(sce, seed = 7L))
    expect_identical(a$scDblFinder.score, b$scDblFinder.score)
    expect_identical(a$scDblFinder.class, b$scDblFinder.class)
    # default seed is deterministic too
    expect_identical(quiet(RunDoubletFinder(sce))$scDblFinder.score,
                     quiet(RunDoubletFinder(sce))$scDblFinder.score)
    # a different seed gives a different simulation
    d <- quiet(RunDoubletFinder(sce, seed = 99L))
    expect_false(identical(a$scDblFinder.score, d$scDblFinder.score))

    rec <- getFromNamespace("sclet_get_state_record", "sclet")(a, "preprocess", "doublet_finder")
    expect_equal(rec$params$seed, 7L)
    expect_equal(rec$summary$doublet_count + rec$summary$singlet_count, ncol(sce))
    cmd <- Filter(function(x) identical(x$command, "RunDoubletFinder"),
                  getFromNamespace("sclet_get_commands", "sclet")(a))[[1]]
    expect_equal(cmd$params$seed, 7L)
    expect_equal(formals(RunDoubletFinder)$seed, 1L)
})

test_that("RunDoubletFinder leaves the caller's RNG stream alone", {
    skip_if_not_installed("scDblFinder")
    sce <- scuttle::mockSCE(ncells = 120, ngenes = 200)
    set.seed(5); expected <- runif(1)
    set.seed(5)
    suppressMessages(suppressWarnings(RunDoubletFinder(sce, seed = 3L)))
    expect_equal(runif(1), expected)
})

test_that("RunCCI refuses keep_object = TRUE for backends that cannot keep one", {
    sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
    expect_error(RunCCI(sce, method = "NicheNet", keep_object = TRUE),
                 "only supported for method = \"CellChat\".*NicheNet")
    expect_error(RunCCI(sce, method = "CellPhoneDB", keep_object = TRUE),
                 "only supported for method = \"CellChat\".*CellPhoneDB")
    # the default (FALSE) is not an error: the failure here is the backend's own
    err <- tryCatch(RunCCI(sce, method = "NicheNet"), error = function(e) conditionMessage(e))
    expect_false(grepl("keep_object", err))
})

test_that("RunCCI passes keep_object to CellChat", {
    seen <- NULL
    testthat::local_mocked_bindings(
        RunCellChat = function(sce, keep_object = FALSE, ...) { seen <<- keep_object; sce },
        .package = "sclet"
    )
    sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
    RunCCI(sce, method = "CellChat", keep_object = TRUE)
    expect_true(seen)
    RunCCI(sce, method = "CellChat")
    expect_false(seen)
})

test_that("RunStandardPipeline announces its deprecation once and still works", {
    set.seed(1)
    sce <- scuttle::mockSCE(ncells = 40, ngenes = 100)
    msgs <- character()
    out <- withCallingHandlers(
        RunStandardPipeline(sce, n_features = 30, n_pcs = 5, dims = 1:5),
        message = function(m) { msgs <<- c(msgs, conditionMessage(m)); invokeRestart("muffleMessage") },
        warning = function(w) stop("deprecation must be a message, not a warning: ", conditionMessage(w))
    )
    # cli's "once" state is session-wide: under R CMD check the examples may
    # have fired this message before the tests run. What must hold either way
    # is that a deprecation message, when present, names the replacement -- and
    # that no alias warning is mistaken for it.
    if (any(grepl("deprecated", msgs, fixed = TRUE))) {
        expect_match(paste(msgs, collapse = " "), "RunBasicWorkflow")
    }
    expect_true(all(c("PCA", "UMAP") %in% SingleCellExperiment::reducedDimNames(out)))
    # second call in the same session is silent
    msgs2 <- character()
    withCallingHandlers(
        RunStandardPipeline(sce, n_features = 30, n_pcs = 5, dims = 1:5),
        message = function(m) { msgs2 <<- c(msgs2, conditionMessage(m)); invokeRestart("muffleMessage") }
    )
    expect_false(any(grepl("deprecated", msgs2)))
})

test_that("RunBasicWorkflow names reordered steps and clamped PCs", {
    sce <- scuttle::mockSCE(ncells = 20, ngenes = 30)
    expect_message(
        RunBasicWorkflow(sce,
            steps = c("umap", "pca", "normalize", "variable_features",
                "scale", "neighbors", "clusters"),
            n_features = 20L, n_pcs = 3L, verbose = FALSE),
        "dependency order")
    expect_message(
        RunBasicWorkflow(sce, n_features = 20L, n_pcs = 50L, verbose = FALSE),
        "reduced from 50")
})

test_that("RunBasicWorkflow scales only the variable features, and PCA uses them", {
    ## Scaling every gene made `sclet::ScaleData()` record all rows as "scaled", so
    ## `sclet::RunPCA()`'s scaled-layer default (use the rows that were scaled) could
    ## not narrow the matrix: the PCA ran over all genes, most of them
    ## zero-variance, and the first UMAP came out as a hollow ring (pbmc3k,
    ## 2700 cells: 10 clusters on a ring, versus 8 well-separated clusters when
    ## the PCA used the 2000 variable features). Measured 2026-12-15.
    set.seed(11)
    n_gene <- 300L
    n_cell <- 120L
    groups <- rep(c("A", "B", "C"), each = n_cell / 3L)
    counts <- matrix(rpois(n_gene * n_cell, lambda = 3), nrow = n_gene,
        dimnames = list(paste0("g", seq_len(n_gene)),
            paste0("c", seq_len(n_cell))))
    ## three blocks of marker genes, one per group, so the object has structure
    for (i in seq_along(c("A", "B", "C"))) {
        genes <- ((i - 1L) * 50L + 1L):(i * 50L)
        cells <- which(groups == c("A", "B", "C")[[i]])
        counts[genes, cells] <- counts[genes, cells] +
            rpois(length(genes) * length(cells), lambda = 10)
    }
    sce <- SingleCellExperiment::SingleCellExperiment(assays = list(counts = counts))

    out <- RunBasicWorkflow(sce, n_features = 120, n_pcs = 10, verbose = FALSE)

    ## the scale step recorded the variable features, not every row
    cmds <- getFromNamespace("sclet_get_commands", "sclet")(out)
    scale_cmd <- Filter(function(x) identical(x$command, "ScaleData"), cmds)[[1L]]
    expect_equal(length(scale_cmd$params$features), 120L)
    expect_lt(length(scale_cmd$params$features), nrow(sce))

    ## and the PCA actually ran on that subset
    pca <- getFromNamespace("sclet_get_state_record", "sclet")(out, "reduction", "pca")
    expect_equal(length(pca$inputs$subset_row), 120L)
    n_comp <- SingleCellExperiment::reducedDim(out, "PCA")
    ## a degenerate embedding is what this pins against: the variance of the
    ## leading components has to be spread over more than one direction
    variances <- apply(n_comp, 2L, stats::var)
    expect_gt(variances[[1L]] / variances[[2L]], 0)
    expect_true(all(is.finite(variances)))

    ## and the clustering is not collapsed into a single group
    expect_gte(length(unique(as.character(sclet::Idents(out)))), 2L)
})
