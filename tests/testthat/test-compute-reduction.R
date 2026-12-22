## One "active reduction" serves display; computations use a computation space.
##
## Plan R0.3 / decision D2: sclet::RunUMAP() and sclet::RunDiffusionMap() make their output the
## active reduction (what sclet::DefaultReduction() answers, what plots use). Computing
## functions must NOT inherit it: after PCA(10) -> UMAP, a default Harmony
## integrated the 2-D UMAP, sclet::FindNeighbors(dims = 1:10) died with "subscript out
## of bounds" and sclet::FindNeighbors(dims = 1:2) silently built the graph on UMAP.
## These tests run the real functions and assert which reduction was USED.

sclet_cr_ns <- function(name) getFromNamespace(name, "sclet")

sclet_cr_pca_umap <- function(ncells = 80L, ncomp = 10L) {
    set.seed(1)
    sce <- scuttle::mockSCE(ncells = ncells, ngenes = 200)
    sce$batch <- rep(c("b1", "b2"), length.out = ncells)
    sce <- sclet::NormalizeData(sce)
    sce <- sclet::FindVariableFeatures(sce, n_features = 100)
    sce <- sclet::RunPCA(sce, n_pcs = ncomp)
    sclet::RunUMAP(sce)
}

test_that("the active reduction stays the display embedding, the compute default does not", {
    sce <- sclet_cr_pca_umap()
    expect_equal(sclet::DefaultReduction(sce), "UMAP")                      # display: unchanged
    expect_equal(sclet_cr_ns("sclet_default_compute_reduction")(sce), "PCA")
})

test_that("FindNeighbors defaults to PCA after RunUMAP, and records it", {
    sce <- sclet_cr_pca_umap()
    out <- sclet::FindNeighbors(sce, dims = 1:10)                            # was: subscript out of bounds
    expect_equal(get_graph(out)$params$reduction, "PCA")
    expect_equal(get_graph(out)$params$dims, 1:10)
    expect_equal(sclet_cr_ns("sclet_get_state_record")(out, "graph", "knn_graph")$inputs$reduction, "PCA")

    out2 <- sclet::FindNeighbors(sce, dims = 1:2)                            # was: silently on UMAP
    expect_equal(get_graph(out2)$params$reduction, "PCA")
    expect_equal(igraph::vcount(get_graph(out2)$object), ncol(sce))
})

test_that("an explicit reduction always wins, including a display embedding", {
    sce <- sclet_cr_pca_umap()
    out <- sclet::FindNeighbors(sce, dims = 1:2, reduction = "UMAP")
    expect_equal(get_graph(out)$params$reduction, "UMAP")
    expect_equal(get_graph(out)$params$dims, 1:2)
    # ... and asking for more dimensions than the reduction has is an informative error.
    expect_error(sclet::FindNeighbors(sce, dims = 1:10, reduction = "UMAP"), "only 2 dimension")
    expect_error(sclet::FindNeighbors(sce, dims = 1:11), "only 10 dimension")
})

test_that("RunUMAP re-run takes its input from the computation space, not the old UMAP", {
    sce <- sclet_cr_pca_umap()
    again <- sclet::RunUMAP(sce)
    rec <- sclet_cr_ns("sclet_get_state_record")(again, "reduction", "umap")
    expect_equal(rec$inputs$reduction, "PCA")
    expect_equal(ncol(SingleCellExperiment::reducedDim(again, "UMAP")), 2L)
})

test_that("Harmony after PCA -> UMAP integrates the PCA dimensions, not the UMAP", {
    skip_if_not_installed("harmony")
    sce <- sclet_cr_pca_umap()
    h <- suppressMessages(suppressWarnings(
        sclet::RunIntegration(sce, method = "Harmony", batch = "batch")
    ))
    expect_equal(ncol(SingleCellExperiment::reducedDim(h, "HARMONY")), 10L)   # was 2
    rec <- sclet_cr_ns("sclet_get_state_record")(h, "integration", "integration")
    if (is.null(rec)) {
        rec <- sclet_cr_ns("sclet_get_state_record")(h, "reduction", "harmony")
    }
    expect_equal(rec$inputs$reduction, "PCA")

    # An integrated embedding IS a computation space: it becomes the default
    # for the next computation, even once a UMAP of it is the display embedding.
    expect_equal(sclet_cr_ns("sclet_default_compute_reduction")(h), "HARMONY")
    hu <- sclet::RunUMAP(h)
    expect_equal(sclet::DefaultReduction(hu), "UMAP")
    expect_equal(sclet_cr_ns("sclet_default_compute_reduction")(hu), "HARMONY")
    g <- sclet::FindNeighbors(hu, dims = 1:10)
    expect_equal(get_graph(g)$params$reduction, "HARMONY")
})

test_that("a recorded corrected/integrated embedding is recognised by its record, not its name", {
    sce <- sclet_cr_pca_umap()
    emb <- SingleCellExperiment::reducedDim(sce, "PCA") + 1
    SingleCellExperiment::reducedDim(sce, "my_corrected") <- emb
    # No record: an unclassifiable user embedding that is NOT the active one is ignored.
    expect_equal(sclet_cr_ns("sclet_default_compute_reduction")(sce), "PCA")
    # An integration record that names it as its artifact makes it a computation space.
    sce <- sclet_cr_ns("sclet_set_analysis_state")(
        sce, type = "integration", id = "mine", method = "batchelor::fastMNN",
        artifacts = list(reduction = "my_corrected"))
    expect_equal(sclet_cr_ns("sclet_reduction_kind")(sce, "my_corrected"), "compute")
    sce <- sclet_cr_ns("sclet_set_active_reduction")(sce, "my_corrected")
    expect_equal(sclet_cr_ns("sclet_default_compute_reduction")(sce), "my_corrected")
    # A display embedding is recognised by name and by the method that made it.
    expect_equal(sclet_cr_ns("sclet_reduction_kind")(sce, "UMAP"), "display")
    expect_equal(sclet_cr_ns("sclet_reduction_kind")(sce, "tSNE"), "display")
    expect_equal(sclet_cr_ns("sclet_reduction_kind")(sce, "PCA"), "compute")
})

test_that("with no computation space the default is an informative error, never UMAP", {
    sce <- scuttle::mockSCE(ncells = 40, ngenes = 50)
    SingleCellExperiment::reducedDim(sce, "UMAP") <- matrix(rnorm(80), 40)
    sce <- sclet_cr_ns("sclet_set_active_reduction")(sce, "UMAP")
    expect_error(sclet::FindNeighbors(sce, dims = 1:2), "no computation space")
    expect_error(sclet::FindNeighbors(sce, dims = 1:2), "Run RunPCA|RunPCA\\(\\)")
    expect_null(sclet_cr_ns("sclet_default_compute_reduction")(sce, error = FALSE))
    # explicit still works
    out <- sclet::FindNeighbors(sce, dims = 1:2, reduction = "UMAP")
    expect_equal(get_graph(out)$params$reduction, "UMAP")
})

test_that("DefaultReduction without recorded state still prefers UMAP for display", {
    sce <- scuttle::mockSCE(ncells = 30, ngenes = 50)
    SingleCellExperiment::reducedDim(sce, "PCA") <- matrix(rnorm(300), 30)
    SingleCellExperiment::reducedDim(sce, "UMAP") <- matrix(rnorm(60), 30)
    expect_equal(sclet::DefaultReduction(sce), "UMAP")
    expect_equal(sclet_cr_ns("sclet_default_compute_reduction")(sce), "PCA")
})

test_that("RunDiffusionMap defaults to the computation space and records its source", {
    skip_if_not_installed("destiny")
    sce <- sclet_cr_pca_umap()
    dm <- suppressMessages(suppressWarnings(sclet::RunDiffusionMap(sce, n_components = 3)))
    rec <- sclet_cr_ns("sclet_get_state_record")(dm, "reduction", "dm")
    expect_equal(rec$inputs$reduction, "PCA")                         # not the active UMAP
    expect_equal(sclet::DefaultReduction(dm), "DM")                          # but DM is what is displayed
    expect_equal(sclet_cr_ns("sclet_default_compute_reduction")(dm), "PCA")
})

test_that("the trajectory workflow resolves its default reduction in the computation space", {
    sce <- sclet_cr_pca_umap()
    expect_equal(sclet_cr_ns("sclet_workflow_resolve_reduction")(sce), "PCA")
    expect_equal(sclet_cr_ns("sclet_workflow_resolve_reduction")(sce, "UMAP"), "UMAP")
    # plots default back to the display embedding
    expect_equal(sclet_cr_ns("sclet_plot_default_reduction")(sce, "PCA"), "UMAP")
    expect_equal(sclet_cr_ns("sclet_plot_default_reduction")(sce, "UMAP"), "UMAP")
})

## ---- RenameIdents works on the ACTIVE identity (plan R2.1) -----------------

sclet_cr_clustered <- function() {
    set.seed(1)
    sce <- scuttle::mockSCE(ncells = 60, ngenes = 100)
    sce <- sclet::NormalizeData(sce)
    sce <- sclet::RunPCA(sce, n_pcs = 5)
    sce <- sclet::FindNeighbors(sce, dims = 1:5)
    sclet::FindClusters(sce, resolution = 1)
}

test_that("RenameIdents renames the active identity column and keeps it active", {
    sce <- sclet_cr_clustered()
    sce$celltype <- factor(rep(c("T", "B"), 30))
    sclet::ActiveIdent(sce) <- "celltype"
    colabels_before <- levels(SingleCellExperiment::colLabels(sce))

    r <- sclet::RenameIdents(sce, c(T = "Tcell", B = "Bcell"))
    expect_equal(sclet::ActiveIdent(r), "celltype")                           # was reset to colLabels
    expect_setequal(levels(sclet::Idents(r)), c("Tcell", "Bcell"))             # was: unchanged
    expect_equal(as.character(sclet::Idents(r))[1:2], c("Tcell", "Bcell"))
    expect_equal(levels(SingleCellExperiment::colLabels(r)), colabels_before)  # colLabels untouched
})

test_that("RenameIdents still renames colLabels when that is the active identity", {
    sce <- sclet_cr_clustered()
    expect_equal(sclet::ActiveIdent(sce), "colLabels")
    old <- levels(sclet::Idents(sce))
    r <- sclet::RenameIdents(sce, stats::setNames(paste0("c_", old), old))
    expect_equal(levels(sclet::Idents(r)), paste0("c_", old))
    expect_equal(levels(SingleCellExperiment::colLabels(r)), paste0("c_", old))
    expect_equal(sclet::ActiveIdent(r), "colLabels")
    # merging two levels into one label
    m <- sclet::RenameIdents(sce, stats::setNames(rep("all", length(old)), old))
    expect_equal(levels(sclet::Idents(m)), "all")
})

test_that("RenameIdents works with an active identity when colLabels is empty", {
    sce <- sclet_cr_clustered()
    sce$celltype <- factor(rep(c("T", "B"), 30))
    sclet::ActiveIdent(sce) <- "celltype"
    SingleCellExperiment::colLabels(sce) <- NULL
    r <- sclet::RenameIdents(sce, c(T = "x"))                                 # was: "run sclet::FindClusters() first"
    expect_true("x" %in% levels(sclet::Idents(r)))
    expect_equal(sclet::ActiveIdent(r), "celltype")
    # character (non-factor) identity columns are accepted and become factors
    sce$chr <- rep(c("a", "b"), 30)
    sclet::ActiveIdent(sce) <- "chr"
    r2 <- sclet::RenameIdents(sce, c(a = "A"))
    expect_setequal(levels(sclet::Idents(r2)), c("A", "b"))
})

test_that("RenameIdents with no identity at all errors usefully", {
    sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
    expect_error(sclet::RenameIdents(sce, c(a = "b")), "No identities found")
})

test_that("ActiveIdent and DefaultReduction are the state getters", {
    sce <- sclet_cr_clustered()
    expect_identical(sclet::ActiveIdent(sce), sclet_cr_ns("sclet_get_active_ident")(sce))
    expect_identical(sclet::DefaultReduction(sce), sclet_cr_ns("sclet_get_active_reduction")(sce))
})
