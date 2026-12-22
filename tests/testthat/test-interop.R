# Real conversions; nothing here is mocked.

interop_mock_sce <- function() {
    set.seed(11)
    sce <- scuttle::mockSCE(ncells = 120, ngenes = 400)
    sce <- suppressWarnings(scuttle::logNormCounts(sce))
    pca <- matrix(stats::rnorm(ncol(sce) * 5), ncol = 5,
                  dimnames = list(colnames(sce), paste0("PC", 1:5)))
    attr(pca, "percentVar") <- c(30, 20, 10, 5, 2)
    umap <- matrix(stats::rnorm(ncol(sce) * 2), ncol = 2,
                   dimnames = list(colnames(sce), paste0("UMAP", 1:2)))
    SingleCellExperiment::reducedDim(sce, "PCA") <- pca
    SingleCellExperiment::reducedDim(sce, "UMAP") <- umap
    sce$cluster <- factor(rep(c("c1", "c2", "c3"), length.out = ncol(sce)))
    SummarizedExperiment::rowData(sce)$symbol <- paste0("SYM", seq_len(nrow(sce)))
    sce <- sclet:::sclet_set_active_ident(sce, "cluster")
    sce <- sclet:::sclet_log_command(sce, "InteropFixture", params = list(n = 1))
    S4Vectors::metadata(sce)$user_note <- "kept"
    sce
}

dense <- function(x) as.matrix(x)

test_that("as.Seurat converts a log-normalized SCE with an unnormalized altExp: all genes, both layers, reductions, metadata, identity", {
    skip_if_not_installed("Seurat")
    skip_if_not_installed("SeuratObject")
    sce <- interop_mock_sce()
    expect_identical(SingleCellExperiment::altExpNames(sce), "Spikes")
    expect_false("logcounts" %in% SummarizedExperiment::assayNames(SingleCellExperiment::altExp(sce)))

    # the Spikes altExp has counts only, so it converts with counts alone; no warning
    so <- suppressMessages(sclet::as.Seurat(sce))

    expect_s4_class(so, "Seurat")
    expect_identical(SeuratObject::DefaultAssay(so), "originalexp")
    expect_identical(dim(so), dim(sce))
    expect_setequal(SeuratObject::Assays(so), c("originalexp", "Spikes"))
    expect_identical(nrow(so[["Spikes"]]), nrow(SingleCellExperiment::altExp(sce)))
    expect_identical(SeuratObject::Cells(so), colnames(sce))

    cells <- colnames(sce)[c(1, 50, 120)]
    genes <- rownames(sce)[c(1, 200, 400)]
    seurat_genes <- gsub("_", "-", genes, fixed = TRUE)
    expect_equal(
        unname(dense(SeuratObject::LayerData(so, assay = "originalexp", layer = "counts")[seurat_genes, cells])),
        unname(dense(SummarizedExperiment::assay(sce, "counts")[genes, cells]))
    )
    expect_equal(
        unname(dense(SeuratObject::LayerData(so, assay = "originalexp", layer = "data")[seurat_genes, cells])),
        unname(dense(SummarizedExperiment::assay(sce, "logcounts")[genes, cells]))
    )

    expect_setequal(SeuratObject::Reductions(so), c("PCA", "UMAP"))
    expect_equal(unname(SeuratObject::Embeddings(so, "PCA")),
                 unname(SingleCellExperiment::reducedDim(sce, "PCA")[, 1:5]), ignore_attr = TRUE)
    expect_equal(unname(SeuratObject::Embeddings(so, "UMAP")),
                 unname(SingleCellExperiment::reducedDim(sce, "UMAP")), ignore_attr = TRUE)

    md <- so[[]]
    expect_true(all(c("Mutation_Status", "Cell_Cycle", "Treatment", "sizeFactor", "cluster") %in% colnames(md)))
    expect_identical(as.character(md$Treatment), sce$Treatment)
    expect_identical(as.character(SeuratObject::Idents(so)), as.character(sce$cluster))
    expect_identical(unname(as.character(SeuratObject::Idents(so)[cells])),
                     as.character(sce$cluster[match(cells, colnames(sce))]))
})

test_that("as.Seurat skips an altExp with none of the requested assays, and refuses a missing named assay", {
    skip_if_not_installed("Seurat")
    skip_if_not_installed("SeuratObject")
    sce <- interop_mock_sce()
    spikes <- SingleCellExperiment::altExp(sce)
    SummarizedExperiment::assayNames(spikes) <- "raw"
    SingleCellExperiment::altExp(sce, "Spikes") <- spikes

    expect_warning(so <- suppressMessages(sclet::as.Seurat(sce)), "altExp 'Spikes'")
    expect_identical(SeuratObject::Assays(so), "originalexp")
    expect_identical(nrow(so), nrow(sce))

    so_main <- suppressMessages(sclet::as.Seurat(sce, altexps = FALSE))
    expect_identical(SeuratObject::Assays(so_main), "originalexp")

    expect_error(sclet::as.Seurat(sce, data = "normcounts"), "normcounts")
})

test_that("sclet::as.SCE(sclet::as.Seurat(sce)) round-trips assays, reducedDims, colData, rowData, identity and sclet state", {
    skip_if_not_installed("Seurat")
    skip_if_not_installed("SeuratObject")
    sce <- interop_mock_sce()
    back <- sclet::as.SCE(suppressMessages(sclet::as.Seurat(sce)))

    expect_s4_class(back, "SingleCellExperiment")
    expect_identical(dim(back), dim(sce))
    expect_identical(rownames(back), rownames(sce))
    expect_identical(colnames(back), colnames(sce))
    expect_null(SingleCellExperiment::mainExpName(back))
    expect_true(all(c("counts", "logcounts") %in% SummarizedExperiment::assayNames(back)))
    expect_equal(dense(SummarizedExperiment::assay(back, "counts")),
                 dense(SummarizedExperiment::assay(sce, "counts")))
    expect_equal(dense(SummarizedExperiment::assay(back, "logcounts")),
                 dense(SummarizedExperiment::assay(sce, "logcounts")))

    expect_identical(SingleCellExperiment::altExpNames(back), "Spikes")
    expect_identical(rownames(SingleCellExperiment::altExp(back, "Spikes")),
                     rownames(SingleCellExperiment::altExp(sce, "Spikes")))
    expect_equal(dense(SummarizedExperiment::assay(SingleCellExperiment::altExp(back, "Spikes"), "counts")),
                 dense(SummarizedExperiment::assay(SingleCellExperiment::altExp(sce, "Spikes"), "counts")))

    expect_setequal(SingleCellExperiment::reducedDimNames(back), c("PCA", "UMAP"))
    expect_equal(SingleCellExperiment::reducedDim(back, "PCA"), SingleCellExperiment::reducedDim(sce, "PCA"))
    expect_equal(SingleCellExperiment::reducedDim(back, "UMAP"), SingleCellExperiment::reducedDim(sce, "UMAP"))
    expect_identical(attr(SingleCellExperiment::reducedDim(back, "PCA"), "percentVar"), c(30, 20, 10, 5, 2))

    cd <- SummarizedExperiment::colData(back)
    for (col in c("Mutation_Status", "Cell_Cycle", "Treatment", "sizeFactor")) {
        expect_equal(unname(cd[[col]]), unname(SummarizedExperiment::colData(sce)[[col]]), info = col)
    }
    expect_identical(as.character(cd$cluster), as.character(sce$cluster))
    expect_identical(SummarizedExperiment::rowData(back)$symbol, SummarizedExperiment::rowData(sce)$symbol)

    expect_identical(sclet::ActiveIdent(back), "cluster")
    expect_identical(S4Vectors::metadata(back)$user_note, "kept")
    log <- CommandLog(back)
    expect_true("InteropFixture" %in% log$command)
})

test_that("as.SCE drops sclet state with one warning when cells changed in Seurat, and follows changed identities", {
    skip_if_not_installed("Seurat")
    skip_if_not_installed("SeuratObject")
    sce <- interop_mock_sce()
    so <- suppressMessages(sclet::as.Seurat(sce))

    sub <- so[, SeuratObject::Cells(so)[1:60]]
    expect_warning(back <- sclet::as.SCE(sub), "not restored")
    expect_identical(ncol(back), 60L)
    expect_null(S4Vectors::metadata(back)$user_note)
    expect_identical(rownames(back), rownames(sce))
    expect_identical(sclet::ActiveIdent(back), "cluster")

    so2 <- so
    SeuratObject::Idents(so2) <- factor(rep(c("a", "b"), length.out = ncol(so2)))
    back2 <- sclet::as.SCE(so2)
    expect_identical(sclet::ActiveIdent(back2), "ident")
    expect_identical(as.character(back2$ident), rep(c("a", "b"), length.out = ncol(so2)))
    expect_identical(S4Vectors::metadata(back2)$user_note, "kept")
})

test_that("as.SCE on a native Seurat object uses its identities as the active identity", {
    skip_if_not_installed("Seurat")
    skip_if_not_installed("SeuratObject")
    set.seed(3)
    counts <- matrix(stats::rpois(50 * 30, 3), nrow = 50,
                     dimnames = list(paste0("G", 1:50), paste0("C", 1:30)))
    so <- SeuratObject::CreateSeuratObject(counts = methods::as(counts, "CsparseMatrix"))
    SeuratObject::Idents(so) <- factor(rep(c("x", "y", "z"), 10))
    back <- sclet::as.SCE(so)
    expect_identical(dim(back), dim(counts))
    expect_equal(dense(SummarizedExperiment::assay(back, "counts")), counts)
    expect_identical(sclet::ActiveIdent(back), "ident")
    expect_identical(as.character(back$ident), rep(c("x", "y", "z"), 10))
})

test_that("as.SCE joins split Seurat v5 layers before converting", {
    skip_if_not_installed("Seurat")
    skip_if_not_installed("SeuratObject")
    set.seed(4)
    counts <- matrix(stats::rpois(40 * 20, 3), nrow = 40,
                     dimnames = list(paste0("G", 1:40), paste0("C", 1:20)))
    so <- SeuratObject::CreateSeuratObject(
        counts = SeuratObject::CreateAssay5Object(counts = methods::as(counts, "CsparseMatrix"))
    )
    so[["RNA"]] <- split(so[["RNA"]], f = rep(c("b1", "b2"), 10))
    expect_true(length(SeuratObject::Layers(so[["RNA"]])) > 1)
    back <- sclet::as.SCE(so)
    expect_identical(dim(back), dim(counts))
    expect_equal(dense(SummarizedExperiment::assay(back, "counts"))[, colnames(counts)], counts)
})

test_that("ReadH5AD reads an .h5ad with zellkonverter's R reader (no Python)", {
    skip_if_not_installed("zellkonverter")
    skip_if_not_installed("rhdf5")
    file <- system.file("extdata", "krumsiek11.h5ad", package = "zellkonverter")
    skip_if(!nzchar(file), "zellkonverter example file not shipped")
    sce <- suppressWarnings(ReadH5AD(file, reader = "R"))
    expect_s4_class(sce, "SingleCellExperiment")
    # krumsiek11: 640 cells x 11 genes, with a cell_type annotation
    expect_identical(dim(sce), c(11L, 640L))
    expect_true("X" %in% SummarizedExperiment::assayNames(sce))
    expect_true("cell_type" %in% colnames(SummarizedExperiment::colData(sce)))
    expect_true(all(is.finite(as.matrix(SummarizedExperiment::assay(sce, "X")))))
})

test_that("Interop functions check dependencies", {
    if (!requireNamespace("zellkonverter", quietly = TRUE)) {
        expect_error(ReadH5AD("dummy.h5ad"), "zellkonverter")
    }
    if (!requireNamespace("Seurat", quietly = TRUE)) {
        expect_error(sclet::as.Seurat(NULL), "Seurat")
    }
    skip_if_not_installed("Seurat")
    expect_error(sclet::as.Seurat(matrix(1)), "SingleCellExperiment")
    expect_error(sclet::as.SCE(matrix(1)), "Seurat")
})
