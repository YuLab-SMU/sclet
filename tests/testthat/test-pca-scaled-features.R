# sclet::ScaleData(features = hvg) scales only those rows; the rest of the "scaled"
# assay is unscaled source expression. A PCA over every row of it is a PCA of
# mostly unscaled data: on pbmc3k that turned 9 clusters into 5 (2026-12-04).
# With no subset_row on the scaled layer, RunPCA uses the rows ScaleData scaled.

pca_fixture <- function() {
    set.seed(5)
    sce <- scuttle::mockSCE(ncells = 120, ngenes = 400)
    sce <- sclet::NormalizeData(sce)
    sce <- sclet::FindVariableFeatures(sce, n_features = 60)
    hvg <- sclet::VariableFeatures(sce)
    list(sce = sclet::ScaleData(sce, features = hvg), hvg = hvg)
}

test_that("PCA on the scaled layer defaults to the features that were scaled", {
    fx <- pca_fixture()
    implicit <- sclet::RunPCA(fx$sce, n_pcs = 5)
    explicit <- sclet::RunPCA(fx$sce, n_pcs = 5, subset_row = fx$hvg)
    a <- SingleCellExperiment::reducedDim(implicit, "PCA")
    b <- SingleCellExperiment::reducedDim(explicit, "PCA")
    # Same subspace: each component agrees up to sign.
    for (i in 1:5) expect_gt(abs(stats::cor(a[, i], b[, i])), 0.999)
    rec <- sclet_get_state_record(implicit, "reduction", "pca")
    expect_setequal(rec$inputs$subset_row, fx$hvg)
})

test_that("an explicit subset_row is respected, and all rows can still be asked for", {
    fx <- pca_fixture()
    all_rows <- sclet::RunPCA(fx$sce, n_pcs = 5, subset_row = rownames(fx$sce))
    rec <- sclet_get_state_record(all_rows, "reduction", "pca")
    expect_length(rec$inputs$subset_row, nrow(fx$sce))
})

test_that("a scaled assay over all genes keeps the all-gene PCA", {
    set.seed(5)
    sce <- scuttle::mockSCE(ncells = 60, ngenes = 100)
    sce <- sclet::ScaleData(sclet::NormalizeData(sce))
    out <- sclet::RunPCA(sce, n_pcs = 5)
    expect_null(sclet_get_state_record(out, "reduction", "pca")$inputs$subset_row)
})
