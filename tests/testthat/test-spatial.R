# The spatial callees' feature contract (P6 M1).
#
# SVP's `runGLOBALBV(features1=)` and `runLISA(features=)` index ASSAY ROWS
# (`x <- assay(data, assay.type); x <- x[features, , drop = FALSE]`), while this
# package's spatial features of interest are cell-type proportions in colData.
# The old code asserted `features %in% colnames(colData)` and passed those names
# on, so it could not succeed for any input (measured 2026-10-24). These tests
# pin the two paths that now work and the three constraints on the wrapper that
# turns colData columns into assay rows, each of which fails SILENTLY when
# broken rather than erroring.
#
# The fixtures are 200-spot SpatialExperiments. 200 is deliberate: it is below
# SVP's hardcoded `knn.k.use = 600` floor, which is what makes the kNN guard
# testable at all.

spatial_fixture <- function(n_spots = 200L, n_genes = 40L, samples = NULL,
                            with_coords = TRUE) {
    set.seed(20251024L)
    counts <- matrix(
        stats::rpois(n_genes * n_spots, lambda = 8),
        nrow = n_genes, ncol = n_spots,
        dimnames = list(paste0("gene_", seq_len(n_genes)),
            paste0("spot_", seq_len(n_spots)))
    )
    coldata <- S4Vectors::DataFrame(
        x = stats::runif(n_spots),
        y = stats::runif(n_spots),
        celltype_A = stats::runif(n_spots),
        celltype_B = stats::runif(n_spots)
    )
    if (!is.null(samples)) {
        coldata$sample_id <- rep(samples, length.out = n_spots)
    }
    assays <- list(counts = counts, logcounts = log1p(counts))
    if (!with_coords) {
        # A plain SCE with no spatial information at all: the wrapper cannot be
        # built, and the error must say why rather than letting SVP abort.
        return(SingleCellExperiment::SingleCellExperiment(
            assays = assays, colData = coldata))
    }
    SpatialExperiment::SpatialExperiment(
        assays = assays,
        colData = coldata,
        spatialCoords = cbind(coldata$x, coldata$y)
    )
}

skip_without_svp <- function() {
    testthat::skip_if_not_installed("SVP")
    testthat::skip_if_not_installed("SpatialExperiment")
}

test_that("colData feature columns are promoted to assay rows SVP can index", {
    skip_without_svp()
    # This is the path that was permanently broken: two deconvolution
    # proportion columns in colData, which SVP cannot look up in the assay.
    sce <- spatial_fixture()
    out <- RunSpatialColocalization(sce, features = c("celltype_A", "celltype_B"),
        permutation = 10L)

    record <- get_colocalization(out)
    expect_false(is.null(record))
    expect_true(isTRUE(record$features_promoted))
    expect_identical(record$weight_method, "voronoi")
    expect_identical(record$n_features, 2L)
    # A real Lee matrix, square over the requested features -- not an empty
    # placeholder that would pass a `not null` check.
    expect_identical(dim(record$matrix), c(2L, 2L))
    expect_identical(sort(rownames(record$matrix)),
        sort(c("celltype_A", "celltype_B")))
    expect_true(all(is.finite(record$matrix)))
})

test_that("gene features take SVP's native path without promotion", {
    skip_without_svp()
    sce <- spatial_fixture()
    out <- RunSpatialColocalization(sce, features = c("gene_1", "gene_5"),
        permutation = 10L)
    record <- get_colocalization(out)
    expect_false(isTRUE(record$features_promoted))
    expect_identical(dim(record$matrix), c(2L, 2L))
})

test_that("a feature the object does not have is named in the error", {
    skip_without_svp()
    sce <- spatial_fixture()
    expect_error(
        RunSpatialColocalization(sce, features = c("celltype_A", "no_such_feature")),
        "no_such_feature"
    )
})

test_that("the wrapper keeps sample_id, so a multi-slice object stays multi-slice", {
    skip_without_svp()
    # Without `sample_id` on the wrapper SVP's `.extract_sampleid()` returns
    # NULL and the whole object is analysed as one sample -- a wrong answer
    # that looks right. The record has to say which happened.
    sce <- spatial_fixture(samples = c("s1", "s2"))
    out <- RunSpatialColocalization(sce, features = c("celltype_A", "celltype_B"),
        permutation = 5L)
    record <- get_colocalization(out)
    expect_identical(record$n_samples, 2L)
    expect_identical(record$weight_method, "voronoi")
})

test_that("promoted features without coordinates are refused by name", {
    skip_without_svp()
    # No spatialCoords and no reduction: the wrapper cannot be built, and SVP's
    # own abort message would not tell the caller what to add.
    sce <- spatial_fixture(with_coords = FALSE)
    expect_error(
        RunSpatialColocalization(sce, features = c("celltype_A", "celltype_B")),
        "spatial coordinate|No spatial coordinates"
    )
})

test_that("non-numeric colData features are refused before SVP runs", {
    skip_without_svp()
    sce <- spatial_fixture()
    SummarizedExperiment::colData(sce)$label <- rep(c("a", "b"), length.out = ncol(sce))
    expect_error(
        RunSpatialColocalization(sce, features = c("celltype_A", "label")),
        "numeric"
    )
})

test_that("knn below SVP's 600-spot floor is refused with the reason", {
    skip_without_svp()
    # SVP's `.build.knn.adj` hardcodes `knn.k.use = 600`, so findKNN() over a
    # smaller object dies with an opaque "'i' and 'j' must be positive". That
    # message is unactionable and would be misread as a bug in the promotion
    # path, so the floor is reported in words.
    sce <- spatial_fixture(n_spots = 200L)
    expect_error(
        RunSpatialColocalization(sce, features = c("celltype_A", "celltype_B"),
            weight.method = "knn"),
        "spots_below_knn_floor"
    )
    expect_error(
        RunSpatialNiche(sce, features = c("celltype_A"), weight.method = "knn"),
        "spots_below_knn_floor"
    )
})

test_that("niche tests the feature the caller named, not every feature", {
    skip_without_svp()
    # `runLISA`'s formal is `features` (plural). The previous code passed
    # `feature = feat`, which matched no formal and fell through to `...`, so
    # each run silently did an all-feature LISA instead of the named one -- and
    # returned a result, which is why it survived. Pin the recorded feature set
    # rather than the absence of an error.
    sce <- spatial_fixture()
    out <- RunSpatialNiche(sce, features = c("celltype_A", "celltype_B"))
    record <- sclet:::sclet_get_analysis(out, "spatial_niche")
    expect_false(is.null(record))
    expect_identical(record$features, c("celltype_A", "celltype_B"))
    expect_true(isTRUE(record$features_promoted))
    expect_identical(record$n_features, 2L)
    # The result of the call is kept, so a reader can check what was tested.
    expect_false(is.null(record$result))
})

test_that("the SVP input helper promotes without mutating the caller's object", {
    skip_without_svp()
    sce <- spatial_fixture()
    before <- SummarizedExperiment::assayNames(sce)
    promoted <- sclet:::sclet_spatial_svp_input(sce, c("celltype_A", "celltype_B"))
    expect_true(isTRUE(promoted$promoted))
    expect_identical(promoted$n_samples, 1L)
    # The wrapper is a separate object: its assay set is `logcounts` only, and
    # the caller's object is untouched.
    expect_identical(SummarizedExperiment::assayNames(promoted$object), "logcounts")
    expect_identical(rownames(promoted$object),
        c("celltype_A", "celltype_B"))
    expect_identical(SummarizedExperiment::assayNames(sce), before)
    # Coordinates survive the promotion.
    expect_false(is.null(sclet:::sclet_spatial_coords(promoted$object)))
})
