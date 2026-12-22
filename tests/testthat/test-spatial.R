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
    expect_true(isTRUE(record$artifacts$features_promoted))
    expect_identical(record$artifacts$weight_method, "voronoi")
    expect_identical(record$artifacts$n_features, 2L)
    # A real Lee matrix, square over the requested features -- not an empty
    # placeholder that would pass a `not null` check.
    expect_identical(dim(record$artifacts$matrix), c(2L, 2L))
    expect_identical(sort(rownames(record$artifacts$matrix)),
        sort(c("celltype_A", "celltype_B")))
    expect_true(all(is.finite(record$artifacts$matrix)))
})

test_that("gene features take SVP's native path without promotion", {
    skip_without_svp()
    sce <- spatial_fixture()
    out <- RunSpatialColocalization(sce, features = c("gene_1", "gene_5"),
        permutation = 10L)
    record <- get_colocalization(out)
    expect_false(isTRUE(record$artifacts$features_promoted))
    expect_identical(dim(record$artifacts$matrix), c(2L, 2L))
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
    expect_identical(record$artifacts$n_samples, 2L)
    expect_identical(record$artifacts$weight_method, "voronoi")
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
    record <- get_spatial_niche(out)
    expect_false(is.null(record))
    expect_identical(record$artifacts$features, c("celltype_A", "celltype_B"))
    expect_true(isTRUE(record$artifacts$features_promoted))
    expect_identical(record$artifacts$n_features, 2L)
    # `features` is what answers "what was tested"; the result table itself is
    # not stored (it can be large, and the object is the return value).
    expect_true("features" %in% names(record$artifacts))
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

test_that("a feature set drawn from genes and colData is refused with both counts", {
    skip_without_svp()
    # Building the "unknown" list from the names found in NEITHER place leaves
    # it empty for a mixed set, so the message named nothing at all and
    # sprintf() complained about unused arguments (measured 2026-10-24).
    sce <- spatial_fixture()
    error <- tryCatch(
        RunSpatialColocalization(sce, features = c("gene_1", "celltype_A")),
        error = function(e) conditionMessage(e))
    expect_match(error, "same place")
    expect_match(error, "gene")
    expect_match(error, "colData")
    # The old message ended with a blank after the colon -- nothing named.
    expect_false(grepl(":\\s*\\.", error))
})

test_that("an empty feature set is refused before SVP is called", {
    skip_without_svp()
    sce <- spatial_fixture()
    expect_error(RunSpatialColocalization(sce, features = character(0)),
        "features.* is empty|`features` is empty")
})

test_that("coordinates in a `spatial` reduction alone are refused, not run", {
    skip_without_svp()
    # SVP's .check_coords() only honours a reduction named in `reduction.used`,
    # which this call never passes, so a `spatial` reduction cannot carry the
    # coordinates for SVP. The old code built a wrapper holding exactly that
    # reduction and it could never succeed; the refusal now names what is
    # actually missing. A plain SCE that still has `spatialCoords` in its
    # int_colData DOES work, which is why this fixture omits them entirely.
    sce <- spatial_fixture()
    reduced_only <- SingleCellExperiment::SingleCellExperiment(
        assays = SummarizedExperiment::assays(sce),
        colData = SummarizedExperiment::colData(sce),
        reducedDims = list(spatial = SpatialExperiment::spatialCoords(sce)))
    expect_null(sclet:::sclet_spatial_coords(reduced_only))
    error <- tryCatch(
        RunSpatialColocalization(reduced_only,
            features = c("celltype_A", "celltype_B")),
        error = function(e) conditionMessage(e))
    expect_true(is.character(error))
    expect_match(error, "spatialCoords")
})

# No test for "a plain SCE that still carries spatialCoords": `as(x,
# "SingleCellExperiment")` drops int_colData, and the plain constructor cannot
# set it either, so the shape is unreachable from the public API. If a caller
# ever has one, `sclet_spatial_coords()` reads it and the promotion works --
# but a test would have to reach into int_colData (not exported) to build the
# fixture, which is the kind of test that asserts the fixture rather than the
# code.

test_that("both weight_method spellings are honoured, and a bad one is refused", {
    skip_without_svp()
    sce <- spatial_fixture()
    # The underscore spelling used to fall into `...`, reach SVP under a name
    # it does not have, and vanish: no error, voronoi ran anyway (measured).
    # Both spellings now reach the resolver, which refuses knn below the floor.
    expect_error(
        RunSpatialColocalization(sce, features = c("celltype_A", "celltype_B"),
            weight_method = "knn"),
        "spots_below_knn_floor")
    expect_error(
        RunSpatialColocalization(sce, features = c("celltype_A", "celltype_B"),
            weight.method = "knn"),
        "spots_below_knn_floor")
    expect_error(
        RunSpatialColocalization(sce, features = c("celltype_A", "celltype_B"),
            weight_method = "not-a-method"),
        "weight_method")
    # And a valid one still runs.
    out <- RunSpatialColocalization(sce, features = c("celltype_A", "celltype_B"),
        weight_method = "voronoi", permutation = 5L)
    expect_identical(get_colocalization(out)$artifacts$weight_method, "voronoi")
})

test_that("giving weight_method twice is refused, not silently resolved", {
    skip_without_svp()
    # The formal used to win silently, so `weight_method = "voronoi",
    # weight.method = "knn"` ran voronoi and the kNN request vanished without a
    # word (measured 2026-10-25). Two different requests in one call is a
    # mistake worth naming rather than a precedence rule to guess at.
    sce <- spatial_fixture()
    expect_error(
        RunSpatialColocalization(sce, features = c("celltype_A", "celltype_B"),
            weight_method = "voronoi", weight.method = "knn"),
        "given twice")
    expect_error(
        RunSpatialNiche(sce, features = "celltype_A",
            weight_method = "voronoi", weight.method = "knn"),
        "given twice")
    # One spelling alone still resolves, in either form.
    out <- RunSpatialColocalization(sce, features = c("celltype_A", "celltype_B"),
        weight.method = "voronoi", permutation = 5L)
    expect_identical(get_colocalization(out)$artifacts$weight_method, "voronoi")
})

test_that("a NULL feature set and a one-feature set get different messages", {
    skip_without_svp()
    # Both used to hit "`features` must be provided ... at least 2", which
    # blames the caller for not providing something they did provide (the
    # deconvolution record supplied one column) and hides the real reason.
    sce <- spatial_fixture()
    null_error <- tryCatch(RunSpatialColocalization(sce),
        error = function(e) conditionMessage(e))
    expect_match(null_error, "is NULL")
    expect_match(null_error, "RunSpatialDeconvolution")

    one <- sclet:::sclet_set_analysis_state(sce, type = "spatial",
        id = "deconv_one", method = "c2l",
        artifacts = list(analysis_key = "spatial_deconv",
            columns = "celltype_A"),
        summary = list(n_features = 1L))
    one_error <- tryCatch(RunSpatialColocalization(one),
        error = function(e) conditionMessage(e))
    expect_match(one_error, "at least 2")
    expect_match(one_error, "celltype_A")
})

test_that("knn above the floor really runs, on coordinates that carry row names", {
    skip_without_svp()
    # The kNN path used to fail at EVERY size with "'i' and 'j' must be
    # positive", and the opaque message was misread as the 600-spot floor --
    # measured 2026-10-25 on 200/650/700/800 spots and with k=10 too. The real
    # cause: SVP's `.build.knn.adj()` labels its neighbour matrix with
    # `rownames(coords)`, and `spatialCoords()` has none, so every size failed.
    # `sclet_spatial_coords()` now labels the rows with the cell names.
    sce <- spatial_fixture(n_spots = 650L)
    expect_identical(rownames(sclet:::sclet_spatial_coords(sce)),
        colnames(sce))
    out <- RunSpatialColocalization(sce, features = c("celltype_A", "celltype_B"),
        weight_method = "knn", permutation = 5L)
    record <- get_colocalization(out)
    expect_identical(record$artifacts$weight_method, "knn")
    expect_identical(dim(record$artifacts$matrix), c(2L, 2L))
    expect_true(all(is.finite(record$artifacts$matrix)))
})
