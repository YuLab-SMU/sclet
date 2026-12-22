# upgrade_state(): the one moment an old object is brought to the current
# record contract (2026-12 redesign, stage 6).
#
# The alternative -- every reader guessing -- is what made `has_annotation()`
# true for an object that never ran an annotation step, and made
# `get_annotation()` and `get_mapping()` answer differently depending on which
# legacy key the object happened to carry.

old_object <- function() {
    sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
    sce <- sclet:::sclet_init_state(sce)
    md <- S4Vectors::metadata(sce)
    md$sclet$features$hvg <- list(n = 25, method = "scran",
        rowData_cols = NULL, selected = c("gene1", "gene2"))
    md$sclet$states$superseded <- list(
        milo = list(run1 = list(list(method = "old1"), list(method = "old2")))
    )
    SummarizedExperiment::colData(sce)$SingleR_labels <- rep(c("A", "B"), 10)
    S4Vectors::metadata(sce) <- md
    sce
}

test_that("upgrade_state refuses anything that is not a SingleCellExperiment", {
    expect_error(upgrade_state(list(a = 1)), "SingleCellExperiment")
})

test_that("the SingleR column becomes annotation and mapping records", {
    sce <- old_object()
    expect_false(has_annotation(sce))
    expect_false(has_mapping(sce))

    sce <- upgrade_state(sce, verbose = FALSE)
    expect_true(has_annotation(sce))
    expect_true(has_mapping(sce))
    expect_identical(get_annotation(sce)$id, "singler")
    expect_identical(get_annotation(sce)$summary$n_labels, 2L)
    expect_identical(get_mapping(sce)$artifacts$mapping_type, "reference_mapping")
})

test_that("an existing active record is not displaced by the stand-in", {
    sce <- old_object()
    sce <- sclet:::sclet_set_state_record(sce, "annotation", id = "manual",
        value = list(method = "manual"))
    sce <- upgrade_state(sce, verbose = FALSE)
    # the synthetically derived record is written, but the real run stays active
    expect_identical(get_annotation(sce)$id, "manual")
    expect_true(has_annotation(sce, id = "singler"))
})

test_that("the HVG state key becomes a preprocess record", {
    sce <- old_object()
    expect_null(sclet:::sclet_hvg_record(sce))

    sce <- upgrade_state(sce, verbose = FALSE)
    record <- sclet:::sclet_hvg_record(sce)
    expect_false(is.null(record))
    expect_identical(record$artifacts$n, 25)
    expect_identical(record$artifacts$method, "scran")
    expect_identical(record$artifacts$selected, c("gene1", "gene2"))
    # and the key is gone, so nothing reads two answers
    expect_null(sclet:::sclet_get_state(sce)$features$hvg)
    expect_identical(get_hvg(sce)$n, 25)
})

test_that("the unbounded re-run history collapses to one previous version", {
    sce <- old_object()
    sce <- upgrade_state(sce, verbose = FALSE)
    state <- sclet:::sclet_get_state(sce)
    expect_null(state$states$superseded)
    expect_identical(state$states$previous$milo$run1$method, "old2")  # the last one
})

test_that("upgrade_state is idempotent and stamps the schema", {
    sce <- old_object()
    once <- upgrade_state(sce, verbose = FALSE)
    twice <- upgrade_state(once, verbose = FALSE)
    expect_identical(
        sclet:::sclet_upgrade_count(once),
        sclet:::sclet_upgrade_count(twice)
    )
    expect_identical(sclet:::sclet_get_state(twice)$schema,
        sclet:::sclet_record_schema())
})

test_that("a current object is a no-op", {
    sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
    sce <- upgrade_state(sce, verbose = FALSE)
    expect_identical(sclet:::sclet_upgrade_count(sce), 0L)
})
