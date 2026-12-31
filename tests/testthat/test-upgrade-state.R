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

test_that("upgrade_state completes old records so an identical re-run is not a revision", {
    sce <- old_object()
    old_rec <- list(
        id = "old_run", type = "detest", status = "completed",
        method = "wilcox",
        artifacts = list(result = data.frame(gene = "gene1"))
    )
    md <- S4Vectors::metadata(sce)
    md$sclet$states$records$detest <- list(old_run = old_rec)
    S4Vectors::metadata(sce) <- md
    expect_false(inherits(sclet:::sclet_get_state_records(sce, "detest")$old_run,
        "ScletRecord"))
    expect_null(sclet:::sclet_get_state_records(sce, "detest")$old_run$schema)

    sce <- upgrade_state(sce, verbose = FALSE)
    rec <- sclet:::sclet_get_state_records(sce, "detest")$old_run
    expect_s3_class(rec, "ScletRecord")
    expect_false(is.null(rec$schema))
    expect_identical(rec$revision, 1L)

    sce <- sclet:::sclet_set_state_record(sce, "detest", value = old_rec,
        id = "old_run")
    expect_identical(sclet:::sclet_get_state_records(sce, "detest")$old_run$revision,
        1L)
    expect_null(sclet:::sclet_get_state(sce)$states$previous$detest)
})

test_that("upgrade_state salvages obvious legacy omissions and warns on the rest", {
    sce <- old_object()
    md <- S4Vectors::metadata(sce)
    md$sclet$states$records$detest <- list(
        salvaged = list(method = "wilcox", artifacts = "legacy-result"),
        broken = "not a list"
    )
    S4Vectors::metadata(sce) <- md

    expect_warning(
        sce <- upgrade_state(sce, verbose = FALSE),
        "1 record\\(s\\) could not be completed")
    state <- sclet:::sclet_get_state(sce)
    expect_null(state[["schema"]])
    expect_identical(state$states$records$detest$broken, "not a list")
    salvaged <- state$states$records$detest$salvaged
    expect_s3_class(salvaged, "ScletRecord")
    expect_identical(salvaged$type, "detest")
    expect_identical(salvaged$artifacts$legacy_artifact, "legacy-result")
    expect_identical(salvaged$status, "completed")
    expect_identical(salvaged$revision, 1L)

    # Fixing the broken record lets the next upgrade stamp the schema.
    md <- S4Vectors::metadata(sce)
    md$sclet$states$records$detest$broken <- list(method = "ok")
    S4Vectors::metadata(sce) <- md
    expect_silent(sce <- upgrade_state(sce, verbose = FALSE))
    expect_identical(sclet:::sclet_get_state(sce)[["schema"]],
        sclet:::sclet_record_schema())
})

# Objects written before the 2026-12 rename keep the flat result table under
# `state$analyses`, not `state$cache` (the template was renamed, stored
# objects were not). These fixtures write the OLD key by hand.
pre_rename_object <- function(analyses) {
    sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
    sce <- sclet:::sclet_init_state(sce)
    md <- S4Vectors::metadata(sce)
    md$sclet$analyses <- analyses
    md$sclet$cache <- NULL
    S4Vectors::metadata(sce) <- md
    sce
}

test_that("a pre-rename state$analyses table is migrated, not stranded", {
    sce <- pre_rename_object(list(
        milo = list(id = "m1", method = "miloR", da_results = data.frame(x = 1)),
        trajectory = list(method = "slingshot", dataset = "sds")
    ))
    sce <- upgrade_state(sce, verbose = FALSE)
    state <- sclet:::sclet_get_state(sce)
    expect_null(state$analyses)
    expect_identical(names(state$cache), c("milo", "trajectory"))
    expect_false(is.null(sclet:::sclet_get_state_record(sce, "milo", id = "m1")))
    expect_false(is.null(get_milo(sce)))
})

test_that("unmapped flat keys are skipped, not fatal", {
    sce <- old_object()
    md <- S4Vectors::metadata(sce)
    md$sclet$cache <- list(
        state_priority = list(workflow = TRUE),
        ai_plan_1 = list(steps = 1),
        trajectory_workflow = list(done = TRUE),
        milo = list(id = "m1", method = "miloR", da_results = data.frame(x = 1))
    )
    S4Vectors::metadata(sce) <- md
    expect_silent(sce <- upgrade_state(sce, verbose = FALSE))
    expect_false(is.null(sclet:::sclet_get_state_record(sce, "milo", id = "m1")))
    # unmapped keys stay in the cache: they are working state, not results
    expect_true("state_priority" %in% names(sclet:::sclet_get_state(sce)$cache))
})

test_that("trajectory, mapping and cellrank flat keys migrate to records", {
    sce <- old_object()
    md <- S4Vectors::metadata(sce)
    md$sclet$cache <- list(
        trajectory = list(id = "t1", method = "slingshot", dataset = "sds"),
        mapping = list(id = "map1", method = "SingleR"),
        "cellrank::cr1" = list(id = "cr1", method = "CellRank")
    )
    S4Vectors::metadata(sce) <- md
    sce <- upgrade_state(sce, verbose = FALSE)
    expect_true("t1" %in% names(sclet:::sclet_get_state_records(sce, "trajectory")))
    expect_true("cr1" %in% names(sclet:::sclet_get_state_records(sce, "trajectory")))
    expect_true("map1" %in% names(sclet:::sclet_get_state_records(sce, "mapping")))
})

test_that("metadata$batch_correction becomes the integration/batchcorrect record", {
    sce <- old_object()
    md <- S4Vectors::metadata(sce)
    md$batch_correction <- list(method = "batchelor::batchCorrect", hvg_n = 9)
    S4Vectors::metadata(sce) <- md
    expect_null(get_batch(sce))
    sce <- upgrade_state(sce, verbose = FALSE)
    expect_false(is.null(get_batch(sce)))
    expect_identical(get_batch(sce)$method, "batchelor::batchCorrect")
})
