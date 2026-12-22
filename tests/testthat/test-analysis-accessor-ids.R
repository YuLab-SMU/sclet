test_that("a nonexistent id returns nothing, instead of another record", {
    # The old fallback fired whenever the requested record was missing, so
    # asking for an id that does not exist returned a DIFFERENT record, and
    # `has_<type>(sce, id = "typo")` reported TRUE. Measured 2026-10-22.
    skip_if_not_installed("scuttle")
    sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
    sce <- sclet_set_analysis_state(sce, "velocity", id = "velocity",
        method = "velociraptor::scvelo")
    sce <- sclet_set_analysis_state(sce, "trajectory", id = "trajectory",
        method = "slingshot")
    sce <- sclet_set_analysis_state(sce, "milo", id = "milo", method = "miloR")

    expect_null(get_velocity(sce, id = "typo"))
    expect_false(has_velocity(sce, id = "typo"))
    expect_null(get_trajectory(sce, id = "typo"))
    expect_false(has_trajectory(sce, id = "typo"))
    expect_null(get_milo(sce, milo_id = "typo"))
    expect_false(has_milo(sce, milo_id = "typo"))
})

test_that("a record is reachable without an id, and by its own id", {
    skip_if_not_installed("scuttle")
    sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
    sce <- sclet_set_analysis_state(sce, "velocity", id = "velocity",
        method = "velociraptor::scvelo")
    expect_equal(get_velocity(sce)$method, "velociraptor::scvelo")
    expect_true(has_velocity(sce))
    expect_equal(get_velocity(sce, id = "velocity")$method, "velociraptor::scvelo")
})

test_that("a legacy flat entry is not a record until upgrade_state()", {
    # Objects written before the record contract kept their single analysis in
    # the flat `analyses` slot, and the accessors used to read it. They no
    # longer do: the migration is explicit, so a reader can never be confused
    # about whether it found a record or manufactured one (stage 6).
    skip_if_not_installed("scuttle")
    sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
    sce <- sclet_cache_put(sce, "velocity",
        list(id = "velocity", method = "velociraptor::scvelo"))
    expect_null(get_velocity(sce))
    expect_false(has_velocity(sce))

    sce <- upgrade_state(sce, verbose = FALSE)
    expect_equal(get_velocity(sce)$method, "velociraptor::scvelo")
    expect_true(has_velocity(sce))
    expect_equal(get_velocity(sce, id = "velocity")$method, "velociraptor::scvelo")
})

test_that("a state record asked for by id is the one returned", {
    # With two records on the object, `id` has to select, and it has to select
    # the one named -- not the active one.
    skip_if_not_installed("scuttle")
    sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
    sce <- sclet_set_analysis_state(
        object = sce, type = "velocity", id = "run_a", method = "method-a",
        summary = list(which = "a")
    )
    sce <- sclet_set_analysis_state(
        object = sce, type = "velocity", id = "run_b", method = "method-b",
        summary = list(which = "b")
    )
    expect_equal(get_velocity(sce, id = "run_a")$method, "method-a")
    expect_equal(get_velocity(sce, id = "run_b")$method, "method-b")
    # The active one is the last written, so asking for the other one proves the
    # selection is by id and not by "whatever is active".
    expect_equal(get_velocity(sce)$method, "method-b")
    # And an id that exists nowhere is still nothing.
    expect_null(get_velocity(sce, id = "run_c"))
})

test_that("a legacy metadata slot is migrated once, under its own id", {
    # `metadata$slingshot_info` / `$milo_results` / `$SuperCell` predate even
    # the flat table. They are migrated by upgrade_state() and readable
    # afterwards; without it there is no record and no answer.
    skip_if_not_installed("scuttle")
    sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
    md <- S4Vectors::metadata(sce)
    md$slingshot_info <- list(pseudotime = seq_len(ncol(sce)))
    S4Vectors::metadata(sce) <- md

    expect_null(get_trajectory(sce))
    sce <- upgrade_state(sce, verbose = FALSE)
    record <- get_trajectory(sce)
    expect_false(is.null(record))
    expect_equal(record$id, "legacy_trajectory")
    # The legacy slot becomes the record's `dataset` artifact, keeping the shape
    # `sclet_get_legacy_analysis_record()` rebuilds it in.
    expect_equal(length(record$artifacts$dataset$pseudotime), ncol(sce))
})
