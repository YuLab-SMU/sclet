# The record contract (2026-12 redesign, stage 1).
#
# A record is still a list, so every existing reader keeps working; the class
# is what makes a malformed record fail at the writer instead of surfacing as a
# silent NULL in a consumer three functions away.

test_that("a record built by parts is complete and classed", {
    rec <- sclet_new_record("trajectory", id = "run1", method = "slingshot",
        artifacts = list(pseudotime_cols = "slingPseudotime_1"),
        summary = list(n_lineages = 2))

    expect_s3_class(rec, "ScletRecord")
    expect_type(rec, "list")
    expect_identical(rec$type, "trajectory")
    expect_identical(rec$id, "run1")
    expect_identical(rec$method, "slingshot")
    expect_identical(rec$schema, sclet_record_schema())
    expect_identical(rec$inputs, list())        # filled, not absent
    expect_identical(rec$params, list())
    # `$` and `identical()` keep working on an unclassed copy
    expect_identical(unclass(rec)$artifacts$pseudotime_cols, "slingPseudotime_1")
})

test_that("an unknown record type is refused at the writer", {
    expect_error(sclet_new_record("not_a_type", id = "x"),
        "Unsupported state type")
})

test_that("a malformed record is refused with the field named", {
    expect_error(
        sclet_new_record("milo", id = "x", artifacts = list(1, 2)),
        "must be named")
    expect_error(
        sclet_new_record("milo", id = "x", artifacts = "not-a-list"),
        "must be a list")
    expect_error(
        sclet_new_record("milo", id = 1L),
        "must be a single string")
    expect_error(
        sclet_new_record("milo", id = "x", summary = "not-a-list"),
        "must be a list")
})

test_that("completing a record twice changes nothing", {
    rec <- sclet_new_record("milo", id = "x", method = "miloR")
    expect_identical(sclet_complete_record(rec), rec)
    expect_identical(unclass(sclet_complete_record(rec)), unclass(rec))
})

test_that("a record saved before the class existed still reads", {
    legacy <- list(type = "milo", id = "old", method = "miloR",
        artifacts = list(da_results = data.frame(nhood = 1)))
    expect_false(is_sclet_record(legacy))
    completed <- sclet_complete_record(legacy)
    expect_s3_class(completed, "ScletRecord")
    expect_identical(completed$artifacts$da_results$nhood, 1)
})

test_that("a writer puts a classed record on the object", {
    sce <- scuttle::mockSCE(ncells = 40, ngenes = 60)
    sce <- sclet_init_state(sce)
    sce <- sclet_set_state_record(sce, "milo", id = "m1",
        value = list(method = "miloR", artifacts = list(da_results = data.frame(a = 1))))

    records <- sclet_get_state_records(sce, "milo")
    expect_s3_class(records$m1, "ScletRecord")
    expect_identical(records$m1$method, "miloR")
    expect_identical(sclet_get_active_state(sce, "milo"), "m1")
})

test_that("printing a record names type, method and artifacts", {
    rec <- sclet_new_record("milo", id = "x", method = "miloR",
        artifacts = list(da_results = 1, contrasts = 2))
    out <- capture.output(print(rec))
    expect_true(any(grepl("milo", out)))
    expect_true(any(grepl("da_results", out)))
})

test_that("the cache is working state, never a source for an accessor", {
    # 2026-12 redesign, stage 6. The state's flat `cache` (formerly `analyses`)
    # holds what a multi-step analysis carries between calls. It used to be a
    # second result home, which is how `get_rare_cells()` came to read a table
    # while `RunRareCellDetection()` wrote a record.
    #
    # The invariant, asserted the only way that has teeth: put a decoy into the
    # cache under the same key an accessor reads, and require the accessor to
    # answer from the record.
    sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
    sce <- sclet_set_state_record(sce, "rare_cells", id = "rare_cells",
        value = list(method = "real", artifacts = list(labels = "real")))
    sce <- sclet_set_state_record(sce, "milo", id = "milo",
        value = list(method = "miloR", artifacts = list(da_results = data.frame(n = 1))))

    decoy <- list(decoy = TRUE)
    for (key in c("rare_cells", "augur", "milo", "cellchat", "colocalization")) {
        sce <- sclet_cache_put(sce, key, decoy)
    }

    expect_identical(get_rare_cells(sce)$method, "real")
    expect_identical(get_milo(sce)$method, "miloR")
    expect_null(get_perturbation_priority(sce))
    expect_null(get_cellchat(sce))
    expect_null(get_colocalization(sce))

    # And emptying the cache changes nothing they answer.
    before <- lapply(
        c("get_rare_cells", "get_milo", "get_perturbation_priority", "get_cellchat"),
        function(f) do.call(f, list(sce))
    )
    sce <- sclet:::sclet_cache_clear(sce)
    after <- lapply(
        c("get_rare_cells", "get_milo", "get_perturbation_priority", "get_cellchat"),
        function(f) do.call(f, list(sce))
    )
    expect_identical(lapply(before, unclass), lapply(after, unclass))
})

test_that("the cache keeps one previous value and no unbounded history", {
    sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
    for (i in 1:4) {
        sce <- sclet_cache_put(sce, "workflow", list(step = i))
    }
    state <- sclet:::sclet_get_state(sce)
    expect_identical(state$cache$workflow$step, 4L)
    expect_identical(state$previous_cache$workflow$step, 3L)   # one, not a list
    expect_null(state$superseded_cache)
})

test_that("the internals hatch is complete and callable", {
    # Satellite packages (sclet.ai, sclet.backends) reach the state contract
    # through exactly one export rather than through `:::` (stage 5). This test
    # is what keeps that hatch honest: a rename in core must fail here, not in
    # the other package's check.
    helpers <- sclet_internals()
    expect_type(helpers, "list")
    expect_gt(length(helpers), 20L)
    expect_true(all(c("sclet_get_state", "sclet_set_state_record",
        "sclet_error", "sclet_progress", "%||%") %in% names(helpers)))
    expect_true(all(vapply(helpers, is.function, logical(1L))))

    sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
    expect_identical(helpers$sclet_get_state(sce)$schema_version,
        sclet:::sclet_state_template()$schema_version)
    # the write path works through the hatch as well
    sce <- helpers$sclet_set_state_record(sce, "milo", id = "m1",
        value = list(method = "miloR"))
    expect_identical(helpers$sclet_get_state_records(sce, "milo")$m1$method, "miloR")
})

test_that("the ledger asks the catalogue hook, not the executor", {
    # Stage 5: `capabilities` is derived from the action catalogue; the ledger
    # must reach it through the hook so the catalogue can move out with the AI
    # layer. With nothing registered the fallback (still in this package) is
    # used, so behaviour is unchanged today; registering a stub proves the hook
    # is the path the ledger takes.
    sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
    ledger <- GetAnalysisLedger(sce)
    # With sclet.ai installed the catalogue is registered; without it the
    # action list is empty by design (the catalogue is data the AI layer
    # ships, not something core can invent).
    if (requireNamespace("sclet.ai", quietly = TRUE)) {
        # `load_all()` leaves the source namespace's hook empty even when an
        # installed sclet.ai registered into the installed namespace.
        sclet_ai_catalogue_register(function(object, include = "all") {
            sclet.ai::AIDefaultExecutionRegistry(object, include = include)
        })
        ledger <- GetAnalysisLedger(sce)
        expect_gt(length(ledger$available_actions), 0L)
    } else {
        expect_equal(length(ledger$available_actions), 0L)
    }

    on.exit(sclet_ai_catalogue_register(NULL), add = TRUE)
    sclet_ai_catalogue_register(function(object, include = "all") list())
    expect_equal(length(GetAnalysisLedger(sce)$available_actions), 0L)

    # Unregistering means "no catalogue" now that the catalogue itself lives in
    # sclet.ai: the old fallback (the registry being in this namespace) is gone
    # by design. What must still hold is that the ledger answers, with an empty
    # action list, rather than failing.
    sclet_ai_catalogue_register(NULL)
    ledger <- GetAnalysisLedger(sce)
    expect_equal(length(ledger$available_actions), 0L)
    expect_false(is.null(ledger$dataset))
    # and registering it back restores the full catalogue
    if (requireNamespace("sclet.ai", quietly = TRUE)) {
        sclet_ai_catalogue_register(function(object, include = "all") {
            sclet.ai::AIDefaultExecutionRegistry(object, include = include)
        })
        expect_gt(length(GetAnalysisLedger(sce)$available_actions), 0L)
    }
})

test_that("sclet_ai_catalogue_unregister clears only its own function", {
    original <- sclet_ai_catalogue_hook$fn
    on.exit(sclet_ai_catalogue_hook$fn <- original, add = TRUE)
    f <- function(object, include = "all") list(a = 1)
    g <- function(object, include = "all") list(b = 2)
    sclet_ai_catalogue_register(f)
    expect_false(sclet_ai_catalogue_unregister(g))
    expect_identical(sclet_ai_catalogue_hook$fn, f)
    expect_true(sclet_ai_catalogue_unregister(f))
    expect_null(sclet_ai_catalogue_hook$fn)
})

test_that("a broken catalogue hook degrades to an empty catalogue", {
    original <- sclet_ai_catalogue_hook$fn
    on.exit(sclet_ai_catalogue_hook$fn <- original, add = TRUE)
    sclet_ai_catalogue_register(function(object, include = "all") {
        stop("broken AI layer")
    })
    sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
    catalogue <- sclet_ai_catalogue(sce)
    expect_length(catalogue, 0L)
    expect_identical(attr(catalogue, "catalogue_error"), "broken AI layer")
    expect_false(is.null(GetAnalysisLedger(sce)$dataset))
})
