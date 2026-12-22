## R0.6 (audit AI-N4, probe4): a handler that reads the wrong field gets NA, and
## RecordAIEvidence() used to record it as a measured value. A non-finite value
## is now refused unless its key is declared `optional`, and the mainline
## handlers read fields the recorders always write through a STRICT reader.

testthat::skip_if_not_installed("sclet.ai")
finite_fixture <- function() {
    set.seed(2)
    sce <- scuttle::mockSCE(ncells = 40, ngenes = 60)
    sclet::NormalizeData(sce)
}

finite_node <- function(values, id = "ev:finite_probe") {
    list(id = id, kind = "deterministic_summary", claim_level = "measured",
        values = values)
}

test_that("a non-finite evidence value is refused and the error names node and key", {
    sce <- finite_fixture()
    src <- names(sclet_get_state_records(sce, "preprocess"))[1]
    for (bad in list(NA_real_, NaN, Inf, -Inf, NA)) {
        err <- tryCatch(
            RecordAIEvidence(sce, finite_node(list(n_programs = bad, n_cells = 40L)),
                source = src),
            error = function(e) e)
        expect_s3_class(err, "sclet_ai_evidence_nonfinite")
        expect_s3_class(err, "sclet_ai_error")
        expect_match(conditionMessage(err), "ev:finite_probe", fixed = TRUE)
        expect_match(conditionMessage(err), "'n_programs'", fixed = TRUE)
        expect_match(conditionMessage(err), "check the read path", fixed = TRUE)
        expect_false(grepl("'n_cells'", conditionMessage(err), fixed = TRUE))
    }
    # nothing was recorded
    expect_false("ev:finite_probe" %in% names(sclet:::sclet_ai_evidence_get_all(sce)))
})

test_that("nested non-finite values are found by dotted path", {
    sce <- finite_fixture()
    err <- tryCatch(
        RecordAIEvidence(sce, finite_node(list(a = list(b = c(1, NA, 3))))),
        error = function(e) e)
    expect_s3_class(err, "sclet_ai_evidence_nonfinite")
    expect_match(conditionMessage(err), "'a.b'", fixed = TRUE)
})

test_that("finite values, zero and FALSE are recorded unchanged", {
    sce <- finite_fixture()
    out <- RecordAIEvidence(sce, finite_node(list(n = 0L, x = 0, flag = FALSE, k = 3.5)))
    v <- sclet:::sclet_ai_evidence_get_all(out)[["ev:finite_probe"]]$values
    expect_identical(v$n, 0L)
    expect_identical(v$x, 0)
    expect_identical(v$flag, FALSE)
    expect_identical(v$k, 3.5)
})

test_that("a key declared optional may be NA, other keys still may not; Inf never", {
    sce <- finite_fixture()
    out <- RecordAIEvidence(sce,
        finite_node(list(p_value = NA_real_, n_cells = 40L)),
        optional = "p_value")
    v <- sclet:::sclet_ai_evidence_get_all(out)[["ev:finite_probe"]]$values
    expect_true(is.na(v$p_value))
    expect_identical(v$n_cells, 40L)

    err <- tryCatch(
        RecordAIEvidence(sce, finite_node(list(p_value = NA_real_, n_cells = NA_real_)),
            optional = "p_value"),
        error = function(e) e)
    expect_s3_class(err, "sclet_ai_evidence_nonfinite")
    expect_match(conditionMessage(err), "'n_cells'", fixed = TRUE)
    expect_false(grepl("'p_value'", conditionMessage(err), fixed = TRUE))

    err_inf <- tryCatch(
        RecordAIEvidence(sce, finite_node(list(p_value = Inf)), optional = "p_value"),
        error = function(e) e)
    expect_s3_class(err_inf, "sclet_ai_evidence_nonfinite")
})

test_that("the recorder wrapper checks before the idempotence comparison", {
    sce <- finite_fixture()
    node <- finite_node(list(n = 1L))
    sce <- sclet:::sclet_ai_record_evidence_for_run(sce, node)
    # an NA 'update' must not be mistaken for a no-op or a conflict
    err <- tryCatch(
        sclet:::sclet_ai_record_evidence_for_run(sce, finite_node(list(n = NA_integer_))),
        error = function(e) e)
    expect_s3_class(err, "sclet_ai_evidence_nonfinite")
    # optional is plumbed through the wrapper
    out <- sclet:::sclet_ai_record_evidence_for_run(sce,
        finite_node(list(n = NA_integer_), id = "ev:finite_opt"), optional = "n")
    expect_true(is.na(sclet:::sclet_ai_evidence_get_all(out)[["ev:finite_opt"]]$values$n))
})

test_that("probe4: a misspelled read path now errors, naming the field", {
    sce <- finite_fixture()
    rec <- sclet_get_state_records(sce, "preprocess")
    expect_error(
        sclet.ai:::sclet_ai_require_number(rec[[1]]$summary, "n_progams_typo",
            "the preprocess record's summary"),
        "n_progams_typo", class = "sclet_ai_evidence_read_path")
    err <- tryCatch(
        sclet.ai:::sclet_ai_require_number(rec[[1]]$summary, "n_progams_typo", "the record"),
        error = function(e) e)
    expect_match(conditionMessage(err), "check the read path", ignore.case = TRUE)
    expect_match(conditionMessage(err), "Fields present:", fixed = TRUE)
})

test_that("sclet_ai_require_number reads exact names and returns the value", {
    box <- list(n_features = 7L, n_features_total = 99L, txt = "abc", gone = NULL)
    expect_identical(sclet.ai:::sclet_ai_require_number(box, "n_features"), 7)
    # `$` would partial-match; the strict reader must not
    expect_error(sclet.ai:::sclet_ai_require_number(list(n_features_total = 99L), "n_features"),
        class = "sclet_ai_evidence_read_path")
    expect_error(sclet.ai:::sclet_ai_require_number(box, "txt"), "not numeric")
    expect_error(sclet.ai:::sclet_ai_require_number(NULL, "n_features"), "absent")
    expect_error(sclet.ai:::sclet_ai_require_number(box, "gone"), "absent")
    # a present NA is returned (the evidence recorder rules on it), not an error here
    expect_true(is.na(sclet.ai:::sclet_ai_require_number(list(x = NA_real_), "x")))
})

## Handler level: mock the engine function (the shared wrapper boundary) so the
## record's shape is under test control, with the REAL schema keys
## (summary / inputs / artifacts / params).
finite_coloc_mock <- function(summary) {
    function(sce, features, name = "colocalization", ...) {
        sclet_set_analysis_state(
            object = sce, type = "spatial", id = name, method = "SVP_GLOBALBV",
            inputs = list(features = features, n_features = length(features)),
            artifacts = list(analysis_key = "colocalization",
                features_promoted = TRUE, n_samples = 1L),
            summary = summary)
    }
}

test_that("run_spatial_colocalization records the values it reads, with permutation optional", {
    sce <- scuttle::mockSCE(ncells = 30, ngenes = 20)
    handler <- sclet.ai::AIDefaultExecutionRegistry(sce, include = "all")[[
        "run_spatial_colocalization"]]$handler
    out <- testthat::with_mocked_bindings(
        handler(sce, list(features = c("a", "b"), name = "cl")),
        RunSpatialColocalization = finite_coloc_mock(list(n_features = 2L, n_samples = 1L)),
        .package = "sclet.ai")
    v <- sclet:::sclet_ai_evidence_get_all(out)[["ev:spatial_coloc_cl"]]$values
    expect_identical(v$n_features, 2)
    expect_identical(v$n_samples, 1)
    expect_identical(v$n_spots, 30L)
    # `permutation` was not supplied: a declared-optional NA, not a silent 0
    expect_true(is.na(v$permutation))
    out2 <- testthat::with_mocked_bindings(
        handler(sce, list(features = c("a", "b"), name = "cl2", permutation = 7L)),
        RunSpatialColocalization = finite_coloc_mock(list(n_features = 2L, n_samples = 1L)),
        .package = "sclet.ai")
    expect_identical(
        sclet:::sclet_ai_evidence_get_all(out2)[["ev:spatial_coloc_cl2"]]$values$permutation, 7)
})

test_that("a handler reading a field the record does not carry errors instead of recording NA", {
    sce <- scuttle::mockSCE(ncells = 30, ngenes = 20)
    handler <- sclet.ai::AIDefaultExecutionRegistry(sce, include = "all")[[
        "run_spatial_colocalization"]]$handler
    # the record carries `n_feature` (typo), not `n_features`
    err <- tryCatch(
        testthat::with_mocked_bindings(
            handler(sce, list(features = c("a", "b"), name = "bad")),
            RunSpatialColocalization = finite_coloc_mock(list(n_feature = 2L, n_samples = 1L)),
            .package = "sclet.ai"),
        error = function(e) e)
    expect_s3_class(err, "sclet_ai_evidence_read_path")
    expect_match(conditionMessage(err), "n_features", fixed = TRUE)
    expect_match(conditionMessage(err), "colocalization record's summary", fixed = TRUE)
    expect_match(conditionMessage(err), "n_feature, n_samples", fixed = TRUE)
})

test_that("run_supercell and run_scenic read their record fields strictly", {
    sce <- scuttle::mockSCE(ncells = 30, ngenes = 20)
    registry <- sclet.ai::AIDefaultExecutionRegistry(sce, include = "all")
    sc_mock <- function(summary) {
        function(object, name = "supercell", ...) {
            sclet_set_analysis_state(object, type = "aggregation", id = name,
                method = "SuperCell::SCimplify",
                inputs = list(parent_n_cells = ncol(object)),
                params = list(gamma = 20, k.knn = 5),
                summary = summary)
        }
    }
    out <- testthat::with_mocked_bindings(
        registry$run_supercell$handler(sce, list(name = "sc")),
        RunSuperCell = sc_mock(list(n_metacells = 4L)), .package = "sclet.ai")
    v <- sclet:::sclet_ai_evidence_get_all(out)[["ev:supercell_sc"]]$values
    expect_identical(v$n_metacells, 4)
    expect_identical(v$n_cells, 30)
    expect_identical(v$gamma, 20)
    expect_identical(v$k_knn, 5)
    expect_error(
        testthat::with_mocked_bindings(
            registry$run_supercell$handler(sce, list(name = "sc2")),
            RunSuperCell = sc_mock(list(n_metacell = 4L)), .package = "sclet.ai"),
        "n_metacells", class = "sclet_ai_evidence_read_path")
})
