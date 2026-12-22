## Accessor correctness (plan R2.2): a requested id that does not exist is "no
## such record", has_*() take the same `id` as get_*(), and an `element` that
## does not exist -- or exists in several places with different values -- is an
## error instead of a silent NULL / silent first match.

sclet_ae_ns <- function(name) getFromNamespace(name, "sclet")

sclet_ae_sce <- function() scuttle::mockSCE(ncells = 20, ngenes = 50)

test_that("get_annotation / get_mapping read records, and upgrade_state() makes them", {
    s <- sclet_ae_sce()
    s$SingleR_labels <- rep(c("a", "b"), 10)
    # A colData column is not a record any more: readers used to manufacture one
    # on every read, which made has_annotation() true for an object that never
    # ran an annotation step (2026-12 redesign, stage 6).
    expect_null(get_annotation(s))
    expect_null(get_mapping(s))
    expect_false(has_annotation(s))

    s <- upgrade_state(s, verbose = FALSE)
    expect_equal(get_annotation(s)$id, "singler")
    expect_equal(get_annotation(s)$summary$n_labels, 2L)
    expect_equal(get_mapping(s)$id, "singler")
    # its own id is honoured
    expect_equal(get_annotation(s, id = "singler")$id, "singler")
    expect_true(has_mapping(s, id = "singler"))
    # a typo is not a record
    expect_null(get_annotation(s, id = "typo"))
    expect_null(get_mapping(s, id = "typo"))
    expect_false(has_annotation(s, id = "typo"))        # was TRUE
    expect_false(has_mapping(s, id = "typo"))           # was TRUE
    expect_null(get_annotation(s, id = "typo", element = "method"))

    # a real state record by id is returned, a different id still is not
    s <- sclet_ae_ns("sclet_set_state_record")(s, "annotation", id = "manual",
        value = list(method = "manual", summary = list(n_labels = 7L)))
    expect_equal(get_annotation(s, id = "manual")$summary$n_labels, 7L)
    expect_true(has_annotation(s, id = "manual"))
    expect_false(has_annotation(s, id = "manual2"))
})

test_that("has_cellrank / has_spatial / has_perturbation take an id like their getters", {
    for (f in c("has_cellrank", "has_spatial", "has_perturbation")) {
        expect_true("id" %in% names(formals(f)), info = f)
    }
    s <- sclet_ae_sce()
    set <- sclet_ae_ns("sclet_set_state_record")
    s <- set(s, "trajectory", id = "cr1", value = list(method = "CellRank"))
    s <- set(s, "spatial", id = "sp1", value = list(method = "cell2location"))
    s <- set(s, "perturbation", id = "pt1", value = list(method = "CellOracle"))
    expect_true(has_cellrank(s));      expect_true(has_cellrank(s, id = "cr1"))
    expect_false(has_cellrank(s, id = "typo"))
    expect_true(has_spatial(s));       expect_true(has_spatial(s, id = "sp1"))
    expect_false(has_spatial(s, id = "typo"))
    expect_true(has_perturbation(s));  expect_true(has_perturbation(s, id = "pt1"))
    expect_false(has_perturbation(s, id = "typo"))
})

sclet_ae_record <- function() {
    # `method` at the record level AND inside params with a different value;
    # `n` in params and summary with the same value; `only_summary` once.
    s <- sclet_ae_sce()
    sclet_ae_ns("sclet_set_state_record")(s, "integration", id = "int1", value = list(
        method = "harmony::RunHarmony",
        inputs = list(batch = "batch"),
        artifacts = list(reduction = "HARMONY"),
        params = list(method = "inner", n = 3L, seed = 1L),
        summary = list(n = 3L, only_summary = 9L)
    ))
}

test_that("an element that exists nowhere is an error naming what is available", {
    s <- sclet_ae_record()
    err <- expect_error(get_integration(s, element = "nope"),
        class = "sclet_element_not_found")
    expect_s3_class(err, "sclet_accessor_error")
    expect_false(inherits(err, "sclet_element_ambiguous"))
    expect_match(conditionMessage(err), "not found in this record")
    expect_match(conditionMessage(err), "artifacts: reduction")
    expect_match(conditionMessage(err), "summary: n, only_summary")
    expect_match(conditionMessage(err), "Top-level fields: .*method")
    expect_error(get_integration(s, element = "reduction_typo"),
        class = "sclet_element_not_found")
    # The class reaches every getter that routes through the element lookup.
    s2 <- sclet_ae_ns("sclet_set_state_record")(s, "sample_embedding", id = "se1",
        value = list(method = "pca", summary = list(n_samples = 4L)))
    expect_error(get_sample_embedding(s2, element = "nope"),
        class = "sclet_element_not_found")
    # A caller can branch on the class without reading the message.
    caught <- tryCatch(get_integration(s, element = "nope"),
        sclet_accessor_error = function(e) "handled")
    expect_identical(caught, "handled")
})

test_that("an element in one place is returned; the same value in several places is not ambiguous", {
    s <- sclet_ae_record()
    expect_equal(get_integration(s, element = "only_summary"), 9L)
    expect_equal(get_integration(s, element = "reduction"), "HARMONY")
    expect_equal(get_integration(s, element = "seed"), 1L)
    expect_equal(get_integration(s, element = "n"), 3L)        # params$n == summary$n
    expect_equal(get_integration(s, element = "artifacts")$reduction, "HARMONY")
})

test_that("an element with different values in several places is an error, not a silent pick", {
    s <- sclet_ae_record()
    err <- expect_error(get_integration(s, element = "method"),
        class = "sclet_element_ambiguous")
    expect_s3_class(err, "sclet_accessor_error")
    expect_false(inherits(err, "sclet_element_not_found"))
    expect_match(conditionMessage(err), "is ambiguous")
    expect_match(conditionMessage(err), "the record itself, params")
    expect_match(conditionMessage(err), "params\\$method")
    # the explicit path names one place
    expect_equal(get_integration(s, element = "params$method"), "inner")
    expect_equal(get_integration(s, element = "summary$only_summary"), 9L)
    err <- expect_error(get_integration(s, element = "params$nope"),
        class = "sclet_element_not_found")
    expect_match(conditionMessage(err), "Element 'params$nope' not found", fixed = TRUE)
    # and the record is always there for the caller who wants the record-level value
    expect_equal(get_integration(s)$method, "harmony::RunHarmony")
})

test_that("extract_analysis_element handles NULL records and bad element arguments", {
    f <- sclet_ae_ns("extract_analysis_element")
    expect_null(f(NULL, "anything"))
    expect_identical(f(list(a = 1), NULL), list(a = 1))
    err <- expect_error(f(list(a = 1), c("a", "b")), class = "sclet_element_invalid")
    expect_s3_class(err, "sclet_accessor_error")
    expect_match(conditionMessage(err), "single non-empty character string")
    expect_error(f(list(a = 1), NA_character_), class = "sclet_element_invalid")
    # non-list section values do not blow up the lookup
    expect_equal(f(list(params = 1:3, summary = list(k = 2L)), "k"), 2L)
})
