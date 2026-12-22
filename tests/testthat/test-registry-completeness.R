# The registry is the single source of truth for "what kinds of analysis exist".
# These assertions are what make that true rather than aspirational: they fail
# when a new record type, accessor or writer is added without a row, and when a
# row names something the package does not install.
#
# Everything is asserted against the live namespace, never against source text:
# a test that greps R/ passes under devtools::test() and fails under R CMD check.

registry <- sclet_analysis_registry()

exported <- function() {
    if (exists("getNamespaceExports", mode = "function")) {
        exports <- tryCatch(getNamespaceExports("sclet"), error = function(e) character())
        if (length(exports)) {
            return(exports)
        }
    }
    ls(asNamespace("sclet"))
}

available <- function(name) {
    nzchar(name) && exists(name, envir = asNamespace("sclet"), inherits = FALSE)
}

test_that("the record type set is the registry's row set, in order", {
    expect_identical(sclet_state_types(), names(registry))
    expect_identical(sclet_state_types(), names(sclet_analysis_registry()))
})

test_that("every row is well formed", {
    required <- c("label", "accessor", "extra_accessors", "native", "check",
                  "predicates", "writers", "artifacts", "status")
    for (type in names(registry)) {
        row <- registry[[type]]
        expect_true(all(required %in% names(row)), info = type)
        expect_type(row$label, "character")
        expect_true(nzchar(row$label), info = type)
        expect_true(row$status %in% c("active", "retired"), info = type)
        expect_type(row$writers, "character")
        expect_type(row$artifacts, "character")
        expect_type(row$extra_accessors, "character")
        expect_type(row$predicates, "character")
        expect_true(is.null(row$check) || is.character(row$check), info = type)
        expect_true(is.null(row$native) || is.character(row$native), info = type)
        expect_true(is.null(row$accessor) || is.character(row$accessor), info = type)
    }
})

test_that("every accessor a row names is an exported function", {
    exports <- exported()
    declared <- sclet_registry_accessors()
    expect_gt(length(declared), 20L)
    for (accessor in names(declared)) {
        expect_true(accessor %in% exports, info = accessor)
        expect_true(available(accessor), info = accessor)
    }
})

test_that("every writer a row names is a function in the namespace", {
    for (type in names(registry)) {
        for (writer in registry[[type]]$writers) {
            expect_true(available(writer), info = paste(type, writer))
        }
    }
})

test_that("every exported record accessor is declared by a row", {
    exports <- exported()
    declared <- names(sclet_registry_accessors())
    allowed <- sclet_non_record_accessors()

    # a getter, its has_* twin, and the Get* aggregate views
    candidates <- exports[grepl("^(get_|has_|Get)", exports)]
    twins <- sub("^has_", "", candidates[grepl("^has_", candidates)])
    candidates <- candidates[!grepl("^has_", candidates)]

    undeclared <- setdiff(candidates, c(declared, allowed))
    expect_identical(undeclared, character())

    # every has_* twin belongs to a declared getter, or to an allowed
    # non-record accessor such as has_hvg
    predicates <- unlist(lapply(registry, `[[`, "predicates"), use.names = FALSE)
    for (predicate in predicates) {
        expect_true(available(predicate), info = predicate)
    }
    accepted <- c(sub("^get_", "", declared),
                  sub("^(get_|Get)", "", allowed[grepl("^(get_|Get)", allowed)]))
    missing_getter <- setdiff(twins, c(accepted, sub("^has_", "", predicates)))
    expect_identical(missing_getter, character())
})

test_that("every declared readiness gate exists, and every gate is accounted for", {
    exports <- exported()
    declared <- sclet_registry_checks()
    expect_gt(length(declared), 10L)
    for (gate in names(declared)) {
        expect_true(available(gate), info = gate)
        expect_true(gate %in% exports, info = gate)
    }
    gates <- exports[grepl("^check_", exports)]
    undeclared <- setdiff(gates, c(names(declared), sclet_ungrouped_readiness()))
    expect_identical(undeclared, character())
    # a gate names one type, and that type's row names that gate
    for (type in names(declared)) {
        expect_identical(sclet_registry_check(declared[[type]]), type)
    }
})

test_that("a declared native home is a real slot on the object", {
    # A row that names a native home is claiming its record is provenance, not
    # the result. That claim is only meaningful if the slot exists after the
    # analysis has run, so run a minimal pipeline and look.
    sce <- scuttle::mockSCE(ncells = 40, ngenes = 80)
    sce <- sclet::NormalizeData(sce)
    sce <- sclet::FindVariableFeatures(sce, n_features = 20)
    sce <- sclet::RunPCA(sce, n_pcs = 5)
    sce <- sclet::FindNeighbors(sce, dims = 1:5)
    sce <- sclet::FindClusters(sce, resolution = 0.2)

    slot_present <- function(object, slot) {
        switch(slot,
            assays = length(SummarizedExperiment::assayNames(object)) > 0L,
            reducedDims = length(SingleCellExperiment::reducedDimNames(object)) > 0L,
            colData = length(SummarizedExperiment::colData(object)) > 0L,
            `state$graphs` = length(sclet:::sclet_get_state(object)$graphs) > 0L,
            FALSE
        )
    }

    for (type in names(registry)) {
        slot <- registry[[type]]$native
        if (is.null(slot)) next
        expect_true(slot_present(sce, slot), info = paste(type, slot))
        expect_identical(sclet_registry_native(type), slot)
    }
})

test_that("a retired type is read but never written", {
    retired <- names(registry)[vapply(registry, function(r) r$status == "retired", logical(1))]
    for (type in retired) {
        expect_identical(registry[[type]]$writers, character(), info = type)
    }
})

test_that("an undeclared record type is rejected with the supported list", {
    expect_error(sclet_registry_row("not_a_type"), "Supported types are")
    expect_error(sclet_validate_state_type("not_a_type"), "Supported types are")
})

test_that("artifact names are a registry-wide known set", {
    known <- sclet_registry_artifacts()
    expect_gt(length(known), 10L)
    # every declared name is a syntactically valid list name
    expect_true(all(grepl("^[A-Za-z_.][A-Za-z0-9_.]*$", known)))
    # per-type names are a subset of the union
    for (type in names(registry)) {
        expect_true(all(registry[[type]]$artifacts %in% known), info = type)
    }
})
