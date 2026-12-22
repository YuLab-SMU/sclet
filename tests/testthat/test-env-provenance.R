# Which Python environment produced a number. The analysis records name the
# method ("pySCENIC") and the parameters; an auditor asked "which pySCENIC" and
# the record could not say (2026-12-04). The environment is keyed on its spec
# fingerprint, so the answer is on disk -- these tests pin that it reaches the
# object and the env table.

testthat::skip_if_not_installed("sclet.backends")
skip_if_no_env <- function(envname) {
    skip_if(!identical(Sys.getenv("SCLET_TEST_ENVS"), "true"),
        "set SCLET_TEST_ENVS=true to probe the built Python environments")
    path <- tryCatch(sclet_env_path(envname), error = function(e) NULL)
    skip_if(is.null(path) || !file.exists(file.path(path, ".sclet-built")),
        paste(envname, "is not built on this machine"))
}

test_that("env provenance names the environment, its fingerprint and its versions", {
    skip_if_no_env("sclet_cellphonedb_env")
    p <- sclet_env_provenance("sclet_cellphonedb_env", refresh = TRUE)
    expect_identical(p$env, "sclet_cellphonedb_env")
    expect_true(nzchar(p$spec))
    expect_match(p$path, paste0("-", p$spec, "$"))
    expect_true(p$available)
    expect_match(p$python, "^[0-9]+\\.[0-9]+")
    expect_true("cellphonedb" %in% names(p$packages))
    expect_match(unname(p$packages[["cellphonedb"]]), "^[0-9]+\\.")
})

test_that("the provenance reaches the object's runtime block", {
    skip_if_no_env("sclet_cellphonedb_env")
    sce <- sclet::NormalizeData(scuttle::mockSCE(ncells = 40, ngenes = 80))
    sce <- sclet:::sclet_record_env_provenance(sce, "sclet_cellphonedb_env")
    runtime <- sclet_get_state(sce)$runtime
    expect_true("sclet_cellphonedb_env" %in% names(runtime$python_envs))
    entry <- runtime$python_envs[["sclet_cellphonedb_env"]]
    expect_match(entry$python, "^[0-9]+\\.")
    # Reachable from the ledger, which is what an auditor reads.
    expect_identical(GetAnalysisLedger(sce)$runtime$python_envs[["sclet_cellphonedb_env"]]$spec,
        entry$spec)
})

test_that("an unbuilt environment is reported, not invented", {
    skip_if_not_installed("basilisk")
    # Point the environment at an empty directory: on a machine where it IS
    # built the answer must not be invented there either.
    local_mocked_bindings(sclet_env_path = function(envname, create = FALSE) {
        file.path(withr::local_tempdir(), "empty")
    }, .package = "sclet")
    probe <- sclet_env_provenance("sclet_scenic_env", refresh = TRUE)
    expect_false(probe$available)
    expect_true(is.na(probe$python))
    expect_length(probe$packages, 0L)
})

test_that("env_check reports a version column for built environments", {
    skip_if_not_installed("basilisk")
    x <- sclet_env_check()
    expect_true(all(c("python", "packages") %in% colnames(x)))
    expect_true(all(is.na(x$python[!x$importable])))
    expect_true(all(nzchar(x$packages[x$importable == TRUE])))
})

test_that("an unknown environment is refused", {
    expect_error(sclet_env_provenance("no_such_env"), class = "sclet_unknown_env")
})

test_that("CellPhoneDB gets gene symbols, and duplicate symbols are summed", {
    # A 10x object read by read10xCounts() has Ensembl IDs as row names; every
    # gene was filtered out by CellPhoneDB ("All counts filtered", 2026-12-04).
    ids <- c("ENSG00000167286", "ENSG00000167286", "ENSG00000090382")
    mat <- Matrix::Matrix(matrix(c(1, 2, 3, 4, 5, 6), nrow = 3,
        dimnames = list(ids, c("c1", "c2"))), sparse = TRUE)
    sce <- SingleCellExperiment::SingleCellExperiment(list(counts = mat))
    SummarizedExperiment::rowData(sce)$Symbol <- c("CD3D", "CD3D", "LYZ")
    mapped <- sclet:::sclet_cci_gene_symbols(sce, mat)
    expect_setequal(mapped$genes, c("CD3D", "LYZ"))
    expect_identical(mapped$n_collapsed, 1L)
    # Column-major fill: rows are (1,4), (2,5), (3,6); the CD3D rows sum to (3,9).
    expect_equal(as.numeric(mapped$matrix["CD3D", ]), c(3, 9))
    # Symbols already present are left alone.
    symbol_mat <- mat
    rownames(symbol_mat) <- c("CD3D", "CD3E", "LYZ")
    untouched <- sclet:::sclet_cci_gene_symbols(sce, symbol_mat)
    expect_identical(untouched$genes, c("CD3D", "CD3E", "LYZ"))
    expect_identical(untouched$matrix, symbol_mat)
})
