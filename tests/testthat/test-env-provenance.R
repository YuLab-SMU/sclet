# Which Python environment produced a number. The analysis records name the
# method ("pySCENIC") and the parameters; an auditor asked "which pySCENIC" and
# the record could not say (2026-12-04). The environment is keyed on its spec
# fingerprint, so the answer is on disk -- these tests pin that it reaches the
# object and the env table.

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
    sce <- NormalizeData(scuttle::mockSCE(ncells = 40, ngenes = 80))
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
    probe <- sclet_env_provenance("sclet_gpu_env", refresh = TRUE)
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
