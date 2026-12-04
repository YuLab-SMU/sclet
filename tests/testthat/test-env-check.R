## sclet_env_check(): report, never error for a merely missing or broken
## environment. The interpreter is a shell-script stand-in (see
## helper-env-fake.R); nothing here imports real Python packages.

test_that("a nonexistent environment reports exists = FALSE without error", {
    root <- withr::local_tempdir()
    withr::local_envvar(SCLET_ENV_ROOT = root, BASILISK_USE_SYSTEM_DIR = NA)

    res <- sclet_env_check("sclet_scvi_env")
    expect_s3_class(res, "data.frame")
    # `python` and `packages` were added when the ledger started recording which
    # interpreter produced a number; both stay empty for an environment that is
    # not there.
    expect_named(res, c("env", "path", "exists", "built_marker", "importable",
        "python", "packages", "failed_modules", "message"))
    expect_true(is.na(res$python))
    expect_identical(res$packages, "")
    expect_identical(res$env, "sclet_scvi_env")
    expect_identical(res$path, sclet_env_path("sclet_scvi_env"))
    expect_false(res$exists)
    expect_false(res$built_marker)
    expect_true(is.na(res$importable))
    expect_identical(res$failed_modules[[1L]], character())
    expect_match(res$message, "create = TRUE", fixed = TRUE)
    # Read-only: asking did not create anything.
    expect_length(list.files(root, all.files = TRUE, no.. = TRUE), 0L)
})

test_that("with no argument it reports every registered environment", {
    root <- withr::local_tempdir()
    withr::local_envvar(SCLET_ENV_ROOT = root, BASILISK_USE_SYSTEM_DIR = NA)
    res <- sclet_env_check()
    expect_identical(res$env, sclet_env_names())
    expect_false(any(res$exists))
    expect_error(sclet_env_check("sclet_no_such_env"), class = "sclet_unknown_env")
})

test_that("a working environment is importable; a broken one names the module", {
    skip_on_os("windows")
    root <- withr::local_tempdir()
    withr::local_envvar(SCLET_ENV_ROOT = root, BASILISK_USE_SYSTEM_DIR = NA)
    local_mocked_bindings(sclet_env_registry = fake_env_registry())
    path <- sclet_env_path("sclet_fake_env")

    fake_env_python(path)
    ok <- sclet_env_check("sclet_fake_env")
    expect_true(ok$exists)
    expect_false(ok$built_marker)
    expect_true(ok$importable)
    expect_identical(ok$failed_modules[[1L]], character())

    fake_env_python(path, fail = "fakemod_b")
    file.create(file.path(path, ".sclet-built"))
    bad <- sclet_env_check("sclet_fake_env")
    expect_true(bad$built_marker)
    expect_false(bad$importable)
    expect_identical(bad$failed_modules[[1L]], "fakemod_b")
    expect_match(bad$message, "fakemod_b: ImportError: fakemod_b is broken",
        fixed = TRUE)
    # Reporting a broken environment never adds or removes the marker.
    expect_true(file.exists(file.path(path, ".sclet-built")))
})

test_that("a directory with no interpreter is reported broken, not an error", {
    root <- withr::local_tempdir()
    withr::local_envvar(SCLET_ENV_ROOT = root, BASILISK_USE_SYSTEM_DIR = NA)
    local_mocked_bindings(sclet_env_registry = fake_env_registry())
    dir.create(sclet_env_path("sclet_fake_env"))

    res <- sclet_env_check("sclet_fake_env")
    expect_true(res$exists)
    expect_false(res$importable)
    expect_setequal(res$failed_modules[[1L]], c("fakemod_a", "fakemod_b"))
})

test_that("an interpreter that dies partway leaves unconfirmed modules failed", {
    skip_on_os("windows")
    root <- withr::local_tempdir()
    withr::local_envvar(SCLET_ENV_ROOT = root, BASILISK_USE_SYSTEM_DIR = NA)
    local_mocked_bindings(sclet_env_registry = fake_env_registry())
    path <- sclet_env_path("sclet_fake_env")
    dir.create(file.path(path, "bin"), recursive = TRUE)
    py <- file.path(path, "bin", "python3")
    # Confirms the first module, then crashes before the second.
    writeLines(c("#!/bin/sh", "shift", "printf 'SCLET_OK\\t%s\\n' \"$1\"", "exit 139"), py)
    Sys.chmod(py, "755")

    res <- sclet_env_check("sclet_fake_env")
    expect_false(res$importable)
    expect_identical(res$failed_modules[[1L]], "fakemod_b")
})
