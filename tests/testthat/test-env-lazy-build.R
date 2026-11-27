## Lazy build of sclet's Python environments: first use builds, under a lock,
## and "built" means "the completion marker exists AND the modules import".
##
## No real environment is built or imported. The two seams
## `sclet_env_build()` (setupBasiliskEnv) and `sclet_env_import_check()` are
## mocked; the lock, marker, adoption, removal and error-class logic around
## them is real, and runs against an empty SCLET_ENV_ROOT.

local_fake_env_root <- function(frame = parent.frame()) {
    root <- withr::local_tempdir(.local_envir = frame)
    withr::local_envvar(
        SCLET_ENV_ROOT = root,
        BASILISK_USE_SYSTEM_DIR = NA,
        .local_envir = frame
    )
    testthat::local_mocked_bindings(
        sclet_env_registry = fake_env_registry(),
        .env = frame
    )
    root
}

## Counting builder + scripted import check. `checks` is the sequence of verdicts
## the import check returns (the last one repeats).
local_fake_seams <- function(checks = list(TRUE), build_error = NULL,
                             frame = parent.frame()) {
    calls <- new.env(parent = emptyenv())
    calls$build <- 0L
    calls$check <- 0L
    testthat::local_mocked_bindings(
        sclet_env_build = function(envname, path) {
            calls$build <- calls$build + 1L
            if (!is.null(build_error)) {
                stop(build_error, call. = FALSE)
            }
            dir.create(file.path(path, "bin"), recursive = TRUE, showWarnings = FALSE)
            writeLines("fresh", file.path(path, "bin", "python3"))
            invisible(path)
        },
        sclet_env_import_check = function(envname, path, ...) {
            calls$check <- calls$check + 1L
            ok <- isTRUE(checks[[min(calls$check, length(checks))]])
            list(
                ok = ok,
                failed = if (ok) character() else "fakemod_b",
                message = if (ok) "all modules import" else "fakemod_b: ImportError: nope"
            )
        },
        .env = frame
    )
    calls
}

test_that("a missing environment is built once on first use and marked", {
    root <- local_fake_env_root()
    calls <- local_fake_seams()
    path <- sclet_env_path("sclet_fake_env")
    expect_false(dir.exists(path))

    # A missing directory is a first build, not an "interrupted" one.
    expect_no_message(
        expect_identical(sclet_env_path("sclet_fake_env", create = TRUE), path)
    )
    expect_identical(calls$build, 1L)
    expect_identical(calls$check, 1L)
    expect_true(file.exists(file.path(path, ".sclet-built")))
    # Compare resolved paths: on macOS the temp dir is /var/..., a symlink to
    # /private/var/..., so the unresolved and resolved spellings differ while
    # naming the same directory (failed on the macOS CI cell, 2026-11-27).
    expect_identical(normalizePath(dirname(path)), normalizePath(root))
})

test_that("an environment with the marker is not built or checked again", {
    local_fake_env_root()
    calls <- local_fake_seams()
    path <- sclet_env_path("sclet_fake_env")
    dir.create(path)
    file.create(file.path(path, ".sclet-built"))

    sclet_env_path("sclet_fake_env", create = TRUE)
    expect_identical(calls$build, 0L)
    expect_identical(calls$check, 0L)
})

test_that("two sequential first uses build exactly once", {
    local_fake_env_root()
    calls <- local_fake_seams()
    sclet_env_path("sclet_fake_env", create = TRUE)
    sclet_env_path("sclet_fake_env", create = TRUE)
    expect_identical(calls$build, 1L)
    expect_identical(calls$check, 1L)
})

test_that("a pre-marker environment that imports is adopted, not rebuilt", {
    local_fake_env_root()
    calls <- local_fake_seams(checks = list(TRUE))
    path <- sclet_env_path("sclet_fake_env")
    dir.create(file.path(path, "bin"), recursive = TRUE)
    writeLines("existing", file.path(path, "bin", "python3"))

    expect_message(
        sclet_env_path("sclet_fake_env", create = TRUE),
        class = "sclet_env_adopted"
    )
    expect_identical(calls$build, 0L)
    expect_true(file.exists(file.path(path, ".sclet-built")))
    # The existing contents were left alone.
    expect_identical(readLines(file.path(path, "bin", "python3")), "existing")
})

test_that("a markerless environment that fails its import check is rebuilt", {
    local_fake_env_root()
    # first verdict (adoption attempt) fails, second (after the rebuild) passes
    calls <- local_fake_seams(checks = list(FALSE, TRUE))
    path <- sclet_env_path("sclet_fake_env")
    dir.create(file.path(path, "bin"), recursive = TRUE)
    writeLines("half-installed", file.path(path, "stale.txt"))

    expect_message(
        sclet_env_path("sclet_fake_env", create = TRUE),
        class = "sclet_env_rebuilding"
    )
    expect_identical(calls$build, 1L)
    expect_identical(calls$check, 2L)
    expect_false(file.exists(file.path(path, "stale.txt")))
    expect_true(file.exists(file.path(path, ".sclet-built")))
})

test_that("an empty directory is an interrupted build and is rebuilt unchecked", {
    local_fake_env_root()
    calls <- local_fake_seams()
    path <- sclet_env_path("sclet_fake_env")
    dir.create(path)

    suppressMessages(sclet_env_path("sclet_fake_env", create = TRUE))
    expect_identical(calls$build, 1L)
    # Only the post-build check ran: there was nothing to adopt.
    expect_identical(calls$check, 1L)
    expect_true(file.exists(file.path(path, ".sclet-built")))
})

test_that("a builder failure writes no marker and raises sclet_env_setup_failed", {
    local_fake_env_root()
    calls <- local_fake_seams(build_error = "pip exploded")
    path <- sclet_env_path("sclet_fake_env")

    err <- expect_error(
        sclet_env_path("sclet_fake_env", create = TRUE),
        class = "sclet_env_setup_failed"
    )
    expect_match(conditionMessage(err), "pip exploded", fixed = TRUE)
    # The advice leads with the explicit build and the check.
    expect_match(conditionMessage(err), "sclet_env_path(\"sclet_fake_env\", create = TRUE)",
        fixed = TRUE)
    expect_match(conditionMessage(err), "sclet_env_check(\"sclet_fake_env\")",
        fixed = TRUE)
    expect_false(file.exists(file.path(path, ".sclet-built")))
    expect_identical(calls$build, 1L)

    # The failure is not sticky: the next call tries again.
    expect_error(sclet_env_path("sclet_fake_env", create = TRUE),
        class = "sclet_env_setup_failed")
    expect_identical(calls$build, 2L)
})

test_that("a build whose modules do not import is not marked built", {
    local_fake_env_root()
    calls <- local_fake_seams(checks = list(FALSE))
    path <- sclet_env_path("sclet_fake_env")

    err <- expect_error(
        sclet_env_path("sclet_fake_env", create = TRUE),
        class = "sclet_env_setup_failed"
    )
    expect_match(conditionMessage(err), "fakemod_b")
    expect_false(file.exists(file.path(path, ".sclet-built")))
})

test_that("the lock is released after a failed build", {
    local_fake_env_root()
    local_fake_seams(build_error = "boom")
    expect_error(sclet_env_path("sclet_fake_env", create = TRUE),
        class = "sclet_env_setup_failed")
    # If the lock leaked, taking it again in this process would hang or error.
    path <- sclet_env_path("sclet_fake_env")
    lock <- basilisk::lockExternalDir(path, exclusive = TRUE)
    basilisk::unlockExternalDir(lock, clear = FALSE)
    succeed()
})

test_that("environment removal refuses anything outside the environment root", {
    root <- local_fake_env_root()
    outside <- withr::local_tempdir()
    victim <- file.path(outside, "sclet_fake_env-0123456789ab")
    dir.create(victim)
    writeLines("keep", file.path(victim, "data.txt"))
    expect_error(sclet_env_remove_dir(victim), "refusing")
    expect_true(file.exists(file.path(victim, "data.txt")))

    # Inside the root but not shaped like an environment directory.
    other <- file.path(root, "my-notes")
    dir.create(other)
    expect_error(sclet_env_remove_dir(other), "refusing")
    expect_true(dir.exists(other))

    # Degenerate inputs.
    expect_error(sclet_env_remove_dir(""), "refusing")
    expect_error(sclet_env_remove_dir(NA_character_), "refusing")

    # A symlinked environment is unlinked, never followed.
    skip_on_os("windows")
    target <- file.path(outside, "real-tree")
    dir.create(target)
    writeLines("keep", file.path(target, "data.txt"))
    link <- file.path(root, "sclet_fake_env-aaaaaaaaaaaa")
    file.symlink(target, link)
    sclet_env_remove_dir(link)
    expect_false(file.exists(link))
    expect_true(file.exists(file.path(target, "data.txt")))
})

test_that("sclet_basilisk_run builds on first use and hands basilisk a plain path", {
    root <- local_fake_env_root()
    calls <- local_fake_seams()
    seen <- new.env(parent = emptyenv())
    testthat::local_mocked_bindings(
        basiliskStart = function(env, ...) {
            seen$env <- env
            "proc"
        },
        basiliskStop = function(proc) invisible(NULL),
        basiliskRun = function(proc, fun, ...) "ran",
        .package = "basilisk"
    )
    env <- .env("sclet_fake_env")

    expect_identical(sclet_basilisk_run(env, function() 1), "ran")
    expect_identical(calls$build, 1L)
    expect_type(seen$env, "character")
    expect_identical(seen$env, sclet_env_path("sclet_fake_env"))
    # basilisk resolves a plain path to itself: no lookup, no creation, no
    # package version anywhere in it.
    expect_identical(basilisk::obtainEnvironmentPath(seen$env), seen$env)

    # Second run: already built.
    sclet_basilisk_run(env, function() 1)
    expect_identical(calls$build, 1L)
})

test_that("a first-use build failure inside sclet_basilisk_run is one typed error", {
    local_fake_env_root()
    local_fake_seams(build_error = "pip exploded")
    started <- FALSE
    testthat::local_mocked_bindings(
        basiliskStart = function(env, ...) {
            started <<- TRUE
            "proc"
        },
        .package = "basilisk"
    )
    err <- expect_error(
        sclet_basilisk_run(.env("sclet_fake_env"), function() 1),
        class = "sclet_env_setup_failed"
    )
    expect_false(started)
    # Wrapped once, not twice.
    expect_length(gregexpr("could not be created or started",
        conditionMessage(err), fixed = TRUE)[[1L]], 1L)
    expect_match(conditionMessage(err), "BASILISK_CUSTOM_PYTHON_3_10", fixed = TRUE)
})

test_that("the setup error keeps the glibcxx class and does not rewrap typed errors", {
    env <- .env("sclet_scvi_env")
    err <- expect_error(
        sclet_env_setup_error(env, simpleError(
            "GLIBCXX_3.4.31 not found in libstdc++.so.6")),
        class = "sclet_glibcxx_not_found"
    )
    typed <- structure(
        class = c("sclet_env_setup_failed", "error", "condition"),
        list(message = "already typed", call = NULL)
    )
    again <- expect_error(sclet_env_setup_error(env, typed),
        class = "sclet_env_setup_failed")
    expect_identical(conditionMessage(again), "already typed")
})
