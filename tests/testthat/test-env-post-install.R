# Some requirements cannot be installed in the same pip call as the rest of an
# environment (celloracle -> velocyto: an sdist that imports numpy at build time
# without declaring it). They are installed in a second step, without build
# isolation, and that step must reach pip in exactly that shape.

fake_pip_python <- function(path, exit = 0L) {
    dir.create(file.path(path, "bin"), recursive = TRUE, showWarnings = FALSE)
    py <- file.path(path, "bin", "python3")
    writeLines(c(
        "#!/bin/sh",
        sprintf("printf '%%s\\n' \"$@\" > %s", shQuote(file.path(path, "argv.txt"))),
        sprintf("printf '%%s' \"$LDFLAGS\" > %s", shQuote(file.path(path, "ldflags.txt"))),
        sprintf("printf '%%s' \"$LD_LIBRARY_PATH|$PYTHONHOME|$PYTHONPATH\" > %s", shQuote(file.path(path, "loader.txt"))),
        if (exit != 0L) c("echo 'ERROR: boom while building velocyto'", sprintf("exit %d", exit))
    ), py)
    Sys.chmod(py, "755")
    py
}

test_that("a post-install step runs pip without build isolation, in the cleaned environment", {
    skip_on_os("windows")  # the stand-in interpreter is a shell script
    path <- withr::local_tempdir()
    fake_pip_python(path)
    sclet:::sclet_env_pip_install(path, c("celloracle==0.20.0"),
        env = c(LDFLAGS = "-Wl,--no-as-needed -lmvec -lm"))
    argv <- readLines(file.path(path, "argv.txt"))
    expect_identical(argv, c("-m", "pip", "install", "--no-user",
        "--no-build-isolation", "--no-cache-dir", "celloracle==0.20.0"))
    # A value with spaces survives the shell intact, as ONE variable.
    expect_identical(readLines(file.path(path, "ldflags.txt"), warn = FALSE),
        "-Wl,--no-as-needed -lmvec -lm")
    # ... and the loader variables are still cleared (R's own would make a venv
    # python resolve the system libpython).
    expect_identical(readLines(file.path(path, "loader.txt"), warn = FALSE), "||")
})

test_that("a failing post-install step stops with the tail of pip's output", {
    skip_on_os("windows")  # the stand-in interpreter is a shell script
    path <- withr::local_tempdir()
    fake_pip_python(path, exit = 3L)
    err <- expect_error(
        sclet:::sclet_env_pip_install(path, "celloracle==0.20.0"),
        "failed \\(exit 3\\)"
    )
    expect_match(conditionMessage(err), "boom while building velocyto", fixed = TRUE)
})

test_that("the lazy build runs the post-install step after the base environment, and only then", {
    calls <- character()
    reg <- function() {
        env <- basilisk::BasiliskEnvironment("sclet_fake_env", "sclet", packages = "python=3.10")
        list(sclet_fake_env = list(env = env, modules = "m",
            post_install = "extra==1.0", post_install_env = c(FOO = "a b")))
    }
    testthat::local_mocked_bindings(
        sclet_env_registry = reg,
        sclet_env_pip_install = function(path, requirements, env = character()) {
            calls <<- c(calls, paste("pip:", requirements, names(env), unname(env)))
            invisible(path)
        }
    )
    testthat::local_mocked_bindings(
        setupBasiliskEnv = function(...) { calls <<- c(calls, "base"); invisible(NULL) },
        .package = "basilisk"
    )
    root <- withr::local_tempdir()
    withr::local_envvar(SCLET_ENV_ROOT = root)
    sclet:::sclet_env_build("sclet_fake_env", file.path(root, "x"))
    expect_identical(calls, c("base", "pip: extra==1.0 FOO a b"))
})

test_that("post-install requirements are part of the spec fingerprint, and absent ones change nothing", {
    env <- basilisk::BasiliskEnvironment("sclet_fake_env", "sclet", packages = "python=3.10")
    plain <- sclet:::sclet_env_spec_fingerprint(env)
    expect_identical(sclet:::sclet_env_spec_fingerprint(env, character()), plain)
    expect_false(identical(sclet:::sclet_env_spec_fingerprint(env, "extra==1.0"), plain))
    expect_false(identical(
        sclet:::sclet_env_spec_fingerprint(env, "extra==1.0"),
        sclet:::sclet_env_spec_fingerprint(env, "extra==1.1")
    ))
})

test_that("only the celloracle environment has a post-install step, and its pins can resolve", {
    with_post <- Filter(function(e) length(e$post_install),
        sclet:::sclet_env_registry())
    expect_identical(names(with_post), "sclet_celloracle_env")
    # celloracle 0.20.0 declares pandas<=1.5.3 (requires_dist on PyPI); the old
    # pandas==2.2.2 made the whole spec unsatisfiable.
    pkgs <- sclet:::sclet_env_entry("sclet_celloracle_env")$env@packages
    expect_true("pandas==1.5.3" %in% sub("([^=])=([^=])", "\\1==\\2", pkgs))
    expect_false(any(grepl("celloracle", pkgs)))
})
