## The Python environment path must not follow the version of the R package.
##
## `basilisk::obtainEnvironmentPath()` builds
## `<external>/<basilisk-version>/<pkgname>/<packageVersion(pkgname)>/<envname>`,
## so bumping DESCRIPTION's Version used to move every environment: the next
## call reinstalled a multi-GB stack, and `dir.expiry` eventually deleted the
## previous one. sclet keys the directory on the environment *specification*
## instead. These tests assert the property directly, without ever building or
## importing an environment -- they must stay cheap and offline.

test_that("an environment path carries no package version", {
    skip_if_not_installed("basilisk")
    for (envname in sclet_env_names()) {
        path <- sclet_env_path(envname)
        expect_type(path, "character")
        version <- as.character(utils::packageVersion("sclet"))
        # The whole version string must be absent, and so must its major.minor
        # prefix -- a path keyed on "1.1" would break on the same schedule.
        expect_false(grepl(version, path, fixed = TRUE))
        expect_false(grepl(paste0("/", strsplit(version, ".", fixed = TRUE)[[1L]][1L],
            "\\.", strsplit(version, ".", fixed = TRUE)[[1L]][2L]), path))
        expect_true(grepl(envname, basename(path), fixed = TRUE))
    }
})

test_that("the path is a function of the environment specification", {
    skip_if_not_installed("basilisk")
    env <- sclet_scvi_env
    path <- sclet_env_path("sclet_scvi_env")

    # Same spec, same path. The environment may already exist on this machine
    # (built by an earlier run), so the assertion is on stability and on not
    # *creating* anything, not on absence: `create = FALSE` must leave the
    # filesystem untouched, which is checked by comparing a directory that
    # cannot be created by a lookup, the env root itself.
    root <- dirname(path)
    before <- if (dir.exists(root)) sort(list.files(root)) else character()
    expect_identical(sclet_env_path("sclet_scvi_env"), path)
    after <- if (dir.exists(root)) sort(list.files(root)) else character()
    expect_identical(before, after)

    # A changed pin produces a different directory. Build the altered
    # environment object by hand rather than by editing the package source.
    changed <- basilisk::BasiliskEnvironment(
        envname = env@envname,
        pkgname = env@pkgname,
        packages = c(env@packages, "different-spec-sentinel=0.0.1")
    )
    expect_false(identical(
        sclet_env_spec_fingerprint(env),
        sclet_env_spec_fingerprint(changed)
    ))
    # And that different spec resolves to a path outside the existing tree.
    expect_false(identical(
        sclet_env_path("sclet_scvi_env"),
        file.path(dirname(path), sclet_env_spec_fingerprint(changed))
    ))
})

test_that("sclet no longer modifies basilisk's namespace", {
    skip_if_not_installed("basilisk")
    # The version-free path used to be installed by rebinding
    # `basilisk:::obtainEnvironmentPath` in .onLoad. It is now passed to
    # basiliskStart() as a plain directory, so basilisk's own function must be
    # basilisk's own, and a string must resolve to itself.
    ns <- asNamespace("basilisk")
    lookup <- get("obtainEnvironmentPath", envir = ns)
    expect_null(attr(lookup, "sclet_shim"))
    expect_identical(environmentName(environment(lookup)), "basilisk")
    expect_true(bindingIsLocked("obtainEnvironmentPath", ns))
    path <- sclet_env_path("sclet_scvi_env")
    expect_identical(lookup(path), path)
})

test_that("the environment names are one list that every declaration is in", {
    skip_if_not_installed("basilisk")
    registry <- sclet_env_registry()
    expect_identical(sclet_env_names(), names(registry))
    expect_length(sclet_env_names(), 8L)
    for (nm in names(registry)) {
        expect_identical(registry[[nm]]$env@envname, nm)
        expect_true(is.character(registry[[nm]]$modules) &&
            length(registry[[nm]]$modules) >= 1L)
    }
    # A declared BasiliskEnvironment that is missing from the table could never
    # be resolved by name, so the table must cover every one in the namespace.
    ns <- asNamespace("sclet")
    declared <- Filter(
        function(nm) methods::is(get(nm, envir = ns), "BasiliskEnvironment"),
        ls(ns, pattern = "^sclet_.*_env$")
    )
    expect_setequal(declared, names(registry))
})

test_that("the GPU environment does not pin cell2location (decision D3)", {
    skip_if_not_installed("basilisk")
    gpu_pins <- sclet_gpu_env@packages
    expect_false(any(grepl("^cell2location", gpu_pins)))
    # The one environment that does run cell2location still pins it.
    expect_true(any(grepl("^cell2location=", sclet_cell2location_env@packages)))
    expect_true(all(c("torch", "scvi", "scvelo", "cellrank") %in%
        sclet_env_modules("sclet_gpu_env")))
})

test_that("the sandboxed python runner clears the inherited loader path", {
    skip_on_os("windows")
    # Regression: a child python inherited R's LD_LIBRARY_PATH and resolved the
    # system libpython, failing with `_ctypes ... undefined symbol:
    # _PyErr_SetLocaleString`. Run a stand-in interpreter (a shell script) that
    # records the loader variables it was started with.
    root <- withr::local_tempdir()
    withr::local_envvar(
        SCLET_ENV_ROOT = root,
        BASILISK_USE_SYSTEM_DIR = NA,
        LD_LIBRARY_PATH = "/poisoned/lib",
        PYTHONHOME = "/poisoned/home",
        PYTHONPATH = "/poisoned/path"
    )
    local_mocked_bindings(sclet_env_registry = fake_env_registry())
    path <- sclet_env_path("sclet_fake_env")
    fake_env_python(path)
    file.create(file.path(path, ".sclet-built"))
    script <- file.path(root, "noop.py")
    writeLines("pass", script)

    sclet_env_run("sclet_fake_env", script)
    expect_identical(readLines(file.path(path, "seen.txt"), warn = FALSE), "||")
})
