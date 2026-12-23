# Backend dispatch: core's ten dispatchers must give an actionable condition
# when sclet.backends is absent, broken or installed without registering hooks,
# and the hook table must support selective unregistration.

test_that("an absent sclet.backends gives sclet_backends_missing", {
    saved <- as.list(sclet:::sclet_backend_hook, all.names = TRUE)
    on.exit({
        sclet_backend_register(NULL)
        if (length(saved)) sclet_backend_register(saved)
    }, add = TRUE)
    sclet_backend_register(NULL)
    with_mocked_bindings(
        sclet_backend_installed = function() FALSE,
        .package = "sclet",
        expect_error(sclet:::sclet_backend_get("run"),
            class = "sclet_backends_missing")
    )
})

test_that("a broken sclet.backends gives sclet_backends_missing", {
    saved <- as.list(sclet:::sclet_backend_hook, all.names = TRUE)
    on.exit({
        sclet_backend_register(NULL)
        if (length(saved)) sclet_backend_register(saved)
    }, add = TRUE)
    sclet_backend_register(NULL)
    with_mocked_bindings(
        sclet_backend_installed = function() TRUE,
        sclet_backend_load = function() stop("broken namespace"),
        .package = "sclet",
        expect_error(sclet:::sclet_backend_get("run"),
            class = "sclet_backends_missing")
    )
})

test_that("a failed load clears hooks left by a partial .onLoad", {
    saved <- as.list(sclet:::sclet_backend_hook, all.names = TRUE)
    on.exit({
        sclet_backend_register(NULL)
        if (length(saved)) sclet_backend_register(saved)
    }, add = TRUE)
    sclet_backend_register(NULL)
    calls <- 0L
    with_mocked_bindings(
        sclet_backend_installed = function() TRUE,
        sclet_backend_load = function() {
            calls <<- calls + 1L
            sclet:::sclet_backend_register(list(run = function(...) "stale"))
            stop("broken namespace")
        },
        .package = "sclet",
        expect_error(sclet:::sclet_backend_get("run"),
            class = "sclet_backends_missing")
    )
    expect_null(sclet:::sclet_backend_hook$run)
    expect_identical(calls, 1L)
    # A second call must not return the stale hook from the partial load.
    with_mocked_bindings(
        sclet_backend_installed = function() TRUE,
        sclet_backend_load = function() {
            calls <<- calls + 1L
            stop("still broken")
        },
        .package = "sclet",
        expect_error(sclet:::sclet_backend_get("run"),
            class = "sclet_backends_missing")
    )
    expect_identical(calls, 2L)
})

test_that("a failed load preserves custom hooks while clearing sclet.backends hooks", {
    saved <- as.list(sclet:::sclet_backend_hook, all.names = TRUE)
    on.exit({
        sclet_backend_register(NULL)
        if (length(saved)) sclet_backend_register(saved)
    }, add = TRUE)
    sclet_backend_register(NULL)
    custom <- function(...) "custom"
    owned <- c("run", "env_path", "gpu_env_for", "gpu_status", "env_device",
        "gpu_scan", "env_check", "env_clean_vars", "env_entry", "env_python")
    # `run` is deliberately left unregistered so the dispatcher reaches the
    # failing load; the partial load leaves a stale `run` hook behind.
    preloaded <- setdiff(owned, "run")
    sclet_backend_register(c(
        stats::setNames(rep(list(function(...) "stale"), length(preloaded)), preloaded),
        list(custom_hook = custom)
    ))
    with_mocked_bindings(
        sclet_backend_installed = function() TRUE,
        sclet_backend_load = function() {
            sclet:::sclet_backend_register(list(run = function(...) "stale2"))
            stop("broken namespace")
        },
        .package = "sclet",
        expect_error(sclet:::sclet_backend_get("run"),
            class = "sclet_backends_missing")
    )
    expect_true(all(vapply(owned, function(nm) is.null(sclet:::sclet_backend_hook[[nm]]),
        logical(1L))))
    expect_identical(sclet:::sclet_backend_hook$custom_hook, custom)
    expect_identical(sclet:::sclet_backend_hook$custom_hook(), "custom")
})

test_that("an installed sclet.backends with no hooks gives sclet_backends_unregistered", {
    saved <- as.list(sclet:::sclet_backend_hook, all.names = TRUE)
    on.exit({
        sclet_backend_register(NULL)
        if (length(saved)) sclet_backend_register(saved)
    }, add = TRUE)
    sclet_backend_register(NULL)
    with_mocked_bindings(
        sclet_backend_installed = function() TRUE,
        sclet_backend_load = function() emptyenv(),
        .package = "sclet",
        expect_error(sclet:::sclet_backend_get("run"),
            class = "sclet_backends_unregistered")
    )
})

test_that("sclet_backend_register removes only NULL-valued hooks", {
    saved <- as.list(sclet:::sclet_backend_hook, all.names = TRUE)
    on.exit({
        sclet_backend_register(NULL)
        if (length(saved)) sclet_backend_register(saved)
    }, add = TRUE)
    sclet_backend_register(NULL)
    sclet_backend_register(list(
        run = function(...) "run",
        env_path = function(...) "path",
        gpu_status = function() "gpu"
    ))
    expect_true(is.function(sclet:::sclet_backend_hook$run))
    expect_true(is.function(sclet:::sclet_backend_hook$gpu_status))

    sclet_backend_register(list(run = NULL, env_path = function(...) "path2"))
    expect_null(sclet:::sclet_backend_hook$run)
    expect_identical(sclet:::sclet_backend_hook$env_path("x"), "path2")
    expect_true(is.function(sclet:::sclet_backend_hook$gpu_status))

    expect_error(sclet_backend_register(list(run = 1)), "must be a function or NULL")
    expect_error(sclet_backend_register(list(1)), "named list")
})

test_that("sclet_backend_register validates every duplicate name and applies atomically", {
    saved <- as.list(sclet:::sclet_backend_hook, all.names = TRUE)
    on.exit({
        sclet_backend_register(NULL)
        if (length(saved)) sclet_backend_register(saved)
    }, add = TRUE)
    sclet_backend_register(NULL)
    sclet_backend_register(list(run = function(...) "run"))

    # A duplicate valid name followed by a bad value must be rejected, not
    # bypassed by hooks[[nm]] resolving to the first entry.
    expect_error(
        sclet_backend_register(list(run = function(...) "run2", run = 42)),
        "must be a function or NULL")
    expect_identical(sclet:::sclet_backend_hook$run("x"), "run")

    # A bad value later in the list must not leave earlier hooks registered.
    expect_error(
        sclet_backend_register(list(env_path = function() "path", run = 42)),
        "must be a function or NULL")
    expect_null(sclet:::sclet_backend_hook$env_path)

    # A duplicate NULL entry deletes the hook.
    sclet_backend_register(list(run = function(...) "run2", run = NULL))
    expect_null(sclet:::sclet_backend_hook$run)
})
