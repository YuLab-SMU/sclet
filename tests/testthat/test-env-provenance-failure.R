# A failed version probe must not be cached as successful provenance for the
# rest of the session (2026-12-10).

testthat::skip_if_not_installed("sclet.backends")
test_that("a failed Python probe is reported and not cached", {
    key <- "sclet_scenic_env"
    cache <- sclet:::.sclet_env_provenance_cache
    if (!is.null(cache[[key]])) {
        rm(list = key, envir = cache)
    }
    tmp <- tempfile("sclet-provenance-")
    dir.create(tmp)
    file.create(file.path(tmp, ".sclet-built"))
    probe <- testthat::with_mocked_bindings(
        testthat::with_mocked_bindings(
            sclet::sclet_env_provenance(key, refresh = TRUE),
            system2 = function(...) stop("probe timeout"),
            .package = "base"
        ),
        sclet_env_path = function(...) tmp,
        sclet_env_python = function(...) file.path(tmp, "python"),
        .package = "sclet"
    )
    expect_match(probe$probe_status, "^unavailable: probe timeout")
    expect_null(cache[[key]])
})
