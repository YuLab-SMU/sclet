# A failed version probe must not be cached as successful provenance for the
# rest of the session (2026-12-10).

test_that("a failed Python probe is reported and not cached", {
    key <- "sclet_scenic_env"
    cache <- sclet:::.sclet_env_provenance_cache
    if (!is.null(cache[[key]])) {
        rm(list = key, envir = cache)
    }
    tmp <- tempfile("sclet-provenance-")
    dir.create(tmp)
    fake_py <- file.path(tmp, "python")
    writeLines("#!/bin/sh\nexit 1", fake_py)
    Sys.chmod(fake_py, "0755")
    probe <- testthat::with_mocked_bindings(
        sclet::sclet_env_provenance(key, refresh = TRUE),
        sclet_pywork_resolve_env = function(...) fake_py,
        .package = "sclet"
    )
    expect_match(probe$probe_status, "^unavailable")
    expect_false(probe$available)
    expect_null(cache[[key]])
})
