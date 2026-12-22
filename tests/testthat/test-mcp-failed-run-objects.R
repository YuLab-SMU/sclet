# A failed MCP run_r must not leave an unrecorded SCE behind (2026-12-10).

testthat::skip_if_not_installed("sclet.ai")
test_that("a failed code step removes SCE objects it created", {
    session <- sclet.ai:::sclet_mcp_new_session(
        list(sce = scuttle::mockSCE(ncells = 10, ngenes = 20)))
    result <- sclet.ai:::sclet_mcp_run_code(session, paste(
        "created <- scuttle::mockSCE(ncells = 5, ngenes = 10)",
        "stop('boom')", sep = "\n"))
    expect_identical(result$status, "failed")
    expect_false("created" %in% sclet.ai:::sclet_mcp_sce_names(session))
    expect_true("sce" %in% sclet.ai:::sclet_mcp_sce_names(session))
})
