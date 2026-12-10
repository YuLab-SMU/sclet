# A failed MCP run_r must not leave an unrecorded SCE behind (2026-12-10).

test_that("a failed code step removes SCE objects it created", {
    session <- sclet:::sclet_mcp_new_session(
        list(sce = scuttle::mockSCE(ncells = 10, ngenes = 20)))
    result <- sclet:::sclet_mcp_run_code(session, paste(
        "created <- scuttle::mockSCE(ncells = 5, ngenes = 10)",
        "stop('boom')", sep = "\n"))
    expect_identical(result$status, "failed")
    expect_false("created" %in% sclet:::sclet_mcp_sce_names(session))
    expect_true("sce" %in% sclet:::sclet_mcp_sce_names(session))
})
