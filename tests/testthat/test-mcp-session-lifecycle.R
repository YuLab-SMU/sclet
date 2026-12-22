# A session that outlives an install must say so. Before this, the first call
# after a reinstall died with "sclet.rdb is corrupt" (two agents hit it,
# 2026-12-05).

testthat::skip_if_not_installed("sclet.ai")
test_that("a session whose loaded version differs from the installed one refuses", {
    session <- sclet.ai:::sclet_mcp_new_session()
    expect_identical(session$version, as.character(utils::packageVersion("sclet")))
    # Pretend this session loaded an older package.
    session$version <- "0.0.1"
    expect_error(sclet.ai:::sclet_mcp_version_check(session), "was reinstalled")
    expect_error(sclet.ai:::sclet_mcp_version_check(session), "Restart the MCP server")
})

test_that("a session on the installed version passes", {
    session <- sclet.ai:::sclet_mcp_new_session()
    expect_silent(sclet.ai:::sclet_mcp_version_check(session))
})

test_that("the server reports its version in the handshake", {
    skip_if_not_installed("aisdk.mcp", minimum_version = "0.1.4")
    server <- sclet.ai:::sclet_mcp_server(list())
    resp <- server$process_message(jsonlite::toJSON(list(jsonrpc = "2.0", id = 1,
        method = "initialize", params = list(protocolVersion = "2025-06-18")),
        auto_unbox = TRUE))
    expect_identical(resp$result$serverInfo$version,
        as.character(utils::packageVersion("sclet")))
})
