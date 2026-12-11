# Agents need self-describing tool contracts (2026-12-11).

test_that("list_actions emits parameter types and allowed values", {
    session <- sclet:::sclet_mcp_new_session(
        list(sce = scuttle::mockSCE(ncells = 20, ngenes = 30)))
    tool <- Filter(function(x) identical(x$name, "list_actions"),
        sclet:::sclet_mcp_tools(session))[[1L]]
    text <- tool$run(list(name = "sce"))
    expect_match(text, "- run_de_test\\(", fixed = FALSE)
    expect_match(text, "one of summary/full")
    expect_match(text, "integer")
})

test_that("the report tool names the claim vocabulary and evidence rule", {
    session <- sclet:::sclet_mcp_new_session(
        list(sce = scuttle::mockSCE(ncells = 20, ngenes = 30)))
    tool <- Filter(function(x) identical(x$name, "report"),
        sclet:::sclet_mcp_tools(session))[[1L]]
    expect_match(tool$description, "claim_level is one of")
    expect_match(tool$description, "evidence_refs must be ids")
})
