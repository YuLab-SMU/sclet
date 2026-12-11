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

test_that("list_actions groups actions in newcomer order", {
    session <- sclet:::sclet_mcp_new_session(
        list(sce = scuttle::mockSCE(ncells = 20, ngenes = 30)))
    tool <- Filter(function(x) identical(x$name, "list_actions"),
        sclet:::sclet_mcp_tools(session))[[1L]]
    text <- tool$run(list(name = "sce"))
    expect_match(text, "\\[inspect and check\\]")
    expect_match(text, "\\[core workflow \\(usually in this order\\)\\]")
    expect_match(text, "\\[not yet grouped\\]")
    expect_true(sum(grepl("^\\[other\\]", strsplit(text, "\n")[[1L]])) == 1L)
})

test_that("run_action refusals name the next MCP call", {
    session <- sclet:::sclet_mcp_new_session(
        list(sce = scuttle::mockSCE(ncells = 20, ngenes = 30)))
    tool <- Filter(function(x) identical(x$name, "run_action"),
        sclet:::sclet_mcp_tools(session))[[1L]]
    out <- tool$run(list(name = "sce", action = "not_a_registered_action"))
    expect_match(out, "refused:")
    expect_match(out, "MCP fix:")
    expect_match(out, "run_action again")
})

test_that("run_action returns a machine-readable result payload", {
    session <- sclet:::sclet_mcp_new_session(
        list(sce = scuttle::mockSCE(ncells = 20, ngenes = 30)))
    tool <- Filter(function(x) identical(x$name, "run_action"),
        sclet:::sclet_mcp_tools(session))[[1L]]
    out <- tool$run(list(name = "sce", action = "inspect_status"))
    expect_match(out, "results_json:")
    expect_match(out, "inspect_status")
})

test_that("an MCP report can be paired by the resume door", {
    session <- sclet:::sclet_mcp_new_session(
        list(sce = scuttle::mockSCE(ncells = 20, ngenes = 30)))
    tool <- Filter(function(x) identical(x$name, "report"),
        sclet:::sclet_mcp_tools(session))[[1L]]
    tool$run(list(name = "sce", answer = "A short human answer."))
    sce <- get("sce", envir = session$env)
    prev <- GetAIAgentPayload(sce, what = "previous_round")$payload$previous_round
    expect_identical(prev$status, "completed")
    expect_false(is.na(prev$execution_id))
})

test_that("a clustering gate points at find_clusters, not normalize_data", {
    sce <- RunBasicWorkflow(scuttle::mockSCE(ncells = 20, ngenes = 30),
        n_features = 20L, n_pcs = 3L, verbose = FALSE)
    session <- sclet:::sclet_mcp_new_session(list(sce = sce))
    tool <- Filter(function(x) identical(x$name, "run_action"),
        sclet:::sclet_mcp_tools(session))[[1L]]
    out <- tool$run(list(name = "sce", action = "run_de_test", dry_run = TRUE))
    expect_match(out, "identity_levels_insufficient")
    expect_match(out, "run find_clusters")
    expect_false(grepl("run normalize_data first", out, fixed = TRUE))
})

test_that("run_action can preview without changing the object", {
    session <- sclet:::sclet_mcp_new_session(
        list(sce = scuttle::mockSCE(ncells = 20, ngenes = 30)))
    tool <- Filter(function(x) identical(x$name, "run_action"),
        sclet:::sclet_mcp_tools(session))[[1L]]
    out <- tool$run(list(name = "sce", action = "inspect_status", dry_run = TRUE))
    expect_match(out, "dry run; nothing changed")
    expect_identical(sclet:::sclet_mcp_sce_names(session), "sce")
})

test_that("explain_object gives a newcomer-readable summary", {
    session <- sclet:::sclet_mcp_new_session(
        list(sce = scuttle::mockSCE(ncells = 20, ngenes = 30)))
    tool <- Filter(function(x) identical(x$name, "explain_object"),
        sclet:::sclet_mcp_tools(session))[[1L]]
    out <- tool$run(list(name = "sce"))
    expect_match(out, "genes x")
    expect_match(out, "Expression matrices")
    expect_match(out, "Next: call list_actions")
})

test_that("list_evidence exposes real citation ids", {
    sce <- scuttle::mockSCE(ncells = 20, ngenes = 30)
    sce <- sclet:::sclet_set_analysis_state(sce, "ai_evidence", id = "ev:demo",
        method = "test", inputs = list(),
        artifacts = list(result = list(value = 1)), summary = list(), active = FALSE)
    session <- sclet:::sclet_mcp_new_session(list(sce = sce))
    tool <- Filter(function(x) identical(x$name, "list_evidence"),
        sclet:::sclet_mcp_tools(session))[[1L]]
    expect_match(tool$run(list(name = "sce")), "ev:demo")
})

test_that("the report tool names the claim vocabulary and evidence rule", {
    session <- sclet:::sclet_mcp_new_session(
        list(sce = scuttle::mockSCE(ncells = 20, ngenes = 30)))
    tool <- Filter(function(x) identical(x$name, "report"),
        sclet:::sclet_mcp_tools(session))[[1L]]
    expect_match(tool$description, "claim_level is one of")
    expect_match(tool$description, "evidence_refs must be ids")
})
