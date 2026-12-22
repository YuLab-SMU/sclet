# Agents need self-describing tool contracts (2026-12-11).

testthat::skip_if_not_installed("sclet.ai")
test_that("newcomer entry points are available through MCP", {
    session <- sclet.ai:::sclet_mcp_new_session(
        list(sce = scuttle::mockSCE(ncells = 20, ngenes = 30)))
    tools <- sclet.ai:::sclet_mcp_tools(session)
    get <- function(n) Filter(function(x) identical(x$name, n), tools)[[1L]]

    nav <- get("next_steps")$run(list(name = "sce"))
    expect_match(nav, "Core tools: next_steps, result_data, plot, run_action, check_analysis", fixed = TRUE)
    expect_match(nav, "Preferred loop:", fixed = TRUE)
    expect_match(nav, "Recommended actions now (same first pass as human RunBasicWorkflow):", fixed = TRUE)
    expect_match(nav, "shortlist_json:", fixed = TRUE)
    expect_match(nav, "Start here:", fixed = TRUE)
    expect_match(nav, "next_json:", fixed = TRUE)
    expect_match(nav, "Ready to run:", fixed = TRUE)

    missing <- get("result_data")$run(list(name = "sce", what = "de"))
    expect_match(missing, "not_run", fixed = TRUE)
    expect_match(missing, "RunDEtest", fixed = TRUE)

    guide <- get("plot")$run(list(name = "sce"))
    expect_match(guide, "Use run_r with this call:", fixed = TRUE)
    expect_match(guide, "reductions_json:", fixed = TRUE)
})

test_that("list_actions emits parameter types and allowed values", {
    session <- sclet.ai:::sclet_mcp_new_session(
        list(sce = scuttle::mockSCE(ncells = 20, ngenes = 30)))
    tool <- Filter(function(x) identical(x$name, "list_actions"),
        sclet.ai:::sclet_mcp_tools(session))[[1L]]
    text <- tool$run(list(name = "sce"))
    expect_match(text, "- run_de_test\\(", fixed = FALSE)
    expect_match(text, "one of summary/full")
    expect_match(text, "integer")
})

test_that("list_actions groups actions in newcomer order", {
    session <- sclet.ai:::sclet_mcp_new_session(
        list(sce = scuttle::mockSCE(ncells = 20, ngenes = 30)))
    tool <- Filter(function(x) identical(x$name, "list_actions"),
        sclet.ai:::sclet_mcp_tools(session))[[1L]]
    text <- tool$run(list(name = "sce"))
    expect_match(text, "\\[inspect and check\\]")
    expect_match(text, "\\[core workflow \\(usually in this order\\)\\]")
    expect_match(text, "\\[not yet grouped\\]")
    expect_true(sum(grepl("^\\[other\\]", strsplit(text, "\n")[[1L]])) == 1L)
})

test_that("run_action refusals name the next MCP call", {
    session <- sclet.ai:::sclet_mcp_new_session(
        list(sce = scuttle::mockSCE(ncells = 20, ngenes = 30)))
    tool <- Filter(function(x) identical(x$name, "run_action"),
        sclet.ai:::sclet_mcp_tools(session))[[1L]]
    out <- tool$run(list(name = "sce", action = "not_a_registered_action"))
    expect_match(out, "refused:")
    expect_match(out, "MCP fix:")
    expect_match(out, "run_action again")
})

test_that("run_action returns a machine-readable result payload", {
    session <- sclet.ai:::sclet_mcp_new_session(
        list(sce = scuttle::mockSCE(ncells = 20, ngenes = 30)))
    tool <- Filter(function(x) identical(x$name, "run_action"),
        sclet.ai:::sclet_mcp_tools(session))[[1L]]
    out <- tool$run(list(name = "sce", action = "inspect_status"))
    expect_match(out, "results_json:")
    expect_match(out, "inspect_status")
})

test_that("an MCP report can be paired by the resume door", {
    session <- sclet.ai:::sclet_mcp_new_session(
        list(sce = scuttle::mockSCE(ncells = 20, ngenes = 30)))
    tool <- Filter(function(x) identical(x$name, "report"),
        sclet.ai:::sclet_mcp_tools(session))[[1L]]
    tool$run(list(name = "sce", answer = "A short human answer."))
    sce <- get("sce", envir = session$env)
    prev <- sclet.ai::GetAIAgentPayload(sce, what = "previous_round")$payload$previous_round
    expect_identical(prev$status, "completed")
    expect_false(is.na(prev$execution_id))
})

test_that("a clustering gate points at find_clusters, not normalize_data", {
    sce <- RunBasicWorkflow(scuttle::mockSCE(ncells = 20, ngenes = 30),
        n_features = 20L, n_pcs = 3L, verbose = FALSE)
    session <- sclet.ai:::sclet_mcp_new_session(list(sce = sce))
    tool <- Filter(function(x) identical(x$name, "run_action"),
        sclet.ai:::sclet_mcp_tools(session))[[1L]]
    out <- tool$run(list(name = "sce", action = "run_de_test", dry_run = TRUE))
    expect_match(out, "identity_levels_insufficient")
    expect_match(out, "run find_clusters")
    expect_false(grepl("run normalize_data first", out, fixed = TRUE))
})

test_that("run_action can preview without changing the object", {
    session <- sclet.ai:::sclet_mcp_new_session(
        list(sce = scuttle::mockSCE(ncells = 20, ngenes = 30)))
    tool <- Filter(function(x) identical(x$name, "run_action"),
        sclet.ai:::sclet_mcp_tools(session))[[1L]]
    out <- tool$run(list(name = "sce", action = "inspect_status", dry_run = TRUE))
    expect_match(out, "dry run; nothing changed")
    expect_identical(sclet.ai:::sclet_mcp_sce_names(session), "sce")
})

test_that("explain_object gives a newcomer-readable summary", {
    session <- sclet.ai:::sclet_mcp_new_session(
        list(sce = scuttle::mockSCE(ncells = 20, ngenes = 30)))
    tool <- Filter(function(x) identical(x$name, "explain_object"),
        sclet.ai:::sclet_mcp_tools(session))[[1L]]
    out <- tool$run(list(name = "sce"))
    expect_match(out, "genes x")
    expect_match(out, "Expression matrices")
    expect_match(out, "Next: call list_actions")
})

test_that("structured inspect and check tools exist", {
    sce <- scuttle::mockSCE(ncells = 20, ngenes = 30)
    colData(sce)$donor <- factor(rep(c("d1", "d2"), 10))
    session <- sclet.ai:::sclet_mcp_new_session(list(sce = sce))
    tools <- sclet.ai:::sclet_mcp_tools(session)
    get <- function(n) Filter(function(x) identical(x$name, n), tools)[[1L]]
    inspect <- get("inspect_object_data")$run(list(name = "sce"))
    expect_match(inspect, "d1")
    expect_match(inspect, "d2")
    expect_match(inspect, "colData")
    checks <- get("check_analysis_data")$run(list(name = "sce"))
    expect_match(checks, "check")
})

test_that("list_evidence exposes real citation ids and node metadata", {
    sce <- scuttle::mockSCE(ncells = 20, ngenes = 30)
    sce <- sclet:::sclet_set_state_record(sce, "detest", list(method = "a"), id = "x")
    ev <- list(id = "ev:demo", values = list(n = 1), kind = "deterministic_summary",
        claim_level = "observed", label = "demo")
    sce <- sclet:::sclet_ai_record_evidence_for_run(sce, ev, source = "x")
    session <- sclet.ai:::sclet_mcp_new_session(list(sce = sce))
    tool <- Filter(function(x) identical(x$name, "list_evidence"),
        sclet.ai:::sclet_mcp_tools(session))[[1L]]
    out <- tool$run(list(name = "sce"))
    expect_match(out, "ev:demo")
    expect_match(out, "evidence_json:")
    expect_match(out, "dependency_group")
    expect_match(out, "object_fingerprint")
})

test_that("the report tool names the claim vocabulary and evidence rule", {
    session <- sclet.ai:::sclet_mcp_new_session(
        list(sce = scuttle::mockSCE(ncells = 20, ngenes = 30)))
    tool <- Filter(function(x) identical(x$name, "report"),
        sclet.ai:::sclet_mcp_tools(session))[[1L]]
    expect_match(tool$description, "claim_level is one of")
    expect_match(tool$description, "evidence_refs must be ids")
})
