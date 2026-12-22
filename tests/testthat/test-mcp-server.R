# sclet.ai::ServeMCP(): open R code in a resident session, every step recorded in the
# object's ledger, checked afterwards, rendered in the report. These tests
# drive the tools the way a client does -- through JSON-RPC messages -- and one
# of them launches the server as a separate Rscript process over pipes.

testthat::skip_if_not_installed("sclet.ai")
skip_if_no_mcp <- function() {
    skip_if_not_installed("aisdk")
    skip_if_not_installed("aisdk.mcp", minimum_version = "0.1.4")
}

mcp_fixture <- function() {
    set.seed(1)
    scuttle::mockSCE(ncells = 200, ngenes = 300)
}

mcp_call <- function(server, tool, args, id = 1L) {
    req <- jsonlite::toJSON(list(jsonrpc = "2.0", id = id, method = "tools/call",
        params = list(name = tool, arguments = args)), auto_unbox = TRUE)
    resp <- server$process_message(req)
    list(error = isTRUE(resp$result$isError),
        text = paste(vapply(resp$result$content, function(x) x$text, ""), collapse = "\n"))
}

session_object <- function(server, name = "sce") {
    get(name, envir = attr(server, "session")$env)
}

code_steps <- function(object) sclet:::sclet_mcp_code_records(object)

test_that("a filtering step is recorded with its parameters and the cells it removed", {
    skip_if_no_mcp()
    server <- sclet.ai::sclet_mcp_server(list(sce = mcp_fixture()))
    out <- mcp_call(server, "run_r", list(
        code = "sce <- scuttle::addPerCellQCMetrics(sce); sce <- sce[, sce$detected > quantile(sce$detected, 0.05)]",
        name = "sce", rationale = "drop the lowest 5% by detected genes",
        params = list(detected_quantile = 0.05)))
    expect_false(out$error)
    object <- session_object(server)
    steps <- code_steps(object)
    expect_length(steps, 1L)
    step <- steps[[1]]
    expect_identical(step$type, "ai_code")
    expect_identical(step$summary$status, "completed")
    expect_identical(step$summary$cells_before, 200L)
    expect_identical(step$summary$cells_after, ncol(object))
    expect_identical(step$summary$cells_removed, 200L - ncol(object))
    expect_gt(step$summary$cells_removed, 0L)
    expect_identical(step$params$detected_quantile, 0.05)
    expect_match(step$artifacts$code, "addPerCellQCMetrics", fixed = TRUE)
    expect_match(step$summary$coldata_added, "detected", fixed = TRUE)
    # The fingerprint the step started from is kept, so the record says which
    # object state the code ran on.
    expect_match(step$inputs$context_fingerprint, "^sclet-ai-")
})

test_that("a failed call leaves the object as it was and is recorded as failed", {
    skip_if_no_mcp()
    sce <- mcp_fixture()
    server <- sclet.ai::sclet_mcp_server(list(sce = sce))
    out <- mcp_call(server, "run_r", list(
        code = "sce <- sce[, 1:10]; stop('deliberate')", name = "sce"))
    expect_match(out$text, "status: failed", fixed = TRUE)
    expect_match(out$text, "deliberate", fixed = TRUE)
    object <- session_object(server)
    # The half-done subset did not survive.
    expect_identical(ncol(object), 200L)
    steps <- code_steps(object)
    expect_length(steps, 1L)
    expect_identical(steps[[1]]$summary$status, "failed")
    expect_match(steps[[1]]$artifacts$error, "deliberate", fixed = TRUE)
})

test_that("a look-up that changes nothing and names no object is not recorded", {
    skip_if_no_mcp()
    server <- sclet.ai::sclet_mcp_server(list(sce = mcp_fixture()))
    out <- mcp_call(server, "run_r", list(code = "dim(sce)"))
    expect_match(out$text, "300 200", fixed = TRUE)
    expect_length(code_steps(session_object(server)), 0L)
    # Naming the object records the step even when it changed nothing: a
    # resolution sweep computes a reported result without touching the object.
    mcp_call(server, "run_r", list(code = "dim(sce)", name = "sce",
        params = list(note = "a result-only step")))
    expect_length(code_steps(session_object(server)), 1L)
})

test_that("what the code prints is returned, not written to the protocol stream", {
    skip_if_no_mcp()
    server <- sclet.ai::sclet_mcp_server(list(sce = mcp_fixture()))
    out <- mcp_call(server, "run_r", list(code = "cat('hello from R\\n'); message('a note')"))
    expect_match(out$text, "hello from R", fixed = TRUE)
    expect_match(out$text, "a note", fixed = TRUE)
})

test_that("CheckAnalysis reports thresholds, unparameterised clusters and unreferenced labels", {
    skip_if_no_mcp()
    server <- sclet.ai::sclet_mcp_server(list(sce = mcp_fixture()))
    mcp_call(server, "run_r", list(code = "sce <- sce[, 1:150]", name = "sce"))
    mcp_call(server, "run_r", list(code = "sce$cluster_k <- rep(c('a','b'), length.out = ncol(sce))", name = "sce"))
    mcp_call(server, "run_r", list(code = "sce$cell_type <- 'T'", name = "sce"))
    checks <- CheckAnalysis(session_object(server))
    status <- stats::setNames(checks$status, checks$check)
    expect_identical(status[["cells_removed_without_parameters"]], "warn")
    expect_identical(status[["clusters_without_parameters"]], "warn")
    expect_identical(status[["labels_without_reference"]], "warn")
    expect_identical(status[["failed_steps"]], "ok")
    expect_match(checks$detail[checks$check == "cells_removed_without_parameters"], "removed 50 cells")

    # Declared parameters and a declared reference clear the same checks.
    server <- sclet.ai::sclet_mcp_server(list(sce = mcp_fixture()))
    mcp_call(server, "run_r", list(code = "sce <- sce[, 1:150]", name = "sce",
        params = list(keep_first = 150)))
    mcp_call(server, "run_r", list(code = "sce$cell_type <- 'T'", name = "sce",
        params = list(reference = "MonacoImmuneData", labels = "label.main")))
    status <- stats::setNames(CheckAnalysis(session_object(server))$status,
        CheckAnalysis(session_object(server))$check)
    expect_identical(status[["cells_removed_without_parameters"]], "ok")
    expect_identical(status[["labels_without_reference"]], "ok")
})

test_that("the report renders the code steps and the checks, and counts check warnings", {
    skip_if_no_mcp()
    server <- sclet.ai::sclet_mcp_server(list(sce = mcp_fixture()))
    mcp_call(server, "run_r", list(code = "sce <- sce[, 1:150]", name = "sce",
        params = list(keep_first = 150), rationale = "keep the first 150 cells"))
    mcp_call(server, "run_r", list(code = "sce$cell_type <- 'T'", name = "sce"))
    out <- mcp_call(server, "report", list(name = "sce", answer = "a short test analysis"))
    expect_false(out$error)
    expect_match(out$text, "## Code steps (recorded by the session)", fixed = TRUE)
    expect_match(out$text, "200 -> 150", fixed = TRUE)
    expect_match(out$text, "keep the first 150 cells", fixed = TRUE)
    expect_match(out$text, "[warn] labels_without_reference", fixed = TRUE)
    expect_match(out$text, "1 code-step check(s) warn", fixed = TRUE)
    # The rendered record is the session's result, not a code step.
    expect_match(out$text, "^# session - ai_report_session_")
})

test_that("a registered action still runs as a recipe, validated first", {
    skip_if_no_mcp()
    server <- sclet.ai::sclet_mcp_server(list(sce = mcp_fixture()))
    refused <- mcp_call(server, "run_action", list(name = "sce", action = "normlize_data"))
    expect_match(refused$text, "did you mean 'normalize_data'", fixed = TRUE)
    ok <- mcp_call(server, "run_action", list(name = "sce", action = "normalize_data"))
    expect_match(ok$text, "status: completed", fixed = TRUE)
    expect_true("logcounts" %in% SummarizedExperiment::assayNames(session_object(server)))
})

test_that("a background job runs the code in another process and is recorded on collect", {
    skip_if_no_mcp()
    skip_if_not_installed("callr")
    server <- sclet.ai::sclet_mcp_server(list(sce = mcp_fixture()))
    started <- mcp_call(server, "start_job", list(code = "sce <- sce[, 1:120]", name = "sce",
        params = list(keep_first = 120)))
    id <- sub("^started ", "", started$text)
    session <- attr(server, "session")
    job <- session$jobs[[id]]
    job$proc$wait(timeout = 120000)
    collected <- mcp_call(server, "collect_job", list(id = id))
    expect_match(collected$text, "status: completed", fixed = TRUE)
    object <- session_object(server)
    expect_identical(ncol(object), 120L)
    step <- code_steps(object)[[1]]
    expect_identical(step$method, "start_job")
    expect_identical(step$summary$cells_removed, 80L)
    expect_identical(step$params$keep_first, 120L)
})

test_that("ServeMCP answers a real client over stdio", {
    skip_if_no_mcp()
    skip_if_not_installed("processx")
    dir <- withr::local_tempdir()
    path <- file.path(dir, "obj.rds")
    saveRDS(mcp_fixture(), path)
    source_dir <- ""
    if (requireNamespace("pkgload", quietly = TRUE) && pkgload::is_dev_package("sclet")) {
        source_dir <- getNamespaceInfo("sclet", "path")
    }
    script <- file.path(dir, "serve.R")
    writeLines(c(
        sprintf("src <- %s", deparse(source_dir)),
        # sclet.ai::ServeMCP() lives in the optional sclet.ai package (stage 5); the child
        # needs it attached, and it needs sclet attached first because it
        # Imports it.
        "suppressMessages(library(sclet)); suppressMessages(library(sclet.ai))",
        sprintf("sclet.ai::ServeMCP(c(sce = %s))", deparse(path))
    ), script)
    proc <- processx::process$new(file.path(R.home("bin"), "Rscript"), script,
        stdin = "|", stdout = "|", stderr = "|",
        env = c("current", R_LIBS = paste(.libPaths(), collapse = .Platform$path.sep)))
    on.exit(if (proc$is_alive()) proc$kill(), add = TRUE)
    send <- function(x) proc$write_input(paste0(jsonlite::toJSON(x, auto_unbox = TRUE), "\n"))
    send(list(jsonrpc = "2.0", id = 1, method = "initialize",
        params = list(protocolVersion = "2025-06-18", clientInfo = list(name = "t", version = "0"))))
    send(list(jsonrpc = "2.0", method = "notifications/initialized"))
    send(list(jsonrpc = "2.0", id = 2, method = "tools/list"))
    send(list(jsonrpc = "2.0", id = 3, method = "tools/call", params = list(name = "run_r",
        arguments = list(code = "print(head(colnames(sce))); sce <- sce[, 1:100]", name = "sce",
            params = list(keep_first = 100)))))
    send(list(jsonrpc = "2.0", id = 4, method = "tools/call", params = list(name = "get_ledger",
        arguments = list(name = "sce"))))
    send(list(jsonrpc = "2.0", id = 5, method = "resources/list"))
    close(proc$get_input_connection())
    proc$wait(timeout = 180000)
    lines <- proc$read_all_output_lines()
    lines <- lines[nzchar(lines)]
    parsed <- lapply(lines, function(l) tryCatch(jsonlite::fromJSON(l, simplifyVector = FALSE),
        error = function(e) NULL))
    # Every stdout line is a protocol message, although the code printed.
    expect_false(any(vapply(parsed, is.null, logical(1))))
    by_id <- stats::setNames(parsed, vapply(parsed, function(p) as.character(p$id), ""))
    expect_identical(by_id[["1"]]$result$serverInfo$name, "sclet")
    tool_names <- vapply(by_id[["2"]]$result$tools, function(t) t$name, "")
    expect_true(all(c("run_r", "check_analysis", "report", "read_skill") %in% tool_names))
    run_text <- by_id[["3"]]$result$content[[1]]$text
    expect_match(run_text, "cells 200 -> 100 (removed 100)", fixed = TRUE)
    expect_match(by_id[["4"]]$result$content[[1]]$text, "{\"keep_first\":100}", fixed = TRUE)
    uris <- vapply(by_id[["5"]]$result$resources, function(r) r$uri, "")
    expect_true("sclet://skills/sclet-analysis" %in% uris)
})

test_that("a finding's evidence reaches the report as a resolved citation", {
    # The report tool wrote `evidence_ids`; the engine reads `evidence_refs`, so
    # every citation was a missing field and printed as FALSE (2026-12-04).
    skip_if_no_mcp()
    server <- sclet.ai::sclet_mcp_server(list(sce = mcp_fixture()))
    for (a in list(list(action = "normalize_data"),
        list(action = "find_variable_features", params = list(nfeatures = 100L)),
        list(action = "run_pca", params = list(ncomponents = 10L)),
        list(action = "find_neighbors", params = list(dims = 1:10)),
        list(action = "find_clusters", params = list(resolution = 0.8)),
        list(action = "run_de_test", params = list(name = "markers")))) {
        out <- mcp_call(server, "run_action", c(list(name = "sce"), a))
        expect_match(out$text, "status: completed", fixed = TRUE)
    }
    evidence <- names(sclet:::sclet_ai_evidence_get_all(session_object(server)))
    expect_true("ev:findallmarkers" %in% evidence)
    for (field in c("evidence_refs", "evidence_ids")) {
        finding <- list(statement = "the clusters have marker genes", claim_level = "observed")
        finding[[field]] <- list("ev:findallmarkers")
        out <- mcp_call(server, "report", list(name = "sce", answer = "markers found",
            findings = list(finding)))
        expect_match(out$text, "Citations resolve: PASS of 1", fixed = TRUE, info = field)
        expect_false(grepl("`FALSE`", out$text, fixed = TRUE), info = field)
    }
})
