# What the ledger must record for the analysis to be reproducible and
# auditable. Each of these was missing on 2026-12-04 and found by asking two
# agents the same questions about one object, one with its ledger and one
# without: package versions, the PCA seed, the DE test's own settings, the
# plan's rationale, and whether a file a step said it wrote exists.

testthat::skip_if_not_installed("sclet.ai")
test_that("the object records which package, R and backends produced it", {
    sce <- scuttle::mockSCE(ncells = 60, ngenes = 120)
    sce <- sclet::NormalizeData(sce)
    runtime <- sclet_get_state(sce)$runtime
    expect_false(is.null(runtime))
    expect_identical(runtime$sclet, as.character(utils::packageVersion("sclet")))
    expect_match(runtime$R, "^[0-9]+\\.[0-9]+")
    expect_true(nzchar(runtime$platform))
    # The backends whose numbers are stored on the object.
    expect_true(all(c("SingleCellExperiment", "scuttle", "scater", "bluster", "igraph") %in%
        names(runtime$deps)))
    expect_identical(runtime$deps[["SingleCellExperiment"]],
        as.character(utils::packageVersion("SingleCellExperiment")))
    # Reachable from the ledger, which is what an auditor reads.
    expect_identical(GetAnalysisLedger(sce)$runtime$sclet, runtime$sclet)
})

test_that("the runtime block is written once, not on every call", {
    sce <- sclet::NormalizeData(scuttle::mockSCE(ncells = 40, ngenes = 80))
    first <- sclet_get_state(sce)$runtime
    again <- sclet_get_state(sclet::FindVariableFeatures(sce, n_features = 20L))$runtime
    expect_identical(first$recorded_at, again$recorded_at)
})

test_that("RunPCA records the seed it used and is reproducible", {
    sce <- scuttle::mockSCE(ncells = 80, ngenes = 150)
    sce <- sclet::NormalizeData(sce)
    one <- sclet::RunPCA(sce, n_pcs = 5, seed = 7)
    two <- sclet::RunPCA(sce, n_pcs = 5, seed = 7)
    expect_equal(sclet_get_state_record(one, "reduction", "pca")$params$seed, 7)
    expect_equal(SingleCellExperiment::reducedDim(one, "PCA"),
        SingleCellExperiment::reducedDim(two, "PCA"), tolerance = 0)
})

test_that("the DE record carries everything that shapes the table", {
    sce <- scuttle::mockSCE(ncells = 100, ngenes = 200)
    sce <- sclet::NormalizeData(sce)
    SingleCellExperiment::colLabels(sce) <- factor(rep(c("a", "b"), length.out = ncol(sce)))
    out <- sclet::RunDEtest(sce, name = "markers", min.pct = 0.25, logfc.threshold = 0.5,
        return.thresh = 0.2)
    params <- sclet_get_state_record(out, "detest", "markers")$params
    expect_identical(params$min.pct, 0.25)
    expect_identical(params$logfc.threshold, 0.5)
    expect_identical(params$return.thresh, 0.2)
    expect_false(is.null(params$only.pos))
    expect_match(params$test, "wilcox")
    expect_identical(params$assay, "logcounts")
})

test_that("the evidence node's p threshold is the DE run's, not a constant", {
    sce <- scuttle::mockSCE(ncells = 100, ngenes = 200)
    sce <- sclet::NormalizeData(sce)
    SingleCellExperiment::colLabels(sce) <- factor(rep(c("a", "b"), length.out = ncol(sce)))
    # return.thresh 0.2 is not the old hard-coded 0.05: the node has to say 0.2.
    out <- sclet::RunDEtest(sce, name = "markers", return.thresh = 0.2)
    rec <- sclet_get_state_record(out, "detest", "markers")
    expect_identical(as.numeric(rec$params$return.thresh), 0.2)
})

test_that("an execution record keeps the plan's rationale", {
    sce <- scuttle::mockSCE(ncells = 80, ngenes = 150)
    sce <- sclet::NormalizeData(sce)
    registry <- sclet.ai::AIDefaultExecutionRegistry(sce, include = "all")
    plan <- new_sclet_ai_plan(
        task = "rationale_test",
        rationale = "the user wants a reduction to look at",
        context_fingerprint = GetAnalysisLedger(sce)$fingerprint,
        actions = list(list(id = "s1", action = "run_pca", params = list(ncomponents = 5L),
            description = "reduce to five components for a plot")))
    v <- sclet.ai::ValidateAIPlan(plan, object = sce, registry = registry, strict = TRUE)
    ex <- ExecuteAIPlan(sce, plan, registry, validation = v, dry_run = FALSE,
        confirmation = v$confirmation_token)
    rec <- sclet_get_state(ex$object)$cache[[ex$execution_id]]
    expect_identical(rec$inputs$rationale, "the user wants a reduction to look at")
    expect_identical(unname(rec$inputs$step_rationale[["s1"]]),
        "reduce to five components for a plot")
})

test_that("a file a step said it wrote is checked, and a missing one is reported", {
    skip_if_not_installed("aisdk")
    skip_if_not_installed("aisdk.mcp", minimum_version = "0.1.4")
    set.seed(1)
    sce <- scuttle::mockSCE(ncells = 60, ngenes = 120)
    server <- sclet.ai::sclet_mcp_server(list(sce = sce))
    call <- function(tool, args) {
        resp <- server$process_message(jsonlite::toJSON(list(jsonrpc = "2.0", id = 1,
            method = "tools/call", params = list(name = tool, arguments = args)),
            auto_unbox = TRUE))
        paste(vapply(resp$result$content, function(x) x$text, ""), collapse = "\n")
    }
    dir <- withr::local_tempdir()
    # The files are written where the agent works, which is not the server's
    # getwd(); the session has to be told.
    call("set_project_dir", list(dir = dir))
    old <- setwd(dir)
    on.exit(setwd(old), add = TRUE)
    object <- get("sce", envir = attr(server, "session")$env)
    # One step writes the file it declares ...
    call("run_r", list(code = "write.csv(data.frame(a = 1), 'written.csv')", name = "sce",
        params = list(export = "written.csv")))
    # ... and one declares a file it never writes.
    call("run_r", list(code = "invisible(NULL)", name = "sce",
        params = list(export = "never.csv")))
    object <- get("sce", envir = attr(server, "session")$env)
    steps <- sclet:::sclet_mcp_code_records(object)
    expect_true(all(unlist(steps[[1]]$artifacts$declared_outputs)))
    expect_false(any(unlist(steps[[2]]$artifacts$declared_outputs)))
    checks <- CheckAnalysis(object)
    expect_identical(checks$status[checks$check == "declared_outputs_present"], "warn")
    expect_match(checks$detail[checks$check == "declared_outputs_present"], "never.csv")
})

test_that("a contrast that is collinear with a design column is reported", {
    # Kang IFNB: every stim cell is in one 10x library and almost every control
    # in another, so the treatment contrast is also a library contrast. An agent
    # reported the donor pairing and missed this (2026-12-04).
    sce <- scuttle::mockSCE(ncells = 80, ngenes = 60)
    SummarizedExperiment::colData(sce)$condition <- rep(c("ctrl", "stim"), each = 40)
    SummarizedExperiment::colData(sce)$library <- rep(c("L1", "L2"), each = 40)
    SummarizedExperiment::colData(sce)$donor <- rep(rep(c("d1", "d2"), each = 20), 2)
    SummarizedExperiment::colData(sce)$irrelevant <- rep(c("x", "y"), 40)
    sce <- sclet::NormalizeData(sce)
    sce <- sclet::RunDEtest(sce, group = "condition", ident.1 = "stim", ident.2 = "ctrl",
        covariates = "donor", name = "paired")
    checks <- CheckAnalysis(sce)
    row <- checks[checks$check == "contrast_without_confounding", ]
    expect_identical(row$status, "warn")
    expect_match(row$detail, "`library`")
    # The adjusted column is not reported as a confounder; unrelated columns are
    # not either.
    expect_false(grepl("`donor`", row$detail))
    expect_false(grepl("`irrelevant`", row$detail))
})

test_that("a threshold is not mistaken for a declared output file", {
    # logfc.threshold = 0.25 ends in ".25" and was collected as a declared file
    # named "0.25" (found on a real QC run, 2026-12-05).
    dir <- withr::local_tempdir()
    out <- sclet.ai:::sclet_mcp_declared_outputs(
        list(logfc.threshold = 0.25, min.pct = 0.1, export = "markers.csv"), dir = dir)
    expect_named(out, "markers.csv")
    expect_false("0.25" %in% names(out))
})
