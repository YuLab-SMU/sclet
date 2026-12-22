# A newcomer typing Status(sce) should see where they are and what to do next,
# not 40 lines of internal health flags (2026-12-11).

test_that("Status prints a short, actionable summary before any workflow", {
    sce <- scuttle::mockSCE(ncells = 20, ngenes = 30)
    out <- capture.output(print(Status(sce)))
    expect_true(any(grepl("Expression matrices", out, fixed = TRUE)))
    expect_true(any(grepl("Next: run RunBasicWorkflow", out, fixed = TRUE)))
    expect_false(any(grepl("has_velocity|mainline_missing", out)))
})

test_that("Status print still exposes the full list to code", {
    sce <- RunBasicWorkflow(scuttle::mockSCE(ncells = 20, ngenes = 30),
        n_features = 20L, n_pcs = 3L, verbose = FALSE)
    status <- Status(sce)
    expect_s3_class(status, "sclet_status")
    expect_true(all(c("active", "available", "health", "n_commands") %in%
        names(status)))
    out <- capture.output(print(status))
    expect_true(any(grepl("Next: run Next(sce)", out, fixed = TRUE)))
})

test_that("analysis getters print a short human summary", {
    sce <- RunBasicWorkflow(scuttle::mockSCE(ncells = 20, ngenes = 30),
        n_features = 20L, n_pcs = 3L, verbose = FALSE)
    sce <- suppressWarnings(sclet::NormalizeData(sce))
    sce <- sclet::FindVariableFeatures(sce, n_features = 10L)
    rec <- get_hvg(sce)
    expect_s3_class(rec, "sclet_analysis_record")
    out <- capture.output(print(rec))
    expect_true(any(grepl("sclet hvg record", out, fixed = TRUE)))
    expect_true(any(grepl("More: str(x) or ?sclet-api", out, fixed = TRUE)))
    expect_false(any(grepl("rowData_cols", out)))
})

test_that("readiness checks print a plain-language verdict", {
    sce <- scuttle::mockSCE(ncells = 20, ngenes = 30)
    r <- check_de_readiness(sce)
    expect_s3_class(r, "sclet_readiness")
    out <- capture.output(print(r))
    expect_true(any(grepl("sclet readiness:", out, fixed = TRUE)))
    expect_true(any(grepl("More: str(x) or ?sclet-api", out, fixed = TRUE)))
    expect_false(any(grepl("ready_for_diagnostic|not_ready", out)))
})

test_that("check getters print a verdict in plain language", {
    sce <- scuttle::mockSCE(ncells = 20, ngenes = 30)
    colData(sce)$condition <- rep(c("ctrl", "stim"), 10)
    colData(sce)$donor <- rep(c("d1", "d2"), 10)
    sce <- AuditDesign(sce, group_by = "condition")
    audit <- GetDesignAudit(sce)
    expect_s3_class(audit, "sclet_check_result")
    out <- capture.output(print(audit))
    expect_true(any(grepl("Design audit", out, fixed = TRUE)))
    expect_true(any(grepl("More: str(x) or ?sclet-api", out, fixed = TRUE)))
    expect_false(any(grepl("not_identifiable|identifiable_within", out)))
})

test_that("CheckAnalysis prints a short review while keeping the table", {
    sce <- scuttle::mockSCE(ncells = 20, ngenes = 30)
    checks <- CheckAnalysis(sce)
    expect_s3_class(checks, "sclet_check_analysis")
    expect_true(is.data.frame(as.data.frame(checks)))
    out <- capture.output(print(checks))
    expect_true(any(grepl("sclet analysis checks", out, fixed = TRUE)))
    expect_true(any(grepl("More: str(x) or ?sclet-api", out, fixed = TRUE)))
})

test_that("AI result print translates codes into human labels", {
    result <- structure(list(task = "qc_review", answer = "QC looks mixed.",
        findings = list(), recommendations = list(), proposed_actions = list()),
        class = c("sclet_ai_result", "list"))
    out <- capture.output(print(result))
    expect_true(any(grepl("QC review", out, fixed = TRUE)))
    expect_true(any(grepl("More: str(x) or ?sclet-api", out, fixed = TRUE)))
})

test_that("AI execution print translates codes into human labels", {
    # `print.sclet_ai_execution` ships with sclet.ai; without it the object
    # falls back to list printing.
    skip_if_not_installed("sclet.ai")
    execution <- structure(list(status = "failed", dry_run = FALSE,
        results = list(list(id = "s1", action = "run_de_test",
            status = "failed", gate = "identity_levels_insufficient"))),
        class = c("sclet_ai_execution", "list"))
    out2 <- capture.output(print(execution))
    expect_true(any(grepl("Failed steps", out2, fixed = TRUE)))
    expect_true(any(grepl("identity_levels_insufficient", out2, fixed = TRUE)))
    expect_true(any(grepl("Next: fix the named gate", out2, fixed = TRUE)))
})
