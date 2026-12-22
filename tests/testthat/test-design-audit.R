# Who is the replicate, and can this contrast be identified at all?
#
# Found by two experiments on 2026-12-04: agents recovered the donor pairing and
# the library confounding, but each missed what the other caught. The judgement
# is a contingency-table computation, so it is pinned here.

design_object <- function(colData) {
    sce <- scuttle::mockSCE(ncells = nrow(colData), ngenes = 40)
    # Replace mockSCE's own design columns: they are random, and a random binary
    # column with both groups in every level would look like a replicate unit.
    SummarizedExperiment::colData(sce) <- S4Vectors::DataFrame(colData)
    sclet::NormalizeData(sce)
}

paired_design <- function(n = 10, donors = c("d1", "d2", "d3", "d4")) {
    data.frame(
        condition = factor(rep(c("ctrl", "stim"), each = length(donors) * n),
            levels = c("ctrl", "stim")),
        donor = rep(rep(donors, each = n), 2),
        batch = rep(c("b1", "b2"), each = length(donors) * n),
        stringsAsFactors = FALSE)
}

test_that("a paired design reports the donor as the unit, cells as not replicates", {
    sce <- design_object(paired_design())
    # mockSCE carries its own random design columns; declare which one is the
    # subject so the fixture does not depend on column order.
    sce <- ConfirmAIDesignSemantics(sce, design = list(subject = "donor",
        condition = "condition", batch = "batch"))
    sce <- AuditDesign(sce, group_by = "condition")
    audit <- GetDesignAudit(sce)
    expect_identical(audit$verdict, "identifiable")
    expect_identical(audit$unit, "donor")
    expect_identical(unname(audit$n_units), c(4L, 4L))
    expect_true(audit$paired)
    expect_match(paste(audit$notes, collapse = " "), "cells inside one unit are not replicates")
})

test_that("a contrast that only exists inside one batch is reported as such", {
    # Kang IFNB: batch1 is control-only, batch2 carries both conditions.
    cd <- data.frame(
        condition = factor(c(rep("ctrl", 30), rep("ctrl", 20), rep("stim", 20)),
            levels = c("ctrl", "stim")),
        donor = c(rep(c("d5", "d6", "d7"), each = 10), rep(c("d1", "d2"), each = 10),
            rep(c("d1", "d2"), each = 10)),
        batch = c(rep("b1", 30), rep("b2", 40)),
        stringsAsFactors = FALSE)
    sce <- AuditDesign(design_object(cd), group_by = "condition", exclude = "Mutation_Status")
    audit <- GetDesignAudit(sce)
    expect_identical(audit$verdict, "identifiable_within")
    expect_identical(audit$within, "batch")
    expect_identical(audit$strata, "b2")
    expect_identical(audit$unit, "donor")
    expect_match(audit$notes[1], "only identifiable inside `batch`")
})

test_that("one sample per condition is not identifiable at all", {
    cd <- data.frame(
        condition = factor(rep(c("ctrl", "stim"), each = 15), levels = c("ctrl", "stim")),
        sample = rep(c("s1", "s2"), each = 15), stringsAsFactors = FALSE)
    sce <- AuditDesign(design_object(cd), group_by = "condition", exclude = "Mutation_Status")
    audit <- GetDesignAudit(sce)
    expect_identical(audit$verdict, "not_identifiable")
    expect_true(is.na(audit$unit))
    expect_match(audit$notes[1], "pseudoreplicated")
})

test_that("the audit is recorded and bound to the object", {
    sce <- AuditDesign(design_object(paired_design()), group_by = "condition")
    ledger <- GetAnalysisLedger(sce)
    expect_true("design_audit::design_audit_condition" %in% names(ledger$analyses))
    # The summary view of the ledger is for reading; the state record is the
    # record. The declared role outranks the heuristic: `subject` is the unit
    # even though the `batch` column varies inside it.
    rec <- sclet_get_state(sce)$states$records$design_audit[["design_audit_condition"]]
    expect_identical(as.character(rec$params$unit), "donor")
    expect_identical(rec$summary$verdict, "identifiable")
    expect_identical(GetDesignAudit(sce)$unit, "donor")
})

test_that("a paired design defaults to the audited unit, not to pseudoreplication", {
    sce <- design_object(paired_design(n = 15, donors = c("d1", "d2")))
    expect_silent(
        paired <- sclet::RunDEtest(sce, group = "condition", ident.1 = "stim", ident.2 = "ctrl",
            name = "paired"))
    rec <- get_detest(paired, detest_id = "paired")
    expect_identical(rec$params$unit, "donor")
    expect_false(isTRUE(rec$params$pseudoreplication))
    expect_identical(rec$params$role, "primary")
    expect_match(rec$inputs$adjustment, "design audit")
    # An explicit covariate still wins and is not relabelled as automatic.
    expect_silent(
        explicit <- sclet::RunDEtest(sce, group = "condition", ident.1 = "stim", ident.2 = "ctrl",
            covariates = "donor", name = "explicit"))
    expect_false(grepl("design audit", get_detest(explicit, detest_id = "explicit")$inputs$adjustment,
        fixed = TRUE))
})

test_that("forcing a cell-level test records pseudoreplication and a hypothesis role", {
    sce <- design_object(paired_design(n = 15, donors = c("d1", "d2")))
    expect_warning(
        cell <- sclet::RunDEtest(sce, group = "condition", ident.1 = "stim", ident.2 = "ctrl",
            unit = "cell", name = "cell"),
        "Cells are not replicates")
    rec <- get_detest(cell, detest_id = "cell")
    expect_true(isTRUE(rec$params$pseudoreplication))
    expect_identical(rec$params$role, "hypothesis")
    expect_identical(rec$params$unit, "cell")
    expect_error(
        sclet::RunDEtest(sce, group = "condition", ident.1 = "stim", ident.2 = "ctrl",
            unit = "cell", covariates = "donor"),
        "cannot be combined")
})

test_that("a contrast with no paired unit stays a cell-level hypothesis", {
    cd <- data.frame(
        condition = factor(rep(c("ctrl", "stim"), each = 15),
            levels = c("ctrl", "stim")),
        sample = rep(c("s1", "s2"), each = 15), stringsAsFactors = FALSE)
    sce <- design_object(cd)
    expect_warning(
        out <- sclet::RunDEtest(sce, group = "condition", ident.1 = "stim", ident.2 = "ctrl"),
        "No independent unit")
    rec <- get_detest(out)
    expect_true(isTRUE(rec$params$pseudoreplication))
    expect_identical(rec$params$audit_verdict, "not_identifiable")
    expect_identical(rec$params$role, "hypothesis")
})

test_that("a within-scope contrast records the scope and tests only that scope", {
    cd <- data.frame(
        condition = factor(c(rep("ctrl", 30), rep("ctrl", 20), rep("stim", 20)),
            levels = c("ctrl", "stim")),
        donor = c(rep(c("d5", "d6", "d7"), each = 10),
            rep(c("d1", "d2"), each = 10), rep(c("d1", "d2"), each = 10)),
        batch = c(rep("b1", 30), rep("b2", 40)), stringsAsFactors = FALSE)
    sce <- design_object(cd)
    out <- sclet::RunDEtest(sce, group = "condition", ident.1 = "stim", ident.2 = "ctrl",
        name = "within")
    rec <- get_detest(out, detest_id = "within")
    expect_identical(rec$params$audit_verdict, "identifiable_within")
    expect_identical(rec$params$audit_scope, "batch = b2")
    expect_identical(rec$params$unit, "donor")
    expect_false(isTRUE(rec$params$pseudoreplication))
})

test_that("a QC label is not mistaken for the replicate", {
    # Kang IFNB carries `multiplets` (singlet/doublet/amb): three levels, each
    # with both conditions, so every level "varies within the group" and a
    # coarser-wins rule picks it. A QC flag is not a unit (found by an agent
    # reading the audit, 2026-12-05).
    cd <- data.frame(
        condition = factor(rep(c("ctrl", "stim"), each = 40), levels = c("ctrl", "stim")),
        donor = rep(rep(c("d1", "d2", "d3", "d4"), each = 10), 2),
        multiplets = rep(c("singlet", "doublet", "amb"), length.out = 80),
        percent.mt = rep(c(1, 2, 3, 4), length.out = 80),
        stringsAsFactors = FALSE)
    sce <- AuditDesign(design_object(cd), group_by = "condition")
    audit <- GetDesignAudit(sce)
    expect_identical(audit$unit, "donor")
    expect_false("multiplets" %in% c(audit$unit, audit$confounders$column))
})

test_that("a design column whose name ends in type is not blacklisted", {
    # `type$` used to discard genotype / treatment_type / sample_type, so a
    # perfectly confounded batch went uncorrected (2026-12-10).
    cd <- data.frame(
        condition = factor(rep(c("ctrl", "stim"), each = 20),
            levels = c("ctrl", "stim")),
        genotype = factor(rep(c("WT", "KO"), each = 20)),
        batch = factor(rep(c("b1", "b2"), each = 20)),
        stringsAsFactors = FALSE)
    sce <- design_object(cd)
    conf <- sclet:::sclet_batch_confounders(sce, "batch")
    expect_true("genotype" %in% conf$column)
    audit <- sclet:::sclet_design_audit_compute(cd, group = "condition")
    expect_true("genotype" %in% audit$confounders$column)
})
