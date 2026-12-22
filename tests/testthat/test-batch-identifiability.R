# Correcting a batch that is the contrast's own shadow.
#
# On Kang IFNB every stim cell came from one 10x library and almost every
# control from another; "first correct the batch" would have taken the treatment
# with it (2026-12-05). sclet::RunIntegration() now refuses that, with the numbers.

batch_objects <- function(confounded = TRUE) {
    cd <- data.frame(
        condition = factor(rep(c("ctrl", "stim"), each = 40), levels = c("ctrl", "stim")),
        batch = if (confounded) rep(c("b1", "b2"), each = 40) else rep(c("b1", "b2"), 40),
        stringsAsFactors = FALSE)
    sce <- scuttle::mockSCE(ncells = 80, ngenes = 40)
    SummarizedExperiment::colData(sce) <- S4Vectors::DataFrame(cd)
    sclet::NormalizeData(sce)
}

test_that("a batch that is collinear with the condition is refused", {
    expect_error(sclet::RunIntegration(batch_objects(TRUE), method = "Harmony", batch = "batch"),
        class = "sclet_batch_confounded")
    err <- tryCatch(sclet::RunIntegration(batch_objects(TRUE), method = "Harmony",
        batch = "batch"), error = function(e) conditionMessage(e))
    expect_match(err, "`batch` is confounded with condition")
    expect_match(err, "0% of them are in `batch` = b2")
    expect_match(err, "AuditDesign")
})

test_that("a separable batch is integrated without complaint", {
    skip_if_not_installed("harmony")
    out <- sclet::RunIntegration(batch_objects(FALSE), method = "Harmony", batch = "batch")
    expect_true("HARMONY" %in% SingleCellExperiment::reducedDimNames(out))
})

test_that("an explicit override records the correction instead of refusing", {
    skip_if_not_installed("harmony")
    out <- sclet::RunIntegration(batch_objects(TRUE), method = "Harmony", batch = "batch",
        allow_confounded_batch = TRUE)
    expect_true("HARMONY" %in% SingleCellExperiment::reducedDimNames(out))
})

test_that("the guard names every confounded column, once", {
    cd <- data.frame(
        condition = factor(rep(c("ctrl", "stim"), each = 40), levels = c("ctrl", "stim")),
        subject = rep(rep(c("d1", "d2"), each = 20), 2),
        batch = rep(c("b1", "b2"), each = 40),
        stringsAsFactors = FALSE)
    sce <- scuttle::mockSCE(ncells = 80, ngenes = 40)
    SummarizedExperiment::colData(sce) <- S4Vectors::DataFrame(cd)
    sce <- sclet::NormalizeData(sce)
    conf <- sclet:::sclet_batch_confounders(sce, "batch")
    expect_true("condition" %in% conf$column)
    # `subject` varies inside both batches, so it is not a confounder.
    expect_false("subject" %in% conf$column)
})
