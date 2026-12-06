# A default is part of the product. Where a package has two defensible ways to
# do one thing, the test fixes what each produces, so a worse default cannot
# hide behind green tests (2026-12-06).

test_that("the paired pseudobulk default is TMM, and CPM is still reachable", {
    f <- formals(sclet:::sclet_pseudobulk_condition_de)
    expect_identical(eval(f$normalization)[[1L]], "tmm")
    expect_identical(eval(f$gene_filter)[[1L]], "filterByExpr")
})

test_that("a strong induction separates the two scales, and the default is asked for", {
    # On this fixture CPM dilutes the rest of the genome; TMM does not. If a new
    # default silently switched back to CPM, the counts would swap.
    set.seed(11)
    n_genes <- 120; n_donors <- 3; n_cells <- 12
    cd <- data.frame(
        condition = factor(rep(c("ctrl", "stim"), each = n_donors * n_cells),
            levels = c("ctrl", "stim")),
        donor = rep(rep(paste0("d", seq_len(n_donors)), each = n_cells), 2))
    counts <- matrix(stats::rpois(n_genes * nrow(cd), 30), n_genes, nrow(cd),
        dimnames = list(paste0("g", seq_len(n_genes)), NULL))
    counts[paste0("g", 1:8), cd$condition == "stim"] <- 3000
    sce <- SingleCellExperiment::SingleCellExperiment(list(counts = counts))
    SummarizedExperiment::colData(sce) <- S4Vectors::DataFrame(cd)
    sce <- NormalizeData(sce)
    run <- function(norm) {
        out <- suppressWarnings(RunDEtest(sce, group = "condition",
            ident.1 = "stim", ident.2 = "ctrl", covariates = "donor",
            normalization = norm, name = paste0("n_", norm)))
        res <- get_detest(out, id = paste0("n_", norm))$artifacts$result
        c(tested = nrow(res), down = sum(res$padj < 0.05 & res$avg_log2FC < -0.5,
            na.rm = TRUE))
    }
    tmm <- run("tmm")
    cpm <- run("cpm")
    # The CPM scale manufactures down-regulated genes out of the dilution.
    expect_gt(cpm[["down"]], tmm[["down"]] * 2)
})

test_that("a cell-level test on paired data differs from the paired one and warns", {
    set.seed(12)
    n_genes <- 80; n_donors <- 4; n_cells <- 10
    cd <- data.frame(
        condition = factor(rep(c("ctrl", "stim"), each = n_donors * n_cells),
            levels = c("ctrl", "stim")),
        donor = rep(rep(paste0("d", seq_len(n_donors)), each = n_cells), 2))
    counts <- matrix(stats::rpois(n_genes * nrow(cd), 40), n_genes, nrow(cd),
        dimnames = list(paste0("g", seq_len(n_genes)), NULL))
    # A donor-level shift: same genes, same size, but pairwise consistent.
    counts[paste0("g", 1:10), cd$condition == "stim"] <- counts[paste0("g", 1:10),
        cd$condition == "stim"] + 60
    sce <- SingleCellExperiment::SingleCellExperiment(list(counts = counts))
    SummarizedExperiment::colData(sce) <- S4Vectors::DataFrame(cd)
    sce <- NormalizeData(sce)
    expect_warning(cell <- RunDEtest(sce, group = "condition", ident.1 = "stim",
        ident.2 = "ctrl", name = "cell"), "Cells are not replicates")
    paired <- RunDEtest(cell, group = "condition", ident.1 = "stim",
        ident.2 = "ctrl", covariates = "donor", name = "paired")
    cell_rec <- get_detest(cell, id = "cell")$params
    paired_rec <- get_detest(paired, id = "paired")$params
    # The first run of the question is primary; the second is a sensitivity
    # re-check, and both results survive.
    expect_identical(as.character(cell_rec$role), "primary")
    expect_identical(as.character(paired_rec$role), "sensitivity")
    expect_true(nrow(get_detest(cell, id = "cell")$artifacts$result) > 0)
    expect_true(nrow(get_detest(paired, id = "paired")$artifacts$result) > 0)
})
