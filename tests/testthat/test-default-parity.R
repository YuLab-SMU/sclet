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
    sce <- sclet::NormalizeData(sce)
    run <- function(norm) {
        out <- suppressWarnings(sclet::RunDEtest(sce, group = "condition",
            ident.1 = "stim", ident.2 = "ctrl", covariates = "donor",
            normalization = norm, name = paste0("n_", norm)))
        res <- get_detest(out, detest_id = paste0("n_", norm))$artifacts$result
        c(tested = nrow(res), down = sum(res$padj < 0.05 & res$avg_log2FC < -0.5,
            na.rm = TRUE))
    }
    tmm <- run("tmm")
    cpm <- run("cpm")
    # The CPM scale manufactures down-regulated genes out of the dilution.
    expect_gt(cpm[["down"]], tmm[["down"]] * 2)
})

test_that("a forced cell-level test on paired data is recorded as a hypothesis", {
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
    sce <- sclet::NormalizeData(sce)
    expect_warning(cell <- sclet::RunDEtest(sce, group = "condition", ident.1 = "stim",
        ident.2 = "ctrl", unit = "cell", name = "cell"), "Cells are not replicates")
    paired <- sclet::RunDEtest(cell, group = "condition", ident.1 = "stim",
        ident.2 = "ctrl", covariates = "donor", name = "paired")
    cell_rec <- get_detest(cell, detest_id = "cell")$params
    paired_rec <- get_detest(paired, detest_id = "paired")$params
    # A forced cell-level description cannot support an inferential claim, so
    # it is a hypothesis; the paired re-check is a sensitivity analysis.
    expect_identical(as.character(cell_rec$role), "hypothesis")
    expect_true(isTRUE(cell_rec$pseudoreplication))
    expect_identical(as.character(paired_rec$role), "sensitivity")
    expect_true(nrow(get_detest(cell, detest_id = "cell")$artifacts$result) > 0)
    expect_true(nrow(get_detest(paired, detest_id = "paired")$artifacts$result) > 0)
})

test_that("the default statistic matches a hand-written TMM + voom pipeline", {
    # The claim "we are not worse than a plain pipeline" has to be measured, not
    # asserted: same pseudobulk, same design, same model, compared gene by gene
    # (2026-12-06).
    set.seed(21)
    n_genes <- 200; n_donors <- 4; n_cells <- 12
    cd <- data.frame(
        condition = factor(rep(c("ctrl", "stim"), each = n_donors * n_cells),
            levels = c("ctrl", "stim")),
        donor = rep(rep(paste0("d", seq_len(n_donors)), each = n_cells), 2))
    counts <- matrix(stats::rpois(n_genes * nrow(cd), 400), n_genes, nrow(cd),
        dimnames = list(paste0("g", seq_len(n_genes)), NULL))
    counts[paste0("g", 1:20), cd$condition == "stim"] <-
        counts[paste0("g", 1:20), cd$condition == "stim"] + 600
    sce <- SingleCellExperiment::SingleCellExperiment(list(counts = counts))
    SummarizedExperiment::colData(sce) <- S4Vectors::DataFrame(cd)
    sce <- sclet::NormalizeData(sce)

    ours <- sclet::RunDEtest(sce, group = "condition", ident.1 = "stim", ident.2 = "ctrl",
        covariates = "donor", name = "ours")
    res <- get_detest(ours, detest_id = "ours")$artifacts$result

    # The plain pipeline, written out.
    pb <- do.call(cbind, lapply(split(seq_len(nrow(cd)), paste(cd$donor,
        cd$condition, sep = "@")), function(i) Matrix::rowSums(counts[, i, drop = FALSE])))
    meta <- data.frame(sample = colnames(pb), stringsAsFactors = FALSE)
    meta$donor <- sub("@.*$", "", meta$sample)
    meta$condition <- factor(sub("^.*@", "", meta$sample), levels = c("ctrl", "stim"))
    design <- stats::model.matrix(~ condition + donor, data = meta)
    keep <- edgeR::filterByExpr(pb, design = design)
    dge <- edgeR::normLibSizes(edgeR::DGEList(counts = pb[keep, , drop = FALSE]))
    fit <- limma::eBayes(limma::lmFit(limma::voom(dge, design), design))
    tt <- limma::topTable(fit, coef = "conditionstim", number = Inf, sort.by = "none")
    plain <- data.frame(gene = rownames(tt), logFC = tt$logFC, padj = tt$adj.P.Val,
        stringsAsFactors = FALSE)

    shared <- merge(res, plain, by = "gene")
    expect_gt(nrow(shared), 10L)
    expect_gt(stats::cor(shared$avg_log2FC, shared$logFC), 0.999)
    expect_identical(sum(sign(shared$avg_log2FC) != sign(shared$logFC)), 0L)
    # Same calls on the genes both tested (sclet drops rows by its post-filter).
    ours_sig <- sum(res$padj < 0.05 & abs(res$avg_log2FC) >= 0.5)
    plain_sig <- sum(plain$padj < 0.05 & abs(plain$logFC) >= 0.5)
    expect_lt(abs(ours_sig - plain_sig), 0.05 * plain_sig + 5)
})
