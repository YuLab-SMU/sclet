# AUCell and GSVA paths of RunGeneSetScoring(): real runs on a mock with a
# planted program. Cells 1..20 express the 10 program genes at a high level;
# the other 40 cells express them at background level, so a working scorer must
# rank the planted cells above the rest.

# skip_if_not_installed("GSVA") LOADS GSVA, and GSVA's .onLoad sets
# options(Matrix.warnDeprecatedCoerce = 2) for the whole session -- which turned a
# later, unrelated test (destiny's diffusion map in test-trajectory-workflow.R)
# into an error under R CMD check. Restore the option when this file ends.
withr::local_options(Matrix.warnDeprecatedCoerce = getOption("Matrix.warnDeprecatedCoerce"))

geneset_planted_sce <- function() {
    set.seed(42)
    n_genes <- 200
    n_cells <- 60
    counts <- matrix(stats::rpois(n_genes * n_cells, lambda = 2), nrow = n_genes)
    rownames(counts) <- sprintf("Gene%03d", seq_len(n_genes))
    colnames(counts) <- sprintf("Cell%02d", seq_len(n_cells))
    planted_cells <- seq_len(20)
    program <- rownames(counts)[1:10]
    counts[program, planted_cells] <- stats::rpois(10 * 20, lambda = 40)
    sce <- SingleCellExperiment::SingleCellExperiment(assays = list(counts = counts))
    sce <- suppressWarnings(scuttle::logNormCounts(sce))
    list(
        sce = sce,
        planted = colnames(sce)[planted_cells],
        gene_sets = list(Planted = program, Control = rownames(counts)[101:110])
    )
}

expect_planted_scores_higher <- function(score, cells, planted) {
    in_program <- cells %in% planted
    expect_true(all(is.finite(score)))
    expect_gt(min(score[in_program]), max(score[!in_program]))
}

test_that("loading GSVA through sclet leaves the session's Matrix option alone", {
    # GSVA's .onLoad sets options(Matrix.warnDeprecatedCoerce = 2), after which
    # every deprecated Matrix coercion is an error for the whole session --
    # destiny's diffusion map hits one. This can only be observed when sclet is
    # the one that loads GSVA.
    # Not skip_if_not_installed(): that call itself loads GSVA.
    skip_if(!nzchar(system.file(package = "GSVA")), "GSVA not installed")
    skip_if(isNamespaceLoaded("GSVA"), "GSVA already loaded in this session")
    withr::local_options(Matrix.warnDeprecatedCoerce = NULL)
    expect_true(sclet:::sclet_load_gsva())
    expect_true(isNamespaceLoaded("GSVA"))
    expect_null(getOption("Matrix.warnDeprecatedCoerce"))
})

test_that("RunGeneSetScoring(method = 'AUCell') writes scores and a record that rank planted cells first", {
    skip_if_not_installed("AUCell")
    fx <- geneset_planted_sce()
    # AUCell always reports the aucMaxRank it used; that note is not a defect.
    # Any other warning (e.g. the old `nCores` deprecation) still surfaces.
    sce <- sclet:::sclet_muffle_known_warnings(
        suppressMessages(RunGeneSetScoring(
            fx$sce, gene_sets = fx$gene_sets, method = "AUCell",
            assay_use = "counts", name = "auc", aucMaxRank = 50
        )),
        patterns = "aucMaxRank"
    )

    expect_true(all(c("auc_Planted", "auc_Control") %in% colnames(SummarizedExperiment::colData(sce))))
    score <- sce$auc_Planted
    expect_length(score, ncol(sce))
    expect_planted_scores_higher(score, colnames(sce), fx$planted)

    record <- sclet:::sclet_get_state_records(sce, "geneset_scoring")[["auc"]]
    expect_false(is.null(record))
    expect_identical(record$method, "AUCell")
    expect_identical(record$artifacts$score_columns, c("auc_Planted", "auc_Control"))
    expect_identical(record$summary$n_programs, 2L)
    expect_identical(record$summary$n_cells, ncol(sce))
})

test_that("RunGeneSetScoring(method = 'GSVA') writes scores and a record that rank planted cells first", {
    skip_if_not_installed("GSVA")
    fx <- geneset_planted_sce()
    sce <- suppressMessages(RunGeneSetScoring(
        fx$sce, gene_sets = fx$gene_sets, method = "GSVA",
        assay_use = "logcounts", name = "gsva"
    ))

    expect_true(all(c("gsva_Planted", "gsva_Control") %in% colnames(SummarizedExperiment::colData(sce))))
    score <- sce$gsva_Planted
    expect_length(score, ncol(sce))
    expect_planted_scores_higher(score, colnames(sce), fx$planted)

    record <- sclet:::sclet_get_state_records(sce, "geneset_scoring")[["gsva"]]
    expect_false(is.null(record))
    expect_identical(record$method, "GSVA")
    expect_identical(record$inputs$assay, "logcounts")
    expect_identical(record$summary$n_programs, 2L)
})

test_that("RunGeneSetScoring(method = 'GSVA', as_altExp = TRUE) stores a programs x cells score assay", {
    skip_if_not_installed("GSVA")
    fx <- geneset_planted_sce()
    sce <- suppressMessages(RunGeneSetScoring(
        fx$sce, gene_sets = fx$gene_sets, method = "GSVA",
        assay_use = "logcounts", name = "gsva_alt", as_altExp = TRUE
    ))

    expect_true("gsva_alt" %in% SingleCellExperiment::altExpNames(sce))
    scores <- SummarizedExperiment::assay(SingleCellExperiment::altExp(sce, "gsva_alt"), "scores")
    expect_identical(dim(scores), c(2L, ncol(sce)))
    expect_identical(colnames(scores), colnames(sce))
    expect_planted_scores_higher(scores["Planted", ], colnames(sce), fx$planted)
    record <- sclet:::sclet_get_state_records(sce, "geneset_scoring")[["gsva_alt"]]
    expect_identical(record$method, "GSVA")
    expect_identical(record$artifacts$storage, "altExp")
})
