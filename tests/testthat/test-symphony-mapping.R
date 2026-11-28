# RunSymphonyMapping, with the REAL symphony backend (it was only ever tested
# through a stub, which is how it shipped writing an all-NA confidence column).
#
# symphony::knnPredict(save_as = "symphony_predicted", confidence = TRUE) stores
# its score under `symphony_predicted_prob`. sclet read `..._confidence`, got NULL
# and silently wrote NA for every cell; the step still "completed". Found by the
# first real execution of map_reference_symphony (2026-11-28, pbmc3k -> pbmc4k).

symphony_pop_sce <- function(n_per = 60, seed = 1, shift = 0) {
    set.seed(seed)
    n_genes <- 300
    pops <- 3L
    markers <- split(seq_len(n_genes)[seq_len(pops * 30)], rep(seq_len(pops), each = 30))
    cells <- rep(seq_len(pops), each = n_per)
    base <- matrix(rpois(n_genes * length(cells), 1), n_genes)
    for (p in seq_len(pops)) {
        base[markers[[p]], cells == p] <- base[markers[[p]], cells == p] +
            matrix(rpois(30 * sum(cells == p), 8 + shift), 30)
    }
    rownames(base) <- paste0("g", seq_len(n_genes))
    colnames(base) <- paste0("c", seed, "_", seq_along(cells))
    sce <- SingleCellExperiment::SingleCellExperiment(list(counts = base))
    sce$celltype <- paste0("type", cells)
    # Harmony (inside Symphony's reference build) needs >= 2 levels in `vars`.
    sce$batch <- rep(c("b1", "b2"), length.out = length(cells))
    # log-CPM by hand: scuttle::logNormCounts() now emits deprecation warnings.
    lib <- colSums(base)
    SummarizedExperiment::assay(sce, "logcounts") <- log1p(t(t(base) / lib * 1e4))
    sce
}

test_that("RunSymphonyMapping writes a confidence score with spread, from the real backend", {
    skip_if_not_installed("symphony")
    skip_if_not_installed("harmony")
    ref <- symphony_pop_sce(seed = 1)
    query <- symphony_pop_sce(seed = 2)
    # Give the query genes the reference does not have: the 2026-11-28 real run
    # lost 3,489 of pbmc4k's genes this way (all genes absent from pbmc3k).
    extra <- matrix(rpois(50 * ncol(query), 3), 50,
        dimnames = list(paste0("query_only_", 1:50), colnames(query)))
    cnt <- rbind(SummarizedExperiment::assay(query, "counts"), extra)
    lc <- log1p(t(t(cnt) / colSums(cnt) * 1e4))
    cd <- SummarizedExperiment::colData(query)
    query <- SingleCellExperiment::SingleCellExperiment(
        list(counts = cnt, logcounts = lc), colData = cd)
    query$celltype_true <- query$celltype
    query$celltype <- NULL
    out <- suppressWarnings(suppressMessages(
        RunSymphonyMapping(query, ref, labels = "celltype", vars = "batch")
    ))
    pred <- out$symphony_predicted
    conf <- out$symphony_confidence
    expect_length(pred, ncol(query))
    expect_false(anyNA(pred))
    # The defect: every value NA. Probabilities of a kNN vote are finite in (0, 1].
    expect_false(all(is.na(conf)))
    expect_true(all(is.finite(conf)))
    expect_true(all(conf > 0 & conf <= 1))
    # Planted populations are separable: most query cells map to their own type.
    expect_gt(mean(pred == query$celltype_true), 0.9)
    # A mapping adds two columns; it must not drop the query's genes. The query
    # here carries genes the reference does not, as two real datasets do.
    expect_identical(rownames(out), rownames(query))
    expect_gt(nrow(out), nrow(ref))
})

test_that("a symphony that stops writing the confidence column is an error, not an NA column", {
    skip_if_not_installed("symphony")
    skip_if_not_installed("harmony")
    ref <- symphony_pop_sce(seed = 1)
    query <- symphony_pop_sce(seed = 2)
    real <- symphony::knnPredict
    testthat::local_mocked_bindings(
        knnPredict = function(...) {
            out <- real(...)
            out$meta_data$symphony_predicted_prob <- NULL
            out
        },
        .package = "symphony"
    )
    expect_error(
        suppressWarnings(suppressMessages(RunSymphonyMapping(query, ref, labels = "celltype", vars = "batch"))),
        "symphony_predicted_prob"
    )
})
