# The scPAS compatibility message.
#
# scPAS 0.2.0 calls GetAssayData(slot =), defunct since SeuratObject 5, and with
# Seurat 6 its imputation step then fails on a missing data layer. sclet cannot
# fix a dependency, so RunPhenotypeAssociation names the cause and the way out
# instead of surfacing lifecycle_error_deprecated from three call levels down.
# Also pinned here: the assay scPAS is pointed at is the one as.Seurat() produced
# ("originalexp"), not the "RNA" default that made every call fail first.

test_that("the known scPAS incompatibilities are named, and anything else is left alone", {
    f <- sclet:::sclet_phenotype_backend_problem
    a <- f("The `slot` argument of `GetAssayData()` was deprecated in SeuratObject 5.0.0 and is now defunct.")
    expect_match(a, "not compatible with SeuratObject >= 5", fixed = TRUE)
    expect_match(a, "layer =", fixed = TRUE)
    b <- f("Error in array(x, ...): 'data' must be of a vector type, was 'NULL'")
    expect_match(b, "no 'data' layer", fixed = TRUE)
    expect_null(f("something unrelated broke"))
})

test_that("RunPhenotypeAssociation reports the incompatibility as a classed error, or works", {
    skip_if_not_installed("scPAS")
    skip_if_not_installed("Seurat")
    set.seed(3)
    n <- 8L; g <- 200L
    bulk <- matrix(rpois(g * n, 20), g, n,
        dimnames = list(paste0("g", seq_len(g)), paste0("S", seq_len(n))))
    counts <- matrix(rpois(g * 60L, 2), g, 60L,
        dimnames = list(rownames(bulk), paste0("c", seq_len(60L))))
    sce <- sclet::NormalizeData(
        SingleCellExperiment::SingleCellExperiment(list(counts = counts)))
    err <- tryCatch(
        suppressMessages(suppressWarnings(RunPhenotypeAssociation(sce, bulk,
            as.numeric(rep(1:2, length.out = n)),
            family = "gaussian", permutation_times = 10L, skip_quantile_norm = TRUE))),
        error = function(e) e)
    if (inherits(err, "sclet_scpas_incompatible")) {
        expect_match(conditionMessage(err), "Seurat", fixed = TRUE)
    } else {
        expect_false(inherits(err, "error"), info = conditionMessage(err))
        expect_true("scPAS" %in% c(get_phenotype_association(err, id = "scPAS")$id))
    }
})
