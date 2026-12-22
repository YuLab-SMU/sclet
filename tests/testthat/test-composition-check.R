# Expression change or composition change?
#
# A pseudobulk sum cannot tell them apart: a gene rises because its cells were
# more abundant, or because they turned it on. On Kang IFNB the CD14+ monocyte
# share falls 2.1 pp in 7 of 8 donors (paired p 0.018, BH over 8 types 0.071)
# and the "down" markers are exactly its genes (2026-12-05).

composition_fixture <- function(shift = TRUE, n_donors = 4, n_cells = 20,
                                levels = c("ctrl", "stim")) {
    set.seed(3)
    types <- rep(c("T", "Mono"), each = n_donors * n_cells)
    donor <- rep(rep(paste0("d", seq_len(n_donors)), each = n_cells), 2)
    condition <- factor(rep(levels, each = length(types) / 2), levels = levels)
    # Mono share is 25% in the first condition and 60% in the second, with
    # per-donor sampling noise, so the test has variation to work with.
    if (shift) {
        for (i in seq_along(types)) {
            p_mono <- if (condition[i] == levels[[2L]]) 0.6 else 0.25
            types[i] <- if (stats::runif(1) < p_mono) "Mono" else "T"
        }
    }
    genes <- 40
    counts <- matrix(stats::rpois(genes * length(types), 20), genes,
        dimnames = list(paste0("g", seq_len(genes)), paste0("c", seq_along(types))))
    # Markers of Mono: g1..g5, expressed only there and at a constant level.
    counts[paste0("g", 1:5), types == "T"] <- 0
    counts[paste0("g", 1:5), types == "Mono"] <- 200
    sce <- SingleCellExperiment::SingleCellExperiment(list(counts = counts))
    SummarizedExperiment::colData(sce) <- S4Vectors::DataFrame(
        data.frame(condition = condition, donor = donor, cell_type = types,
            stringsAsFactors = FALSE))
    sclet::NormalizeData(sce)
}

test_that("a type that expands in the treated group implicates its markers", {
    sce <- composition_fixture(shift = TRUE)
    sce <- sclet::RunDEtest(sce, group = "condition", ident.1 = "stim", ident.2 = "ctrl",
        covariates = "donor", name = "paired")
    sce <- CheckComposition(sce, id = "paired", cell_type_col = "cell_type")
    check <- GetCompositionCheck(sce)
    expect_identical(check$verdict, "composition_contributes")
    expect_gt(nrow(check$shifted), 0L)
    expect_gt(check$attributed_share, 0.2)
    expect_match(paste(check$notes, collapse = " "), "may be composition")
})

test_that("a stable composition reports no shift", {
    sce <- composition_fixture(shift = FALSE)
    sce <- sclet::RunDEtest(sce, group = "condition", ident.1 = "stim", ident.2 = "ctrl",
        covariates = "donor", name = "paired")
    sce <- CheckComposition(sce, id = "paired", cell_type_col = "cell_type")
    check <- GetCompositionCheck(sce)
    expect_identical(check$verdict, "composition_stable")
    expect_identical(nrow(check$shifted), 0L)
    expect_match(paste(check$notes, collapse = " "), "no composition signature|0 cell type")
})

test_that("the label column is required, not guessed", {
    sce <- composition_fixture()
    sce <- sclet::RunDEtest(sce, group = "condition", ident.1 = "stim", ident.2 = "ctrl",
        covariates = "donor", name = "paired")
    expect_error(CheckComposition(sce, id = "paired"), "cell_type_col")
    expect_error(CheckComposition(sce, id = "paired", cell_type_col = "nope"),
        "not a colData column")
})

test_that("the check is recorded beside the contrast it attributes", {
    sce <- composition_fixture(shift = TRUE)
    sce <- sclet::RunDEtest(sce, group = "condition", ident.1 = "stim", ident.2 = "ctrl",
        covariates = "donor", name = "paired")
    sce <- CheckComposition(sce, id = "paired", cell_type_col = "cell_type")
    rec <- sclet_get_state(sce)$states$records$composition_check[["paired_composition"]]
    expect_identical(rec$summary$verdict, "composition_contributes")
    expect_identical(rec$inputs$detest, "paired")
    expect_identical(rec$inputs$cell_type_col, "cell_type")
    expect_identical(GetCompositionCheck(sce)$detest, "paired")
})

test_that("a shifted composition is found under arbitrary level names", {
    # The paired test used to hardcode ctrl/stim and called every other
    # contrast "composition_stable" with p = NA (2026-12-10).
    sce <- composition_fixture(shift = TRUE, levels = c("untreated", "treated"))
    sce <- sclet::RunDEtest(sce, group = "condition", ident.1 = "treated",
        ident.2 = "untreated", covariates = "donor", name = "paired")
    sce <- CheckComposition(sce, id = "paired", cell_type_col = "cell_type")
    check <- GetCompositionCheck(sce)
    expect_gt(nrow(check$shifted), 0L)
    expect_true(any(is.finite(check$proportions$p)))
    expect_match(check$verdict, "^composition_")
    expect_false(identical(check$verdict, "composition_stable"))
})

test_that("composition pairs on every covariate the DE used", {
    set.seed(5)
    n_donors <- 4L; n_cells <- 20L
    cd <- data.frame(
        condition = factor(rep(c("ctrl", "stim"), each = n_donors * n_cells),
            levels = c("ctrl", "stim")),
        donor = rep(rep(paste0("d", seq_len(n_donors)), each = n_cells), 2),
        batch = rep(rep(c("b1", "b2"), each = n_cells / 2), 2 * n_donors),
        stringsAsFactors = FALSE)
    types <- vapply(seq_len(nrow(cd)), function(i) {
        p <- if (cd$condition[i] == "stim") 0.6 else 0.25
        if (stats::runif(1) < p) "Mono" else "T"
    }, character(1))
    cd$cell_type <- types
    counts <- matrix(stats::rpois(40 * nrow(cd), 20), 40, nrow(cd),
        dimnames = list(paste0("g", seq_len(40)), NULL))
    sce <- SingleCellExperiment::SingleCellExperiment(list(counts = counts))
    SummarizedExperiment::colData(sce) <- S4Vectors::DataFrame(cd)
    sce <- sclet::NormalizeData(sce)
    sce <- sclet::RunDEtest(sce, group = "condition", ident.1 = "stim",
        ident.2 = "ctrl", covariates = c("donor", "batch"), name = "paired")
    sce <- CheckComposition(sce, id = "paired", cell_type_col = "cell_type")
    keys <- GetCompositionCheck(sce)$sample_keys
    expect_true(any(grepl("d1\\|b1@", keys)))
    expect_gt(length(keys), 0L)
})
