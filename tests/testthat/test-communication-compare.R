# Two communication runs are not a between-condition test.
#
# The engines' p-values are permutations over cells, and cells are not
# replicates. CompareCommunication() runs the engine per condition and then tests
# the union of pairs at the donor level. The engine is mocked here: the test is
# about the comparison, not about CellPhoneDB.

fake_engine <- function(object, cell_type_col, condition_col, donor_col, min_cells) {
    cd <- SummarizedExperiment::colData(object)
    groups <- sort(unique(as.character(cd[[cell_type_col]])))
    pairs <- data.frame(
        source_group = c(groups[1], groups[1], groups[2]),
        target_group = c(groups[2], groups[2], groups[1]),
        ligand = c("g1", "g2", "complex:XYZ"),
        receptor = c("g3", "g4", "g5"),
        pathway = "test", probability = 0.5, p_value = 0.01, method = "fake",
        stringsAsFactors = FALSE)
    pairs
}

test_that("the comparison tests pairs at the donor level, not with the engine's p-values", {
    set.seed(7)
    cd <- data.frame(
        condition = factor(rep(c("ctrl", "stim"), each = 40), levels = c("ctrl", "stim")),
        donor = rep(rep(paste0("d", 1:4), each = 10), 2),
        cell_type = rep(rep(c("T", "B"), each = 5), 8),
        stringsAsFactors = FALSE)
    counts <- matrix(stats::rpois(30 * nrow(cd), 30), 30, nrow(cd),
        dimnames = list(paste0("g", seq_len(30)), paste0("c", seq_len(nrow(cd)))))
    sce <- SingleCellExperiment::SingleCellExperiment(list(counts = counts))
    SummarizedExperiment::colData(sce) <- S4Vectors::DataFrame(cd)
    sce <- sclet::NormalizeData(sce)

    local_mocked_bindings(
        RunCellPhoneDB = function(sce, group, name, ...) {
            pairs <- fake_engine(sce, group, "condition", "donor", 1L)
            sce <- sclet_set_analysis_state(sce, type = "communication", id = name,
                method = "CellPhoneDB", inputs = list(group = group),
                artifacts = list(analysis_key = "cellphonedb"),
                params = list(), summary = list(n_groups = 2))
            sclet_cache_put(sce, "cellphonedb",
                list(id = name, method = "CellPhoneDB", interactions = pairs))
        }, .package = "sclet")

    out <- CompareCommunication(sce, cell_type_col = "cell_type",
        condition_col = "condition", donor_col = "donor", method = "CellPhoneDB",
        name = "cmp", min_cells = 2L)
    cmp <- GetCommunicationComparison(out)
    expect_identical(cmp$conditions, c("ctrl", "stim"))
    expect_identical(cmp$n_pairs, 3L)
    # The two runs agree on two pairs; the complex ligand is not a gene, so it is
    # reported untestable rather than dropped.
    expect_identical(cmp$n_in_both, 3L)
    expect_true(any(grepl("complex", cmp$pairs$why_not_tested)))
    expect_identical(cmp$n_untestable, 1L)
    expect_identical(cmp$n_tested, 2L)
    # The record says the engine p-values are not the test.
    expect_match(paste(cmp$notes, collapse = " "), "cell-level permutations")
    # Both runs left a record, and the comparison is one more.
    ledger <- GetAnalysisLedger(out)
    expect_true(all(c("communication::cmp_ctrl", "communication::cmp_stim",
        "communication_compare::cmp") %in% names(ledger$analyses)))
})

test_that("a pair carried by fewer than three donors is not tested", {
    set.seed(8)
    cd <- data.frame(
        condition = factor(rep(c("ctrl", "stim"), each = 20), levels = c("ctrl", "stim")),
        donor = rep(rep(c("d1", "d2"), each = 10), 2),
        cell_type = rep(rep(c("T", "B"), each = 5), 4),
        stringsAsFactors = FALSE)
    counts <- matrix(stats::rpois(30 * nrow(cd), 30), 30, nrow(cd),
        dimnames = list(paste0("g", seq_len(30)), paste0("c", seq_len(nrow(cd)))))
    sce <- SingleCellExperiment::SingleCellExperiment(list(counts = counts))
    SummarizedExperiment::colData(sce) <- S4Vectors::DataFrame(cd)
    sce <- sclet::NormalizeData(sce)
    local_mocked_bindings(
        RunCellPhoneDB = function(sce, group, name, ...) {
            pairs <- fake_engine(sce, group, "condition", "donor", 1L)
            sce <- sclet_set_analysis_state(sce, type = "communication", id = name,
                method = "CellPhoneDB", inputs = list(group = group),
                artifacts = list(analysis_key = "cellphonedb"),
                params = list(), summary = list(n_groups = 2))
            sclet_cache_put(sce, "cellphonedb",
                list(id = name, method = "CellPhoneDB", interactions = pairs))
        }, .package = "sclet")
    out <- CompareCommunication(sce, cell_type_col = "cell_type",
        condition_col = "condition", donor_col = "donor", name = "cmp2", min_cells = 2L)
    cmp <- GetCommunicationComparison(out)
    expect_identical(cmp$n_tested, 0L)
    expect_match(paste(cmp$pairs$why_not_tested, collapse = " "), "fewer than 3 donors")
})

test_that("two runs of one engine keep two result sets", {
    # The store used to be keyed by engine name, so a second CellPhoneDB run
    # replaced the first (found while writing CompareCommunication, 2026-12-06).
    sce <- scuttle::mockSCE(ncells = 40, ngenes = 20)
    SummarizedExperiment::colData(sce)$cell_type <- rep(c("T", "B"), 20)
    sce <- sclet::NormalizeData(sce)
    make <- function(sce, name, pairs) {
        sce <- sclet_set_analysis_state(sce, type = "communication", id = name,
            method = "CellPhoneDB", inputs = list(group = "cell_type"),
            artifacts = list(analysis_key = "cellphonedb"),
            params = list(), summary = list(n_groups = 2))
        sclet_cache_put(sce, sclet_analysis_key("cellphonedb", name),
            list(id = name, method = "CellPhoneDB", interactions = pairs))
    }
    a <- data.frame(source_group = "T", target_group = "B", ligand = "g1",
        receptor = "g2", stringsAsFactors = FALSE)
    b <- data.frame(source_group = "T", target_group = "B", ligand = "g3",
        receptor = "g4", stringsAsFactors = FALSE)
    sce <- make(sce, "run_a", a)
    sce <- make(sce, "run_b", b)
    first <- sclet_cache_get(sce, sclet_analysis_key("cellphonedb", "run_a"))
    second <- sclet_cache_get(sce, sclet_analysis_key("cellphonedb", "run_b"))
    expect_identical(first$interactions$ligand, "g1")
    expect_identical(second$interactions$ligand, "g3")
    # The bare key still resolves to the newest run, for older readers.
    newest <- sclet_cache_get(sce, "cellphonedb", engine = "cellphonedb")
    expect_identical(newest$id, "run_b")
})
