# RunNicheNet(): the wrapper's own logic, with the two nichenetr calls mocked.
#
# Nothing in tests/ called RunNicheNet before this file: the NicheNet path had
# zero coverage, because the package is optional and its prior models
# (ligand_target_matrix, lr_network, weighted_networks) are downloaded
# separately. Neither is needed here. The prior models are tiny synthetic ones
# and the two nichenetr functions are mocked, so what is under test is what
# sclet itself computes: the expressed-gene filtering, the ligand/receptor
# intersection, the merge with the activity scores, the empty-result warning,
# and the record and state it writes. No network call, no model download.

sclet_nichenet_fixture <- function() {
    set.seed(3)
    ligands <- c("L1", "L2", "L3")
    receptors <- c("R1", "R2")
    genes <- c(ligands, receptors, "T1", "T2", paste0("F", seq_len(6L)))
    n_cells <- 40L
    counts <- matrix(0L, nrow = length(genes), ncol = n_cells,
        dimnames = list(genes, paste0("c", seq_len(n_cells))))
    group <- rep(c("treat1", "treat2"), each = 20L)
    recv <- which(group == "treat1")
    send <- which(group == "treat2")
    ## the receiver expresses the receptors, the sender the ligands
    counts[receptors, recv] <- rpois(length(receptors) * length(recv), 5)
    counts[ligands, send] <- rpois(length(ligands) * length(send), 5)
    ## filler genes everywhere, so the background is not empty
    counts[grep("^F", genes), ] <- rpois(6L * n_cells, 3)
    sce <- SingleCellExperiment::SingleCellExperiment(assays = list(counts = counts))
    SummarizedExperiment::colData(sce)$group <- group
    sce
}

sclet_nichenet_models <- function() {
    list(
        lr_network = data.frame(
            from = c("L1", "L2", "L3"),
            to = c("R1", "R2", "R1"),
            stringsAsFactors = FALSE),
        ligand_target_matrix = matrix(0.1, nrow = 2L, ncol = 3L,
            dimnames = list(c("T1", "T2"), c("L1", "L2", "L3"))),
        weighted_networks = list(lr_sig = data.frame(
            from = "L1", to = "R1", weight = 0.5, stringsAsFactors = FALSE))
    )
}

## Skip unless nichenetr is installed, and load it once, quietly: attaching its
## namespace warns about an import conflict it resolves itself
## ("replacing previous import 'e1071::element' by 'ggplot2::element'"), which
## is not this file's signal. Checking with `system.file()` keeps the
## not-installed path from loading anything at all.
sclet_nichenet_skip_if_absent <- function() {
    if (!nzchar(system.file(package = "nichenetr"))) {
        testthat::skip("nichenetr is not installed")
    }
    suppressWarnings(suppressMessages(
        requireNamespace("nichenetr", quietly = TRUE)))
    invisible(TRUE)
}

## Mock the two nichenetr entry points and record what sclet handed them, so the
## filtering upstream of the call is pinned rather than assumed. `links = NULL`
## returns a two-row link table; pass `data.frame()` for the empty-result path.
sclet_nichenet_mock <- function(env = parent.frame(), links = NULL) {
    seen <- new.env(parent = emptyenv())
    testthat::local_mocked_bindings(
        predict_ligand_activities = function(geneset, background_expressed_genes,
                                              ligand_target_matrix, potential_ligands, ...) {
            seen$activities <- list(geneset = geneset,
                background = background_expressed_genes,
                potential_ligands = potential_ligands)
            data.frame(
                test_ligand = potential_ligands,
                pearson = c(0.1, 0.9, 0.5)[seq_along(potential_ligands)],
                auroc = 0.5, aupr = 0.5, stringsAsFactors = FALSE)
        },
        get_weighted_ligand_receptor_links = function(best_upstream_ligands,
                expressed_receptors, lr_network, weighted_networks_lr_sig, ...) {
            seen$links <- list(best_upstream_ligands = best_upstream_ligands,
                expressed_receptors = expressed_receptors)
            if (is.null(links)) {
                links <- data.frame(from = c("L2", "L3"), to = c("R1", "R2"),
                    weight = c(0.8, 0.4), stringsAsFactors = FALSE)
            }
            links
        },
        .package = "nichenetr", .env = env)
    seen
}

sclet_nichenet_run <- function(sce, models, ...) {
    RunNicheNet(sce, group = "group", receiver = "treat1", sender = "treat2",
        genes_oi = c("T1", "T2"),
        ligand_target_matrix = models$ligand_target_matrix,
        lr_network = models$lr_network,
        weighted_networks = models$weighted_networks, ...)
}

test_that("RunNicheNet refuses without the nichenetr package", {
    ## `system.file()` asks whether it is installed without loading it
    skip_if(nzchar(system.file(package = "nichenetr")))
    sce <- sclet_nichenet_fixture()
    models <- sclet_nichenet_models()
    expect_error(sclet_nichenet_run(sce, models),
        "Package 'nichenetr' is needed")
})

test_that("RunNicheNet names the prior models it needs", {
    sclet_nichenet_skip_if_absent()
    sce <- sclet_nichenet_fixture()
    expect_error(
        RunNicheNet(sce, group = "group", receiver = "treat1", sender = "treat2",
            genes_oi = c("T1", "T2")),
        "NicheNet requires prior models")
})

test_that("RunNicheNet validates the receiver and the sender", {
    sclet_nichenet_skip_if_absent()
    sce <- sclet_nichenet_fixture()
    models <- sclet_nichenet_models()

    expect_error(
        RunNicheNet(sce, group = "group", receiver = "nope", sender = "treat2",
            genes_oi = c("T1", "T2"),
            ligand_target_matrix = models$ligand_target_matrix,
            lr_network = models$lr_network,
            weighted_networks = models$weighted_networks),
        "Receiver cluster not found")

    expect_error(
        RunNicheNet(sce, group = "group", receiver = "treat1", sender = "nope",
            genes_oi = c("T1", "T2"),
            ligand_target_matrix = models$ligand_target_matrix,
            lr_network = models$lr_network,
            weighted_networks = models$weighted_networks),
        "Sender clusters not found: nope")
})

test_that("RunNicheNet refuses an empty gene set and an unmatchable network", {
    sclet_nichenet_skip_if_absent()
    sce <- sclet_nichenet_fixture()
    models <- sclet_nichenet_models()

    expect_error(
        RunNicheNet(sce, group = "group", receiver = "treat1", sender = "treat2",
            genes_oi = character(0),
            ligand_target_matrix = models$ligand_target_matrix,
            lr_network = models$lr_network,
            weighted_networks = models$weighted_networks),
        "No genes of interest found")

    ## a network whose ligands the sender does not express
    unexpressed <- models
    unexpressed$lr_network <- data.frame(from = "ZZZ", to = "R1",
        stringsAsFactors = FALSE)
    expect_error(sclet_nichenet_run(sce, unexpressed),
        "No potential ligands expressed")
})

test_that("RunNicheNet filters to expressed ligands and receptors, then records", {
    sclet_nichenet_skip_if_absent()
    sce <- sclet_nichenet_fixture()
    models <- sclet_nichenet_models()
    seen <- sclet_nichenet_mock()

    out <- sclet_nichenet_run(sce, models)

    ## what sclet handed nichenetr: only the expressed side of the network
    expect_identical(seen$activities$potential_ligands, c("L1", "L2", "L3"))
    expect_identical(seen$activities$geneset, c("T1", "T2"))
    expect_true(all(c("R1", "R2") %in% seen$activities$background))
    expect_identical(seen$links$expressed_receptors, c("R1", "R2"))
    ## the ligands are ranked by the activity score, best first
    expect_identical(seen$links$best_upstream_ligands, c("L2", "L3", "L1"))

    expect_true(has_nichenet(out))
    rec <- get_nichenet(out)
    expect_identical(rec$method, "NicheNet")
    expect_identical(rec$params$receiver, "treat1")
    expect_identical(rec$params$sender, "treat2")
    expect_equal(rec$params$top_n_ligands, 20)

    inter <- rec$interactions
    expect_identical(nrow(inter), 2L)
    expect_identical(inter$ligand, c("L2", "L3"))
    expect_identical(inter$receptor, c("R1", "R2"))
    expect_equal(inter$probability, c(0.9, 0.5))
    expect_identical(inter$source_group, c("treat2", "treat2"))
    expect_identical(inter$target_group, c("treat1", "treat1"))
    expect_identical(inter$method, c("NicheNet", "NicheNet"))
    expect_true(all(is.na(inter$pathway)))
    expect_true(all(is.na(inter$p_value)))
})

test_that("RunNicheNet warns and records an empty result when no links come back", {
    sclet_nichenet_skip_if_absent()
    sce <- sclet_nichenet_fixture()
    models <- sclet_nichenet_models()
    sclet_nichenet_mock(links = data.frame())

    expect_warning(out <- sclet_nichenet_run(sce, models),
        "found no ligand-receptor pairs")
    expect_identical(nrow(get_nichenet(out)$interactions), 0L)
})
