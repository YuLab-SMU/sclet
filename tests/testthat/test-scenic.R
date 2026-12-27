testthat::skip_if_not_installed("sclet.backends")
test_that("RunSCENIC validates inputs before reaching basilisk", {
    skip_if_not_installed("SingleCellExperiment")
    skip_if_not_installed("basilisk")

    counts <- matrix(rpois(100, 5), nrow = 20)
    rownames(counts) <- paste0("gene", 1:20)
    colnames(counts) <- paste0("cell", 1:5)
    sce <- SingleCellExperiment::SingleCellExperiment(assays = list(counts = counts))

    tfs <- tempfile(fileext = ".txt")
    writeLines(c("gene1", "gene2", "gene3"), tfs)
    motifs <- tempfile(fileext = ".tbl")
    writeLines(c("motif\tTF"), motifs)
    db <- tempfile(fileext = ".feather")
    writeLines("not a real feather", db)

    # Unknown assay
    expect_error(
        RunSCENIC(sce, tfs, motifs, db, assay_use = "counts2"),
        class = "sclet_missing_assay"
    )

    # Missing TFs file
    expect_error(
        RunSCENIC(sce, file.path(tempdir(), "nope_tfs.txt"), motifs, db),
        class = "sclet_file_not_found"
    )

    # Missing motif annotations file
    expect_error(
        RunSCENIC(sce, tfs, file.path(tempdir(), "nope_motifs.tbl"), db),
        class = "sclet_file_not_found"
    )

    # Missing database file
    expect_error(
        RunSCENIC(sce, tfs, motifs, file.path(tempdir(), "nope_db.feather")),
        class = "sclet_file_not_found"
    )

    # output_dir required for save_intermediate / resume
    expect_error(
        RunSCENIC(sce, tfs, motifs, db, save_intermediate = TRUE),
        class = "sclet_missing_output_dir"
    )
    expect_error(
        RunSCENIC(sce, tfs, motifs, db, resume = TRUE),
        class = "sclet_missing_output_dir"
    )
})

test_that("RunSCENIC stores the AUC altExp and registers a scenic record", {
    skip_if_not_installed("SingleCellExperiment")
    skip_if_not_installed("basilisk")

    counts <- matrix(rpois(100, 5), nrow = 20)
    rownames(counts) <- paste0("gene", 1:20)
    colnames(counts) <- paste0("cell", 1:5)
    sce <- SingleCellExperiment::SingleCellExperiment(assays = list(counts = counts))

    tfs <- tempfile(fileext = ".txt")
    writeLines(c("gene1", "gene2"), tfs)
    motifs <- tempfile(fileext = ".tbl")
    writeLines(c("motif\tTF"), motifs)
    db <- tempfile(fileext = ".feather")
    writeLines("not a real feather", db)

    outdir <- tempfile("scenic_")
    on.exit(unlink(outdir, recursive = TRUE), add = TRUE)

    captured <- NULL
    mock_run <- function(env, fun, ...) {
        captured <<- list(env = env, dots = list(...))
        # Return a cells x regulons data.frame as the Python callback would.
        data.frame(
            reg1 = c(0.1, 0.2, 0.3, 0.4, 0.5),
            reg2 = c(0.5, 0.4, 0.3, 0.2, 0.1),
            row.names = colnames(counts)
        )
    }

    out <- with_mocked_bindings(
        RunSCENIC(
            sce, tfs, motifs, db,
            assay_use = "counts",
            num_workers = 2L,
            name = "scenic_main",
            output_dir = outdir,
            save_intermediate = TRUE,
            resume = TRUE
        ),
        sclet_basilisk_run = mock_run,
        .package = "sclet"
    )

    # altExp stored with regulons (rows) x cells (cols)
    expect_true("SCENIC_AUC" %in% SingleCellExperiment::altExpNames(out))
    auc <- SingleCellExperiment::altExp(out, "SCENIC_AUC")
    expect_equal(nrow(auc), 2L)
    expect_equal(ncol(auc), 5L)

    # The basilisk callback received the checkpoint arguments.
    expect_equal(captured$dots$n_workers, 2L)
    expect_equal(captured$dots$out_dir, outdir)
    expect_true(captured$dots$save_mid)
    expect_true(captured$dots$resume)

    # The scenic state record is registered.
    rec <- get_scenic(out, id = "scenic_main")
    expect_equal(rec$params$num_workers, 2L)
    expect_true(rec$params$save_intermediate)
    expect_true(rec$params$resume)
    expect_equal(rec$artifacts$output_dir, outdir)
    expect_equal(rec$summary$n_regulons, 2L)
    expect_equal(rec$summary$n_cells, 5L)
})

test_that("RunSCENIC supports engine = 'pywork' and records engine", {
    skip_if_not_installed("SingleCellExperiment")
    counts <- matrix(rpois(100, 5), nrow = 20)
    rownames(counts) <- paste0("gene", 1:20)
    colnames(counts) <- paste0("cell", 1:5)
    sce <- SingleCellExperiment::SingleCellExperiment(assays = list(counts = counts))
    tfs <- tempfile(fileext = ".txt"); writeLines(c("gene1", "gene2"), tfs)
    motifs <- tempfile(fileext = ".tbl"); writeLines("motif\tTF", motifs)
    db <- tempfile(fileext = ".feather"); writeLines("not a real feather", db)
    captured <- NULL
    mock_pywork <- function(...) {
        captured <<- list(...)
        # cells x regulons, matching the basilisk callback's shape
        data.frame(reg1 = seq_len(5), row.names = colnames(counts))
    }
    out <- with_mocked_bindings(
        RunSCENIC(sce, tfs, motifs, db, engine = "pywork", min_genes = 3L),
        sclet_pywork_run_scenic = mock_pywork,
        .package = "sclet")
    expect_equal(captured$min_genes, 3L)
    expect_true("SCENIC_AUC" %in% SingleCellExperiment::altExpNames(out))
    expect_equal(get_scenic(out)$params$engine, "pywork")
})
