# HDF5-backed objects must survive saveRDS/reload; the backing directory
# therefore has to be caller-controlled, not a session tempfile (2026-12-10).

hdf5_read10x_fixture <- function() {
    m <- Matrix::Matrix(matrix(seq_len(20), nrow = 5), sparse = TRUE)
    sce <- SingleCellExperiment::SingleCellExperiment(list(counts = m))
    SummarizedExperiment::rowData(sce)$ID <- paste0("g", seq_len(5))
    SummarizedExperiment::rowData(sce)$Symbol <- paste0("G", seq_len(5))
    sce
}

test_that("sclet::Read10X(backend = 'HDF5') uses a persistent caller directory", {
    skip_if_not_installed("HDF5Array")
    sce <- hdf5_read10x_fixture()
    backend_dir <- tempfile("sclet-hdf5-")
    on.exit(unlink(backend_dir, recursive = TRUE), add = TRUE)
    out <- testthat::with_mocked_bindings(
        sclet::Read10X("unused", backend = "HDF5", backend_dir = backend_dir),
        read10xCounts = function(...) sce,
        .package = "DropletUtils"
    )
    backing <- HDF5Array::path(DelayedArray::seed(
        SummarizedExperiment::assay(out, "counts")))
    expect_true(dir.exists(backend_dir))
    expect_true(startsWith(backing, backend_dir))
})

test_that("Read10X warns that the default HDF5 backing is temporary", {
    skip_if_not_installed("HDF5Array")
    sce <- hdf5_read10x_fixture()
    expect_warning(
        out <- testthat::with_mocked_bindings(
            sclet::Read10X("unused", backend = "HDF5"),
            read10xCounts = function(...) sce,
            .package = "DropletUtils"
        ),
        "session temp directory")
    expect_s4_class(out, "SingleCellExperiment")
})
