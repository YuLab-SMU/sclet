# CellChat requires matrix/dgCMatrix; delayed assay must be materialized in sclet.

test_that("CellChat matrix helper converts DelayedMatrix and keeps dimnames", {
    testthat::skip_if_not_installed("DelayedArray")
    m <- matrix(rpois(40L, 3L), nrow = 10L,
        dimnames = list(paste0("g", seq_len(10L)), paste0("c", seq_len(4L))))
    delayed <- DelayedArray::DelayedArray(m)

    out <- sclet:::sclet_cci_cellchat_matrix(delayed)

    expect_s4_class(out, "dgCMatrix")
    expect_identical(dim(out), dim(m))
    expect_identical(dimnames(out), dimnames(m))
    expect_equal(as.matrix(out), m)
})

test_that("CellChat matrix helper passes matrix and dgCMatrix through", {
    m <- matrix(rpois(12L, 2L), nrow = 3L,
        dimnames = list(c("g1", "g2", "g3"), c("c1", "c2", "c3", "c4")))
    expect_identical(sclet:::sclet_cci_cellchat_matrix(m), m)

    dg <- methods::as(m, "dgCMatrix")
    expect_identical(sclet:::sclet_cci_cellchat_matrix(dg), dg)
})

test_that("RunCellChat explains a symbol/Ensembl mismatch before CellChat runs", {
    testthat::skip_if_not_installed("CellChat")
    sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
    sce <- NormalizeData(sce)
    expect_error(
        RunCellChat(sce, group_by = "Treatment"),
        "gene symbols"
    )
})
