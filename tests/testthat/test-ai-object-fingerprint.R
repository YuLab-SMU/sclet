## F4 (backlog 2026-11-28): `GetAnalysisLedger()$fingerprint` has to identify the
## OBJECT, not only its ledger state. It used to be a 31-bit additive checksum of
## the state with no data in it, so a copy with permuted cells or shuffled counts
## got the same fingerprint, and a plan validated on object A executed on a
## same-state object B. Pins are value-level: they compare real fingerprints of
## real objects.

testthat::skip_if_not_installed("sclet.ai")
fp_sce <- function(ncells = 40L, ngenes = 30L, seed = 3L) {
    set.seed(seed)
    scuttle::mockSCE(ncells = ncells, ngenes = ngenes)
}

fp <- function(x, ...) GetAnalysisLedger(x, ...)$fingerprint

## A copy of `sce` whose counts columns are shuffled but whose names stay put:
## same shape, same dimnames, same ledger state, different data.
fp_shuffled_counts <- function(sce, seed = 9L) {
    set.seed(seed)
    out <- sce
    m <- SummarizedExperiment::assay(out, "counts", withDimnames = FALSE)
    SummarizedExperiment::assay(out, "counts", withDimnames = FALSE) <- unname(m[, sample(ncol(m))])
    out
}

test_that("the fingerprint has the documented sclet-ai-<16 hex> shape and is stable", {
    sce <- fp_sce()
    expect_match(fp(sce), "^sclet-ai-[0-9a-f]{16}$")
    expect_identical(fp(sce), fp(sce))
    expect_match(sclet:::sclet_ai_fingerprint(list(1, "a")), "^sclet-ai-[0-9a-f]{16}$")
    ## It is a hash, not a checksum: a one-byte change anywhere moves it.
    expect_false(identical(sclet:::sclet_ai_fingerprint(list(1, "a")),
        sclet:::sclet_ai_fingerprint(list(1, "b"))))
    expect_false(identical(sclet:::sclet_ai_fingerprint(c(1, 2)),
        sclet:::sclet_ai_fingerprint(c(2, 1))))
})

test_that("an identical copy of the object has an identical fingerprint", {
    sce <- fp_sce()
    copy <- sce
    expect_identical(fp(sce), fp(copy))
    ## Rebuilt from the same inputs, not just a pointer copy.
    expect_identical(fp(fp_sce(seed = 3L)), fp(fp_sce(seed = 3L)))
})

test_that("permuted cells change the fingerprint", {
    sce <- fp_sce()
    set.seed(2)
    permuted <- sce[, sample(ncol(sce))]
    expect_false(identical(fp(sce), fp(permuted)))
})

test_that("shuffled counts (same names, same state) change the fingerprint", {
    sce <- fp_sce()
    shuffled <- fp_shuffled_counts(sce)
    expect_identical(colnames(sce), colnames(shuffled))
    expect_identical(sclet:::sclet_ai_fingerprint_projection(GetAnalysisLedger(sce)[c("dataset", "analyses")]),
        sclet:::sclet_ai_fingerprint_projection(GetAnalysisLedger(shuffled)[c("dataset", "analyses")]))
    expect_false(identical(fp(sce), fp(shuffled)))
})

test_that("renamed cells or features change the fingerprint", {
    sce <- fp_sce()
    cells <- sce
    colnames(cells) <- rev(colnames(cells))
    expect_false(identical(fp(sce), fp(cells)))
    genes <- sce
    rownames(genes)[1L] <- "GENE_RENAMED"
    expect_false(identical(fp(sce), fp(genes)))
})

test_that("a single changed count at a sampled position changes it (sparse and dense)", {
    sce <- fp_sce()
    sparse <- sce
    SummarizedExperiment::assay(sparse, "counts") <- methods::as(
        SummarizedExperiment::assay(sparse, "counts"), "CsparseMatrix"
    )
    expect_s4_class(SummarizedExperiment::assay(sparse, "counts"), "dgCMatrix")
    edited <- sparse
    m <- SummarizedExperiment::assay(edited, "counts", withDimnames = FALSE)
    m@x[5L] <- m@x[5L] + 1
    SummarizedExperiment::assay(edited, "counts", withDimnames = FALSE) <- m
    expect_false(identical(fp(sparse), fp(edited)))

    dense <- sce
    SummarizedExperiment::assay(dense, "counts") <- as.matrix(SummarizedExperiment::assay(dense, "counts"))
    edited <- dense
    m <- SummarizedExperiment::assay(edited, "counts", withDimnames = FALSE)
    m[7L] <- m[7L] + 1
    SummarizedExperiment::assay(edited, "counts", withDimnames = FALSE) <- m
    expect_false(identical(fp(dense), fp(edited)))
})

test_that("with a small budget a SAMPLED position is caught and an unsampled one is not (documented limit)", {
    withr::local_options(sclet.ai.fingerprint_budget = 64L)
    set.seed(4)
    m <- Matrix::rsparsematrix(200, 400, density = 0.2)
    dimnames(m) <- list(paste0("g", 1:200), paste0("c", 1:400))
    sce <- SingleCellExperiment::SingleCellExperiment(assays = list(counts = m))
    nz <- length(m@x)
    sampled <- sclet:::sclet_ai_stride_index(nz, 64L)
    expect_length(sampled, 64L)
    expect_identical(sampled[[1L]], 1)
    expect_identical(sampled[[64L]], as.numeric(nz))
    unsampled <- setdiff(seq_len(nz), sampled)[[10L]]

    change <- function(at) {
        out <- sce
        mm <- SummarizedExperiment::assay(out, "counts", withDimnames = FALSE)
        mm@x[at] <- mm@x[at] + 1
        SummarizedExperiment::assay(out, "counts", withDimnames = FALSE) <- mm
        out
    }
    expect_false(identical(fp(sce), fp(change(sampled[[20L]]))))
    ## The documented limitation, pinned so the docs and the code agree: this is
    ## an identity check, not a tamper seal. Pinned on the data identity itself:
    ## the ledger also carries a few data-derived summary statistics
    ## (analysis_story$data_support), which may happen to move with the edit.
    digest_of <- function(x) sclet:::sclet_ai_object_identity(x, budget = 64L)$data_digest
    expect_false(identical(digest_of(sce), digest_of(change(sampled[[20L]]))))
    expect_identical(digest_of(sce), digest_of(change(unsampled)))
    ## Wholesale differences are still caught at this budget.
    expect_false(identical(fp(sce), fp(fp_shuffled_counts(sce))))
})

test_that("counts is preferred, else the first assay; the basis says which and how", {
    sce <- fp_sce()
    basis <- GetAnalysisLedger(sce)$fingerprint_basis
    expect_identical(basis$data_assay, "counts")
    expect_match(basis$data_digest, "^[0-9a-f]{16}$")
    expect_match(basis$dimnames_digest, "^[0-9a-f]{16}$")
    expect_identical(basis$sample_budget, 200000L)

    other <- SingleCellExperiment::SingleCellExperiment(
        assays = list(logcounts = SummarizedExperiment::assay(sce, "counts")[, 1:10])
    )
    expect_identical(GetAnalysisLedger(other)$fingerprint_basis$data_assay, "logcounts")

    none <- SingleCellExperiment::SingleCellExperiment()
    expect_identical(sclet:::sclet_ai_object_identity(none)$data_digest, "unavailable: no assay")
})

test_that("a delayed or disk-backed matrix is not materialised and says so", {
    skip_if_not_installed("DelayedArray")
    ## 1e5 x 1e5 = 1e10 virtual cells: reading it would exhaust memory, so this
    ## passing at all is the pin that the matrix is not read.
    huge <- DelayedArray::ConstantArray(c(1e5L, 1e5L), value = 1)
    sce <- SingleCellExperiment::SingleCellExperiment(assays = list(counts = huge))
    id <- sclet:::sclet_ai_object_identity(sce)
    expect_match(id$data_digest, "^unavailable: ")
    expect_match(GetAnalysisLedger(sce)$fingerprint_basis$data_digest, "^unavailable: ")

    ## The identity then rests on dims + dimnames: renaming cells still moves it.
    small <- DelayedArray::DelayedArray(matrix(rpois(60, 3), 6, 10,
        dimnames = list(paste0("g", 1:6), paste0("c", 1:10))))
    a <- SingleCellExperiment::SingleCellExperiment(assays = list(counts = small))
    expect_match(sclet:::sclet_ai_object_identity(a)$data_digest, "^unavailable: Delayed")
    b <- a
    colnames(b) <- rev(colnames(b))
    expect_false(identical(fp(a), fp(b)))
})

test_that("the fingerprint is still view-invariant and still moves when a record is written", {
    sce <- fp_sce()
    sce <- sclet.ai::RecordAIResult(sce,
        sclet:::new_sclet_ai_result(task = "fp_data", answer = "recorded"), id = "ai_fp_data")
    plain <- fp(sce)
    expect_identical(plain, fp(sce, include_artifacts = TRUE))
    expect_identical(plain, fp(sce, include_data = TRUE))
    expect_identical(plain, fp(sce, include_artifacts = TRUE, include_data = TRUE))
    ## `detail` is a different matter: sclet.ai::ValidateAIPlan() accepts either the summary
    ## or the full-detail fingerprint, so each only has to be stable on its own.
    expect_identical(fp(sce, detail = "full"), fp(sce, detail = "full", include_artifacts = TRUE))

    ## Writing a record changes it by design (the previous plan is refused).
    after <- sclet:::sclet_set_analysis_state(
        object = sce, type = "preprocess", id = "preprocess_fp_data",
        method = "test", summary = list(n_cells = ncol(sce))
    )
    expect_false(identical(plain, fp(after)))
})

test_that("END TO END: a plan validated on object A is refused on a same-state object B with different counts", {
    A <- fp_sce()
    B <- fp_shuffled_counts(A)
    ## Same ledger state by every measure the old fingerprint looked at.
    expect_identical(names(GetAnalysisLedger(A)$analyses), names(GetAnalysisLedger(B)$analyses))
    registry <- sclet.ai::AIDefaultExecutionRegistry(A, include = "read")
    plan <- sclet:::new_sclet_ai_plan(
        task = "object_bound",
        context_fingerprint = fp(A),
        actions = list(list(id = "status", action = "inspect_status", params = list()))
    )

    validation_a <- sclet.ai::ValidateAIPlan(plan, object = A, registry = registry)
    expect_true(validation_a$valid)
    expect_true(validation_a$object_bound)
    expect_identical(validation_a$context_fingerprint, fp(A))

    ## ... and on B the same plan does not validate.
    validation_b <- sclet.ai::ValidateAIPlan(plan, object = B, registry = registry)
    expect_false(validation_b$valid)
    expect_true(any(grepl("does not match the current object",
        unlist(validation_b$errors), fixed = TRUE)))

    ## Re-using A's validation to execute on B is refused as stale.
    expect_error(
        ExecuteAIPlan(B, plan, registry, validation = validation_a, dry_run = FALSE,
            confirmation = validation_a$confirmation_token, record = FALSE),
        class = "sclet_ai_stale_plan"
    )
    ## It still runs on A, so the refusal above is about the object.
    executed <- ExecuteAIPlan(A, plan, registry, validation = validation_a, dry_run = FALSE,
        confirmation = validation_a$confirmation_token, record = FALSE)
    expect_s3_class(executed, "sclet_ai_execution")
})

test_that("validations minted with the old 8-hex fingerprint are refused as stale", {
    sce <- fp_sce()
    registry <- sclet.ai::AIDefaultExecutionRegistry(sce, include = "read")
    plan <- sclet:::new_sclet_ai_plan(
        task = "legacy_fp",
        context_fingerprint = "sclet-ai-0e527294",
        actions = list(list(id = "status", action = "inspect_status", params = list()))
    )
    v <- sclet.ai::ValidateAIPlan(plan, object = sce, registry = registry)
    expect_false(v$valid)
})
