## The sample-level functions read and write the STATE record, from real runs.
##
## Every fixture here comes from a real RunMilo() on a small simulated cohort,
## then real RunSampleEmbedding() / RunSampleTrajectory() / ... calls on it --
## not from hand-written records, because the defects pinned here were all
## "the function reads a field from where a hand-written record puts it, not
## from where the real record keeps it":
##   * the stability grid read design_df / formula / contrasts_model from the
##     top level of the Milo record (they live under `artifacts`, and
##     contrasts_model was not stored at all);
##   * the association read `trajectory$embedding_id` (it lives at
##     `inputs$embedding_id`) and silently fell back to the active embedding;
##   * `adjust` was matched to samples by row position;
##   * nothing tied the `milo` object in hand to the Milo record it read.
## Each of these was invisible while the legacy `analyses` slot was merged
## into the record, so the legacy slot is removed from the object in the
## second half of the tests and everything must still work.

.sl_cache <- new.env(parent = emptyenv())

# One cohort, one RunMilo(), shared by the file. 8 samples, 4 per condition.
sl_run <- function() {
    if (!is.null(.sl_cache$run)) {
        return(.sl_cache$run)
    }
    set.seed(1)
    sce <- scuttle::mockSCE(ncells = 600, ngenes = 300)
    sce$sample <- paste0("s", rep(1:8, length.out = 600))
    sce$condition <- ifelse(sce$sample %in% paste0("s", 1:4), "a", "b")
    sce <- suppressWarnings(suppressMessages(sclet::NormalizeData(sce)))
    sce <- suppressWarnings(suppressMessages(sclet::RunPCA(sce, n_pcs = 10)))
    res <- suppressWarnings(suppressMessages(RunMilo(
        sce, sample_col = "sample", condition_col = "condition",
        contrasts = "b - a", k2 = 20, d2 = 10, d1 = 10, d3 = 10
    )))
    .sl_cache$run <- list(input = sce, res = res)
    .sl_cache$run
}

# The same object with the legacy `analyses` slot emptied. Only the state
# records are left, which is all a current object is guaranteed to carry.
sl_without_legacy <- function(sce) {
    md <- S4Vectors::metadata(sce)
    md$sclet$cache <- NULL
    S4Vectors::metadata(sce) <- md
    sce
}

sl_has_legacy <- function(sce, key) {
    !is.null(sclet:::sclet_cache_get(sce, key))
}

sl_quiet <- function(expr) suppressWarnings(suppressMessages(expr))

# A sample-level covariate that is NOT a function of the sample index.
sl_covariate <- function(samples) {
    stats::setNames(c(5, 90, 12, 40, 3, 70, 22, 8)[seq_along(samples)], samples)
}

skip_if_no_sample_level <- function() {
    skip_if_not_installed("miloR")
    skip_if_not_installed("edgeR")
}

## --- naming convention (D1) -------------------------------------------------

test_that("sample-level functions take `sce` first and name inputs <type>_id", {
    first <- function(f) names(formals(f))[[1L]]
    expect_identical(first(RunSampleEmbedding), "sce")
    expect_identical(first(RunSampleEmbeddingStability), "sce")
    expect_identical(first(RunSampleTrajectory), "sce")
    expect_identical(first(RunSampleTrajectoryAssociation), "sce")

    expect_true("milo_id" %in% names(formals(RunSampleEmbedding)))
    expect_true("milo_id" %in% names(formals(RunSampleEmbeddingStability)))
    expect_true("embedding_id" %in% names(formals(RunSampleTrajectory)))
    expect_true("trajectory_id" %in% names(formals(RunSampleTrajectoryAssociation)))
    # Output record: `name`. An input selector called `id` is gone.
    for (f in list(RunSampleEmbedding, RunSampleEmbeddingStability,
                   RunSampleTrajectory, RunSampleTrajectoryAssociation)) {
        expect_true("name" %in% names(formals(f)))
        expect_false("id" %in% names(formals(f)))
    }
})

## --- R1.1: the state record is enough ---------------------------------------

test_that("RunMilo keeps the model contrasts, the design and the formula under artifacts", {
    skip_if_no_sample_level()
    rec <- get_milo(sl_run()$res$sce)
    expect_identical(rec$artifacts$contrasts, "b - a")
    expect_identical(rec$artifacts$contrasts_model, "conditionb - conditiona")
    expect_identical(rec$artifacts$formula, "~0 + condition")
    expect_identical(rownames(rec$artifacts$design_df), paste0("s", 1:8))
    # and NOT at the state record's top level (that was the legacy shape)
    st <- sclet:::sclet_get_state_record(sl_run()$res$sce, "milo")
    expect_null(st$design_df)
    expect_null(st$contrasts_model)
})

test_that("the four sample-level functions do not write the legacy analyses slot", {
    skip_if_no_sample_level()
    skip_if_not_installed("slingshot")
    res <- sl_run()$res
    obj <- sl_without_legacy(res$sce)
    e <- RunSampleEmbedding(obj, normalization = "log_cpm")
    expect_false(sl_has_legacy(e, "sample_embedding"))
    s <- sl_quiet(RunSampleEmbeddingStability(
        e, milo = res$milo, seeds = 1:2, normalization = "log_cpm"
    ))
    expect_false(sl_has_legacy(s, "sample_embedding_stability"))
    t <- RunSampleTrajectory(e, n_clusters = 2)
    expect_false(sl_has_legacy(t, "sample_trajectory"))
    a <- RunSampleTrajectoryAssociation(t, variable = seq_len(8))
    expect_false(sl_has_legacy(a, "sample_trajectory_association"))
    # ...and the getters do not read a legacy slot either: a decoy planted
    # there cannot leak into the record.
    decoy <- sclet:::sclet_cache_put(a, "sample_trajectory",
        list(id = "decoy", embedding_id = "decoy_embedding"))
    expect_null(get_sample_trajectory(decoy)$embedding_id)
    expect_identical(get_sample_trajectory(decoy)$id, "sample_trajectory")
})

test_that("stability tests significance from the state record alone", {
    skip_if_no_sample_level()
    res <- sl_run()$res
    with_legacy <- sl_quiet(RunSampleEmbeddingStability(
        res$sce, milo = res$milo, seeds = 1:2, normalization = "log_cpm"
    ))
    obj <- sl_without_legacy(res$sce)
    expect_false(sl_has_legacy(obj, "milo"))
    # contrast taken from the Milo record
    from_record <- sl_quiet(RunSampleEmbeddingStability(
        obj, milo = res$milo, seeds = 1:2, normalization = "log_cpm"
    ))
    rec <- get_sample_embedding_stability(from_record)
    expect_true(rec$params$tested)
    expect_null(rec$params$test_skipped_reason)
    expect_identical(rec$inputs$contrasts, "conditionb - conditiona")
    expect_identical(rec$inputs$contrasts_source, "milo_record")
    expect_false(anyNA(rec$artifacts$runs$n_significant))
    expect_type(rec$artifacts$runs$n_significant, "integer")
    expect_identical(
        rec$artifacts$runs$n_significant,
        get_sample_embedding_stability(with_legacy)$artifacts$runs$n_significant
    )
    expect_false(is.na(rec$summary$n_runs_no_significant))

    # contrast passed explicitly (the original reproduction)
    explicit <- sl_quiet(RunSampleEmbeddingStability(
        obj, milo = res$milo, seeds = 1:2, normalization = "log_cpm",
        contrasts = "b - a"
    ))
    rec2 <- get_sample_embedding_stability(explicit)
    expect_true(rec2$params$tested)
    expect_false(anyNA(rec2$artifacts$runs$n_significant))
    expect_identical(rec2$inputs$contrasts_source, "supplied")
    expect_identical(rec2$artifacts$runs$n_significant,
        rec$artifacts$runs$n_significant)
})

test_that("a contrast that cannot be tested is an error, not tested = FALSE", {
    skip_if_no_sample_level()
    fx <- sl_run()
    # No Milo record on the object at all.
    expect_error(
        sl_quiet(RunSampleEmbeddingStability(
            fx$input, milo = fx$res$milo, sample_col = "sample", seeds = 1:2,
            normalization = "log_cpm", contrasts = "b - a"
        )),
        class = "sclet_sample_contrast_untestable"
    )
    # A Milo record without a design table.
    broken <- fx$res$sce
    st <- sclet:::sclet_get_state_record(broken, "milo")
    st$artifacts$design_df <- NULL
    broken <- sclet:::sclet_set_state_record(broken, "milo", st, id = st$id)
    err <- tryCatch(
        sl_quiet(RunSampleEmbeddingStability(
            broken, milo = fx$res$milo, seeds = 1:2,
            normalization = "log_cpm", contrasts = "b - a"
        )),
        error = function(e) e
    )
    expect_s3_class(err, "sclet_sample_contrast_untestable")
    expect_match(conditionMessage(err), "design table")
    expect_match(conditionMessage(err), "b - a", fixed = TRUE)
})

test_that("without any contrast the run says why nothing was tested", {
    skip_if_no_sample_level()
    fx <- sl_run()
    expect_message(
        out <- suppressWarnings(RunSampleEmbeddingStability(
            fx$input, milo = fx$res$milo, sample_col = "sample", seeds = 1:2,
            normalization = "log_cpm"
        )),
        "not counted"
    )
    rec <- get_sample_embedding_stability(out)
    expect_false(rec$params$tested)
    expect_match(rec$params$test_skipped_reason, "no Milo record")
    expect_true(all(is.na(rec$artifacts$runs$n_significant)))
    expect_true(is.na(rec$summary$n_runs_no_significant))
})

test_that("a trajectory records the embedding it was fitted to, and the association reads it", {
    skip_if_no_sample_level()
    skip_if_not_installed("slingshot")
    obj <- sl_without_legacy(sl_run()$res$sce)
    o <- RunSampleEmbedding(obj, normalization = "log_cpm", name = "embA")
    o <- RunSampleEmbedding(o, normalization = "chi_square", name = "embB")
    o <- RunSampleTrajectory(o, embedding_id = "embA", n_clusters = 2, name = "trA")
    o <- RunSampleTrajectory(o, embedding_id = "embB", n_clusters = 2, name = "trB")

    expect_identical(get_sample_trajectory(o, id = "trA")$inputs$embedding_id, "embA")
    expect_identical(get_sample_trajectory(o, id = "trB")$inputs$embedding_id, "embB")
    # The active embedding is embB; the association for trA must still say embA.
    expect_identical(sclet:::sclet_get_active_state(o, "sample_embedding"), "embB")
    a <- RunSampleTrajectoryAssociation(o, variable = rev(seq_len(8)),
        trajectory_id = "trA", name = "assocA")
    ra <- get_sample_trajectory_association(a, id = "assocA")
    expect_identical(ra$inputs$trajectory_id, "trA")
    expect_identical(ra$inputs$embedding_id, "embA")
    expect_identical(ra$inputs$milo_id, "milo")

    # A trajectory that does not say which embedding it came from is refused;
    # falling back to the active embedding is the defect.
    st <- sclet:::sclet_get_state_record(o, "sample_trajectory", "trA")
    st$inputs$embedding_id <- NULL
    stripped <- sclet:::sclet_set_state_record(o, "sample_trajectory", st, id = "trA")
    expect_error(
        RunSampleTrajectoryAssociation(stripped, variable = seq_len(8),
            trajectory_id = "trA"),
        "does not say which embedding"
    )
    # ...and so is one whose embedding is no longer on the object.
    md <- S4Vectors::metadata(o)
    md$sclet$states$records$sample_embedding$embA <- NULL
    gone <- o
    S4Vectors::metadata(gone) <- md
    expect_error(
        RunSampleTrajectoryAssociation(gone, variable = seq_len(8),
            trajectory_id = "trA"),
        "embA"
    )
})

test_that("an unknown input record id is an error naming it", {
    skip_if_no_sample_level()
    skip_if_not_installed("slingshot")
    obj <- sl_without_legacy(sl_run()$res$sce)
    expect_error(RunSampleEmbedding(obj, milo_id = "nope"),
        class = "sclet_sample_milo_record_missing")
    e <- RunSampleEmbedding(obj, normalization = "log_cpm")
    expect_error(RunSampleTrajectory(e, embedding_id = "nope", n_clusters = 2),
        "'nope'")
    t <- RunSampleTrajectory(e, n_clusters = 2)
    expect_error(
        RunSampleTrajectoryAssociation(t, variable = seq_len(8), trajectory_id = "nope"),
        "'nope'"
    )
})

test_that("the whole chain works on an object with no legacy slot", {
    skip_if_no_sample_level()
    skip_if_not_installed("slingshot")
    res <- sl_run()$res
    obj <- sl_without_legacy(res$sce)
    e <- RunSampleEmbedding(obj, normalization = "log_cpm")
    s <- sl_quiet(RunSampleEmbeddingStability(
        e, milo = res$milo, seeds = 1:2, normalization = "log_cpm"
    ))
    t <- RunSampleTrajectory(s, n_clusters = 2)
    a <- RunSampleTrajectoryAssociation(t, variable = "condition", covariates = NULL) |>
        tryCatch(error = function(err) err)
    # `condition` is categorical: refused in words, not by a legacy lookup.
    expect_match(conditionMessage(a), "belongs in `group`")
    a <- RunSampleTrajectoryAssociation(t, variable = c(1, 3, 2, 5, 4, 7, 6, 8))
    expect_true(has_sample_trajectory_association(a))
    expect_equal(get_sample_trajectory_association(a)$summary$n_samples, 8L)
})

## --- R1.2: alignment and provenance -----------------------------------------

test_that("`adjust` is matched to samples by row name, not by position", {
    skip_if_no_sample_level()
    obj <- sl_run()$res$sce
    samples <- paste0("s", 1:8)
    adj <- data.frame(n = sl_covariate(samples))
    stopifnot(identical(rownames(adj), samples))
    pc1 <- function(adjust) {
        get_sample_embedding(RunSampleEmbedding(
            obj, normalization = "log_cpm", adjust = adjust
        ))$artifacts$embedding
    }
    base <- pc1(adj)
    reordered <- pc1(adj[rev(samples), , drop = FALSE])
    expect_equal(reordered, base)
    expect_equal(pc1(adj[c(3, 1, 8, 2, 7, 4, 6, 5), , drop = FALSE]), base)

    # The unnamed table in reversed order IS misaligned (positional), and does
    # change the coordinates -- the old behaviour for named rows, so the
    # comparison above can fail.
    unnamed_rev <- unname(as.matrix(adj[rev(samples), , drop = FALSE]))
    expect_message(positional <- pc1(unnamed_rev), "no sample row names")
    expect_gt(max(abs(abs(positional$PC1) - abs(base$PC1))), 1e-3)
    rec <- get_sample_embedding(RunSampleEmbedding(
        obj, normalization = "log_cpm", adjust = adj
    ))
    expect_identical(rec$inputs$adjust_alignment, "rownames")
    expect_identical(rec$inputs$adjust, "n")
})

test_that("an unnamed `adjust` in sample order is accepted positionally, with a message", {
    skip_if_no_sample_level()
    obj <- sl_run()$res$sce
    samples <- paste0("s", 1:8)
    named <- data.frame(n = sl_covariate(samples))
    base <- get_sample_embedding(RunSampleEmbedding(
        obj, normalization = "log_cpm", adjust = named
    ))
    expect_message(
        pos <- RunSampleEmbedding(obj, normalization = "log_cpm",
            adjust = data.frame(n = unname(sl_covariate(samples)))),
        "taken to follow the sample order"
    )
    rec <- get_sample_embedding(pos)
    expect_identical(rec$inputs$adjust_alignment, "positional")
    expect_equal(rec$artifacts$embedding, base$artifacts$embedding)
})

test_that("a misaligned `adjust` is an error that names the offending rows", {
    skip_if_no_sample_level()
    obj <- sl_run()$res$sce
    samples <- paste0("s", 1:8)
    cov <- unname(sl_covariate(samples))
    run <- function(adj) RunSampleEmbedding(obj, normalization = "log_cpm", adjust = adj)

    missing_one <- data.frame(n = cov[-1], row.names = samples[-1])
    err <- tryCatch(run(missing_one), error = function(e) e)
    expect_s3_class(err, "sclet_sample_adjust_misaligned")
    expect_match(conditionMessage(err), "No row for: s1", fixed = TRUE)

    wrong_names <- data.frame(n = cov, row.names = c(samples[-1], "zz"))
    err <- tryCatch(run(wrong_names), error = function(e) e)
    expect_s3_class(err, "sclet_sample_adjust_misaligned")
    expect_match(conditionMessage(err), "No row for: s1", fixed = TRUE)
    expect_match(conditionMessage(err), "Not a sample: zz", fixed = TRUE)

    dup <- matrix(cov, ncol = 1, dimnames = list(c(samples[-1], "s2"), "n"))
    err <- tryCatch(run(dup), error = function(e) e)
    expect_s3_class(err, "sclet_sample_adjust_misaligned")
    expect_match(conditionMessage(err), "duplicated row names: s2", fixed = TRUE)

    expect_error(run(data.frame(n = cov[1:5])), "one row per sample \\(8\\); got 5")
})

test_that("the stability grid aligns `adjust` by row name too", {
    skip_if_no_sample_level()
    res <- sl_run()$res
    samples <- paste0("s", 1:8)
    adj <- data.frame(n = sl_covariate(samples))
    stab <- function(adjust) {
        get_sample_embedding_stability(sl_quiet(RunSampleEmbeddingStability(
            res$sce, milo = res$milo, seeds = 1:2, normalization = "log_cpm",
            adjust = adjust
        )))
    }
    a <- stab(adj)
    b <- stab(adj[rev(samples), , drop = FALSE])
    expect_equal(b$artifacts$runs, a$artifacts$runs)
    expect_identical(a$inputs$adjust_alignment, "rownames")
    expect_true(a$params$adjusted)
    expect_error(
        sl_quiet(RunSampleEmbeddingStability(
            res$sce, milo = res$milo, seeds = 1:2, normalization = "log_cpm",
            adjust = data.frame(n = adj$n[-1], row.names = samples[-1])
        )),
        class = "sclet_sample_adjust_misaligned"
    )
})

test_that("the embedding records the Milo record it was built from", {
    skip_if_no_sample_level()
    skip_if_not_installed("slingshot")
    obj <- sl_without_legacy(sl_run()$res$sce)
    e <- RunSampleEmbedding(obj, normalization = "log_cpm")
    expect_identical(get_sample_embedding(e)$inputs$milo_id, "milo")
    t <- RunSampleTrajectory(e, n_clusters = 2)
    expect_identical(get_sample_trajectory(t)$inputs$embedding_id, "sample_embedding")
    expect_identical(get_sample_trajectory(t)$inputs$milo_id, "milo")
    a <- RunSampleTrajectoryAssociation(t, variable = seq_len(8))
    ra <- get_sample_trajectory_association(a)
    expect_identical(ra$inputs$trajectory_id, "sample_trajectory")
    expect_identical(ra$inputs$embedding_id, "sample_embedding")
    expect_identical(ra$inputs$milo_id, "milo")
    s <- sl_quiet(RunSampleEmbeddingStability(
        e, milo = sl_run()$res$milo, seeds = 1:2, normalization = "log_cpm"
    ))
    expect_identical(get_sample_embedding_stability(s)$inputs$milo_id, "milo")
})

test_that("a Milo object that is not the selected record's run is refused", {
    skip_if_no_sample_level()
    fx <- sl_run()
    # A second, different Milo run on the same object; it becomes the active
    # record, while `fx$res$milo` is still the first run's object.
    second <- sl_quiet(RunMilo(
        fx$res$sce, sample_col = "sample", condition_col = "condition",
        contrasts = "b - a", k2 = 15, d2 = 10, d1 = 10, d3 = 10,
        prop = 0.2, seed = 3, name = "milo_b"
    ))
    both <- second$sce
    expect_identical(sclet:::sclet_get_active_state(both, "milo"), "milo_b")
    expect_false(identical(
        dim(get_milo(both, milo_id = "milo")$artifacts$nhood_counts),
        dim(get_milo(both, milo_id = "milo_b")$artifacts$nhood_counts)
    ))

    err <- tryCatch(
        sl_quiet(RunSampleEmbeddingStability(
            both, milo = fx$res$milo, seeds = 1:2, normalization = "log_cpm"
        )),
        error = function(e) e
    )
    expect_s3_class(err, "sclet_sample_milo_mismatch")
    expect_match(conditionMessage(err), "milo_b", fixed = TRUE)
    expect_s3_class(
        tryCatch(RunSampleEmbedding(both, milo = fx$res$milo), error = function(e) e),
        "sclet_sample_milo_mismatch"
    )

    # Selecting the record that object came from makes it consistent, and the
    # record says which one was used.
    ok <- sl_quiet(RunSampleEmbeddingStability(
        both, milo = fx$res$milo, milo_id = "milo", seeds = 1:2,
        normalization = "log_cpm"
    ))
    expect_identical(get_sample_embedding_stability(ok)$inputs$milo_id, "milo")
    # milo_id also selects what the embedding reads when no object is given.
    e <- RunSampleEmbedding(both, milo_id = "milo", normalization = "log_cpm")
    expect_identical(get_sample_embedding(e)$inputs$milo_id, "milo")
    expect_equal(get_sample_embedding(e)$summary$n_nhoods,
        nrow(sclet:::sclet_sample_residuals(
            get_milo(both, milo_id = "milo")$artifacts$nhood_counts, "log_cpm")))
})

test_that("the dropped-neighbourhood count survives `adjust`", {
    # The summary used to read the attribute AFTER the projection.
    skip_if_no_sample_level()
    obj <- sl_run()$res$sce
    samples <- paste0("s", 1:8)
    counts <- get_milo(obj)$artifacts$nhood_counts
    # An all-zero neighbourhood row is dropped by the residual step; its count
    # is part of the record whether or not covariates are projected out.
    padded <- rbind(as.matrix(counts), empty = 0)
    obj2 <- sclet:::sclet_set_state_record(
        obj, "milo",
        utils::modifyList(
            sclet:::sclet_get_state_record(obj, "milo"),
            list(artifacts = utils::modifyList(
                sclet:::sclet_get_state_record(obj, "milo")$artifacts,
                list(nhood_counts = padded)))),
        id = "milo")
    plain <- get_sample_embedding(RunSampleEmbedding(obj2, normalization = "log_cpm"))
    adjusted <- get_sample_embedding(RunSampleEmbedding(
        obj2, normalization = "log_cpm",
        adjust = data.frame(n = sl_covariate(samples))
    ))
    expect_identical(plain$params$n_nhoods_dropped, 1L)
    expect_identical(adjusted$params$n_nhoods_dropped, 1L)
    expect_identical(adjusted$summary$n_nhoods, plain$summary$n_nhoods)
})
