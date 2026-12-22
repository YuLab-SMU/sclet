## A re-run of the same analysis must not leave a stale evidence node behind.
##
## Measured 2026-10-21: a node id is derived from the analysis name
## (`ev:doublet_doublet_finder`), so running the same action twice reproduces
## it. RecordAIEvidence() refuses the duplicate and every recorder wrapped the
## call in tryCatch(error = function(e) object), so the second run returned an
## object whose colData said 0 doublets while the citable node still said 150.
## Seven recorders shared the shape; the fix is one shared function, pinned
## here, plus a routing assertion per recorder below.

testthat::skip_if_not_installed("sclet.ai")
rerun_test_object <- function(n = 300L, g = 50L) {
    set.seed(1)
    counts <- matrix(stats::rpois(n * g, 3), g, n,
        dimnames = list(paste0("g", seq_len(g)), paste0("c", seq_len(n))))
    sce <- SingleCellExperiment::SingleCellExperiment(list(counts = counts))
    sce <- sclet:::sclet_set_analysis_state(sce, type = "preprocess",
        id = "doublet_finder", method = "scDblFinder", inputs = list(),
        artifacts = list(), summary = list(), active = TRUE)
    sce$scDblFinder.class <- rep(c("singlet", "doublet"), length.out = n)
    sce$scDblFinder.score <- rep(c(0.1, 0.9), length.out = n)
    sce
}

test_that("an identical re-run is a no-op, not a duplicate error", {
    sce <- rerun_test_object()
    first <- sclet:::sclet_ai_record_doublet_evidence(sce, name = "doublet_finder")
    nodes <- sclet:::sclet_ai_evidence_get_all(first)
    expect_length(nodes, 1L)
    expect_equal(nodes[[1L]]$values$n_called_doublets, 150L)
    ## Same data, recorded again: no error, one node, same numbers.
    again <- sclet:::sclet_ai_record_doublet_evidence(first, name = "doublet_finder")
    expect_length(sclet:::sclet_ai_evidence_get_all(again), 1L)
    expect_equal(sclet:::sclet_ai_evidence_get_all(again)[[1L]]$values$n_called_doublets, 150L)
})

test_that("changed data without replace refuses loudly instead of keeping the old node", {
    sce <- rerun_test_object()
    first <- sclet:::sclet_ai_record_doublet_evidence(sce, name = "doublet_finder")
    ## The honest number is now 0; the node must not keep saying 150.
    SummarizedExperiment::colData(first)$scDblFinder.class <- "singlet"
    expect_error(
        sclet:::sclet_ai_record_doublet_evidence(first, name = "doublet_finder"),
        class = "evidence_id_conflict"
    )
})

test_that("replace = TRUE refreshes the node to the new numbers", {
    sce <- rerun_test_object()
    first <- sclet:::sclet_ai_record_doublet_evidence(sce, name = "doublet_finder")
    SummarizedExperiment::colData(first)$scDblFinder.class <- "singlet"
    refreshed <- sclet:::sclet_ai_record_doublet_evidence(first, name = "doublet_finder",
        replace = TRUE)
    nodes <- sclet:::sclet_ai_evidence_get_all(refreshed)
    expect_length(nodes, 1L)
    expect_equal(nodes[[1L]]$values$n_called_doublets, 0L)
    expect_equal(sum(refreshed$scDblFinder.class == "doublet"), 0L)
})

## One case per recorder: how to build an object the recorder can run on
## (`build`), how to call it (`record`), the node id it writes (`node`), and how
## to change the UNDERLYING data so the recorded numbers differ (`change`).
## Every fixture writes its state record directly, so nothing here needs a
## Suggests package or a Python environment.
evidence_rerun_cases <- function() {
    plain_counts <- function(n = 40L, g = 10L) {
        matrix(1L, g, n, dimnames = list(paste0("g", seq_len(g)), paste0("c", seq_len(n))))
    }
    set_col <- function(object, column, value) {
        SummarizedExperiment::colData(object)[[column]] <- value
        object
    }
    list(
        doublet = list(
            recorder = "sclet_ai_record_doublet_evidence",
            node = "ev:doublet_doublet_finder",
            build = function() rerun_test_object(),
            record = function(o) sclet:::sclet_ai_record_doublet_evidence(o, name = "doublet_finder"),
            change = function(o) set_col(o, "scDblFinder.class", "singlet")
        ),
        cnv = list(
            recorder = "sclet_ai_record_cnv_evidence",
            node = "ev:cnv_cnv",
            build = function() {
                sce <- SingleCellExperiment::SingleCellExperiment(list(counts = plain_counts()))
                store_cnv(sce, burden = seq(0, 1, length.out = ncol(sce)))
            },
            record = function(o) sclet:::sclet_ai_record_cnv_evidence(o, name = "cnv"),
            change = function(o) store_cnv(o, burden = seq(0, 5, length.out = ncol(o)))
        ),
        milo = list(
            recorder = "sclet_ai_record_milo_evidence",
            node = "ev:milo_milo",
            build = function() store_milo(milo_object(), n_nhood = 40L),
            record = function(o) sclet:::sclet_ai_record_milo_evidence(o, name = "milo"),
            change = function(o) store_milo(o, n_nhood = 20L)
        ),
        velocity = list(
            recorder = "sclet_ai_record_velocity_evidence",
            node = "ev:velocity_vel",
            build = function() {
                sce <- SingleCellExperiment::SingleCellExperiment(list(counts = plain_counts()))
                sce$velocity_pseudotime <- seq(0, 1, length.out = ncol(sce))
                sclet:::sclet_set_analysis_state(sce, type = "velocity", id = "vel",
                    method = "velociraptor::scvelo", params = list(mode = "deterministic"),
                    summary = list(n_cells = ncol(sce)), active = TRUE)
            },
            record = function(o) sclet.ai:::sclet_ai_record_velocity_evidence(o, name = "vel"),
            change = function(o) set_col(o, "velocity_pseudotime",
                seq(0, 9, length.out = ncol(o)))
        ),
        trajectory = list(
            recorder = "sclet_ai_record_trajectory_evidence",
            node = "ev:trajectory_traj",
            build = function() {
                sce <- SingleCellExperiment::SingleCellExperiment(list(counts = plain_counts()))
                sce$cluster <- rep(c("A", "B"), length.out = ncol(sce))
                sce$slingPseudotime_1 <- seq(0, 1, length.out = ncol(sce))
                sclet:::sclet_set_analysis_state(sce, type = "trajectory", id = "traj",
                    method = "slingshot", summary = list(n_lineages = 1L), active = TRUE)
            },
            record = function(o) sclet.ai:::sclet_ai_record_trajectory_evidence(o, name = "traj",
                group = "cluster", start_cluster = "A", reduction = "UMAP"),
            change = function(o) set_col(o, "slingPseudotime_1", seq(0, 9, length.out = ncol(o)))
        ),
        fate = list(
            recorder = "sclet_ai_record_fate_evidence",
            node = NULL, # id is derived by sclet_ai_fate_evidence_id(); read it back below
            build = function() {
                sce <- SingleCellExperiment::SingleCellExperiment(list(counts = plain_counts()))
                sce$cluster <- rep(c("A", "B"), length.out = ncol(sce))
                sce$terminal <- rep(c("A", "B"), length.out = ncol(sce))
                sce$fate_1 <- seq(0.1, 0.9, length.out = ncol(sce))
                sce$fate_2 <- 1 - sce$fate_1
                sclet:::sclet_set_analysis_state(sce, type = "trajectory", id = "cr",
                    method = "CellRank",
                    artifacts = list(analysis_key = "cellrank", terminal_state_col = "terminal",
                        fate_probability_cols = c("fate_1", "fate_2")),
                    summary = list(n_terminal_states = 2L, n_fate_dimensions = 2L),
                    active = TRUE)
            },
            record = function(o) sclet:::sclet_ai_record_fate_evidence(o, name = "cr",
                cluster_key = "cluster"),
            change = function(o) {
                o <- set_col(o, "fate_1", rep(0.5, ncol(o)))
                set_col(o, "fate_2", rep(0.5, ncol(o)))
            }
        ),
        enrichment = list(
            recorder = "sclet_ai_record_enrichment_evidence",
            node = "ev:enrichment_enr",
            build = function() store_enrichment(plain_counts(), n_rows = 4L),
            record = function(o) sclet:::sclet_ai_record_enrichment_evidence(o, name = "enr"),
            change = function(o) store_enrichment(plain_counts(), n_rows = 2L, base = o)
        ),
        communication = list(
            recorder = "sclet_ai_record_communication_evidence",
            node = "ev:communication_cci1",
            build = function() sclet_ai_test_cci_store(sclet_ai_test_cci_object()),
            record = function(o) sclet:::sclet_ai_record_communication_evidence(o, name = "cci1",
                method = "CellChat"),
            change = function(o) sclet_ai_test_cci_store(o,
                table = sclet_ai_test_cci_table()[1:2, ])
        )
    )
}

store_cnv <- function(sce, burden) {
    record <- list(status = "completed", n_cells_submitted = ncol(sce),
        n_cells_retained = ncol(sce), dropped_cells = character(),
        n_reference_cells = 10L, n_genes = 100L,
        burden = data.frame(cell = colnames(sce), burden = burden),
        params = list(hmm = FALSE, cutoff = 0.1))
    sce <- sclet:::sclet_cache_put(sce, "malignant_cnv", list(cnv = record))
    ## RunCNVInference() also writes a `cnv` state record; the evidence source
    ## is resolved against it, so the fixture must carry it too.
    sclet:::sclet_set_analysis_state(sce, type = "cnv", id = "cnv",
        method = "inferCNV per-cell copy-number burden",
        summary = list(status = "completed", n_cells = ncol(sce)), active = TRUE)
}

milo_object <- function(n = 60L) {
    counts <- matrix(1L, 10L, n, dimnames = list(paste0("g", 1:10), paste0("c", seq_len(n))))
    sce <- SingleCellExperiment::SingleCellExperiment(list(counts = counts))
    sce$sample <- factor(rep(paste0("m", 1:6), length.out = n))
    sce$condition <- factor(rep(c("ctrl", "trt"), each = n / 2L))
    sce
}

store_milo <- function(sce, n_nhood) {
    da <- data.frame(Nhood = seq_len(n_nhood), LogFC = seq_len(n_nhood) / 10,
        PValue = seq_len(n_nhood) / (n_nhood + 1) * 0.4,
        FDR = seq_len(n_nhood) / (n_nhood + 1) * 0.4)
    sclet:::sclet_set_analysis_state(sce, type = "milo", id = "milo", method = "miloR",
        inputs = list(sample_col = "sample", condition_col = "condition", covariates = NULL),
        artifacts = list(analysis_key = "milo", da_results = da, contrasts = "trt - ctrl"),
        summary = list(n_nhood_results = n_nhood, n_samples = 6L), active = TRUE)
}

store_enrichment <- function(counts, n_rows, base = NULL) {
    sce <- base %||% SingleCellExperiment::SingleCellExperiment(list(counts = counts))
    table <- data.frame(Cluster = rep(c("cluster_1", "cluster_2"), length.out = n_rows),
        ID = paste0("T", seq_len(n_rows)), Description = paste0("term", seq_len(n_rows)),
        p.adjust = seq_len(n_rows) / 100, stringsAsFactors = FALSE)
    sclet:::sclet_set_analysis_state(sce, type = "enrichment", id = "enr",
        method = "clusterProfiler::compareCluster",
        inputs = list(detest_id = "de1"), artifacts = list(result = table),
        summary = list(n_enriched = n_rows), active = TRUE)
}

test_that("every recorder refuses a changed re-run with evidence_id_conflict and treats an identical one as a no-op", {
    ## Behaviour, not source text: each of the eight recorders is actually
    ## called. A recorder that swallowed the duplicate-id error (the original
    ## defect) or bypassed sclet_ai_record_evidence_for_run() would not raise
    ## the classed conflict on the second call, or would not leave the node
    ## alone on the identical one.
    cases <- evidence_rerun_cases()
    expect_length(cases, 8L)
    for (case_name in names(cases)) {
        case <- cases[[case_name]]
        info <- paste("recorder:", case$recorder)
        object <- case$build()
        first <- case$record(object)
        nodes <- sclet:::sclet_ai_evidence_get_all(first)
        expect_length(nodes, 1L)
        node_id <- names(nodes)[[1L]]
        if (!is.null(case$node)) expect_identical(node_id, case$node, info = info)

        ## Identical re-run: no error, same single node, same values.
        again <- case$record(first)
        expect_identical(sclet:::sclet_ai_evidence_get_all(again)[[node_id]]$values,
            nodes[[node_id]]$values, info = info)
        expect_length(sclet:::sclet_ai_evidence_get_all(again), 1L)

        ## Changed input under the same node name: classed, loud refusal, and
        ## the ledger still holds the first run's numbers.
        changed <- case$change(first)
        err <- tryCatch(case$record(changed), error = function(e) e)
        expect_s3_class(err, "error")
        expect_s3_class(err, "evidence_id_conflict")
        expect_identical(
            sclet:::sclet_ai_evidence_get_all(changed)[[node_id]]$values,
            nodes[[node_id]]$values, info = info)
    }
})

## -- the code-to-label mapping is recoverable, and this pins how -----------
## Every group reaching an evidence node is anonymized to cluster_N by
## paste0("cluster_", seq_along(unique(<column values>))). Measured on the
## pancreas object (2026-10-20): the trajectory reported start_group
## "cluster_7" and inputs$group = "cluster", whose seventh level is
## "Ngn3 low EP" -- the root the plan actually asked for. Nothing documented
## that round-trip, so a reader could not resolve a code without guessing.
test_that("an anonymized group code resolves back to its label positionally", {
    sce <- rerun_test_object()
    sce$cluster <- factor(rep(c("Alpha", "Beta", "Delta", "Ductal", "Epsilon",
        "Ngn3 high EP", "Ngn3 low EP", "Pre-endocrine"), length.out = ncol(sce)))
    labels <- levels(factor(as.character(sce$cluster)))
    ## The derivation the evidence layer uses.
    expect_equal(paste0("cluster_", seq_along(labels))[[7L]], "cluster_7")
    expect_equal(labels[[7L]], "Ngn3 low EP")
    ## Re-levelling changes the mapping, which is why a code must never be
    ## carried across objects.
    subsetted <- sce[, as.character(sce$cluster) != "Alpha"]
    subsetted$cluster <- droplevels(subsetted$cluster)
    expect_false(identical(levels(factor(as.character(subsetted$cluster)))[[7L]],
        "Ngn3 low EP"))
})

## -- audit 2026-10-21: the marker node and the clarification transcript -----
## Two more instances of the same two shapes, found by scanning every
## tryCatch(error = function(e) <object>) site rather than by reading the
## backlog.

test_that("re-running marker detection with other thresholds does not leave a stale node", {
    ## ev:findallmarkers is a FIXED id, so a stricter re-run collides. Before
    ## the fix the first run's n_rows/min_pct stayed in the ledger while the
    ## record held the second run's table (measured: record 0 rows, node still
    ## n_rows = 2, min_pct = 0.01).
    set.seed(1)
    n <- 120L; g <- 40L
    counts <- matrix(stats::rpois(n * g, 6), g, n,
        dimnames = list(paste0("g", seq_len(g)), paste0("c", seq_len(n))))
    sce <- SingleCellExperiment::SingleCellExperiment(list(counts = counts))
    sce$cluster <- factor(rep(c("a", "b"), each = 60))
    sclet::ActiveIdent(sce) <- "cluster"
    sce <- sclet::NormalizeData(sce)
    sce <- sclet::RunPCA(sce, n_pcs = 10)

    run_round <- function(object, task, params) {
        registry <- sclet.ai::AIDefaultExecutionRegistry(object, include = "all")
        plan <- sclet:::new_sclet_ai_plan(task = task,
            context_fingerprint = GetAnalysisLedger(object)$fingerprint,
            actions = list(list(id = "d1", action = "run_de_test", params = params)))
        validation <- sclet.ai::ValidateAIPlan(plan, object = object, registry = registry,
            strict = FALSE)
        expect_true(isTRUE(validation$valid))
        ExecuteAIPlan(object, plan, registry, validation = validation, dry_run = FALSE,
            confirmation = validation$confirmation_token)
    }
    first <- run_round(sce, "markers1",
        list(min.pct = 0.01, logfc.threshold = 0.1, name = "markers"))
    node1 <- sclet:::sclet_ai_evidence_get_all(first$object)[["ev:findallmarkers"]]$values
    expect_equal(node1$min_pct, 0.01)

    ## Stricter thresholds: without replace the recorder refuses, so the stale
    ## node cannot be mistaken for the new run.
    strict <- list(min.pct = 0.9, logfc.threshold = 5, name = "markers")
    refused <- run_round(first$object, "markers2", strict)
    expect_equal(refused$status, "failed")
    failed_step <- Filter(function(r) identical(r$status, "failed"), refused$results)[[1L]]
    expect_match(failed_step$error %||% "",
        "already exists with different values")

    ## With replace_evidence = TRUE the node follows the object.
    strict$replace_evidence <- TRUE
    refreshed <- run_round(first$object, "markers3", strict)
    expect_equal(refreshed$status, "completed")
    node2 <- sclet:::sclet_ai_evidence_get_all(refreshed$object)[["ev:findallmarkers"]]$values
    expect_equal(node2$min_pct, 0.9)
    detest <- sclet:::sclet_get_state_record(refreshed$object, "detest", "markers")
    expect_equal(as.integer(node2$n_rows), as.integer(nrow(detest$artifacts$result)))
})

test_that("the clarification transcript reports the recording outcome, not the intent", {
    ## Measured 2026-10-21 by mocking the recorder to fail: the transcript said
    ## recorded = TRUE while the ledger had 0 nodes. A transcript that claims a
    ## durable record the ledger does not have is how a later round reads a
    ## decision the ledger never stored.
    sce <- SingleCellExperiment::SingleCellExperiment(list(counts = matrix(1L, 5L, 12L)))
    clarification <- list(questions = list(list(id = "q1", text = "pick",
        blocked_action = "run_cci", options = c("CellChat"))))

    broken <- with_mocked_bindings(
        ResolveAIClarifications(sce, clarification, ask = function(q) "CellChat",
            record = TRUE),
        sclet_ai_record_clarification_response = function(...) stop("recorder exploded"),
        .package = "sclet.ai"
    )
    expect_false(isTRUE(broken$transcript[[1L]]$recorded))
    expect_true(grepl("recorder exploded", broken$transcript[[1L]]$record_error,
        fixed = TRUE))
    expect_length(sclet:::sclet_ai_evidence_get_all(broken$object), 0L)

    ## The happy path still reports TRUE, and the node really exists.
    ok <- ResolveAIClarifications(sce, clarification, ask = function(q) "CellChat",
        record = TRUE)
    expect_true(isTRUE(ok$transcript[[1L]]$recorded))
    expect_true(is.null(ok$transcript[[1L]]$record_error))
    expect_length(sclet:::sclet_ai_evidence_get_all(ok$object), 1L)
})

test_that("a success criterion blames the ledger read, not the analysis, when the read failed", {
    ## Same class as the two above: a swallowed error turned into a sentence
    ## about the analysis. "no evidence node found for ev:x" sends a caller
    ## looking for a step that never ran when the real problem was the read.
    sce <- SingleCellExperiment::SingleCellExperiment(list(counts = matrix(1L, 5L, 12L)))
    criterion <- list(list(id = "c1", description = "x", source = "evidence",
        evidence_id = "ev:nope", check = "exists"))
    plan <- sclet:::new_sclet_ai_plan(task = "t",
        actions = list(list(id = "a1", action = "inspect_status")),
        success_criteria = criterion)

    failed_read <- with_mocked_bindings(
        sclet.ai:::sclet_ai_assess_success_criteria(plan, list(), sce, character()),
        sclet_ai_evidence_get_all = function(...) stop("ledger unreadable"),
        .package = "sclet.ai"
    )
    expect_equal(failed_read[[1L]]$status, "not_available")
    expect_true(grepl("could not read the evidence ledger", failed_read[[1L]]$reason,
        fixed = TRUE))
    expect_false(grepl("no evidence node found", failed_read[[1L]]$reason, fixed = TRUE))

    ## The genuinely-absent case keeps its own wording.
    absent <- sclet.ai:::sclet_ai_assess_success_criteria(plan, list(), sce, character())
    expect_true(grepl("no evidence node found", absent[[1L]]$reason, fixed = TRUE))
})
