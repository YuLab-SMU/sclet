## F5 (backlog 2026-11-28): a column DERIVED from the clustering is a result, not
## a design column. `capabilities$contrast_levels` used to withhold only the
## active identity and its same-partition copies, so a COARSER annotation (clusters
## 1+2 merged and named by the user) listed its levels verbatim, they reached the
## sanitized payload, and `run_de_test(group = "<that column>")` validated.
##
## Fixture labels are sentinels that appear nowhere else on the object. They must
## not collide with mockSCE()'s design levels (treat1/treat2, positive/negative,
## G0/G1/S/G2M): a collision makes "the string is absent" fail on the design
## value, not on a leak (AGENTS.md).

testthat::skip_if_not_installed("sclet.ai")
derived_labels_sce <- function(seed = 11L) {
    set.seed(seed)
    sce <- scuttle::mockSCE(ncells = 60, ngenes = 120)
    clusters <- sample(rep(c("CLUS_ALPHA", "CLUS_BETA", "CLUS_GAMMA", "CLUS_DELTA"), 15L))
    sce$cluster <- clusters
    sclet::ActiveIdent(sce) <- "cluster"
    ## Coarser than the clustering: alpha+beta -> T, gamma+delta -> B.
    sce$cell_type <- ifelse(
        clusters %in% c("CLUS_ALPHA", "CLUS_BETA"), "T_CELL_SECRET", "B_CELL_SECRET"
    )
    sce
}

flat_text <- function(x) paste(utils::capture.output(dput(x)), collapse = "")

derived_sentinels <- c("T_CELL_SECRET", "B_CELL_SECRET", "CLUS_ALPHA", "CLUS_BETA",
    "CLUS_GAMMA", "CLUS_DELTA")

test_that("a coarser column derived from the clusters is withheld, with its reason", {
    sce <- derived_labels_sce()
    block <- sclet_ai_build_contrast_levels(sce)
    offered <- vapply(block$columns, `[[`, character(1), "column")

    expect_false("cell_type" %in% offered)
    expect_false("cluster" %in% offered)
    expect_true(all(c("cell_type", "cluster") %in% block$withheld))

    reasons <- vapply(block$withheld_detail, `[[`, character(1), "reason")
    columns <- vapply(block$withheld_detail, `[[`, character(1), "column")
    expect_identical(reasons[columns == "cell_type"], "determined_by_active_identity")
    expect_identical(reasons[columns == "cluster"], "determined_by_active_identity")

    ## The levels are nowhere in the block; `levels` stays a character vector.
    for (s in derived_sentinels) expect_false(grepl(s, flat_text(block), fixed = TRUE), info = s)
    expect_true(all(vapply(block$columns, function(e) is.character(e$levels), logical(1))))

    ## The planner is told what to do about a withheld column.
    expect_true(is.character(block$guidance) && length(block$guidance) == 1L)
    expect_match(block$guidance, "confirm", fixed = TRUE)
    expect_match(block$guidance, "ConfirmAIDesignSemantics", fixed = TRUE)
    expect_false("note" %in% names(block))
})

test_that("the derived column's levels never reach the sanitized payload", {
    sce <- derived_labels_sce()
    for (privacy in c("standard", "strict")) {
        out <- sclet.ai::GetAIAgentPayload(sce, what = "ledger", detail = "full", privacy = privacy)
        txt <- flat_text(out$payload)
        for (s in derived_sentinels) expect_false(grepl(s, txt, fixed = TRUE), info = paste(privacy, s))
        ## ... while the structural report of what was withheld survives.
        withheld <- out$payload$capabilities$contrast_levels$withheld
        expect_true("cell_type" %in% withheld)
        detail <- out$payload$capabilities$contrast_levels$withheld_detail
        expect_gte(length(detail), 2L)
        expect_true(all(c("column", "reason") %in% names(detail[[1L]])))
        expect_true(nzchar(out$payload$capabilities$contrast_levels$guidance))
    }
})

test_that("a genuine design column, mixed across clusters, is still listed", {
    sce <- derived_labels_sce()
    block <- sclet_ai_build_contrast_levels(sce)
    offered <- vapply(block$columns, `[[`, character(1), "column")
    expect_true(all(c("Treatment", "Mutation_Status") %in% offered))
    treatment <- block$columns[[which(offered == "Treatment")]]
    expect_identical(treatment$levels, c("treat1", "treat2"))
    expect_true(treatment$levels_available)
})

test_that("a design column the clusters happen to determine is listed iff the user confirmed it", {
    sce <- derived_labels_sce()
    ## `condition` is perfectly separated by cluster -- the false positive.
    sce$condition <- ifelse(sce$cluster %in% c("CLUS_ALPHA", "CLUS_BETA"), "ctrl_arm", "stim_arm")

    before <- sclet_ai_build_contrast_levels(sce)
    expect_false("condition" %in% vapply(before$columns, `[[`, character(1), "column"))
    expect_true("condition" %in% before$withheld)

    confirmed <- ConfirmAIDesignSemantics(sce, design = list(condition = "condition"))
    after <- sclet_ai_build_contrast_levels(confirmed)
    offered <- vapply(after$columns, `[[`, character(1), "column")
    expect_true("condition" %in% offered)
    expect_identical(after$columns[[which(offered == "condition")]]$levels,
        c("ctrl_arm", "stim_arm"))
    ## Explicit designation wins for THAT column only; the annotation stays hidden.
    expect_false("cell_type" %in% offered)
    expect_true("cell_type" %in% after$withheld)

    ## A confirmation is void when the column is reassigned afterwards: the
    ## values changed (still determined by the clusters), so it is withheld again.
    confirmed$condition <- ifelse(confirmed$condition == "ctrl_arm", "arm_x", "arm_y")
    voided <- sclet_ai_build_contrast_levels(confirmed)
    expect_false("condition" %in% vapply(voided$columns, `[[`, character(1), "column"))
})

test_that("an annotation OUTPUT column written by a real analysis is withheld by provenance", {
    skip_if_not_installed("scuttle")
    set.seed(5)
    ref_counts <- matrix(rpois(1000, lambda = 1), ncol = 50)
    rownames(ref_counts) <- paste0("Gene", 1:20)
    colnames(ref_counts) <- paste0("RefCell", 1:50)
    ref <- SingleCellExperiment::SingleCellExperiment(assays = list(logcounts = ref_counts))
    SingleCellExperiment::colLabels(ref) <- sample(c("KNN_SECRET_A", "KNN_SECRET_B"), 50, replace = TRUE)
    query_counts <- matrix(rpois(1000, lambda = 1), ncol = 50)
    rownames(query_counts) <- paste0("Gene", 1:20)
    colnames(query_counts) <- paste0("QueryCell", 1:50)
    query <- SingleCellExperiment::SingleCellExperiment(assays = list(counts = query_counts))
    query$Batch_Design <- rep(c("lane_one", "lane_two"), length.out = 50)
    query <- sclet::NormalizeData(query)
    query <- sclet::FindVariableFeatures(query, n_features = 10)
    query <- RunKNNPredict(query, ref = ref, labels = "label", k = 3)
    expect_true("knn_map_labels" %in% colnames(SummarizedExperiment::colData(query)))

    ## It is not the clustering (there is none) and not a coarsening of one: only
    ## the record's provenance says it is a result.
    expect_identical(sclet_ai_analysis_output_columns(query), c("knn_map_labels", "knn_map_score"))
    block <- sclet_ai_build_contrast_levels(query)
    offered <- vapply(block$columns, `[[`, character(1), "column")
    expect_false("knn_map_labels" %in% offered)
    expect_true("knn_map_labels" %in% block$withheld)
    reasons <- vapply(block$withheld_detail, `[[`, character(1), "reason")
    columns <- vapply(block$withheld_detail, `[[`, character(1), "column")
    expect_identical(reasons[columns == "knn_map_labels"], "analysis_output")
    ## The user's own design column next to it is not touched.
    expect_true("Batch_Design" %in% offered)

    txt <- flat_text(sclet.ai::GetAIAgentPayload(query, what = "ledger", detail = "full")$payload)
    expect_false(grepl("KNN_SECRET", txt, fixed = TRUE))
})

test_that("only declared OUTPUT columns count as analysis output, never a record's inputs", {
    sce <- scuttle::mockSCE(ncells = 20, ngenes = 40)
    sce$Own_Annotation <- rep(c("ANN_ONE", "ANN_TWO"), 10)
    sce <- sclet:::sclet_set_analysis_state(
        object = sce, type = "annotation", id = "ann1", method = "SingleR",
        inputs = list(sample_col = "Treatment", condition_col = "Mutation_Status"),
        artifacts = list(labels_col = "Own_Annotation", score_col = "no_such_column"),
        summary = list(n_labels = 2L)
    )
    expect_identical(sclet_ai_analysis_output_columns(sce), "Own_Annotation")
    block <- sclet_ai_build_contrast_levels(sce)
    offered <- vapply(block$columns, `[[`, character(1), "column")
    expect_true(all(c("Treatment", "Mutation_Status") %in% offered))
    expect_false("Own_Annotation" %in% offered)
})

test_that("determined-by is the coarsening relation, with its two guards", {
    ident <- c("a", "a", "b", "b", "c", "c")
    expect_true(sclet_ai_determined_by(c("x", "x", "x", "x", "y", "y"), ident)) # coarser
    expect_true(sclet_ai_determined_by(c("1", "1", "2", "2", "3", "3"), ident)) # same partition
    expect_false(sclet_ai_determined_by(c("x", "y", "x", "y", "x", "y"), ident)) # mixed
    expect_false(sclet_ai_determined_by(c("a", "b", "c", "d", "e", "f"), ident)) # finer
    expect_true(sclet_ai_determined_by(c("x", NA, "x", "x", "y", "y"), ident)) # NA ignored
    ## One identity level determines nothing; a level per cell would determine everything.
    expect_false(sclet_ai_determined_by(c("x", "x", "y"), c("a", "a", "a")))
    expect_false(sclet_ai_determined_by(c("x", "x", "y"), c("a", "b", "c")))
    ## A constant column carries no contrast.
    expect_false(sclet_ai_determined_by(rep("x", 6), ident))
})
