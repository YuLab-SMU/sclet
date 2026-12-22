## sclet.ai::RenderAIReport() prints a section for every record type a round can leave
## behind: CNV, malignancy, the four sample-level types, preprocessing,
## aggregation and priority -- not only the clustering/DE family it started with.
##
## Every record here comes from a REAL run of the writing function (inferCNV and
## Augur's model are the only things replaced, and only where noted), because
## the facts live under different keys per type (`summary$n_samples`,
## `inputs$n_reference_cells`, an AUC artifact table for Augur) and a section
## built from a hand-written record would pin the path the test author guessed,
## not the one the writer uses. Assertions are on values, not on "not NA".

testthat::skip_if_not_installed("sclet.ai")
rs_quiet <- function(expr) suppressWarnings(suppressMessages(expr))

rs_render <- function(sce, id = "ai_report_sections") {
    result <- sclet:::new_sclet_ai_result(task = "report sections", answer = "x")
    sce <- sclet.ai::RecordAIResult(sce, result, id = id)
    sclet.ai::RenderAIReport(sce, id = id)
}

# The body of one `### type `id`` section, up to the next heading.
rs_section <- function(text, type, id) {
    lines <- strsplit(text, "\n", fixed = TRUE)[[1L]]
    start <- which(lines == sprintf("### %s `%s`", type, id))
    if (length(start) != 1L) return(NULL)
    rest <- lines[-seq_len(start)]
    end <- which(grepl("^##", rest))
    if (length(end)) rest <- rest[seq_len(end[[1L]] - 1L)]
    rest
}

rs_state <- function(sce, type, id) {
    sclet:::sclet_get_state_record(sce, type, id)
}

## --- sample-level chain -----------------------------------------------------

.rs_cache <- new.env(parent = emptyenv())

rs_sample_level <- function() {
    if (!is.null(.rs_cache$sl)) return(.rs_cache$sl)
    set.seed(1)
    sce <- scuttle::mockSCE(ncells = 600, ngenes = 300)
    sce$sample <- paste0("s", rep(1:8, length.out = 600))
    sce$condition <- ifelse(sce$sample %in% paste0("s", 1:4), "a", "b")
    sce <- rs_quiet(sclet::NormalizeData(sce))
    sce <- rs_quiet(sclet::RunPCA(sce, n_pcs = 10))
    res <- rs_quiet(RunMilo(sce, sample_col = "sample", condition_col = "condition",
        contrasts = "b - a", k2 = 20, d2 = 10, d1 = 10, d3 = 10))
    e <- rs_quiet(RunSampleEmbedding(res$sce, normalization = "log_cpm"))
    s <- rs_quiet(RunSampleEmbeddingStability(e, milo = res$milo, seeds = 1:2,
        normalization = "log_cpm"))
    t <- rs_quiet(RunSampleTrajectory(s, n_clusters = 2))
    a <- rs_quiet(RunSampleTrajectoryAssociation(t, variable = seq_len(8)))
    .rs_cache$sl <- a
    a
}

test_that("the four sample-level records each get a section with their real numbers", {
    skip_if_not_installed("miloR")
    skip_if_not_installed("edgeR")
    skip_if_not_installed("slingshot")
    sce <- rs_sample_level()
    text <- rs_render(sce)

    emb <- rs_section(text, "sample_embedding", "sample_embedding")
    expect_false(is.null(emb))
    rec <- rs_state(sce, "sample_embedding", "sample_embedding")
    expect_identical(rec$summary$n_samples, 8L)
    expect_true("- n_samples: 8" %in% emb)
    expect_true(sprintf("- n_nhoods: %d", rec$summary$n_nhoods) %in% emb)
    expect_true(sprintf("- n_components: %d", rec$summary$n_components) %in% emb)
    expect_true(sprintf("- variance_explained_pc1: %s",
        format(signif(rec$summary$variance_explained_pc1, 4L))) %in% emb)
    expect_true("- milo_id: milo" %in% emb)
    expect_true("- Method: miloR::nhoodCounts/pca" %in% emb)

    stab <- rs_section(text, "sample_embedding_stability", "sample_embedding_stability")
    rec <- rs_state(sce, "sample_embedding_stability", "sample_embedding_stability")
    expect_true("- n_runs: 2" %in% stab)
    expect_true(sprintf("- median_distance_correlation: %s",
        format(signif(rec$summary$median_distance_correlation, 4L))) %in% stab)
    expect_true(sprintf("- n_runs_no_significant: %d",
        rec$summary$n_runs_no_significant) %in% stab)

    traj <- rs_section(text, "sample_trajectory", "sample_trajectory")
    rec <- rs_state(sce, "sample_trajectory", "sample_trajectory")
    expect_true("- n_samples: 8" %in% traj)
    expect_true("- n_clusters: 2" %in% traj)
    expect_true(sprintf("- n_lineages: %d", rec$summary$n_lineages) %in% traj)
    expect_true("- embedding_id: sample_embedding" %in% traj)

    assoc <- rs_section(text, "sample_trajectory_association", "sample_trajectory_association")
    rec <- rs_state(sce, "sample_trajectory_association", "sample_trajectory_association")
    expect_true("- n_samples: 8" %in% assoc)
    expect_true(sprintf("- raw_correlation: %s",
        format(signif(rec$summary$raw_correlation, 4L))) %in% assoc)
    expect_true(sprintf("- p_value: %s",
        format(signif(rec$summary$p_value, 4L))) %in% assoc)
    expect_true("- trajectory_id: sample_trajectory" %in% assoc)

    # sclet::NormalizeData() left a preprocess record on the same object.
    pre <- rs_section(text, "preprocess", "normalize_logcounts")
    expect_true("- n_cells: 600" %in% pre)
    expect_true("- n_features: 300" %in% pre)
    expect_true("- scale.factor: 10000" %in% pre)
})

## --- malignancy and CNV -----------------------------------------------------

rs_mal_sce <- function() {
    n_marker <- 12L
    genes <- c(sprintf("MAL%02d", seq_len(n_marker)),
               sprintf("NML%02d", seq_len(n_marker)),
               sprintf("BG%03d", seq_len(240L)))
    set.seed(11)
    n_per <- 40L
    bg <- exp(seq(log(0.3), log(40), length.out = 240L))
    mu <- matrix(2.5, nrow = length(genes), ncol = 2L * n_per)
    mu[n_marker * 2L + seq_len(240L), ] <- bg
    mu[seq_len(n_marker), seq_len(n_per)] <- 25
    mu[n_marker + seq_len(n_marker), n_per + seq_len(n_per)] <- 25
    counts <- matrix(stats::rpois(length(mu), lambda = mu), nrow = length(genes),
        dimnames = list(genes, sprintf("c%04d", seq_len(2L * n_per))))
    sce <- SingleCellExperiment::SingleCellExperiment(assays = list(counts = counts))
    SummarizedExperiment::assay(sce, "logcounts") <- log1p(counts)
    sce$sample <- rep(sprintf("P%d", 1:4), length.out = 2L * n_per)
    sce$reference <- rep(c(FALSE, TRUE), each = n_per)
    sce
}

test_that("a malignancy record from ClassifyMalignantEpithelium is rendered with its counts", {
    sce <- rs_quiet(ClassifyMalignantEpithelium(rs_mal_sce(),
        seed = list(tumor_genes = sprintf("MAL%02d", 1:12),
                    normal_genes = sprintf("NML%02d", 1:12)),
        max_iter = 10, convergence = 0.9, verbose = FALSE))
    rec <- rs_state(sce, "malignancy", "malignant")
    expect_identical(rec$summary$n_malignant, 40L)

    text <- rs_render(sce)
    mal <- rs_section(text, "malignancy", "malignant")
    expect_false(is.null(mal))
    expect_true("- n_malignant: 40" %in% mal)
    expect_true("- n_non_malignant: 40" %in% mal)
    expect_true("- malignant_fraction: 0.5" %in% mal)
    expect_true(sprintf("- iterations: %d", rec$summary$iterations) %in% mal)
    expect_true("- converged: TRUE" %in% mal)
    expect_true("- stop_reason: converged" %in% mal)
    expect_true("- sample_col: sample" %in% mal)
    expect_true("- cells: 80" %in% mal)

    # No record of these types, no heading for them.
    for (type in c("cnv", "sample_embedding", "sample_trajectory", "priority",
                   "aggregation", "sample_embedding_stability",
                   "sample_trajectory_association")) {
        expect_false(grepl(sprintf("### %s `", type), text, fixed = TRUE),
            info = type)
    }
})

test_that("CNV records (completed and unavailable) and the four-state call are rendered", {
    skip_if_not_installed("infercnv")
    sce <- rs_mal_sce()
    ord <- data.frame(gene = rownames(sce),
        chr = rep(c("chr1", "chr2", "chr3"), length.out = nrow(sce)),
        start = seq_len(nrow(sce)) * 1000L, end = seq_len(nrow(sce)) * 1000L + 500L)
    # inferCNV needs JAGS and minutes per run; the record it leaves is sclet's,
    # so only the model is replaced -- RunCNVInference writes the record itself.
    # One cell is dropped by "inferCNV", as its own filters routinely do.
    sce <- with_mocked_bindings(
        with_mocked_bindings(
            rs_quiet(RunCNVInference(sce, reference_col = "reference", gene_order = ord)),
            CreateInfercnvObject = function(...) list(),
            run = function(obj, ...) obj,
            .package = "infercnv"
        ),
        sclet_cnv_burden = function(cnv_obj, cells, ref) {
            kept <- cells[-1L]
            data.frame(cell = kept, burden = ifelse(kept %in% ref, 0.01, 0.5))
        }
    )
    sce <- rs_quiet(RunCNVInference(sce, gene_order = NULL, name = "cnv_unavailable"))
    sce <- rs_quiet(CallMalignantCells(sce, signature = sprintf("MAL%02d", 1:12),
        name = "mal4"))

    text <- rs_render(sce)
    cnv <- rs_section(text, "cnv", "cnv")
    expect_false(is.null(cnv))
    expect_true("- n_cells: 80" %in% cnv)
    expect_true("- n_cells_retained: 79" %in% cnv)
    expect_true("- n_cells_dropped: 1" %in% cnv)
    expect_true("- n_reference_cells: 40" %in% cnv)
    expect_true("- gene_order_source: caller-supplied" %in% cnv)
    expect_false(any(grepl("^- Status:", cnv)))

    un <- rs_section(text, "cnv", "cnv_unavailable")
    expect_true("- Status: unavailable" %in% un)
    expect_true("- n_issues: 1" %in% un)
    expect_false(any(grepl("n_cells_retained", un, fixed = TRUE)))

    rec <- rs_state(sce, "malignancy", "mal4")
    four <- rs_section(text, "malignancy", "mal4")
    expect_true("- cnv_id: cnv" %in% four)
    for (field in c("n_malignant", "n_likely_malignant", "n_undetermined",
                    "n_non_malignant", "n_cnv_positive", "n_signature_positive")) {
        expect_true(sprintf("- %s: %d", field, rec$summary[[field]]) %in% four,
            info = field)
    }
    expect_identical(sum(unlist(rec$summary[c("n_malignant", "n_likely_malignant",
        "n_undetermined", "n_non_malignant")])), 80L)
})

## --- aggregation and priority -----------------------------------------------

test_that("a SuperCell aggregation record is rendered with its metacell count", {
    skip_if_not_installed("SuperCell")
    set.seed(1)
    sce <- scuttle::mockSCE(ncells = 300, ngenes = 200)
    sce <- rs_quiet(sclet::NormalizeData(sce))
    sc <- rs_quiet(RunSuperCell(sce, gamma = 10))
    rec <- rs_state(sc, "aggregation", "supercell")
    expect_identical(rec$summary$n_metacells, 30L)

    text <- rs_render(sc)
    agg <- rs_section(text, "aggregation", "supercell")
    expect_true("- n_metacells: 30" %in% agg)
    expect_true("- parent_n_cells: 300" %in% agg)
    expect_true("- gamma: 10" %in% agg)
    expect_true("- mean_metacell_size: 10" %in% agg)
})

test_that("an Augur priority record is rendered from its AUC table", {
    skip_if_not_installed("Augur")
    set.seed(2)
    grid <- expand.grid(ct = c("a", "b"), cond = c("x", "y"), stringsAsFactors = FALSE)
    grid <- grid[rep(seq_len(nrow(grid)), each = 20L), , drop = FALSE]
    sce <- SingleCellExperiment::SingleCellExperiment(
        list(counts = matrix(rpois(100L * nrow(grid), 5), nrow = 100L)))
    sce$grp <- grid$ct
    sce$condition <- grid$cond
    sce <- rs_quiet(RunPerturbationPriority(sce, condition_col = "condition",
        group_col = "grp"))
    auc <- get_perturbation_priority(sce)$artifacts$AUC

    text <- rs_render(sce)
    pri <- rs_section(text, "priority", "augur")
    expect_false(is.null(pri))
    expect_true("- condition_col: condition" %in% pri)
    expect_true("- group_col: grp" %in% pri)
    expect_true("- n_groups_scored: 2" %in% pri)
    expect_true(sprintf("- max_auc: %s", format(signif(max(auc$auc), 4L))) %in% pri)
})
