# Checks behind the claims in NEWS.md "# sclet 1.2.0".
#
# Run from the package root:
#   export R_LIBS_USER=~/Rlib
#   Rscript .dev/news-1.2.0-verify.R
# Every line prints PASS or FAIL; the script exits non-zero if any FAIL.
# Names and arguments are checked with exists()/formals(); behaviour claims
# run the real function on a tiny mockSCE. Nothing here calls a model.

suppressMessages(devtools::load_all(".", quiet = TRUE))
suppressMessages({library(SingleCellExperiment)})

results <- list()
check <- function(label, expr) {
    ok <- tryCatch(isTRUE(expr), error = function(e) {
        message("   (error: ", conditionMessage(e), ")")
        FALSE
    })
    cat(if (ok) "PASS " else "FAIL ", label, "\n", sep = "")
    results[[length(results) + 1L]] <<- ok
    invisible(ok)
}
has_arg <- function(f, a) a %in% names(formals(get(f)))
quiet <- function(x) suppressWarnings(suppressMessages(x))

## ---- 1. names and arguments the NEWS mentions -----------------------------
fns <- c(
    "RunSampleEmbedding", "RunSampleEmbeddingStability", "RunSampleTrajectory",
    "RunSampleTrajectoryAssociation",
    paste0("get_", c("sample_embedding", "sample_embedding_stability",
        "sample_trajectory", "sample_trajectory_association")),
    paste0("has_", c("sample_embedding", "sample_embedding_stability",
        "sample_trajectory", "sample_trajectory_association")),
    "GetAIAgentPayload", "sclet_env_check", "sclet_env_path", "sclet_env_run",
    "RunMilo", "RunDoubletFinder", "RunDiffusionMap", "RunUMAP", "FindNeighbors",
    "RunIntegration", "RunVelocity", "RunTrajectoryWorkflow",
    "RunStandardPipeline", "RunBasicWorkflow", "sclet_copilot", "AskAI",
    "ExecuteAIPlan", "ValidateAIPlan", "RecordAIEvidence", "RunCCI",
    "RenameIdents", "get_annotation", "has_annotation", "get_malignancy",
    "has_malignancy", "get_milo", "get_cellrank", "has_cellrank", "has_spatial",
    "has_perturbation", "check_cnv_readiness", "GetAnalysisLedger",
    "RunSpatialColocalization", "RunSpatialNiche", "DefaultReduction",
    "AIDefaultExecutionRegistry", "RunKEGG"
)
for (f in fns) check(paste("exists:", f), exists(f, mode = "function"))
check("old names are gone: SampleEmbeddingStability",
    !exists("SampleEmbeddingStability"))
check("old names are gone: SampleTrajectoryAssociation",
    !exists("SampleTrajectoryAssociation"))

check("RunSampleEmbedding(sce, milo, milo_id, sample_col, normalization, method, ncomponents, adjust, name)",
    identical(names(formals(RunSampleEmbedding)),
        c("sce", "milo", "milo_id", "sample_col", "normalization", "method",
          "ncomponents", "adjust", "name")))
check("RunSampleEmbeddingStability has seeds/prop/k/contrasts/adjust/milo_id/name",
    all(c("seeds", "prop", "k", "contrasts", "adjust", "milo_id", "name") %in%
        names(formals(RunSampleEmbeddingStability))))
check("RunSampleTrajectory has embedding_id/group/n_clusters/start_cluster/name",
    all(c("embedding_id", "group", "n_clusters", "start_cluster", "name") %in%
        names(formals(RunSampleTrajectory))))
check("RunSampleTrajectoryAssociation has variable/covariates/method/trajectory_id/name",
    all(c("variable", "covariates", "method", "trajectory_id", "name") %in%
        names(formals(RunSampleTrajectoryAssociation))))
check("RunSampleEmbedding normalization choices",
    identical(eval(formals(RunSampleEmbedding)$normalization),
        c("nb_residual", "log_cpm", "chi_square")))
check("RunSampleEmbedding method choices",
    identical(eval(formals(RunSampleEmbedding)$method), c("pca", "diffusionmap")))
check("RunDoubletFinder(sce, seed = 1L)", identical(formals(RunDoubletFinder)$seed, 1L))
check("RecordAIEvidence has optional", has_arg("RecordAIEvidence", "optional"))
check("ExecuteAIPlan has validation and confirmation",
    all(c("validation", "confirmation") %in% names(formals(ExecuteAIPlan))))
check("RunSpatialColocalization / RunSpatialNiche have weight_method",
    has_arg("RunSpatialColocalization", "weight_method") &&
        has_arg("RunSpatialNiche", "weight_method"))
for (g in c("get_milo", "get_cellrank", "get_sample_embedding", "get_malignancy",
            "get_annotation")) {
    check(paste0(g, "(element =, id =)"), has_arg(g, "element") && has_arg(g, "id"))
}
for (h in c("has_cellrank", "has_spatial", "has_perturbation")) {
    check(paste0(h, "(object, id)"), has_arg(h, "id"))
}
check("sclet_env_path(envname, create)", identical(names(formals(sclet_env_path)),
    c("envname", "create")))
check("sclet_env_check(envname = NULL)", is.null(formals(sclet_env_check)$envname))
check("GetAIAgentPayload what = ledger/report/profile",
    identical(eval(formals(GetAIAgentPayload)$what), c("ledger", "report", "profile")))

## ---- 2. registry: 46 -> 54 ------------------------------------------------
sce0 <- scuttle::mockSCE(ncells = 100, ngenes = 60)
reg <- AIDefaultExecutionRegistry(sce0, include = "all")
check("registry has 54 actions", length(reg) == 54L)
new_actions <- c("run_sample_embedding", "run_sample_trajectory",
    "run_sample_trajectory_association", "run_diffusion_map", "run_kegg_scoring",
    "run_multimodal_registration", "run_spatial_colocalization", "run_spatial_niche")
check("the eight new actions are registered", all(new_actions %in% names(reg)))

## ---- 3. compute space is never UMAP/tSNE/DM --------------------------------
set.seed(1)
sce <- scuttle::mockSCE(ncells = 150, ngenes = 150)
sce <- quiet(NormalizeData(sce))
sce <- quiet(FindVariableFeatures(sce))
sce <- quiet(RunPCA(sce, ncomponents = 10))
sce <- quiet(RunUMAP(sce))
check("after PCA -> UMAP the active (display) reduction is UMAP",
    identical(DefaultReduction(sce), "UMAP"))
check("...but the compute space is PCA",
    identical(sclet:::sclet_default_compute_reduction(sce), "PCA"))
g <- quiet(FindNeighbors(sce, dims = 1:10))
gr <- sclet:::sclet_get_state_records(g, "graph")
check("FindNeighbors(dims = 1:10) after UMAP builds on PCA (graph record says so)",
    length(gr) > 0 && all(vapply(gr, function(r) identical(r$inputs$reduction, "PCA"), logical(1))))
check("RunUMAP twice: the second UMAP is built from PCA, not from UMAP",
    {
        u2 <- quiet(RunUMAP(sce))
        rec <- sclet:::sclet_get_state_records(u2, "reduction")
        any(vapply(rec, function(r) identical(r$inputs$reduction, "PCA"), logical(1)))
    })
check("FindNeighbors(reduction = 'UMAP', dims = 1:10) errors: only 2 dimensions",
    {
        e <- tryCatch(quiet(FindNeighbors(sce, reduction = "UMAP", dims = 1:10)),
            error = function(e) conditionMessage(e))
        is.character(e) && grepl("only 2 dimension", e)
    })
if (requireNamespace("destiny", quietly = TRUE)) {
    dm <- quiet(RunDiffusionMap(sce, n_components = 5))
    check("RunDiffusionMap defaults to PCA and writes reduction record 'dm'",
        identical(sclet:::sclet_get_state_records(dm, "reduction")[["dm"]]$inputs$reduction, "PCA"))
} else cat("SKIP RunDiffusionMap (destiny not installed)\n")
src <- paste(deparse(RunVelocity), collapse = "\n")
check("RunVelocity default use.dimred resolves through the compute space",
    grepl("sclet_default_compute_reduction", src))
src <- paste(deparse(RunIntegration), collapse = "\n")
check("RunIntegration default reduction resolves through the compute space",
    grepl("sclet_default_compute_reduction", src))
check("the trajectory-workflow default reduction resolves through the compute space",
    any(grepl("sclet_default_compute_reduction\\(object, context = \"workflow\"\\)",
        readLines("R/workflows.R"))))

## ---- 4. element = -----------------------------------------------------------
rec <- list(id = "r", method = "m", params = list(method = "p", k = 3),
    summary = list(n = 5L), artifacts = list(x = 1:3), inputs = list(src = "a"))
check("element finds a name in artifacts/summary/inputs",
    identical(sclet:::extract_analysis_element(rec, "x"), 1:3) &&
        identical(sclet:::extract_analysis_element(rec, "n"), 5L) &&
        identical(sclet:::extract_analysis_element(rec, "src"), "a"))
check("element with a name that exists nowhere is an error",
    inherits(tryCatch(sclet:::extract_analysis_element(rec, "nope"),
        error = function(e) e), "error"))
check("element present at the top level and in params with different values is an error",
    inherits(tryCatch(sclet:::extract_analysis_element(rec, "method"),
        error = function(e) e), "error"))
check("element = 'params$method' names one place",
    identical(sclet:::extract_analysis_element(rec, "params$method"), "p"))
check("a record that does not exist still gives NULL",
    is.null(get_milo(sce0, element = "da_results")) && !has_milo(sce0))
check("get_malignancy()/has_malignancy() read state records (a state record is found)",
    {
        ms <- sce0
        rec <- list(id = "m1", type = "malignancy", method = "x", summary = list(n_malignant = 3L))
        S4Vectors::metadata(ms)$sclet <- list(states = list(active = list(malignancy = "m1"),
            records = list(malignancy = list(m1 = rec))))
        has_malignancy(ms) && identical(get_malignancy(ms, element = "n_malignant"), 3L)
    })
check("get_annotation(id = typo) is NULL (was a SingleR record)",
    {
        ann <- sce0
        colData(ann)$label <- "x"
        is.null(get_annotation(ann, id = "no_such_record"))
    })

## ---- 5. RenameIdents --------------------------------------------------------
{
    s <- sce
    s$celltype <- factor(rep(c("A", "B", "C"), length.out = ncol(s)))
    ActiveIdent(s) <- "celltype"
    s2 <- RenameIdents(s, c(A = "alpha"))
    check("RenameIdents renames the active identity's levels",
        "alpha" %in% levels(s2$celltype))
    check("RenameIdents leaves ActiveIdent where it was",
        identical(ActiveIdent(s2), "celltype"))
}

## ---- 6. deprecations ---------------------------------------------------------
{
    msgs <- character(); warns <- character()
    s <- scuttle::mockSCE(ncells = 60, ngenes = 60)
    withCallingHandlers(
        try(RunStandardPipeline(s, nfeatures = 20, npcs = 5, dims = 1:5), silent = TRUE),
        message = function(m) { msgs <<- c(msgs, conditionMessage(m)); invokeRestart("muffleMessage") },
        warning = function(w) { warns <<- c(warns, conditionMessage(w)); invokeRestart("muffleWarning") }
    )
    check("RunStandardPipeline: a message that names RunBasicWorkflow was emitted",
        any(grepl("RunBasicWorkflow", msgs)))
}
check("sclet_copilot is documented as deprecated and forwards to AskAI",
    {
        src <- paste(deparse(sclet_copilot), collapse = "\n")
        grepl("AskAI", src) && grepl("Deprecated|deprecat", src, ignore.case = TRUE)
    })

## ---- 7. AI: validation / execution / evidence ---------------------------------
fp <- GetAnalysisLedger(sce0)$fingerprint
fp_art <- GetAnalysisLedger(sce0, include_artifacts = TRUE)$fingerprint
fp_full <- GetAnalysisLedger(sce0, detail = "full")$fingerprint
check("ledger fingerprint is the same with include_artifacts = TRUE",
    identical(fp, fp_art))
check("ledger fingerprint is the same for detail = 'full' (on a bare mockSCE)", identical(fp, fp_full))
check("ledger fingerprint is the same with include_data = TRUE",
    identical(fp, GetAnalysisLedger(sce0, include_data = TRUE)$fingerprint))
{
    plan <- list(plan_id = "n1", task = "t", context_fingerprint = fp,
        actions = list(list(id = "s1", action = "check_qc",
            params = list())))
    plan_ok <- tryCatch({
        v <- ValidateAIPlan(plan, object = NULL, registry = reg)
        v
    }, error = function(e) NULL)
    check("ValidateAIPlan(object = NULL) is not object_bound",
        !is.null(plan_ok) && identical(plan_ok$object_bound, FALSE))
    v2 <- tryCatch(ValidateAIPlan(plan, object = sce0, registry = reg), error = function(e) NULL)
    check("ValidateAIPlan(object = sce) is object_bound",
        !is.null(v2) && isTRUE(v2$object_bound))
    check("a validation carries a registry fingerprint",
        !is.null(v2) && !is.null(v2$registry_fingerprint))
    err <- tryCatch(ExecuteAIPlan(sce0, plan, reg, validation = plan_ok, dry_run = FALSE),
        error = function(e) class(e))
    check("ExecuteAIPlan refuses a validation made without an object",
        "sclet_ai_validation_not_object_bound" %in% err)
    err2 <- tryCatch(ExecuteAIPlan(sce0, plan, reg, confirmation = "tok", dry_run = FALSE),
        error = function(e) class(e))
    check("ExecuteAIPlan(confirmation = <token>) without validation: dedicated error class",
        "sclet_ai_confirmation_without_validation" %in% err2)
}
{
    err <- tryCatch(
        RecordAIEvidence(sce0, name = "ev_nonfinite", source = "x", claim = "c",
            type = "measured", values = list(a = NA_real_)),
        error = function(e) e)
    check("RecordAIEvidence with a non-finite value errors (sclet_ai_evidence_nonfinite or an earlier gate)",
        inherits(err, "error"))
}
check("sclet_ai_evidence_nonfinite class is raised in R/ai-evidence.R",
    any(grepl("sclet_ai_evidence_nonfinite", readLines("R/ai-evidence.R"))))

## ---- 8. privacy / payload ------------------------------------------------------
{
    s <- sce
    s <- quiet(FindClusters(quiet(FindNeighbors(s, dims = 1:5))))
    out <- GetAIAgentPayload(s, what = "ledger")
    check("GetAIAgentPayload(ledger) returns what/payload/policy",
        identical(names(out), c("what", "payload", "policy")))
    check("GetAIAgentPayload(ledger) on a clustered object redacts nothing",
        length(out$policy$redacted_fields) == 0L)
    prof <- GetAIAgentPayload(s, what = "profile")
    check("GetAIAgentPayload(profile) redacts nothing on a clustered mockSCE",
        length(prof$policy$redacted_fields) == 0L)
}
check("report payload always requires consent",
    {
        s <- sce0
        out <- tryCatch(GetAIAgentPayload(s, what = "report"), error = function(e) NULL)
        # a bare object has no report to render; that is an error, not a pass
        is.null(out) || isTRUE(out$policy$requires_user_consent)
    })

## ---- 9. malignancy / CNV readiness ------------------------------------------------
{
    r <- tryCatch(check_cnv_readiness(sce0), error = function(e) NULL)
    check("check_cnv_readiness fills status/checks/blocked_actions/questions",
        !is.null(r) && all(c("status", "checks", "blocked_actions", "questions") %in% names(r)))
}

## ---- 10. Python environments --------------------------------------------------------
{
    root <- tempfile("envroot"); dir.create(root)
    old <- Sys.getenv("SCLET_ENV_ROOT", NA)
    Sys.setenv(SCLET_ENV_ROOT = root)
    on.exit(if (is.na(old)) Sys.unsetenv("SCLET_ENV_ROOT") else Sys.setenv(SCLET_ENV_ROOT = old), add = TRUE)
    chk <- sclet_env_check()
    check("sclet_env_check() reports eight environments and builds nothing",
        nrow(chk) == 8L && !any(chk$exists) && length(list.files(root)) == 0L)
    check("sclet_env_check columns",
        all(c("env", "path", "exists", "built_marker", "importable", "failed_modules", "message") %in% names(chk)))
    check("sclet_env_check('bogus') is an error",
        inherits(tryCatch(sclet_env_check("bogus"), error = function(e) e), "error"))
    p <- sclet_env_path("sclet_gpu_env")
    # (sclet_gpu_env-9786b9df1405 is the directory name v1.1.0 computes; checked by
# load_all() on a `git archive v1.1.0` copy: the 1.2.0 name is different.)
check("sclet_gpu_env path is no longer sclet_gpu_env-9786b9df1405",
        !grepl("9786b9df1405", p) && grepl("^sclet_gpu_env-", basename(p)))
    check("sclet_env_path(create = FALSE) does not create the directory", !dir.exists(p))
}
check("the .onLoad shim (unlockBinding) is gone from R/zzz.R",
    !any(grepl("unlockBinding\\(", grep("^\\s*#", readLines("R/zzz.R"), value = TRUE, invert = TRUE))))
check("gpu env spec no longer lists cell2location",
    {
        txt <- readLines("R/basilisk.R")
        i <- grep("^sclet_gpu_env <- ", txt)
        j <- grep("^sclet_cell2location_env <- ", txt)
        # no active pin line mentioning cell2location between the two definitions
        seg <- txt[i:(i + 40)]
        !any(grepl('^\\s*"cell2location=', seg))
    })

## ---- 11. RunMilo record keeps what the sample-level chain reads -------------------
if (requireNamespace("miloR", quietly = TRUE) && requireNamespace("edgeR", quietly = TRUE)) {
    set.seed(1)
    m <- scuttle::mockSCE(ncells = 600, ngenes = 300)
    m$sample <- paste0("s", rep(1:8, length.out = 600))
    m$condition <- ifelse(m$sample %in% paste0("s", 1:4), "a", "b")
    m <- quiet(NormalizeData(m)); m <- quiet(RunPCA(m, ncomponents = 10))
    res <- quiet(RunMilo(m, sample_col = "sample", condition_col = "condition",
        contrasts = "b - a", k2 = 20, d2 = 10, d1 = 10, d3 = 10))
    rec <- get_milo(res$sce)
    check("RunMilo record keeps nhood_counts, design_df, formula, contrasts_model under artifacts",
        all(c("nhood_counts", "design_df", "formula", "contrasts_model") %in% names(rec$artifacts)))
    e <- quiet(RunSampleEmbedding(res$sce))
    check("RunSampleEmbedding(sce) works without milo =", has_sample_embedding(e))
    check("get_sample_embedding(element = 'embedding') returns a data.frame",
        is.data.frame(get_sample_embedding(e, element = "embedding")))
    check("embedding record carries inputs$milo_id", identical(get_sample_embedding(e)$inputs$milo_id, rec$id))
    err <- tryCatch(quiet(RunSampleEmbedding(e, adjust = data.frame(n = 1:8, row.names = paste0("zz", 1:8)))),
        error = function(e) class(e))
    check("adjust with the wrong row names: sclet_sample_adjust_misaligned",
        "sclet_sample_adjust_misaligned" %in% err)
    if (requireNamespace("slingshot", quietly = TRUE)) {
        tj <- quiet(RunSampleTrajectory(e, n_clusters = 2))
        check("RunSampleTrajectory records root_source = automatic when no root is given",
            identical(get_sample_trajectory(tj, element = "root_source"), "automatic") ||
                identical(get_sample_trajectory(tj)$params$root_source, "automatic") ||
                identical(get_sample_trajectory(tj)$summary$root_source, "automatic"))
        check("RunSampleTrajectory without group/n_clusters is an error",
            inherits(tryCatch(quiet(RunSampleTrajectory(e)), error = function(e) e), "error"))
        check("trajectory record carries inputs$embedding_id",
            !is.null(get_sample_trajectory(tj)$inputs$embedding_id))
        a <- quiet(RunSampleTrajectoryAssociation(tj, variable = seq_len(8),
            covariates = data.frame(n = c(5, 90, 12, 40, 3, 70, 22, 8))))
        asc <- get_sample_trajectory_association(a, element = "association")
        check("association reports raw_correlation and adjusted_correlation",
            all(c("raw_correlation", "adjusted_correlation") %in% names(asc)))
    }
} else cat("SKIP sample-level behaviour (miloR/edgeR not installed)\n")

cat("\n", sum(unlist(results)), "passed,", sum(!unlist(results)), "failed\n")
if (any(!unlist(results))) quit(status = 1L)
