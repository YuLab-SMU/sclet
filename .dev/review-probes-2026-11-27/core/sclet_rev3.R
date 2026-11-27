suppressMessages(devtools::load_all(".", quiet=TRUE))
set.seed(1)
sce <- scuttle::mockSCE(ncells=600, ngenes=300)
sce$sample <- paste0("s", rep(1:8, length.out=600))
sce$condition <- ifelse(sce$sample %in% paste0("s",1:4), "a", "b")
sce$ncells_cov <- as.numeric(table(sce$sample)[sce$sample]) + as.numeric(sub("s","",sce$sample))
sce <- NormalizeData(sce); sce <- RunPCA(sce, ncomponents=10)
res <- suppressWarnings(suppressMessages(RunMilo(sce, sample_col="sample", condition_col="condition", contrasts="b - a", k2=20, d2=10, d1=10, d3=10)))
obj <- res$sce
rec <- get_milo(obj)
cat("milo record top-level fields:", paste(names(rec), collapse=","), "\n")
st <- sclet:::sclet_get_state_record(obj, "milo")
cat("state record has contrasts_model anywhere?", "contrasts_model" %in% c(names(st), names(st$artifacts)), " design_df top-level in state?", "design_df" %in% names(st), "\n")
e1 <- RunSampleEmbedding(obj, normalization="log_cpm")
er <- get_sample_embedding(e1)
cat("embedding inputs:", paste(names(er$inputs), collapse=","), " -> records milo id?", any(grepl("milo", names(er$inputs))) , er$inputs$source, "\n")
# adjust misalignment: reversed rownames accepted silently
samples <- colnames(rec$artifacts$nhood_counts)
adj <- data.frame(n = tapply(sce$ncells_cov, sce$sample, `[`, 1)[samples]); rownames(adj) <- samples
adj_rev <- adj[rev(samples), , drop=FALSE]
a1 <- get_sample_embedding(RunSampleEmbedding(obj, normalization="log_cpm", adjust=adj))$artifacts$embedding$PC1
a2 <- tryCatch(get_sample_embedding(RunSampleEmbedding(obj, normalization="log_cpm", adjust=adj_rev))$artifacts$embedding$PC1, error=function(e) conditionMessage(e))
cat("adjust reversed-rownames accepted silently? ", is.numeric(a2), " max|PC1 diff| =", if (is.numeric(a2)) max(abs(abs(a1)-abs(a2))) else NA, "\n")
# stability relies on legacy slot
s1 <- suppressMessages(SampleEmbeddingStability(obj, milo=res$milo, seeds=1:2, normalization="log_cpm"))
cat("stability tested (legacy present):", get_sample_embedding_stability(s1)$params$tested, "\n")
noleg <- obj; md <- S4Vectors::metadata(noleg); md$sclet$analyses$milo <- NULL; S4Vectors::metadata(noleg) <- md
s2 <- suppressMessages(SampleEmbeddingStability(noleg, milo=res$milo, seeds=1:2, normalization="log_cpm", contrasts="b - a"))
cat("stability tested (no legacy slot, contrasts given explicitly):", get_sample_embedding_stability(s2)$params$tested, " n_significant:", paste(get_sample_embedding_stability(s2)$artifacts$runs$n_significant, collapse=","), "\n")
# two embeddings + trajectories, association by id
o <- RunSampleEmbedding(obj, normalization="log_cpm", name="embA")
o <- RunSampleEmbedding(o, normalization="chi_square", name="embB")
o <- tryCatch(RunSampleTrajectory(o, id="embA", n_clusters=2, name="trA"), error=function(e){cat("traj err:", conditionMessage(e), "\n"); NULL})
if (!is.null(o)) {
  o <- RunSampleTrajectory(o, id="embB", n_clusters=2, name="trB")
  ta <- get_sample_trajectory(o, id="trA")
  cat("get_sample_trajectory(id='trA')$embedding_id (top-level):", format(ta$embedding_id), " inputs$embedding_id:", ta$inputs$embedding_id, "\n")
  tn <- get_sample_trajectory(o)
  cat("active traj top-level fields from legacy merge:", paste(setdiff(names(tn), c("id","type","status","method","inputs","artifacts","params","summary","created_at")), collapse=","), "\n")
  cat("element='n_clusters' ->", get_sample_trajectory(o, element="n_clusters"), " (params & summary both have it)\n")
  cat("element='method' ->", get_sample_embedding(o, element="method"), " vs params$method:", get_sample_embedding(o)$params$method, "\n")
  cat("element='typo' ->", format(get_sample_embedding(o, element="embeding")), "\n")
}
cat("--- analyses slot vs records after two embeddings: legacy id =", sclet:::sclet_get_analysis(o %||% obj, "sample_embedding")$id, "; records:", paste(names(sclet:::sclet_get_state_records(o %||% obj, "sample_embedding")), collapse=","), "\n")
saveRDS(list(obj=obj, milo=res$milo, o=o), "/tmp/sclet_rev_milo.rds")
