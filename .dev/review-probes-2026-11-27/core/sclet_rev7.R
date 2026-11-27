suppressMessages(devtools::load_all(".", quiet=TRUE))
set.seed(1); sce <- scuttle::mockSCE(ncells=200, ngenes=300); sce$batch <- rep(c("b1","b2"),100)
sce <- NormalizeData(sce); sce <- FindVariableFeatures(sce, nfeatures=100); sce <- RunPCA(sce, ncomponents=10); sce <- RunUMAP(sce)
cat("DefaultReduction after RunUMAP:", DefaultReduction(sce), "\n")
r <- tryCatch({x <- FindNeighbors(sce, dims=1:10); "ran"}, error=function(e) paste("ERROR:", conditionMessage(e)))
cat("FindNeighbors(sce, dims=1:10) after RunUMAP ->", r, "\n")
x <- FindNeighbors(sce, dims=1:2); cat("FindNeighbors(dims=1:2) graph params reduction:", format(get_graph(x)$params$reduction), "\n")
if (requireNamespace("harmony", quietly=TRUE)) {
  h <- tryCatch(suppressMessages(suppressWarnings(RunIntegration(sce, method="Harmony", batch="batch"))), error=function(e) conditionMessage(e))
  if (is.character(h)) cat("Harmony:", h, "\n") else cat("RunIntegration(Harmony) after RunUMAP: HARMONY ncol =", ncol(SingleCellExperiment::reducedDim(h, "HARMONY")), "(PCA had 10)\n")
}
