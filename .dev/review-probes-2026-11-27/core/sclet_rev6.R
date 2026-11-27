suppressMessages(devtools::load_all(".", quiet=TRUE))
set.seed(1); sce <- scuttle::mockSCE(ncells=60, ngenes=100)
sce <- NormalizeData(sce); sce <- RunPCA(sce, ncomponents=5); sce <- FindNeighbors(sce, dims=1:5); sce <- FindClusters(sce, resolution=1)
cat("after FindClusters ActiveIdent:", ActiveIdent(sce), " levels:", levels(Idents(sce)), "\n")
sce$celltype <- factor(rep(c("T","B"), 30))
ActiveIdent(sce) <- "celltype"
r <- RenameIdents(sce, c(T = "Tcell", B = "Bcell"))
cat("after ActiveIdent<-'celltype' + RenameIdents(T->Tcell): Idents levels:", levels(Idents(r)), "; colLabels levels:", head(levels(SingleCellExperiment::colLabels(r))), "\n")
s2 <- sce; SingleCellExperiment::colLabels(s2) <- NULL
cat("colLabels NULL but ActiveIdent set ->", tryCatch({RenameIdents(s2, c(T="x")); "ok"}, error=function(e) conditionMessage(e)), "\n")
cat("DefaultReduction on object with PCA+UMAP and no state:"); s3 <- scuttle::mockSCE(ncells=60, ngenes=100); SingleCellExperiment::reducedDim(s3,"PCA") <- matrix(rnorm(600),60); SingleCellExperiment::reducedDim(s3,"UMAP") <- matrix(rnorm(120),60); cat(DefaultReduction(s3), "\n")
cat("ActiveIdent(sce) after set:", ActiveIdent(sce), " ActiveIdent(r):", ActiveIdent(r), "\n")
