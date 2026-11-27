suppressMessages(devtools::load_all("/home/wang/data/source/omics/sclet", quiet = TRUE))
set.seed(3)
sce <- scuttle::mockSCE(ncells = 200)
sce <- NormalizeData(sce); sce <- FindVariableFeatures(sce); sce <- RunPCA(sce)
reg <- AIDefaultExecutionRegistry(sce, include = "all")
p0 <- list(plan_id = "p0", task = "t", context_fingerprint = GetAnalysisLedger(sce)$fingerprint,
  actions = list(list(id = "s1", action = "run_integration", params = list(batch = "Treatment", method = "fastMNN"))))
cat("with object: valid", ValidateAIPlan(p0, object = sce, registry = reg)$valid, "\n")
v <- ValidateAIPlan(p0, object = NULL, registry = reg)
cat("object=NULL: valid", v$valid, " token minted:", !is.null(v$confirmation_token), "\n")
x <- tryCatch(ExecuteAIPlan(sce, p0, reg, validation = v, dry_run = FALSE, confirmation = v$confirmation_token),
  error = function(e) paste("ERR", conditionMessage(e)))
cat("execute on the real object:", if (is.character(x)) substr(x,1,160) else x$status, "\n")
