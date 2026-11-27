suppressMessages(devtools::load_all("/home/wang/data/source/omics/sclet", quiet = TRUE))
set.seed(3)
sce <- scuttle::mockSCE(ncells = 200)
sce$donor <- rep(paste0("d", 1:8), length.out = ncol(sce))
sce <- NormalizeData(sce); sce <- FindVariableFeatures(sce); sce <- RunPCA(sce)
reg <- AIDefaultExecutionRegistry(sce, include = "all")
mk <- function(acts) list(plan_id = paste0("p", sample(1e6,1)), task = "t",
  context_fingerprint = GetAnalysisLedger(sce)$fingerprint, actions = acts)
p0 <- mk(list(list(id = "s1", action = "run_integration", params = list(batch = "Treatment", method = "fastMNN"))))
v0 <- ValidateAIPlan(p0, object = sce, registry = reg)
cat("integration alone valid:", v0$valid, "\n")
p1 <- mk(list(
  list(id = "s1", action = "confirm_design", params = list(condition = "Cell_Cycle")),
  list(id = "s2", action = "run_integration", params = list(batch = "Treatment", method = "fastMNN"))))
v1 <- ValidateAIPlan(p1, object = sce, registry = reg)
cat("confirm Cell_Cycle as CONDITION, integrate on Treatment as batch -> valid:", v1$valid, paste(unlist(v1$errors), collapse=";"), "\n")
x <- tryCatch(ExecuteAIPlan(sce, p1, reg, validation = v1, dry_run = FALSE, confirmation = v1$confirmation_token),
  error = function(e) paste("ERR", conditionMessage(e)))
if (is.character(x)) cat(substr(x,1,200), "\n") else {
  cat("execution:", x$status, vapply(x$results, function(r) paste(r$action, r$status), ""), "\n")
  conf <- sclet_ai_find_design_confirmation(x$object, batch = "Treatment")
  cat("is Treatment confirmed as batch on the result object?", !is.null(conf), "\n")
}
# promised id vs real id for individual/specimen
d <- reg$confirm_design
cat("promised:", unlist(sclet_ai_planned_state_records(d, list(individual = "donor"))), "\n")
o <- ConfirmAIDesignSemantics(sce, design = list(subject = "donor"))
cat("actual:", names(sclet_get_state_records(o, "ai_design_confirmation")), "\n")
