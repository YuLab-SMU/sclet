suppressMessages(devtools::load_all("/home/wang/data/source/omics/sclet", quiet = TRUE))
set.seed(1)
sce <- scuttle::mockSCE()
reg <- AIDefaultExecutionRegistry(sce, include = "all")
cat("registry size:", length(reg), "\n")

## F5: clustering leak via contrast_levels
s <- NormalizeData(sce); s <- RunPCA(s); s <- FindNeighbors(s, dims = 1:10); s <- FindClusters(s, resolution = 1)
cl <- sclet_ai_build_contrast_levels(s)
cat("contrast columns:", vapply(cl$columns, `[[`, "", "column"), " withheld:", cl$withheld, "\n")
# coarser annotation derived from clusters (merges clusters 1+2) -> a result, not a design
lab <- as.character(colData(s)$label)
s$cell_type <- ifelse(lab %in% c("1","2"), "T_CELL_SECRET", "B_CELL_SECRET")
cl2 <- sclet_ai_build_contrast_levels(s)
cat("after coarse annotation:", vapply(cl2$columns, function(e) paste(e$column, paste(e$levels, collapse="|")), ""), "\n")
ctx <- sclet_ai_context(s)
san <- sclet_ai_sanitize_context(ctx, object = s)
cat("annotation labels in sanitized payload:", grepl("T_CELL_SECRET", paste(deparse(san), collapse="")), "\n")

## F5b: is a DE contrast naming cluster labels still accepted?
plan <- list(plan_id = "p_de", task = "de", context_fingerprint = GetAnalysisLedger(s)$fingerprint,
  actions = list(list(id = "s1", action = "run_de_test", params = list(group = "label", ident.1 = "1", ident.2 = "2"))))
v <- ValidateAIPlan(plan, object = s, registry = AIDefaultExecutionRegistry(s, include = "all"))
cat("DE on label 1 vs 2 valid:", v$valid, paste(unlist(v$errors), collapse=" ; "), "\n")

## F4: fingerprint vs permuted cells
B <- s[, sample(ncol(s))]
cat("fingerprint A == permuted B:", identical(GetAnalysisLedger(s)$fingerprint, GetAnalysisLedger(B)$fingerprint), "\n")
B2 <- s; assay(B2, "counts", withDimnames = FALSE) <- unname(counts(B2)[, sample(ncol(B2))])
cat("fingerprint A == counts-shuffled:", identical(GetAnalysisLedger(s)$fingerprint, GetAnalysisLedger(B2)$fingerprint), "\n")

## F2 residual: read-only plan validated with object=NULL runs on any object without prerequisites
ro <- names(Filter(function(d) !isTRUE(d$requires_confirmation) && !isTRUE(d$mutates_object), reg))
cat("read-only actions:", length(ro), paste(head(ro, 8), collapse=","), "\n")

## F8: execution failure -> continue_blocked?
fns <- body(RunAIAnalysis)
cat("RunAIAnalysis sets continue_blocked on execution failure:",
    any(grepl("execution\\$status.*continue_blocked|continue_blocked.*failed", deparse(fns))), "\n")

## Registry fingerprint ignores prerequisites
reg2 <- reg
reg2$normalize_data$prerequisites <- function(object, params) TRUE
reg2$run_milo$prerequisites <- function(object, params) TRUE
cat("registry fp unchanged after removing run_milo gate:",
    identical(sclet_ai_registry_fingerprint(reg), sclet_ai_registry_fingerprint(reg2)), "\n")
reg3 <- reg; reg3$run_milo$allowed_state_types <- character(); reg3$run_milo$output_schema <- list()
cat("registry fp unchanged after dropping output/state contract:",
    identical(sclet_ai_registry_fingerprint(reg), sclet_ai_registry_fingerprint(reg3)), "\n")
