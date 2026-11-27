suppressMessages(devtools::load_all("/home/wang/data/source/omics/sclet", quiet = TRUE))
ns <- asNamespace("sclet")
for (f in c("ValidateAIPlan","ExecuteAIPlan","AIPlanAnalysis","RunAIAnalysis","sclet_ai_sanitize_context")) {
  sr <- attr(get(f, ns), "srcref"); cat(f, if (!is.null(sr)) sr[3]-sr[1]+1 else NA, "lines\n") }
