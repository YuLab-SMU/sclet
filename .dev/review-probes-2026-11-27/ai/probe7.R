suppressMessages(devtools::load_all("/home/wang/data/source/omics/sclet", quiet = TRUE))
sce <- scuttle::mockSCE(ncells = 30, ngenes = 50)
seen <- NULL
testthat::with_mocked_bindings(
  sclet_ai_call = function(...) { a <- list(...); seen <<- a; list(answer = "ok") },
  { sclet_copilot(sce, "QUESTION_SENTINEL_42"); AskAI(sce, "QUESTION_SENTINEL_43") },
  .package = "sclet")
cat("AskAI prompt has question:", grepl("SENTINEL_43", seen$system_prompt), "\n")
testthat::with_mocked_bindings(
  sclet_ai_call = function(...) { seen <<- list(...); list(answer = "ok") },
  sclet_copilot(sce, "QUESTION_SENTINEL_42"), .package = "sclet")
cat("sclet_copilot passes question anywhere:", grepl("SENTINEL_42", paste(deparse(seen), collapse = "")), "\n")
