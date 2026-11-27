suppressMessages(devtools::load_all("/home/wang/data/source/omics/sclet", quiet = TRUE))
reg <- names(AIDefaultExecutionRegistry(scuttle::mockSCE(), include = "all"))
fs <- list.files("/home/wang/data/source/omics/sclet/R", pattern = "^ai-.*\\.R$", full.names = TRUE)
fs <- fs[!grepl("ai-registry-", fs)]
res <- sapply(fs, function(f) { t <- paste(readLines(f), collapse = "\n"); sum(vapply(reg, function(a) grepl(paste0("[\"`]", a, "[\"`]|\\b", a, " *="), t, perl = TRUE), TRUE)) })
res <- sort(res[res > 0], decreasing = TRUE); names(res) <- basename(names(res)); print(res)
