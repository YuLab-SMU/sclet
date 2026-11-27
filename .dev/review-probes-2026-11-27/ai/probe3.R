suppressMessages(devtools::load_all("/home/wang/data/source/omics/sclet", quiet = TRUE))
sce <- scuttle::mockSCE()
reg <- AIDefaultExecutionRegistry(sce, include = "all")
for (n in names(reg)) { d <- reg[[n]]
  p <- names(sclet_ai_planned_state_records(d, list()))
  u <- setdiff(d$allowed_state_types, c(p, "ai_evidence"))
  if (length(u)) cat(sprintf("%-34s allowed=%-40s promised=%s\n", n, paste(d$allowed_state_types, collapse=","), paste(p, collapse=",")))
}
# which state types do consumers read in prerequisites via planned$state_records?
