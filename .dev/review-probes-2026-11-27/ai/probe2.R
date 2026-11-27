suppressMessages(devtools::load_all("/home/wang/data/source/omics/sclet", quiet = TRUE))
sce <- scuttle::mockSCE()
reg <- AIDefaultExecutionRegistry(sce, include = "all")
rows <- lapply(names(reg), function(n) {
  d <- reg[[n]]
  p <- names(sclet_ai_planned_state_records(d, list()))
  data.frame(action = n, allowed = paste(d$allowed_state_types, collapse = ","),
             promised = paste(p, collapse = ","),
             unpromised = paste(setdiff(d$allowed_state_types, p), collapse = ","),
             planner_visible = isTRUE(d$planner_visible),
             mutates = isTRUE(d$mutates_object), stringsAsFactors = FALSE)
})
df <- do.call(rbind, rows)
cat("actions declaring state types:", sum(nzchar(df$allowed)), "\n")
cat("of which declare a type with no planned promise:", sum(nzchar(df$unpromised)), "\n")
print(df[nzchar(df$unpromised), c("action", "allowed", "promised", "unpromised")], row.names = FALSE)

## Goal map & remedies & skills coverage (completeness)
gm <- names(sclet_ai_goal_action_map())
cat("\ngoal map covers", length(intersect(gm, names(reg))), "of", length(reg), "\n")
vis <- names(Filter(function(d) isTRUE(d$planner_visible), reg))
cat("planner-visible:", length(vis), " visible but not in goal map:", paste(setdiff(vis, gm), collapse = ","), "\n")
sk <- paste(unlist(lapply(list.files("/home/wang/data/source/omics/sclet/inst/skills", recursive = TRUE, full.names = TRUE, pattern = "md$"), readLines)), collapse = "\n")
inskill <- names(reg)[vapply(names(reg), function(n) grepl(paste0("\\b", n, "\\b"), sk, perl = TRUE), TRUE)]
cat("in any skill:", length(inskill), " missing:", paste(setdiff(names(reg), inskill), collapse = ","), "\n")

## Privacy: name-driven classification
for (nm in c("n_pathways", "pathway_count", "n_sets", "levels", "donor_n", "n_donors", "subject_count", "median_umi", "noted_fraction", "n_donors_ok", "denoted", "annotated_fraction", "n_profiles", "filepath_n", "annotation", "cell_type"))
  cat(sprintf("%-16s -> %s\n", nm, tryCatch(sclet_ai_payload_field_kind(nm, paste0("evidence.values.", nm)), error = function(e) paste("ERR", conditionMessage(e)))))
