#!/usr/bin/env Rscript

# What an external agent does, end to end, on a real object.
#
# This is the skeleton of the article demo: the agent is the planner, sclet is
# the authority. Nothing here needs a provider key -- the "model" is the JSON
# files in this script, written the way an agent would write them.
#
#   Rscript .dev/agent-loop-smoke.R
#
# The four pieces it exercises are the ones added in 1.2.3 because an external
# agent needed them: skills as files, a registry payload to plan against, a plan
# as JSON, and the previous round handed back as one object.

suppressMessages(devtools::load_all(".", quiet = TRUE))

step <- function(label) cat("\n== ", label, "\n", sep = "")

# ---------------------------------------------------------------- 0. the object
set.seed(42)
sce <- scuttle::mockSCE(ncells = 200, ngenes = 500)
sce <- scuttle::logNormCounts(sce)
step("0. object")
cat("cells:", ncol(sce), " genes:", nrow(sce), "\n")

# ------------------------------------------------------------- 1. the skills
step("1. the agent receives the skills")
skill_dir <- file.path(tempdir(), "agent-skills")
written <- suppressMessages(WriteAISkills(skill_dir, overwrite = TRUE))
cat("written:", length(written), "files in", skill_dir, "\n")
cat("the driver skill is", file.size(file.path(skill_dir, "sclet-driver", "SKILL.md")),
    "bytes\n")

# ------------------------------------------------------------ 2. what can run
step("2. what can run on THIS object")
registry_payload <- GetAIAgentPayload(sce, what = "registry")$payload
cat("actions:", registry_payload$n_actions, "\n")
cat("fingerprint:", registry_payload$fingerprint, "\n")
pca_names <- registry_payload$actions[[
    which(vapply(registry_payload$actions, function(a) a$action, "") == "run_pca")]]
cat("run_pca takes:", paste(pca_names$params, collapse = ", "), "\n")

# ----------------------------------------------------- 3. a plan written as JSON
# This is what the agent emits: no R types, a string reference, only the fields
# it cares about.
step("3. the agent writes a plan as JSON")
plan_json <- sprintf('{
  "task": "pbmc_markers",
  "context_fingerprint": "%s",
  "rationale": "normalise, find variable genes, PCA, cluster, markers",
  "actions": [
    {"id": "s1", "action": "normalize_data"},
    {"id": "s2", "action": "find_variable_features", "params": {"nfeatures": 200},
     "depends_on": "s1"},
    {"id": "s3", "action": "scale_data", "depends_on": "s2"},
    {"id": "s4", "action": "run_pca", "params": {"ncomponents": 20}, "depends_on": "s3"},
    {"id": "s5", "action": "find_neighbors", "params": {"dims": [1, 2, 3, 4, 5, 6, 7, 8, 9, 10],
     "reduction": "${s4.output.reduction}"}, "depends_on": "s4"},
    {"id": "s6", "action": "find_clusters", "params": {"resolution": 0.8}, "depends_on": "s5"},
    {"id": "s7", "action": "run_de_test", "params": {"name": "markers"}, "depends_on": "s6"}
  ]
}', registry_payload$fingerprint)
plan_path <- file.path(tempdir(), "plan-round1.json")
writeLines(plan_json, plan_path)
cat("plan file:", plan_path, "\n")

# --------------------------------------------------------------- 4. validate
step("4. the engine validates it")
plan <- ReadAIPlan(plan_path)
reg <- AIDefaultExecutionRegistry(sce, include = "all")
validation <- ValidateAIPlan(plan, object = sce, registry = reg, strict = FALSE)
cat("valid:", isTRUE(validation$valid), "\n")
if (!isTRUE(validation$valid)) {
    cat("errors:", paste(unlist(validation$errors), collapse = " | "), "\n")
    quit(status = 1)
}

# ---------------------------------------------------------------- 5. execute
step("5. the engine executes it")
executed <- ExecuteAIPlan(sce, plan, reg, validation = validation,
    dry_run = FALSE, confirmation = validation$confirmation_token)
cat("status:", executed$status, "\n")
for (r in executed$results) {
    cat(sprintf("  %-3s %-24s %s\n", r$id, r$action, r$status))
}
object <- executed$object
cat("reductions:", paste(SingleCellExperiment::reducedDimNames(object), collapse = ", "), "\n")
cat("clusters:", length(unique(object$label)), "\n")

# A round is not over when the plan is executed: the round itself is recorded,
# and that record is what the next round reads. Skipping this is why an agent
# that only calls ExecuteAIPlan() sees `first_round` for ever.
# A round is not over when the plan is executed: CloseAIRound() writes the
# round's own record (the one the next round reads) and renders the report.
# Asking for it after only ExecuteAIPlan() is why `previous_round` below would
# otherwise say first_round for ever.
closed <- CloseAIRound(object, plan, executed,
    answer = paste0("normalised, clustered into ", length(unique(object$label)),
        " groups and tested markers; the marker table is in the `markers` record"),
    findings = list(list(
        id = "f1",
        statement = "the object now carries a clustering and a marker table",
        claim_level = "observed",
        evidence_ids = character()
    )))
object <- closed$object
cat("round recorded:", closed$report_id, "\n")

# ----------------------------------------------------------- 6. the round back
step("6. the next round asks what happened (one payload, two records)")
round_payload <- GetAIAgentPayload(object, what = "previous_round")$payload
cat("status:", round_payload$status, "\n")
prev <- round_payload$previous_round
cat("report:", prev$report_id, "\n")
cat("execution:", prev$execution_id, "\n")
cat("warnings:", prev$n_warnings, "\n")

# ------------------------------------------- 7. round two, written and executed
step("7. round two, planned against the new state")
round2 <- sprintf('{
  "task": "annotation",
  "context_fingerprint": "%s",
  "actions": [
    {"id": "t1", "action": "run_umap", "params": {"dims": [1, 2, 3, 4, 5]}}
  ]
}', GetAnalysisLedger(object)$fingerprint)
plan2 <- ReadAIPlan(round2)
validation2 <- ValidateAIPlan(plan2, object = object,
    registry = AIDefaultExecutionRegistry(object, include = "all"), strict = FALSE)
cat("valid:", isTRUE(validation2$valid), "\n")
if (!isTRUE(validation2$valid)) {
    cat("errors:", paste(unlist(validation2$errors), collapse = " | "), "\n")
    quit(status = 1)
}
executed2 <- ExecuteAIPlan(object, plan2,
    AIDefaultExecutionRegistry(object, include = "all"), validation = validation2,
    dry_run = FALSE, confirmation = validation2$confirmation_token)
closed2 <- CloseAIRound(executed2$object, plan2, executed2,
    answer = "added a second embedding over the existing PCA")
cat("status:", executed2$status, " report:", closed2$report_id, "\n")
cat("rounds on record:",
    length(grep("^ai_report", names(sclet:::sclet_get_state(closed2$object)$analyses))), "\n")

# ------------------------------------------------------------------ 8. a refusal
step("8. and the engine refuses a plan that cannot work")
bad <- ReadAIPlan('{"task": "bad", "actions": [{"id": "x1", "action": "normlize_data"}]}')
bad_validation <- ValidateAIPlan(bad, object = sce, registry = reg, strict = FALSE)
cat("valid:", isTRUE(bad_validation$valid), "\n")
cat(substr(paste(unlist(bad_validation$errors), collapse = " "), 1, 300), "\n")

cat("\nOK: an external agent planned, validated, executed and read back two rounds.\n")
