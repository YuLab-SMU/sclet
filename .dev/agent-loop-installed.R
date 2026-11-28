#!/usr/bin/env Rscript

# The external agent's reality check: `library(sclet)`, not
# devtools::load_all(). The two are different trees (AGENTS.md), and an agent
# installing sclet from GitHub gets the former, so the round loop has to work
# there.
#
#   R CMD INSTALL --no-docs . && Rscript .dev/agent-loop-installed.R
#
# It is the same loop as .dev/agent-loop-smoke.R, cut to the four things an
# external agent does: get the skills, read the registry, run a plan it wrote as
# JSON, close the round, and read the round back.

suppressMessages(library(sclet))

set.seed(1)
sce <- scuttle::mockSCE(ncells = 120, ngenes = 300)
reg <- AIDefaultExecutionRegistry(sce, include = "all")
cat("registry:", length(reg), "actions\n")

dir <- file.path(tempdir(), "sclet-skills")
written <- suppressMessages(WriteAISkills(dir, overwrite = TRUE))
cat("skills written:", length(written), "\n")

plan_json <- sprintf('{
  "task": "installed_package_loop",
  "context_fingerprint": "%s",
  "actions": [
    {"id": "s1", "action": "normalize_data"},
    {"id": "s2", "action": "run_pca", "params": {"ncomponents": 5}, "depends_on": "s1"}
  ]
}', GetAnalysisLedger(sce)$fingerprint)
plan <- ReadAIPlan(plan_json)
validation <- ValidateAIPlan(plan, object = sce, registry = reg, strict = FALSE)
cat("valid:", isTRUE(validation$valid), "\n")
if (!isTRUE(validation$valid)) {
    cat(paste(unlist(validation$errors), collapse = " | "), "\n")
    quit(status = 1)
}
executed <- ExecuteAIPlan(sce, plan, reg, validation = validation,
    dry_run = FALSE, confirmation = validation$confirmation_token)
cat("executed:", executed$status, "\n")

closed <- CloseAIRound(executed$object, plan, executed, answer = "normalised and reduced")
payload <- GetAIAgentPayload(closed$object, what = "previous_round")$payload
cat("round:", payload$status,
    "| report:", !is.null(payload$previous_round$report_id),
    "| execution paired:", !is.na(payload$previous_round$execution_id), "\n")
cat("report rendered:", length(closed$report) > 0, "\n")
cat("OK: the installed package runs the external-agent loop.\n")
