---
name: sclet-driver
description: >
  Use this whenever the user asks for single-cell RNA-seq analysis work --
  QC, normalisation, clustering, marker genes, cell-type annotation,
  integration or batch correction, trajectory, RNA velocity, cell-cell
  communication, spatial, multimodal -- and the project uses the R package
  sclet (check `requireNamespace("sclet")`). It also applies to any
  SingleCellExperiment object handed to the agent for analysis. Without this
  skill an agent writes ad-hoc Seurat/scanpy code; with it, the agent writes a
  plan sclet validates and records.
  How an external AI agent drives sclet WITHOUT any AI package configured:
  read the shipped analysis skills, write the plan as an R list, validate it
  with ValidateAIPlan(), execute with ExecuteAIPlan() or RunAIPlan(), then
  read the ledger and evidence back and report with calibrated claim
  levels. Covers the exact function signatures, the plan JSON shape, the
  confirmation-token requirement, how to recover from validation errors,
  how to advance an analysis in rounds (the engine executes one plan and
  never re-plans mid-run, so each round is a fresh plan the caller starts),
  and what must never be done (executing unvalidated, inventing action
  names, claiming results without ledger evidence). Use when the agent runs
  sclet from R on the user's behalf, when sclet.ai.call / aisdk is absent
  or deliberately unused, or when asked to analyse a SingleCellExperiment
  object through sclet's registered actions.
---

# Driving sclet as an external agent (no aisdk required)

## First choice: the MCP server

If the `sclet` MCP server is connected (the client launches
`Rscript -e 'sclet::ServeMCP()'`), use it. It holds a resident R session and
does not limit what you can do: `run_r` runs any R code, with any package. What
it adds is the record: every call is written into the ledger of each object it
changes -- the code, the `params` you declare, the object diff (cells and genes
before and after, columns, assays, reductions), printed output and time.

- If the user asks you to set up sclet, have them run `sclet::ai_instruction()`
  first and follow the single path it prints. It points to the shipped
  onboarding note for skills and MCP registration.
- `?sclet-ai-loop` is the compact contract for the loop below; `?sclet-recipes`
  maps a user goal to the first function and its readiness gate.
- Preferred MCP loop: **(1)** `next_steps` to decide the next move — it prints
  a `Recommended actions now:` shortlist, so use those action names before
  scanning `list_actions`; **(2)** `result_data` or `plot` to inspect the
  current state, **(3)** `run_action` for a tested recipe (or `run_r` when no
  action fits), **(4)** `check_analysis` to review the recorded step,
  **(5)** `report` when the round is finished.
- `load_object` / `inspect_object` first when there is no object in session;
  `next_steps` is the first analysis door after that.
- Use `result_data(what = "de")` instead of guessing a getter; a missing result
  says which `Run*()` to call. For a plot, call `plot` to get the right
  `Plot(sce, what = ...)` line, then render it with `run_r`.
- `Next(sce)` is deterministic and offline by design (the five-minute path
  needs no API key). To get a model's *interpretation* of the navigator, use
  `NextAI(sce, question = "...")`: it reuses `Next()`'s structured result and
  the configured provider, executes nothing, and keeps the deterministic
  result in `$navigation`. Do not fold AI into `Next()` itself.
- `read_skill("sclet-analysis")` for the stage order, the calibration and the
  traps.
- Declare in `params` every value that shapes a result: QC thresholds,
  `resolution`, `dims`, `k`, `seed`, the annotation `reference`. A reader can
  only reproduce what was declared. Pass `name` for a step that computes a
  result without changing the object (a resolution sweep) so it is recorded.
- Steps over a few minutes: `start_job`, then `job_status`, then `collect_job`.
- Registered actions remain as tested recipes: `list_actions`, `run_action`.
- Finish with `check_analysis` (cells removed without thresholds, clusters
  without parameters, labels without a reference, failed steps) and `report`,
  whose numbers come from the records. Report a check's warning; do not hide it.

The rest of this skill is the registry path, for when the server is not
connected.


sclet's planning model (`AIPlanAnalysis`) needs the `aisdk` package and an
API key, because it asks a provider to write the plan. **Everything else is
plain R.** If you are the agent, YOU are the planner: read these skills,
write the plan yourself, and let sclet validate and execute it under the
same guardrails a built-in model would face. The package must be installed
(`library(sclet)`); the plan functions do not touch the network.

## The contract, in one paragraph

You propose a plan as an R list of steps; `ValidateAIPlan()` checks it
against the registry of actions actually available on THIS object (names,
parameter schemas, prerequisites, dependency declarations) and, when valid,
returns a confirmation token; `ExecuteAIPlan()` runs it with that token,
records every step in the analysis ledger, registers evidence nodes, and
returns the mutated object plus a per-step report; you then report results
at the claim level the recorded evidence supports. The engine is the
authority on what is allowed; these skills are how you get it right on the
first attempt.

## The workflow

```r
library(sclet)

# 1. What can run on THIS object? The registry is object-aware: actions
#    whose prerequisites the object cannot meet are listed with reasons.
sce                                   # your SingleCellExperiment
reg <- AIDefaultExecutionRegistry(sce, include = "all")

# 2. Read the shipped skills (this file is one of them) and plan against
#    them -- stage order, producers before consumers, parameters that are
#    the user's modelling choice.
skills <- AISkills()                  # c("sclet-claims", "sclet-provenance", ...)
guidelines <- ReadAISkill("sclet-analysis")$body

# 3. Write the plan. Every action name must be a verbatim registry key;
#    every parameter a real value of the declared type; every reference
#    ${step_id.output.field} backed by depends_on.
plan <- new_sclet_ai_plan(
    task = "pbmc_markers",
    context_fingerprint = GetAnalysisLedger(sce)$fingerprint,
    actions = list(
        list(id = "s1", action = "normalize_data"),
        list(id = "s2", action = "find_variable_features",
             params = list(nfeatures = 2000L), depends_on = "s1"),
        list(id = "s3", action = "scale_data", depends_on = "s2"),
        list(id = "s4", action = "run_pca",
             params = list(ncomponents = 50L), depends_on = "s3"),
        list(id = "s5", action = "find_neighbors",
             params = list(dims = 1:30), depends_on = "s4"),
        list(id = "s6", action = "find_clusters",
             params = list(resolution = 0.8), depends_on = "s5"),
        list(id = "s7", action = "run_de_test",
             params = list(name = "markers"), depends_on = "s6")
    )
)

# 4. Validate. Read the errors -- they name the received value and the fix.
validation <- ValidateAIPlan(plan, object = sce, registry = reg)
if (!isTRUE(validation$valid)) {
    # Fix the plan in R from validation$errors, then re-validate.
    # Do not execute without a valid validation object.
    stop(paste(validation$errors, collapse = "\n"))
}

# 5. Execute. The confirmation token comes from the validation object --
#    executing without it is refused by design (dry_run first is the safe
#    default and costs nothing).
executed <- ExecuteAIPlan(sce, plan, registry = reg,
    validation = validation, dry_run = FALSE,
    confirmation = validation$confirmation_token)

# 6. Read the object and the ledger, then report at the evidence's level.
executed$status                       # "completed" / "completed_with_errors"
executed$results                      # per-step status and output summaries
GetAnalysisLedger(executed$object)    # the full audit trail
```

`RunAIPlan(sce, plan, reg, dry_run = FALSE, confirm = TRUE)` collapses
steps 4-5 (it validates internally); use it for the common case and
`ExecuteAIPlan` when you need the validation object separately. (`scletAI`
-> `RunAIAnalysis` -> `RunAIPlan` -> `ValidateAIPlan` + `ExecuteAIPlan` is one
operation at four heights; the first two ask a model for the plan, the last two
take yours.) A dry run
(`dry_run = TRUE`, the default) returns what WOULD run, changing nothing.

## What the engine does for you (do not reimplement, do not bypass)

- **Validation refuses what cannot work**: unregistered action names,
  parameters of the wrong shape, prerequisites the object cannot meet,
  dependencies that were not declared, references to fields no step
  exposes. The error text names the received value and, for malformed
  references, the corrected spelling.
- **The plan is fingerprint-bound**: the validation matches the exact plan
  content and object state, so a plan edited after validation is rejected
  (`sclet_ai_stale_plan`) rather than executed against stale assumptions.
- **Every executed step is recorded** in the ledger with its parameters,
  status and output summary; evidence-producing actions register evidence
  nodes with claim levels and parent lineage.
- **Empty plans are refused** (`plan_empty`): a plan with zero steps
  performs no analysis. If the goal genuinely needs no computation, answer
  directly instead of proposing an empty plan.

## Resuming across processes (no resident session required)

The ledger lives ON the object, so the whole analysis state survives
`saveRDS()`. An agent does not need a resident R session: each interaction
can be a fresh `Rscript` that reads the object, plans the next stage against
the fingerprint it carries, executes, and saves it back. Verified end to
end: phase 1 (pipeline + markers) in one process, `saveRDS`, phase 2
(enrichment) in a fresh process reading the object back -- fingerprint
identical, records readable, ceiling computable.

Two rules when resuming:

- **Reference records, not past steps.** A plan may only reference steps of
  ITS OWN plan; `${old_plan_step.output.detest_id}` across a save/load
  boundary is refused (`depends on unknown step(s)`). Read what is on the
  object (`GetAnalysisLedger(sce)`, or the state records) and name the
  record id literally: `detest_id = "markers"`.
- **Re-validate every time.** The fingerprint binds the plan to the object
  state it was validated against, which is exactly what makes the
  stateless pattern safe: an object edited between processes cannot accept
  a plan written against the old state.

A resident session (`callr::r_session`, or an R process the agent keeps
talking to) saves fixture load time and lets the agent inspect objects
interactively, but it is an optimization, not a requirement.

## Advancing in rounds: starting the next plan is yours

Nothing in the engine re-plans. `ExecuteAIPlan()` walks `plan$actions` in
order and stops at the first failure that is not `continue_on_error`; a
failed step is retried with the SAME action and the SAME parameters, and no
step rewrites the ones after it. A non-trivial analysis is therefore a
SEQUENCE of rounds, and starting each round is your decision:

```r
# one round: plan against this state, validate, execute
ledger <- GetAnalysisLedger(sce)   # the records to plan from, and the fingerprint to bind
plan <- ...                 # written for THIS state, or AIPlanAnalysis(sce, goal = goal)
validation <- ValidateAIPlan(plan, object = sce, registry = reg)
if (!isTRUE(validation$valid)) stop(paste(validation$errors, collapse = "\n"))
executed <- ExecuteAIPlan(sce, plan, registry = reg,
    validation = validation, dry_run = FALSE,
    confirmation = validation$confirmation_token)
sce <- executed$object      # the object the next round plans against
```

`RunAIAnalysis(sce, goal, confirm = "yes")$object` is one such round when
aisdk is configured: it plans, validates, previews, asks, executes and
optionally interprets in one call -- running it again is how you continue.
There is no loop option to look for.

Start a new round when:

1. **A stage finished and the next stage feeds on it.** Plan the next stage
   from the ledger you now hold rather than committing a whole pipeline as
   one plan; the later parameters stop being guesses that way.
2. **A step failed for a reason that changes the route** -- a prerequisite
   gate, a parameter the data cannot satisfy, a handler rejecting a value.
   Retrying the same plan replays the same failure. Read the error, plan the
   corrected route (different threshold, the missing upstream step, a
   smaller scope), or tell the user what the object lacks.
3. **The plan never covered the goal.** `plan$metadata$goal_coverage$missing`
   (and `RunAIAnalysis()$report$goal_coverage`) names goal items with no
   step behind them. `AIPlanAnalysis()` spends one round on that before
   returning; a hand-written plan gets no such help -- check it yourself.
4. **What came back decides whether the next step is worth doing** -- QC
   flags, an unexpected cluster count, zero DE genes past threshold, a batch
   effect you did not expect. That is what the round boundary is for: the
   next parameter is a function of the result. (A plan's `success_criteria`
   are evaluated into `success_assessment`, which is observational -- it
   never changes `status`, so judge the round from the results and the
   ledger, not from that list.)
5. **The user answered a question.** A recorded decision appears in
   `analysis_story$user_decisions`, so the next plan can act on it. Never
   invent the answer to an open choice (which reference, which condition,
   which contrast) just to avoid a round trip -- name the choice you need.

Two properties of the round boundary are worth using rather than fighting:

- **An old plan is not reusable after a round.** Validation binds a plan to
  the ledger fingerprint it was written against, and recording a round's
  results changes that fingerprint, so re-validating the previous plan fails
  with `plan context fingerprint does not match the current object`. That is
  the feature, not an obstacle: the plan you checked described a different
  object than the one you now hold.
- **Cross-round inputs are record ids, not `${step.output}`.** A reference
  reaches only the steps of its own plan; carry a value from an earlier
  round by naming the record that produced it (`detest_id = "markers"`),
  which the ledger in front of you supplies literally.

One thing not to attempt: a plan has no conditional steps. Its actions run
unconditionally in order, so "if this succeeds, also do X" is a second
round, not a longer plan.

### End every round by rendering the report (and read its self-check)

A round is not finished when execution returns, and **execution alone does not
leave a round record**: `ExecuteAIPlan()` writes the `ai_execution` record, but
the `ai_report` record the next round reads is a second write. Skip it and
`GetAIAgentPayload(what = "previous_round")` says `first_round` for ever, and
`RenderAIReport()` has nothing to render (measured 2026-11-28 while writing this
loop).

`CloseAIRound()` does both, with the id the engine looks for
(`ai_report_<plan_id>`):

```r
executed <- ExecuteAIPlan(sce, plan, registry = reg, validation = validation,
    dry_run = FALSE, confirmation = validation$confirmation_token)
closed <- CloseAIRound(executed$object, plan, executed,
    answer = "what this round established, in one or two sentences",
    findings = list(list(id = "f1", statement = "...",
        claim_level = "observed", evidence_ids = character())))
sce <- closed$object
report <- closed$report        # its verification section is the self-check
```

If you record the round yourself (`RecordAIResult()`), name the id
`ai_report_<plan_id>`: that is the key the next round pairs with this round's
execution record.

`RenderAIReport()` is not decoration. It re-derives every recorded claim
level from the evidence and re-resolves every citation, and it prints any
disagreement in its own verification section. **A round that is not
rendered loses that check** -- and the next round then plans from a raw
ledger, which grows with every round; a planner reading an ever-longer
ledger is exactly the shape in which citation coverage falls off.

The next round is planned from **this report plus
`analysis_story$data_support`**, not from a fresh reading of everything:

- the report says what this round established, at which claim level, with
  which limitations;
- `data_support$unexplored` says which available analyses the ledger still
  has no result for;
- `data_support$blocked` says what the data cannot answer and which gate
  blocks it.

When the report's self-check FAILS (unresolved citations, or a claim level
that does not re-derive), do not carry that round's findings into the next
plan as settled facts. Report the discrepancy, or fix the record with
`RecordAIEvidence(replace = TRUE)` if the numbers are known to be right.
`RunAIAnalysis()` now does this for you: it renders by default
(`render_report = TRUE`) and sets `report$verification_status` plus
`report$continue_blocked` when the check fails or the execution did not
complete cleanly.

With `record = TRUE` it also writes the round's own record,
`ai_report_<plan_id>` (type `ai_report`): the round's warnings in
`artifacts$warnings`, the execution it reports on in `params$execution_id`,
and `continue_blocked` when set. That is the second of the two records the
next round reads (the first is the `ai_execution` record). The next
`RunAIAnalysis()` then:

- shows its planner a bounded `analysis_story$previous_round` (status, blocked
  reason, up to 8 warnings, which unexplored suggestions were planned or
  declined) and asks it to respond to each warning;
- **refuses to start** (class `sclet_ai_continue_blocked`) when the newest round
  report is blocked; `force = TRUE` overrides it and the override is recorded
  in `report$forced_over_blocked`.

A driver that calls `ExecuteAIPlan()` directly writes that record itself with
`RecordAIResult(task = "report", id = "ai_report_<something>")`, or the next
round's progression judge has nothing to compare against.

### Reading evidence back: two shapes

Evidence nodes are reachable in two forms, and they are not interchangeable:

- `GetAnalysisLedger(object, include_artifacts = TRUE)$state_records$ai_evidence[[id]]$summary`
  -- the ledger form, wrapped in `summary`;
- `sclet_ai_evidence_get_all(object)[[id]]` (internal) -- the bare node, with
  `values` at the top level.

Picking the wrong one yields `NULL` silently, which reads like "no evidence"
instead of "wrong accessor" (one report was generated with empty numbers that
way before the verification pass caught it). Prefer the ledger form, and treat
a `NULL` from the other one as a shape mismatch, not an absent node.

Also: the ledger drops `artifacts` unless `include_artifacts = TRUE`, so a
recorded result's `findings` live there.

## Recovering from validation errors

Validation errors are the repair loop, one round, done by you:

1. `value_reference_malformed: ... uses ${step_4.reduction}; write
   ${step_4.output.reduction} instead` -- fix the spelling to all three
   segments, and make sure the producing step is in `depends_on`.
2. `parameter X has invalid type: expected integer_vector, got the text
   "1:20"` -- pass `1:20` as an integer vector, not a string. Never pass a
   type label or placeholder as a value.
3. `prerequisites not met for action step_N: <gate>_missing ...` -- the
   gate is real. Either reorder the plan so an earlier step produces what
   is missing, drop the step, or tell the user what is missing. Do not
   plan around a gate with a substitute analysis.
4. `unknown parameter(s)` -- check the action's `input_schema`; do not
   pass parameters an action does not declare (e.g. `run_integration`
   takes no `dims`).
5. `plan_empty: ...` -- you returned zero actions. A zero-step plan is
   never the way to record "nothing to do". When the goal names N kinds of
   work, write at least one action per kind; when part of the goal is
   genuinely out of scope for the data, keep the steps you CAN plan and say
   in `success_criteria` (or the rationale) which part you are not doing and
   why. Measured 2026-10-19: an empty plan for a 43k-cell goal was refused,
   and re-proposing without that instruction produced the same shape again.
6. `action is not registered: <name>` -- `action` must be a verbatim
   registry key. Writing `"not_run"`, `"none"` or `"skip"` to drop a step is
   the wrong repair: remove the step from `actions`, and remove its id from
   any other step's `depends_on` and from every `${<id>.output.<field>}`
   reference and success criterion that named it.
7. `depends on unknown step(s): step_N` -- a step is depended on that is not
   in the plan. There are exactly two honest repairs: delete that id from
   `depends_on` (plus any reference or criterion that names it), or put the
   removed step back into `actions`. That error appears when a step was
   dropped without cleaning its dependents -- measured 2 of 9 trials on the
   2026-10-19 Kang repeats. Do not leave a dependency pointing at a step
   that does not exist.

Every message that ends in a `fix:` clause is telling you what to change;
apply exactly that change and re-validate, rather than rewriting the plan
from scratch.

## Reporting: claims are graded by the evidence, not by confidence

After execution, read the evidence nodes on the returned object and phrase
findings at the level their citations support -- see the `sclet-claims`
skill for the ladder and the single-cell fabrication traps. The
`sclet-provenance` skill covers what the ledger already records and what
your report must state (parameters, thresholds, design choices).

Two things you must never do:

- **Claim a result the ledger does not carry.** A step that failed, or a
  plan that was never executed, is not evidence of anything.
- **Execute without validation.** The confirmation token is not red tape;
  it is the check that what runs is what was checked.

## Sending a payload to a model provider

When you or a host will hand data to a model provider, build it with
`GetAIAgentPayload()` instead of passing a ledger, profile or report you
assembled yourself. One door means one place where redaction happens:

```r
out <- GetAIAgentPayload(sce, what = "ledger", include_artifacts = TRUE)
out$payload   # bounded, allowlisted structure
out$policy    # redacted fields, consent requirement, token estimate
```

- `what = "profile"` is the value-free dataset profile; `what = "report"`
  returns the rendered report text.
- A report is free-form prose: `policy$requires_user_consent` is always
  `TRUE` and the text is deliberately NOT truncated. Review it before it is
  sent anywhere.
- If `policy$requires_user_consent` is `TRUE` for a ledger or profile, ask
  the user first rather than suppressing the flag.
- The `fingerprint` inside `payload` binds plans to object state and is
  unaffected by `include_artifacts` / `include_data`: those change what the
  ledger renders, not what the object is, so a plan validated against one
  rendering validates against another.

## Hard contracts the engine enforces (do not argue with them)

- A validation used by `ExecuteAIPlan()` must come from the SAME
  `ValidateAIPlan()` call as its confirmation token. A validation made with
  `object = NULL` is `object_bound = FALSE`: it mints no token and cannot
  authorise a non-dry run. A validation without a registry fingerprint is
  refused. Each plan is bound to the object it was validated against; after a
  round changes the object, validate a NEW plan rather than patching the old.
- A design promise is a role-to-COLUMN map (`list(batch = "Treatment")`),
  not a boolean. Confirming some other column does not satisfy
  `batch = "Treatment"`. Two gates must agree through
  `ConfirmAIDesignSemantics()`; the engine re-checks prerequisites against
  the live object immediately before each step.
- Evidence values must be finite, structurally bounded facts (counts, bools,
  quantiles, bounded strings such as an assay name). No free text, no
  per-cell values, no feature or barcode names. Recording an identical node
  is a no-op; different values under the same id raise `evidence_id_conflict`
  unless you pass `replace = TRUE`. A node's `name` is not the source record
  id it derives from.
- Claim levels are derived from independent evidence, not from model
  confidence; `causal` is not available. A report may not claim more than the
  ledger supports, and a round whose report fails its self-check blocks the
  next round unless `force = TRUE` is an explicit, recorded override.

## What still needs aisdk

Only `AIPlanAnalysis()` (provider-written plans), the interpretive
entry points that call a model (`AskAI`, `AIStatus`, `AIReviewQC`,
`AIRecommendNextStep`, `AIExplainAnalysis`, `AIInvestigate`,
`AIAuditAnalysisChain`; the deprecated `AuditAnalysisChain` and
`sclet_copilot` forward to the last and to `AskAI`), and online tests.
`AIInvestigate` runs its readiness checks (`check_*_readiness`, chosen from
the question) without a model, so call those directly instead. The choice
between all of these is the help topic `?"sclet-ai-entry-points"`. If the user later
configures aisdk, the same plans you wrote by hand become the baseline the
provider-written plans are compared against.
