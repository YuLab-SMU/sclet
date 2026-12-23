#' Internal concepts, on demand
#'
#' This page is the L3 layer of sclet's API. You do not need it for the first
#' session, or to run any `Run*()` mainline. It is here for when you want to
#' know where a result lives, how a claim is graded, or how an agent reads the
#' object.
#'
#' @name sclet-internals
#' @aliases sclet-internals
#' @details
#' **Where results live.** Every `Run*()` writes a structured *state record*
#' on the `SingleCellExperiment`. A record's computed result is an *artifact*
#' (for example, `get_detest(sce)$artifacts$result` is the marker table). The
#' `has_*()` / `get_*()` accessors are the paired, typed doors to those
#' records; `Result(sce, "de")` is the task-oriented shortcut.
#'
#' **How the object is read.** `Status(sce)` is the human one-screen view.
#' `GetAnalysisLedger(sce)` is the bounded, machine-readable view an agent
#' receives: dataset facts, recorded analyses, capabilities, evidence ids and
#' an object fingerprint. `str(x)` on any printed result reveals the full
#' structure behind the curated console view.
#'
#' **Readiness and evidence.** A `check_*_readiness()` call is a *readiness
#' gate*: it names the assay, column, record or package still missing instead
#' of letting a deep call fail. An *evidence node* is a bounded recorded fact
#' with an id agent can cite. A *claim level* (`observed`, `measured`,
#' `associated`, `consistent_with`, up to `hypothesis`) states how strongly a
#' finding may be worded; it is derived from evidence, not confidence.
#'
#' **Names and state.** `Idents(sce)` holds the cluster labels;
#' `ActiveIdent(sce)` is the *source* of the identity (for example
#' `"colLabels"`), not the labels themselves. An *assay* is a named expression
#' matrix; *reduction* is a coordinate matrix for plotting; *graph* is the
#' cell-neighbour graph used by clustering.
#'
#' See `?sclet-api` for the tiered function map, and the
#' [online book](https://yulab-smu.top/sclet) for a runnable tour
#' (`vignette("getting-started")` when the package was installed with vignettes).
NULL

#' Tiered API map
#'
#' sclet has many functions, but only a handful matter at the start. This page
#' is the map the console points to. Nothing here is hidden or removed: the
#' later tiers are simply not shown on the first screen.
#'
#' @name sclet-api
#' @aliases sclet-api
#' @details
#' **L1 — the five first doors.** `Status(sce)` (where am I?), `Next(sce)` /
#' `Doctor(sce)` (what now?), `Result(sce, what)` (get a stored result),
#' `Plot(sce)` (see the object), `CheckAnalysis(sce)` (was it recorded well
#' enough to report?). These need no API key and work offline. For an explicit
#' model reading of the navigator, use `sclet.ai::NextAI(sce, question = ...)`;
#' it goes through `sclet_ai_call()` and requires `aisdk` plus a provider key.
#'
#' **L2 — mainline verbs.** `RunBasicWorkflow()`, `RunDEtest()`,
#' `RunEnrichment()`, `RunIntegration()`, `RunVelocity()`, `RunCellRank()`,
#' `RunCCI()`, `RunMilo()`, `RunCNVInference()`, `RunSpatialWorkflow()` and the
#' other `Run*()` functions. Pick one with `Next(sce)` or the README catalog;
#' `check_*_readiness(sce)` tells you what it still needs.
#'
#' `Next(sce)` is quick by default: it defers the two gates that would load an
#' optional backend just to answer. Use `Next(sce, depth = "full")` when you
#' want spatial and CNV readiness checked too.
#'
#' **MCP tools have the same split.** The five `[core]` tools
#' (`next_steps`, `result_data`, `plot`, `run_action`, `check_analysis`) are the
#' L1 agent path; the remaining tools are marked `[advanced]` and are reachable
#' whenever a task needs them.
#'
#' **L3 — internals and AI.** Accessors (`get_*`, `has_*`), `GetAnalysisLedger()`,
#' evidence helpers, claim levels, plan/validation/execution, the advanced MCP
#' tools and the state contract. See `?sclet-internals` for the concepts and
#' `help("sclet-ai-entry-points", package = "sclet.ai")` for which AI call fits
#' a question.
#'
#' Nothing is deprecated by this layering: every exported function and MCP
#' tool still works exactly as before.
NULL

#' Task recipes: the first function for each goal
#'
#' This page is the task-first index. Each row names a goal, the first function
#' to call, the readiness check that says what is missing, and the accessor that
#' reads the result back. This is the L2 layer: you do not need it for the first
#' five minutes, but it is the fastest way to find a mainline.
#'
#' @name sclet-recipes
#' @aliases sclet-recipes
#' @details
#' | Goal | First function | Ask before | Read back |
#' |---|---|---|---|
#' | Read 10X counts | `Read10X()` | path to `filtered_feature_bc_matrix/` | the returned `SCE` |
#' | QC, clusters, UMAP | `RunBasicWorkflow()` | `Status(sce)` | `Status()`, `Plot()` |
#' | Marker genes / contrast | `RunDEtest()` | `check_de_readiness()` | `Result(sce, "de")` |
#' | Enrichment | `RunEnrichment()` | `check_enrichment_readiness()` | `Result(sce, "enrichment")` |
#' | Batch integration | `RunIntegration()` | `check_integration_readiness()` | `Result(sce, "integration")` |
#' | Cell-type annotation | `RunSingleR()` / `RunReferenceMapping()` | `check_annotation_readiness()` | `Result(sce, "annotation")` |
#' | Trajectory | `RunSlingshot()` | `check_trajectory_readiness()` | `Result(sce, "trajectory")` |
#' | RNA velocity / fate | `RunVelocity()`, `RunCellRank()` | `check_velocity_readiness()`, `check_fate_readiness()` | `Result(sce, "velocity")`, `Result(sce, "fate")` |
#' | Cell-cell communication | `RunCCI()` | `check_communication_readiness()` | `Result(sce, "communication")` |
#' | Rare states | `RunRareCellDetection()` | `check_rare_cell_readiness()` | `Result(sce, "rare")` |
#' | CNV / malignancy | `RunCNVInference()` | `check_cnv_readiness()` | `Result(sce, "cnv")` |
#' | Spatial | `RunSpatialWorkflow()` | `check_spatial_readiness()` | `Result(sce, "spatial")` |
#' | Multimodal | `RunMultimodalWorkflow()` | `check_multimodal_readiness()` | `Result(sce, "multimodal")` |
#' | After any step | — | `Next(sce)` | `CheckAnalysis(sce)` |
#'
#' A readiness check answers "what is missing" with an assay, column, record or
#' package name; it does not guess. `Result(sce)` prints every supported task.
NULL

#' The shortest AI/MCP loop
#'
#' This page is the agent-facing counterpart of `?sclet-recipes`. It is the L1
#' path for an external agent: five tools, one order, and the evidence rule.
#'
#' @name sclet-ai-loop
#' @aliases sclet-ai-loop
#' @details
#' The one-line setup instruction for a user to give their agent is
#' `sclet.ai::ai_instruction()`: it prints the path to the shipped onboarding note
#' that configures skills and MCP. Then use the MCP tools in this order:
#'
#' 1. `next_steps` — status, design audit, readiness gates, grouped actions and
#'    a `Recommended actions now` shortlist.
#' 2. `result_data` or `plot` — inspect a stored result or get the right
#'    `Plot(sce, ...)` call. Run that call with `run_r` when a figure is needed.
#' 3. `run_action` for a tested recipe (or `run_r` when no action fits). Pass
#'    `dry_run = true` to preview; declare the parameters that shape a result.
#' 4. `check_analysis` — confirm the step was recorded with its thresholds and
#'    that no check is flagged.
#' 5. `report` — record the conclusion. Every finding needs a real evidence id
#'    from `list_evidence` and a claim level supported by that evidence.
#'
#' The 23 MCP tools are tiered: these five are `[core]`; the rest are
#' `[advanced]` and remain available. `Next(sce)` is deterministic and offline;
#' for a model's reading of the navigator use `sclet.ai::NextAI(sce, question = ...)`.
#'
#' When a step is refused, read the named gate and fix that gate on the object:
#' do not invent a value, do not execute an unvalidated plan, and start a new
#' round after the object changes. See `sclet.ai`'s
#' `inst/skills/sclet-driver/SKILL.md` for the full contracts and
#' `?sclet-internals` for evidence/claim concepts.
NULL
