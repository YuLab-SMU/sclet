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
#' See `?sclet-api` for the tiered function map, and `vignette("getting-started")`
#' for a runnable tour.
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
#' enough to report?). For an explicit model reading of the navigator, use
#' `NextAI(sce, question = ...)`. These need no API key and work offline.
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
#' `?sclet-ai-entry-points` for which AI call fits a question.
#'
#' Nothing is deprecated by this layering: every exported function and MCP
#' tool still works exactly as before.
NULL
