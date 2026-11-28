#' Choosing an AI entry point
#'
#' sclet exports several functions that reach a language model, and they are not
#' interchangeable: each has one main job, and most of the apparent overlap is
#' only that several of them *look* like "ask the AI something about my
#' object". This page is the map. Pick by what you already have and what you
#' need back.
#'
#' @name sclet-ai-entry-points
#' @aliases sclet-ai-entry-points ai-entry-points
#' @family AI entry points
#'
#' @details
#' ## What you have, what you get, which function
#'
#' "Records" is what the call writes to the analysis ledger of the object it is
#' given. Every question-style function is read-only: it returns a
#' `sclet_ai_result` and changes nothing, so its findings cannot be cited later
#' unless you pass the result to [RecordAIResult()].
#'
#' | you have | you want | call | records |
#' |---|---|---|---|
#' | a goal in words and an object | a plan, your approval, then execution | [scletAI()] | execution, plan, report, evidence |
#' | the same, with the switches exposed | the same | [RunAIAnalysis()] | execution, plan, report, evidence (`record = TRUE`) |
#' | a plan you wrote yourself | validate and execute it in one call | [RunAIPlan()] | execution (`dry_run = FALSE`, `record = TRUE`) |
#' | a plan you wrote yourself | validate, then execute separately | [ValidateAIPlan()], then [ExecuteAIPlan()] | validation: nothing; execution: as above |
#' | one free-form question about the state so far | a short answer, no plan | [AskAI()] | nothing |
#' | "where does this analysis stand?" | completed, missing, warnings | [AIStatus()] | nothing |
#' | "is anything wrong with the data quality?" | ranked QC risks and missing checks | [AIReviewQC()] | nothing |
#' | "what should I do next?" | reviewable recommendations and proposed actions | [AIRecommendNextStep()] | nothing |
#' | analyses already ran | an evidence-linked narrative | [AIExplainAnalysis()] | nothing (`RunAIAnalysis(interpret = TRUE)` records it) |
#' | a dataset-specific scientific question | an answer grounded in the readiness checks the question calls for | [AIInvestigate()] | nothing |
#' | features and a raw and an integrated layer | an audit of the chain between them | [AIAuditAnalysisChain()] | nothing |
#' | a result you want to keep | a ledger record the report can cite | [RecordAIResult()] | the result |
#'
#' ## Three rules
#'
#' * **[AIStatus()] and [AIReviewQC()] never plan.** They return a review, not
#'   actions; a plan built from their prose has no action ids and will be
#'   refused. Ask [AIRecommendNextStep()] for actions, and validate them with
#'   [ValidateAIPlan()].
#' * **[AskAI()] records nothing.** Its findings are not in the ledger, so
#'   they cannot be cited later. Anything that must survive the session goes
#'   through [RunAIAnalysis()] or [ExecuteAIPlan()], or is stored with
#'   [RecordAIResult()].
#' * **[AIAuditAnalysisChain()] audits a chain, it does not plan.** It takes
#'   features and layers; with neither, you want [AIReviewQC()].
#'
#' ## How the six question-style functions differ
#'
#' All six call the same wrapper and use the same read-only tools; they differ
#' in what the model is shown and what it is told.
#'
#' | function | ledger shown | task | extra deterministic facts | post-processing |
#' |---|---|---|---|---|
#' | [AskAI()] | everything, `"full"` | `copilot` | none (the question is in the prompt) | none |
#' | [AIStatus()] | `status` target (health, capabilities, evidence), `"summary"` | `status_review` | none | none |
#' | [AIReviewQC()] | `qc` target (QC, cleaning, doublet, evidence), `"summary"` | `qc_review` | none | none |
#' | [AIRecommendNextStep()] | `planning` target, `"summary"` | `next_step_recommendation` | the action registry | claim-ceiling audit |
#' | [AIExplainAnalysis()] | everything or `type`/`id`, `"full"` | `analysis_explanation` | the evidence ids to cite | citation checks, revision rounds, claim-ceiling audit |
#' | [AIInvestigate()] | profile, `"summary"` ledger, and the `check_*_readiness()` results the question selects | the question | those readiness results, and `diagnostics_run` | claim-ceiling audit |
#'
#' [AskAI()] and [AIExplainAnalysis()] without a filter are shown the same
#' ledger; the difference is the instruction (an open answer versus a cited
#' explanation) and what is checked afterwards. [AIInvestigate()] is the only
#' one that is not given the tool loop: it answers from the diagnostics it ran,
#' and says which ones in `result$metadata$diagnostics_run`.
#'
#' ## The overlap map
#'
#' Several exports are the same operation at different heights, kept so that
#' existing scripts and external agents keep working:
#'
#' * [scletAI()] calls [RunAIAnalysis()]: the one-call door, with the dependency
#'   and model checks made first and the reliability switches hidden.
#' * [RunAIAnalysis()] asks the planner for a plan, then validates and executes
#'   it. [RunAIPlan()] is the execution half for a plan you already have, and it
#'   is [ValidateAIPlan()] followed by [ExecuteAIPlan()] (it validates against
#'   the object, mints the confirmation token, and passes both on).
#' * [AuditAnalysisChain()] is a deprecated wrapper of [AIAuditAnalysisChain()]
#'   that returns only the answer text; the deprecation message is shown once
#'   per session.
#' * `sclet_copilot()` is the deprecated spelling of [AskAI()].
#'
#' Nothing here is removed. A function in the overlap map is the same call as
#' the one it forwards to, so there is never a second code path to disagree.
#'
#' @return No return value: this page documents the choice between functions.
#' @seealso [GetAnalysisLedger()] for the bounded context the question-style
#'   functions are shown, [AIDefaultExecutionRegistry()] for the actions a plan
#'   may use.
NULL
