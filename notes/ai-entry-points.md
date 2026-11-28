# AI entry points: overlap review and consolidation (2026-11-28, v1.2.1 devel)

Source: the 2026-11-27 completeness review ("six question-style entry points
overlap"); roadmap P0 rule "each public AI API has one main job" and the open P1
item "`AIInvestigate()` should call the diagnostics the question needs, not only
integration readiness" (`.dev/ai-product-roadmap.md`).

Constraint: sclet is distributed on GitHub only and the export surface is the
contract with external agents (the `sclet-driver` skill), so the fix is
**non-breaking**: nothing is removed or renamed, no signature changes.

## 1. The overlap, verified

Method: each function was called on a `mockSCE` / an object with `qc`, `clean`,
`workflow`, `marker` records through `options(sclet.ai.call=)`, capturing the
`task`, `context`, `tools` and `system_prompt` that reach the shared wrapper
`sclet_ai_call()`. `tests/testthat/test-ai-entry-points.R` pins the same facts.

| | `AskAI` | `AIStatus` | `AIReviewQC` | `AIRecommendNextStep` | `AIExplainAnalysis` | `AIInvestigate` |
|---|---|---|---|---|---|---|
| context builder | `GetAnalysisLedger(detail = "full")` | `sclet_ai_context(target = "status", "summary")` | `sclet_ai_context(target = "qc", "summary")` | `sclet_ai_context(target = "planning", "summary", registry =)` | `sclet_ai_context(target = type %\|\|% id, "full")` | own: `GetAIProfile()` + `GetAnalysisLedger("summary")` + diagnostics |
| records the model sees (4-record fixture) | all four | none (status keeps evidence nodes only) | `qc`, `clean` | `workflow` | all four (or those matching `type`/`id`) | ledger summary, all four |
| `task` | `copilot` | `status_review` | `qc_review` | `next_step_recommendation` | `analysis_explanation` | the question text |
| system prompt | answer a beginner's question; question embedded in the prompt | summarise status; separate completed / missing / warnings | review QC/readiness facts; rank risks | recommend only when prerequisites visible; actions must be registry keys; level-set rules | explain inputs/method/outputs/evidence; per-finding `evidence_refs`; list of citable ids | investigate; use only deterministic facts; return `clarification_required` when design semantics are missing |
| tools (read-only registry, 6 tools) | yes | yes | yes | yes | yes | **no** (`tools = list()`) |
| action registry (`available_actions`) | no | no | no | **yes** | no | no |
| deterministic facts beyond the ledger | none | none | none | the registry | evidence-id list | the `check_*_readiness()` results the question selects, `diagnostics_run` |
| post-processing | none | none | none | claim-ceiling audit | citation sanitising, up to 2 revision rounds, uncited-finding demotion, claim-ceiling audit | design clarification warning, claim-ceiling audit |
| records anything in the ledger | **no** | **no** | **no** | **no** | **no** (`RunAIAnalysis(interpret = TRUE)` records it) | **no** |
| returns | `sclet_ai_result` | `sclet_ai_result` | `sclet_ai_result` | `sclet_ai_result` | `sclet_ai_result` | `sclet_ai_result` (+ metadata) |

Companions:

| | `AIAuditAnalysisChain` | `AuditAnalysisChain` | `RunAIPlan` | `scletAI` |
|---|---|---|---|---|
| what it is | audit of features across raw vs integrated layer; `target = "report"`, `"full"`; task `analysis_chain_audit`; tools yes; records nothing | `AIAuditAnalysisChain(...)$answer %\|\|% ""` | `ValidateAIPlan(strict = TRUE)` then `ExecuteAIPlan(validation =, confirmation = token)` | dependency + model check, then `RunAIAnalysis(...)` unchanged |
| independent behaviour | the audit | none | none (forwarding) | the two prerequisite checks only |

### Is anything truly redundant?

**No pair of the six is redundant** (identical context AND prompt). The overlap
among them is discoverability: they all look like "ask the model about my
object".

* Closest pair: `AskAI()` and `AIExplainAnalysis()` **with no filter**. Their
  contexts are byte-identical (`identical(GetAnalysisLedger(sce, detail = "full"),
  sclet_ai_context(sce, NULL, "full"))` is `TRUE`). They still differ in what
  they ask (an open answer to a question vs. a cited explanation of recorded
  analyses) and in what is checked afterwards (nothing vs. citation coverage,
  revision rounds, demotion, claim ceiling). `AIExplainAnalysis()` takes no
  question and `AskAI()` has no way to narrow the ledger.
* Second closest: `AIStatus()` and `AIReviewQC()`. Same bounded health /
  capability / quality-check block, but different record filters (`status` keeps
  evidence only; `qc` keeps QC, preprocessing, cleaning, doublet and phenotype
  records) and different prompts (completed / missing / warnings vs. ranked
  risks).
* `AIInvestigate()` was the odd one out for the opposite reason: its
  "question-driven diagnostics" were not question-driven (below).

**Wrappers, not features** (these ARE the same call as another export):

* `AuditAnalysisChain()` = `AIAuditAnalysisChain()` + `$answer`. Truly redundant
  as a function; resolved by forwarding + once-per-session deprecation, exactly
  like `sclet_copilot()` -> `AskAI()` (`R/copilot.R`). Not removed.
* `scletAI()` -> `RunAIAnalysis()` -> `RunAIPlan()` -> `ValidateAIPlan()` +
  `ExecuteAIPlan()`: one operation at four heights. Not deprecated: each height
  is a different door (a first-time user, a power user, an agent holding its own
  plan, an agent that needs the validation object). Documented as such.

Side observation (not changed): `AskAI()` puts the question in the system prompt
and sends `task = "copilot"` as the user message of the tool loop. It works (the
model sees the question) but the user turn carries no content.

## 2. What changed

| change | where |
|---|---|
| package help topic `?"sclet-ai-entry-points"`: decision table with a "records" column, the three rules, the context comparison, the overlap map | `R/ai-entry-points.R` (new) |
| each entry point's `@description` opens with what it is and what it is not; common `@family AI entry points`; `@seealso` the topic | `R/ai-functions.R` (`AskAI`, `AIAuditAnalysisChain`), `R/ai-tools.R` (`AIStatus`, `AIReviewQC`, `AIExplainAnalysis`, `AIRecommendNextStep`), `R/ai-investigate.R`, `R/copilot.R` |
| `AuditAnalysisChain()` deprecated (once per session, forwards, keeps its string return) | `R/copilot.R` |
| `AIInvestigate()` diagnostics are question-driven (below) | `R/ai-investigate.R` |
| skill entry-point tables | `inst/skills/sclet-analysis/SKILL.md`, `inst/skills/sclet-driver/SKILL.md` |
| tests | `tests/testthat/test-ai-entry-points.R` |

## 3. `AIInvestigate()` diagnostics

Before: `sclet_ai_investigate_context()` ran `check_integration_readiness()` for
every question. The facts the model was grounded on were about batch design
whether the question was about a trajectory, a spatial slide or a CNV call.

After: one case-insensitive regular expression per exported
`check_<name>_readiness()` (`sclet_ai_investigate_check_map()`); every matching
check runs (no model call) and lands in `context$diagnostics$<name>_readiness`.

| check | keywords (English; Chinese equivalents included in the code) |
|---|---|
| `integration` | batch, integrat-, harmony, fastMNN, MNN, ComBat, scVI, BBKNN, condition, sample, subject, patient, donor, design |
| `annotation` | annotat-, cell type, label, reference, SingleR, celldex |
| `de` | differential expression, DE, DEG, marker, contrast, up/down-regulat- |
| `enrichment` | enrich-, pathway, gene set, GSEA, KEGG, GO |
| `trajectory` | trajector-, pseudotime, lineage, differentiation, branch, Slingshot, Monocle, root |
| `velocity` | velocit-, spliced, scVelo, RegVelo |
| `fate` | fate, CellRank, terminal state, absorption |
| `fate_drivers` | driver gene, fate driver, lineage driver, drivers of |
| `spatial` | spatial, Visium, Xenium, MERFISH, Slide-seq, spot, niche, colocalization, deconvolution, cell2location |
| `multimodal` | multimodal, modality, ADT, CITE-seq, ATAC, chromatin, multiome, WNN, surface protein |
| `milo` | Milo, abundance, neighbourhood, composition, proportion |
| `communication` | communication, cell-cell, intercellular, ligand, receptor, CellChat, CellPhoneDB, NicheNet, crosstalk |
| `cnv` | CNV, copy number, inferCNV, malignant, tumour, cancer, aneuploid |
| `rare_cell` | rare, doublet, multiplet, small / minor population, low-abundance, scDblFinder |

Rules around the map:

* `DE` / `DEG` / `GO` are matched case-sensitively (`(?-i:...)`), or "de" and
  "go" would match ordinary words.
* **`design` supplied** -> `integration` also runs (it always did), so the stated
  design is checked whatever the question says. `design` is handed only to the
  checks that take it (`integration`, `annotation`).
* **No keyword matches** -> the default battery: `integration`, `annotation`,
  `de` (all milliseconds, applicable to any object); `scope = "advanced"` adds
  `trajectory` and `rare_cell`. `cnv` (about 9 s here: it probes inferCNV/JAGS)
  and `communication` (about 1 s) are never defaults. `diagnostics_basis` says
  `"keyword"`, `"design"` or `"default"`.
* **There is no readiness check for ambient RNA / decontamination**, so those
  words route nowhere; such a question gets the default battery.
* `rare_cell` covers doublets (`check_rare_cell_readiness()` reports the
  `RunDoubletFinder()` inputs).
* The design-clarification gate (the `clarification_required` warning) now keys
  on the `integration` pattern. It used to also fire on `trajectory`, `root` and
  `reference`; those words now route to their own checks instead of raising the
  integration questions. Batch / condition / sample / subject / patient / donor
  questions behave exactly as before.
* Reported on the result: `metadata$diagnostics_run` (e.g. `"trajectory_readiness"`),
  `metadata$diagnostics_basis`, `metadata$diagnostics_unavailable` (checks that
  errored; their entry is `list(status = "not_available", reason = )`, as the
  integration check always was). The same `diagnostics_run` is in the context
  the model sees, and the system prompt tells it to make no claim about a domain
  that is not listed.
* A test asserts that the map names equal the live exported `check_*_readiness`
  set, so a fifteenth check cannot ship unrouted.

## 4. Open defect found on the way (not in this change's files)

`AIInvestigate(sce, q, design = <any design>)` already crashed before this
change, and the routing makes it reachable from more checks: when a readiness
result carries `questions = character(0)` (its "ready" state), the outbound
payload sanitizer fails with `subscript out of bounds`
(`R/ai-privacy.R`, `sclet_ai_payload_bound_text()` does
`as.character(value)[[1L]]` on a zero-length vector; the caller already handles
an empty result as "empty or unsafe text"). Reproduce:
`sclet:::sclet_ai_sanitize_context(NULL, list(questions = character()), privacy = "standard", user_consent = FALSE)`.
Fix in the callee (return `character()` for a zero-length value), not by
wrapping the checks. The last test in `test-ai-entry-points.R` skips itself
while the defect exists and arms itself when it is fixed.
