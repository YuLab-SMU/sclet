<!-- This file is the development-journal form of the NEWS.md section that was headed "sclet 1.1.0.001"; it is kept verbatim, and NEWS.md carries the user-facing "sclet 1.2.0" section instead. -->

# sclet 1.1.0.001

## Milo now accepts the design confirmation its own plan performs

`run_milo`'s prerequisites gate read only the object, so a plan of the form
`confirm_design -> run_milo` -- the canonical way to satisfy the gate -- was
refused before either step could run: a confirmation written by step 2 does not
exist on the object while step 3 is validated. `run_integration` already accepted
that promise; Milo's gate did not, so two gates enforcing one rule disagreed.
Found by the offline execution sweep, not by reading the code.

## API design audit: one deprecation, one contract, one abstraction

- `RunStandardPipeline()` is marked **deprecated** in favour of
  `RunBasicWorkflow()`. Two default pipelines in one package left a user choosing
  between identical-looking spells with different names. It still works and is
  not going away; the note is explicit that the `npcs`/`dims` split (compute 50,
  consume 30) has no `RunBasicWorkflow()` equivalent.
- `check_cnv_readiness()` returned `ready` plus its own diagnostics while the
  other twelve readiness checks share `status` / `checks` / `blocked_actions` /
  `questions`, so any loop over readiness had to special-case CNV. It now fills
  the shared fields and keeps its diagnostics; a test asserts every exported
  readiness check follows the contract.
- The analysis getters shared one twenty-line template ten times
  (`get_cellchat`, `get_supercell`, `get_cellrank`, ...). They now call one
  helper. The first abstraction silently changed which record the legacy
  fallback accepted -- SuperCell's legacy key is `"supercell"` while its state
  type is `"aggregation"`, CellRank's is `"cellrank"` under `"trajectory"` -- so
  the helper takes those explicitly and the behaviour is pinned by comparing the
  old and new implementations on the same fixtures.
- `inst/skills/sclet-analysis/SKILL.md` gains a table mapping the six AI entry
  points to the situations that distinguish them, plus three rules: a review is
  not a plan, `AskAI()` records nothing, an audit chain is not a planner.

## Book and README now match the shipped API

Five places in the documentation described an API that had moved. Each was
checked against the live package rather than against the other docs:

- `ai-in-package` quoted a privacy warning the chapter's own fixture never
  raises. `requires_user_consent` is FALSE on that object, so the sentence
  "Fields requiring consent were redacted" cannot print, and `privacy_consent =
  TRUE` does not bring the field back: `active_states.clustering` is withheld by
  the aggregation rule, not by consent. It also named a field that the scanner
  allows (`features.hvg.*`). The text now quotes the warning that is actually
  emitted and explains what does leave the object -- the clustering, as
  `group_N` codes with per-group counts.
- "the planner is shown only its eleven actions" went stale when
  `run_imputation` and `run_diffusion_map` joined the beginner registry (13
  now, 12 planner-visible). The count is no longer asserted in prose.
- `sclet_copilot()` was taught as the way to ask a question; its own
  documentation calls it a compatibility facade and `ai-quickstart` already
  uses `AskAI()`. The chapter teaches `AskAI()` and names the old one as the
  compat spelling.
- the `scletAI()` status table listed three outcomes and omitted
  `stopped_by_condition`, the one a reader of a stopped round actually meets.
- the registry-refusal quote was missing the tail the engine appends
  ("(or pass a registry that contains it)").

`stop_conditions` had no mention anywhere in the book, while the driver chapter
said "a plan has no conditional steps" -- true for routing, no longer the whole
rule. The driver chapter now has a section on them with an executed example
(a round that stops at 1 of 2 steps), and the rule is stated as *no routing*,
with the distinction drawn.

`RunStandardPipeline()` is deprecated in its Rd but the book still recommended
it as "your best friend" and two chapters called it in executed chunks; the
README still listed it as the co-equal short form. All three now lead with
`RunBasicWorkflow()` and say what does not transfer when porting (the
`npcs`/`dims` split has no `RunBasicWorkflow` equivalent).

README.md is generated from README.Rmd. Regenerating it also surfaced a standing
drift: `b962bf7` hand-edited README.md with the `scletAI()` section and never
put it in README.Rmd, so every later regeneration silently deleted it. The
section is now in the source where it belongs.

## stop_conditions: making them stop was only the first quarter of the job

The previous entry made `stop_conditions` evaluate. A second check found that
the result never reached a reader, in three separate places, each with its own
reason to drop it:

- **The ledger threw the fields away.** `sclet_ai_record_execution()` rebuilds
  `params$steps` through a whitelist, and that list did not include
  `stopped_by_condition` / `stopped_reason`. The round recorded
  `summary$status = "stopped_by_condition"` while the step that triggered it
  read as an ordinary `completed` -- so a reader saw a normal step list that
  simply stopped one row early, with nothing saying why.
- **The report table never showed it.** `sclet_ai_report_steps()` renders a
  status column, and a stop step IS `completed`. The table now carries a line
  beneath it: which step ended the round, that later steps did not run, and the
  condition's own reason.
- **The reason text said nothing.** With `field = "reduction"` it read "it
  completed", which is true of every step. Three cases now: a named field
  reports that field exists in the output; a field-less `exists` reports that
  the step produced an output; a comparator reports `(observed X, check Y)`.

Also: the evaluator read the evidence ledger after EVERY step, though most
plans carry only `action_output` conditions. It now reads it only when a
condition actually references evidence.

The lesson worth keeping: a value written into a result object is not recorded,
not rendered, and not read. Four whitelists, headers and phrasings stand
between an execution and a reader, and the previous pass only cleared the
first.

## Audit pass: the spec that never ran, and the code that could not surprise you

A code audit before shipping found eight structural problems, all in code this
repo owns. Each is a class this file has seen before under a different name.

**`stop_conditions` were validated and stored, and never evaluated.** The plan
schema normalised them, `ValidateAIPlan()` refused unresolvable references, and
`ExecuteAIPlan()` stored them as `stop_conditions_preview` -- and then walked
past them to `completed`. A user writing "stop if a step doublet-rate exceeds X"
had a decorative field, not a brake. The evaluation runs after each step commits
and before the next starts. Three separate defects blocked the first working
implementation, which the pins cover: `exists` is the normalize-default but has
no case in the comparator, the reason message referenced `observed` on the
exists branch where it does not exist, and "the referenced step has not run yet"
is not the same as "the condition is true".

**Six `requireNamespace("digest")` fallbacks were dead, and two of them allowed
leaking data.** `digest` is in Imports (a hard dependency), so the "no digest"
branches never ran. Two of them built ids FROM the raw payload directly --
`cci_0.1,0.2,0.3` -- instead of hashing it, on a path the privacy layer claims
only ever emits codes. All six gone; the identifiers now always come from
`digest::digest()`.

**Fifty-one actions each wrote THREE fields that tracked each other with zero
exceptions.** `returns = "sce"` was always `mutates_object = TRUE` was always
`requires_confirmation = TRUE`. `AIAction()` now derives the second two from
`returns` (one derivation existed; this adds the other), the explicit fields in
the registrations are gone (~100 lines of boilerplate), and an action that
contradicts itself is now impossible to write.

**Seventeen `tryCatch(..., error = function(e) list())` calls hid programming
errors.** `sclet_get_state_records()` only raises when its `type` argument is
invalid, so wrapping the call meant "the programmer mistyped `detest`" produced
"this object has no detest records" silently. Fourteen of them took hardcoded
type strings; all of those are removed.

**Five helper functions were dead code.** Verified by a strict grep across R/,
tests/ and inst/ including dynamic references: `sclet_ai_data_support_gate_for`,
`sclet_ai_dependency_hash`, `sclet_ai_design_confirmation_roles`,
`sclet_ai_multimodal_kinds`, `sclet_ai_tool_description`. ~80 lines deleted.

**The planned-state-records table got a regression test, not a rewrite.** Its
cross-type entries (run_fate_analysis recording trajectory/cellfate) cannot be
auto-derived, so rewriting it would only move the bug. Instead, one test asserts
that every action whose handler calls a record-writer also has a promise in the
table -- adding an action and forgetting the entry now fails a test, not the
next milestone.

Net: –49 lines of code, one new real behaviour (`stop_conditions` actually
stop), no new dependencies.

## Two exported analyses no plan could reach

Sweeping every `Run*` function against the registry found three with no action.
One was a false alarm -- `RunGRN` is an alias that forwards to `RunSCENIC` under
`method = "SCENIC"`, which `run_scenic` already covers, and giving it a second
action would let a plan score the same object twice. The other two were real:

- **`run_diffusion_map`** -- `RunDiffusionMap` returns an SCE and writes a `DM`
  reduction, but the dimred group offered only PCA and UMAP. Driver-only: a
  diffusion map is an alternative view of the same manifold, and choosing it
  over UMAP is the user's call. No evidence node, because the callee logs the
  command and writes no state record -- there is nothing to cite.
- **`run_kegg_scoring`** -- `RunKEGG` downloads the pathways, maps ENTREZ to
  SYMBOL and delegates scoring to `RunGeneSetScoring`, so this sits in the
  geneset group rather than getting a group of its own. Driver-only because the
  species code cannot be inferred from the object.

Two traps while wiring KEGG, both of which produce failures that name the wrong
thing:

- **`RunKEGG` returns `list(sce =, markers =)`, not an SCE.** Reading it as the
  object dies on the first `metadata()` call -- the exact shape that shipped
  `run_milo` broken. The handler unwraps `$sce`, and a test pins that the round
  completes with a real SCE.
- **The evidence value cannot be called `n_pathways`.** The privacy deny list
  matches the substring `path` (local file references), so `n_pathways` and
  `pathway_count` are both refused and the step dies with "evidence$values
  contains unbounded or private values" -- a message that names neither the
  field nor the reason. The value is `n_sets`, which is what it counts.

Also measured: `RunKEGG` fails on any object smaller than the largest pathway,
because UCell's `maxRank` cannot exceed the matrix's row count and KEGG's
biggest set is 1589 genes. The action passes `maxRank = 5000` through `...`
(the callee has no formal for it), which is what makes the function usable on a
2,000-gene object at all.

Registry: 49 -> **51** actions. Coverage rows and a pin file
(`test-ai-unreachable-analyses.R`) land with this change.

## Spatial and multimodal: the callees that could not succeed, and one that lied

Two spatial functions could not work for any input, one silently ignored its own
argument, and the cell2location environment could never be built. None of the
three was visible from a status report; all three were found by running them.

**`RunSpatialColocalization` and `RunSpatialNiche` asserted a contract their
callee does not implement.** SVP's `runGLOBALBV(features1=)` and `runLISA(features=)`
index ASSAY ROWS (`x <- x[features, , drop = FALSE]`), while this package's
spatial features of interest -- cell-type proportions from deconvolution -- live
in colData. The old code asserted `features %in% colnames(colData)` and passed
those names on, so the first use case could never succeed. Features now take two
paths: genes go straight to SVP, and numeric colData columns are promoted into
a standalone wrapper object whose assay rows ARE the feature names.

Three constraints on that wrapper, each of which fails SILENTLY rather than
erroring, and so each is pinned separately: the assay must be named `logcounts`,
coordinates must come along, and **`sample_id` must be preserved** -- without it
a multi-slice object is analysed as a single sample and returns a smaller answer
that looks right.

**`RunSpatialNiche` never tested the feature it was given.** `runLISA`'s formal
is `features` (plural); the old code passed `feature = feat`, which matched no
formal, fell into `...` and was discarded. Every run performed an all-feature
LISA and returned a result, which is why it survived: the wrong behaviour
produced a plausible object rather than an error.

**SVP's kNN graph has a hard 600-spot floor.** `.build.knn.adj` hardcodes
`knn.k.use = 600`, so `weight.method = "knn"` on fewer spots dies inside
`findKNN` with `'i' and 'j' must be positive` -- in SVP, not in the caller, and
passing `k` does not help. `weight.method` now defaults to `"voronoi"` (which
works at any size) and an explicit `knn` below the floor is refused with
`spots_below_knn_floor` naming the bound.

**The cell2location environment could not be built, and then could not be
used.** Four failures in a row, each hidden behind the previous one: the
original pin was unsatisfiable (cell2location 0.1.5 requires `scvi-tools>=1.3.0`,
which requires `anndata>=0.11`, while the pin said 1.2.2/0.10.7); a resolving
combination then built successfully and failed at import on `lamindb`; then on
`tiledbsoma`; then on `cannot import name 'deep_getattr'` because pyro 1.9.2
removed a function cell2location still imports. The working set is pinned with
all four traps recorded in `R/basilisk.R`, and it is verified by an actual
import -- "the environment built" is not the same claim as "the environment
works", which is the lesson the four failures cost.

Related: `sclet_gpu_env` does list `cell2location=0.1.5` and has it on disk, but
it fails to import on the same pyro conflict. Deconvolution is therefore CPU
only for now; the GPU path is a separate milestone, not a missing pin.

## Three actions, and what each one refuses to claim

`run_spatial_colocalization`, `run_spatial_niche` and `run_multimodal_registration`
join the registry (46 -> 49 actions). All three are evidenced against the
object, not the report:

- **The SVP pair evidence `associated`, not `measured`.** Lee is a permutation
  statistic (`permutation = 100` by default), so the node records how the number
  was produced -- feature count, spot count, sample count, permutation count --
  and never carries the Lee matrix: evidence values admit numbers and logicals.
  Both are `planner_visible = FALSE`, because which proportions to correlate is
  the user's modelling choice.
- **`run_multimodal_registration` says what it is not, in its first sentence.**
  It registers that a modality EXISTS; there is no WNN, no totalVI, no MOFA
  behind it. Its purpose is narrower than it looks: before it, the three
  multimodal read-only actions could only ever return a refusal, because nothing
  created the state record they read. Its gate reads the plan's own promise, so
  `register -> check_readiness` validates and runs inside one round -- the same
  defect class as M12's identity gate, where validation ran before execution and
  refused a plan whose earlier step was going to supply the missing state.

**A handler that reads the wrong field returns NA or 0, not an error.** Writing
these three cost that lesson three times: counts live under `summary` for the
spatial records and under `artifacts` for the multimodal one, and reading the
top level yields a silent `NA`/`0` that renders as a confident number. The
pins assert the actual counts (`n_features == 2`, `== 5L`) precisely so a wrong
path shows up red.

Evidence: `sclet-benchmark-ai/results/spatial_deconv.jsonl` (deconvolution on
`Visium_mouseCoronal`, 800 spots, 60/60 epochs, 5 abundance columns verified on
the object) and `.dev/spec-p6-spatial-multimodal.md` (rev 3, with the review in
`.dev/review-p6-spatial-multimodal.md`).

**What that deconvolution record does not say**, and any citation of it must
carry: the reference was derived from the same section (the only scRNA-seq on
this machine is human blood, which shares no genes with mouse brain), so it
proves the pipeline and says nothing about accuracy. Revisit when real paired
data exists.

### Review pass: five defects the code review found, all in this milestone

The P6 change was reviewed before shipping and five of its own defects came
back, four of them of the class this repository keeps re-learning:

- **An evidence node carried a number its own source could not reproduce.**
  Registration summed the feature counts of every modality into ONE node whose
  `source` was the first record: with ADT (5) and ATAC (7) the node said 12
  while `mm_ADT` held 5. There is now one node per modality, each named and
  sourced on that modality, and no aggregate -- a total across modalities
  belongs to no single record, so there is nothing honest to cite it from.
- **A branch that could never run looked like support.** A plain
  `SingleCellExperiment` carrying a `spatial` reduction was wrapped and handed
  to SVP, but `.check_coords()` honours a reduction only when its name arrives
  in `reduction.used`, which this call never passes. The branch is gone, and
  so is the `reducedDim` fallback in the coordinate helper that fed it.
- **A mixed feature set produced an empty error message.** Building the
  "unknown" list from names found in NEITHER rownames nor colData leaves it
  empty when the caller passes one gene and one column, so the message named
  nothing (`...:  .`) and `sprintf()` warned about unused arguments. It now
  says how many came from each side.
- **The gates let three kinds of impossible feature set through.** Mixed
  sources, unknown names and non-numeric colData columns all reached the
  handler and failed there, after a planning round had been spent. All three
  are refused at validation with a named reason.
- **`weight_method` was a parameter only SVP's spelling could reach.** Writing
  the underscore form -- the convention everywhere else in this package -- fell
  into `...`, matched no formal in SVP, and vanished: no error, and voronoi ran
  anyway. It is now a formal argument, both spellings reach the resolver, and
  an unknown value is refused instead of travelling onward.

Two smaller things the same pass fixed: an empty `features` vector now says so
before SVP is called, and the niche record no longer stores the LISA table
(`features` answers what was tested; the table can be large).

### Correction: the kNN path never worked, at any size

The review pass above added a kNN guard and a report claiming the path was
verified on 800 spots. Both were wrong, and the second one was a measurement
error worth recording.

`weight.method = "knn"` failed at **every** object size with `'i' and 'j' must
be positive` -- 200, 650, 700 and 800 spots, and with `k = 10` as well as the
default 600. The message names the neighbour count, so the first diagnosis went
after SVP's `knn.k.use = 600` default and produced a guard for a floor that was
not the cause.

The actual cause: SVP's `.build.knn.adj()` builds its neighbour matrix from
`rownames(coords)`, and `spatialCoords()` carries no row names. Every size
therefore failed identically. `sclet_spatial_coords()` now labels the rows with
the cell names, which is one line and makes the branch work -- verified by a
test that asserts the Lee matrix is finite, not merely that no error was
raised.

The 600-spot floor is real and separate: `findKNN` is asked for 600 neighbours
whatever the object holds, so a smaller object cannot answer. That guard stays,
with its comment corrected to say it was never the reason knn failed.

**The measurement error**: the "verified on 800 spots" claim came from a run
where the parameter had not actually reached SVP, so voronoi ran and reported
success. A green result from a parameter you have not proved was applied is not
evidence about that parameter -- the same class as "assert the artifact, not the
printed message", which this file already says twice.


