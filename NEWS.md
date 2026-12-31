# sclet 1.3.1.001

- `upgrade_state()` now migrates objects written before the `analyses` →
  `cache` rename: `sclet_get_state()` folds `state$analyses` into
  `state$cache`, unmapped flat keys are skipped instead of crashing
  (`subscript out of bounds`), and the flat-key table gains `trajectory`,
  `mapping` and `cellrank`. `metadata$batch_correction` migrates to the
  `integration`/`batchcorrect` record so `get_batch()`/`get_integration()`
  answer after upgrade.
- Read-only environment probes no longer build Python environments:
  `sclet_pywork_resolve_env()` honours `create = FALSE` (used by
  `sclet_env_path()`, `sclet_env_python_path()`, `sclet_gpu_status()`,
  `sclet_env_provenance()`), so `device = "auto"` device selection cannot
  trigger a multi-GB `uv pip install`. Lock-built environments now land in
  the sclet env root as `<env>-<lockhash>` so `sclet_env_check()` sees them.
- `sclet_env_check()` reports a real build marker (`.sclet-built` /
  `pywork-env.json`) instead of echoing `exists`; dead
  `sclet_pywork_device()` removed; `pywork` added to `Remotes:`.
- Tests: `test-ai-routes.R` and the CCI engine pin mock in the caller's
  namespace (`sclet`, not `sclet.ai`); basilisk references updated to
  pywork. `sclet.backends` 1.3.1.001 loads as a no-op (its hooks were
  removed with the basilisk layer).

# sclet 1.3.1

## Changed -- pywork is the sole Python engine; sclet.backends is no longer needed
- `sclet_pywork_env_root()` now uses `yulab.utils::user_dir("sclet",
  which = "cache")` (with `SCLET_ENV_ROOT` override), matching pywork's
  application-directory convention; the old `BASILISK_EXTERNAL_DIR`
  fallback is gone.
- Removed the unused `sclet_env_device()` / `sclet_gpu_env_for()` helpers.
- pySCENIC cisTarget database inputs are cached by their content hash, so
  a stale store entry cannot substitute a different database file.

- The `sclet.backends` hook registry (`sclet_backend_register()`) and the
  `engine` / `backend` / `python` arguments on the Python-backed methods were
  removed: pywork is the only engine, with no compatibility shim or switch.


- All seven Python-backed methods (scVI, cell2location, CellPhoneDB,
  pySCENIC, CellOracle, CellRank, RegVelo) now default to the pywork engine;
  the basilisk/reticulate branches and their callbacks were removed.
- Environments resolve natively through pywork from the exact lock files in
  `inst/env/` (`sclet_pywork_resolve_env()`), with `sclet_env_*` /
  `sclet_gpu_status` reimplemented as thin wrappers over pywork. `pywork`
  moved to Imports; `sclet.backends` dropped from Suggests and
  `sclet_backends()`.
- `sclet.ai` guards and fate backend defaults switched from basilisk/reticulate
  to pywork.

## Changed -- CellRank and RegVelo can run on the pywork backend

- `RunCellRank()` / `RunCellFate()` and `RunRegVelo()` gain `backend =
  "pywork"` (basilisk remains default pending real-data experience).
  CellRank emits mixed JSON/parquet outputs (terminal states, fate
  probabilities, lineage drivers); RegVelo emits a parquet velocity matrix
  plus JSON cell/vector statistics. `inst/env/cellrank.lock` and
  `inst/env/regvelo.lock` pin the working environments.

## Changed -- CellOracle can run on the pywork engine

- `RunInSilicoPerturbation()` gains `engine = c("basilisk", "pywork")`
  (basilisk remains default pending real-data experience). The pywork
  adapter uses a format-neutral mtx directory + TSV/CSV inputs (AnnData is
  assembled inside Python), parquet shift output bound to input IDs, and
  `inst/env/celloracle.lock` pins the working environment.

## Changed -- pySCENIC can run on the pywork engine

- `RunSCENIC()` gains `engine = c("basilisk", "pywork")` (basilisk remains
  the default while the pywork path gains real-data experience). The pywork
  adapter uses the mtx directory + parquet AUC (`ids = "input_cols"`),
  multi-path cisTarget database inputs, and `resume_from` checkpoints;
  `inst/env/scenic.lock` pins the working environment.

## Changed -- pywork is the default Python job engine

- **`RunIntegration(scVI)`, `RunSpatialDeconvolution()` and `RunCellPhoneDB()` now use `engine = "pywork"` by default.** The detached file-contract runtime replaces in-process `basilisk` callbacks for these three methods; `engine = "basilisk"` remains available as a fallback. pywork v2 contracts carry inputs, params, output descriptors, ID/dims checks and env gates in one `contract.json`, with exact package versions in `inst/env/*.lock`, parquet/mtx IO, content-addressed input reuse and job GC. `fastMNN` and `Harmony` are pure R and unaffected.

## Changed -- the AI layer and Python environments are optional packages

- **The AI layer moved to `sclet.ai`.** The planner, executor, report, skills,
  MCP server, copilot and agent kit now live there (`Imports: sclet`).
  `sclet` keeps the evidence ledger, claim grading, design confirmation and
  every `check_*_readiness()` gate, so recording, reading and printing analyses
  works without `sclet.ai`. With it absent,
  `GetAnalysisLedger()$available_actions` is empty and attaching `sclet` says
  where the AI entry points live; with it installed the action catalogue is
  registered and the ledger reports the 41 planner-visible actions of the 54 in
  `AIDefaultExecutionRegistry()`.
- **The Python-environment layer moved to `sclet.backends`.** It owns the eight
  pinned `basilisk` environments, the lazy build logic and the interpreter
  runner; `sclet` installs without `basilisk`. The eight environment
  fingerprints are unchanged, so environments already built are reused. With
  the package missing, the dispatcher stops with a `sclet_backends_missing`
  error naming the package to install, `RunSCENIC()` (and the `basilisk`
  backend of `RunCellRank()` / `RunRegVelo()`) raises `sclet_package_missing`,
  and `RunInSilicoPerturbation()`, `RunSpatialDeconvolution()` and the scVI
  route in `RunIntegration()` name `sclet.backends` in a plain error.
- **Installing `sclet` no longer pulls in either satellite.** `sclet.ai` and
  `sclet.backends` are no longer in `Remotes`, so
  `remotes::install_github("YuLab-SMU/sclet")` and `pak` install only `sclet`.
  `sclet_backends()` still lists both with their GitHub source, and
  `sclet_install_backend()` installs them. The README, `?sclet-api` and
  `?sclet-ai-loop` use `sclet.ai::` for the AI entry points and give the
  install commands.
- **`sclet_internals()`** is the one hatch the companion packages use for the
  state contract (263 helpers); it is documented as an unstable interface.

## Changed -- one record store behind every getter

- **Every record has the same shape.** One validator fills the absent
  `method`, `inputs`, `artifacts`, `params` and `summary` fields, requires
  `artifacts` to be a named list, and attaches class `ScletRecord`; records
  stay lists, so existing readers and saved objects keep working.
- **Every typed getter reads typed records only.** `get_annotation()`,
  `get_mapping()`, `get_integration()`, `get_spatial()`, `get_colocalization()`,
  `get_spatial_niche()`, `get_perturbation()`, `get_rare_cells()`,
  `get_perturbation_priority()`, `get_detest()`, `get_enrichment()` and the
  four communication accessors resolve through one record lookup; they no
  longer read the flat `analyses` table or build a record from `colData`. On an
  object written by an older release, `has_annotation()`, `has_mapping()` and
  `has_integration()` are `FALSE` until `upgrade_state()` has been called;
  freshly computed objects are unaffected.
- **`upgrade_state()` converts an old object.** It is exported, idempotent and
  a no-op on a current object. It writes annotation, mapping and integration
  records where readers used to invent them, moves the HVG selection out of
  `state$features`, moves every legacy flat `analyses` entry and legacy
  `metadata` slot to a typed record under `legacy_<type>`, keeps one previous
  version per record id, and stamps the record schema. Run it once on an old
  `.rds` before using the typed getters.
- **A re-run is a revision.** Records carry a `revision`, one previous version
  is kept under `states$previous`, replacing a record no longer warns, and an
  identical re-run does not count as a revision. `states$superseded` is gone;
  `replace = FALSE` still refuses a different value.
- **The HVG selection is an analysis record.** `FindVariableFeatures()` writes
  a `preprocess`/`hvg` record (`artifacts$n`, `$method`, `$rowData_cols`,
  `$selected`) which `get_hvg()` and `GetAnalysisLedger()` report; the old
  `state$features$hvg` key is still read on old objects.
- **The flat `analyses` table is now `state$cache`.** The cache is working
  state between steps and never a result home, and no exported accessor reads
  it. `BatchRemover()` writes its correction as an `integration` record (id
  `"batchcorrect"`) that `get_batch()` and `get_integration()` read.
- **A result stays in the record that computed it.** `RunCellChat()`,
  `RunCellPhoneDB()` and `RunNicheNet()` store `interactions` (and CellChat's
  `object`) in the typed record, and `RunSpatialColocalization()` stores the
  Lee `matrix`, so the writer and the accessor cannot disagree.
- **One declaration per record type.** Every type's label, accessors,
  predicates, writers, artifacts, status and the slot that natively holds its
  result are declared in one table, and the record validator and the list of
  record types are read from it.
- **`sclet_get_analysis_by_type()` and `sclet_legacy_analysis()` are removed**,
  as is `sclet_record_fallback()`; getters have one read path and derive
  nothing at read time.

## Changed -- Result(sce) marks which tasks have a result

- **`Result(sce)` shows recorded and not-run tasks when printed.** The 20-task
  list is still a plain character vector underneath, so `%in%`, `match.arg`
  and existing callers are unchanged; only its `print()` differs. Tasks with a
  result show `✓`, tasks without show `·` and the function that would produce
  them, and the header reports how many of the 20 have a result. A getter that
  errors is shown as not run; metadata tasks are read from the ledger or the
  command log.

## Fixed

- **`RunEnrichment()` records the parameters that change the answer.**
  `keyType` and `ont` now go into the enrichment record, and `keyType`, `ont`,
  `p_val_cutoff` and `logfc_cutoff` go into the command log, so `CommandLog()`
  and `GetAnalysisLedger()` can reproduce an enrichment run that did not use
  the defaults.
- **`RunCellChat()` names a gene-symbol mismatch before CellChat fails.** When
  no ligand or receptor in the selected CellChatDB subset matches
  `rownames(sce)`, the call stops with an instruction to map Ensembl IDs to
  symbols instead of failing later inside `identifyOverExpressedGenes()` on an
  empty `data.signaling`.
- **The `Result()` hint for trajectory names the exported entry point.**
  `RunSlingshot(sce)` is suggested instead of the internal
  `RunSlingshot_trajectory()`.
- **An old CellRank trajectory record without a `status` field is read as
  completed**, not as a failed run, when the record is resolved.
- **`upgrade_state()` reports what it cannot complete.** A record missing its
  `type` or carrying a scalar `artifacts` is repaired; a record that still
  cannot be completed warns and leaves the schema unstamped, so a later
  upgrade can retry.
- **Identical re-runs no longer record a spurious revision.** The timestamp
  each writer stamps and the order of list fields are no longer treated as a
  change in the result.
- **`sclet_env_check()`'s `python` and `packages` columns no longer come back
  empty.** The environment record they read is parsed with `jsonlite`, which is
  now an `Import` rather than a suggested package.
- **A failed `sclet.backends` load clears only that package's ten hooks**,
  leaving custom hooks intact; `sclet_backend_register()` validates every entry
  before applying any, and a broken installation raises
  `sclet_backends_missing` like an absent one.
- **An erroring AI catalogue hook no longer breaks `GetAnalysisLedger()`.** It
  returns an empty action list with the message attached as `catalogue_error`,
  and `sclet_ai_catalogue_unregister(fn)` clears the hook only when it still
  holds `fn`.
- **`sclet_install_backend()` returns cleanly with a message** when
  `confirm = TRUE` in a non-interactive session.
- **The attach message gives a working install command.** When `sclet.ai` is
  absent it points to `remotes::install_github("YuLab-SMU/sclet.ai")` instead
  of an `install.packages()` call that cannot find the package.
- **`?sclet-api` lists `sclet.ai::NextAI()` with the model-bound entry points**,
  which need `aisdk` and a provider key.

# sclet 1.3.0

## Added -- optional backends you can list and install

- **`sclet_backends()` lists every optional package** with the source it comes
  from (`CRAN/Bioconductor` or `GitHub`) and the spec an installer needs. The
  list is derived from `DESCRIPTION` (`Suggests`, `Enhances`, `Remotes`), so it
  cannot drift from what the package declares.
- **`sclet_install_backend("CellChat")` installs one.** It uses `pak` when it is
  available -- it resolves CRAN, Bioconductor and GitHub sources together and
  reports the system libraries a build needs -- and falls back to
  `BiocManager::install()` or `remotes::install_github()` otherwise. It is an
  explicit call on purpose: `sclet` never installs a package while an analysis
  runs, because what a run would install depends on when it ran and a failed
  build in the middle of an analysis is worse than a refusal at the start.

## Fixed -- the first UMAP came out as a ring

- **`RunBasicWorkflow()` scaled every gene, so its PCA used every gene.**
  `ScaleData()` records the rows it scaled, and `RunPCA()` on the `scaled` layer
  narrows the matrix to those rows; calling `ScaleData()` without `features`
  recorded all 32,738 of them, so the default could not narrow anything and the
  PCA ran over a matrix that is mostly zero-variance. On pbmc3k (2,700 cells)
  the first UMAP was a hollow ring with 10 clusters; with the 2,000 variable
  features it is the usual eight well-separated ones. `RunBasicWorkflow()` now
  passes `VariableFeatures()`, and `test-run-defaults.R` pins the recorded
  feature count, the PCA subset and the cluster count.

## Fixed -- plotting a gene the object keeps under another name

- **`Plot(sce, "feature", features = "CD3D")` works on an object whose row names
  are Ensembl IDs.** Such objects keep symbols in `rowData`, so the gene was not
  found, ggsc returned `NULL`, and the error was `'data' must be of a vector
  type, was 'NULL'`, which names neither the gene nor the object. Features are
  now resolved through the symbol columns of `rowData`, the panels are titled
  with the name the caller wrote, and an unknown gene reports what was searched.
- A feature plot now defaults to a non-scaled layer. `RunBasicWorkflow()` leaves
  `scaled` active, so the plot was showing z-scores with negative values instead
  of expression.

## Changed -- installing sclet

- **The README now installs with `pak::pkg_install("YuLab-SMU/sclet")`.** A
  clean install was measured end to end in an empty library: it pulls on the
  order of 150 packages and needs about a dozen system libraries, which `pak`
  reports. `remotes::install_github()` still works, but it looks for
  dependencies only in `getOption("repos")`, so it needs Bioconductor
  repositories configured first.
- **`Depends: R (>= 4.4.0)`** (it said 4.1.0). The dependency chain already
  requires 4.4 -- `scater` -> `BiocSingular` -> `rsvd` -- so on R 4.1-4.3 a
  from-scratch install would fail inside the chain rather than at the door.

## Added -- one entry point per question, for a person and for an agent

- **`Next(object)` (alias `Doctor(object)`) is one call that answers "what now?"** It
  collects the object status, the recorded checks, every readiness gate and the
  design audit, then prints a short brief with concrete next actions instead of
  making the reader assemble four print methods. `depth = "quick"` is the
  default: the two backend-loading gates are deferred to `depth = "full"`, which
  took a cold call from ~11 s and 131 namespaces to ~0.25 s and none.
- **`Result(object, what)` reads a stored result by task name**, so a script does
  not have to know the typed getter, the engine key or the record id. A missing
  analysis returns a classed `not_run` value that names the task and the
  function to run, rather than `NULL`.
- **`Plot(object, what)` routes a first plot** to `DimPlot()`, `CellDimPlot()` or
  `FeatureDimPlot()` using the object's active reduction and identity, and
  `Plot(marker)` reads the gene names from the marker table's row names.
- **`NextAI(object, question =)` is the explicit, opt-in model reading** over
  `Next()`: `Next()` itself stays deterministic and key-free, `NextAI()` reuses
  its structured result, and the privacy allowlist keeps the navigator summary
  intact on the way out.
- **`ai_instruction()` is the one command to hand an external agent.** It prints
  the path to the shipped onboarding note, which points at the skills and the
  MCP server; the driver skill, the README and `?sclet-ai-loop` all lead there.
- **`AIClaimLevels()` publishes the claim and finding vocabularies as data**, so
  an agent validating a finding's ceiling does not have to hard-code the
  strings.
- `?sclet-api` is a tiered map of the exported surface whose MCP section follows
  the core/advanced tool split, and `?sclet-internals` the on-demand concept
  page; the AI print footers are unified across the entry points, and the book
  gained task-recipe and AI-loop indexes.

## Changed -- the home screens say less and point further

- `Next()` collapses the optional mainlines to a count, folds "can wait" to
  three items, names the five core verbs on the first screen and shows the real
  blocker when a step is not ready. Post-workflow `Status()` ends with a
  concrete next step, shows the analysis count rather than the names, and
  `next_steps` gained a recommended-action shortlist.
- `next_steps`, `result_data` and `plot` are exposed over MCP, and tool
  discovery is tiered into core and advanced, so an agent meets the entry points
  before the catalog.
- The AI action schemas publish the canonical parameter names (`n_features`,
  `n_pcs`, `group_by`); legacy plan parameters are normalized before validation
  and every handler still accepts both spellings.
- Long Python-backed steps (environment builds, SuperCell, Milo, inferCNV) print
  short `sclet:` progress lines with elapsed time;
  `options(sclet.quiet_progress = TRUE)` silences them.
- `Next()` prints friendlier English gate labels in the console, while the
  machine fields keep the canonical gate ids an agent reads.

## Fixed

- **`RunCellChat()` needed a base matrix and could receive a `DelayedMatrix`.**
  A `Read10X(backend_dir =)` or `TENxPBMCData` object now goes through a
  dimname-preserving sparse conversion instead of failing inside CellChat.
- **`Plot(marker)` used a gene column the marker table does not have**, so it
  reported "no result" for a table it had found; it reads the row names now.
- The MCP navigator's `capture.output()` is qualified, and the `data_scale` gate
  reads the canonical `n_pcs` (falling back to `ncomponents`), so a plan that
  uses either spelling is gated against the object it runs on.

## Added -- the MCP surface a newcomer agent needs

- **`explain_object` summarises a session object in plain language** -- what it
  contains, what is active and what to do next -- so an agent starting out does
  not have to decode `inspect_object` output.
- **`run_action` gained `dry_run = TRUE` and `include`.** An agent can validate
  and preview a registered action without mutating the object (matching the
  registry path's default), and a refusal now says whether to retry with
  `include`, satisfy the gate through `run_r`, or re-validate on the current
  object.
- **`list_actions` and `report` describe themselves.** `list_actions` emits
  parameter types and enums from the registry and groups the actions by newcomer
  stage; `report` names the claim-level vocabulary and requires evidence node ids.
- **`list_evidence` reports values, source, fingerprint and dependency group**,
  so an agent cites real evidence ids instead of inventing `evidence_refs` the
  claim audit cannot resolve. `inspect_object_data` and `check_analysis_data`
  return JSON with every level and check row.
- **The registry payload carries full action contracts** -- input/output schemas,
  side-effect flags, cost and planner visibility -- instead of a clipped
  name-only catalog, and `GetAnalysisLedger()` exposes every registered action;
  the catalog is excluded from the fingerprint, so refreshing it never looks
  like an object change.
- **`run_action` appends a JSON payload of every result**, and MCP reports carry
  `round_status` and `execution_id`, so `previous_round` no longer answers
  `unknown`.
- **Agents get an ordered bootstrap and a route rule** in the injected project
  instructions and tool descriptions: `list`/`load` -> `inspect` -> driver skill
  -> analysis skill -> `list_actions`; `run_action` for one registered step,
  `run_r` for free code, a plan for many. The `sclet-driver` skill now carries
  the execution contracts (object-bound validation, role-to-column design
  promises, evidence-id rules, claim ceilings) that were only in `man/` and
  `AGENTS.md`.
- **`sclet_mcp_server()` builds the server without starting it**, for embedding;
  `ServeMCP()` remains the one-call entry.

## Changed -- console output leads with plain language

- **All 14 `check_*_readiness()` results print as `Ready` / `Not ready` /
  `Needs your decision`**, with their questions and a `Next` line; the structured
  fields are unchanged for code.
- **Check and comparison getters print a verdict in words** -- normalization,
  composition, design audit, communication comparison -- with key counts and
  notes. `get_detest()`, `get_enrichment()`, `get_hvg()`, `get_graph()`,
  `get_integration()`, `get_milo()` and `get_cellchat()` return a classed record
  whose console view is a few plain lines, with every field still available to
  code and to the AI layer.
- **`Status(sce)` prints a short actionable summary**: matrices, plots, graph,
  recorded analyses and one concrete next step. The full list is unchanged for
  code and `str()`.
- **Warnings and errors lead with a plain sentence.** A supersede warning points
  at `GetAnalysisLedger()`; an empty NicheNet result explains how to fix it; an
  evidence conflict keeps its code in the condition class while the message says
  what to do.
- **Three common failures now say what to change**: a missing batch column lists
  the available columns, an empty gene overlap explains how to map the gene
  space, and empty enrichment cutoffs name the parameters to adjust. An unknown
  reduction or graph lists the valid names and the function that creates them.
- **Execution prints failed steps and a next action**, and the analysis, plan,
  result and graph prints translate task codes and validation errors into plain
  labels. Four refusals name the next action: a forward dependency says which
  step to move after, a fingerprint mismatch says to re-validate on the current
  object, and a prerequisite failure names the gate and says to fix it, then
  re-validate.

## Changed -- the README teaches before it catalogs

- A newcomer glossary defines the ten load-bearing words at first use, the
  question-to-function index sits above the mainline catalog, and install and
  the first plot share one card.
- The data-free happy path (`mockSCE` -> `RunBasicWorkflow()` -> `Status()` ->
  `DimPlot()`) is canonical, with the 10X route marked as an extension; mainline
  entries point at their `check_*_readiness()` gates; a mainline
  argument-vocabulary guide lists the canonical names beside the spellings users
  actually meet.
- `AIPlanAnalysis()` (asks a model for a plan) and `RunAIPlan()` (validates and
  executes a plan you already wrote) are no longer described as one thing, and a
  short section tells a human what to ask an agent, what behaviour to expect, and
  the three checks to run before trusting the result.

## Fixed -- what the December real-data pass corrected

- **A rewritten analysis id no longer erases the old record silently.**
  `sclet_set_analysis()` warns and archives the previous value under state;
  reusing an id with different values warns, archives, and can be refused with
  `replace = FALSE`.
- **`RunMilo()`, `refit_milo()` and `RunSlingshot()` no longer change the
  caller's random stream.** They seeded without restoring `.Random.seed`, so
  every later simulation in the session silently changed.
- **An all-zero cell no longer poisons `logcounts` with `NaN`.** It stays an
  all-zero profile, with a warning.
- **A failed TMM/voom fit no longer reports a confident 0% retained.** The error
  is captured, a warning is raised, and the verdict is `comparison_unavailable`
  with `NA` shares.
- **`AuditDesign()` and `RunIntegration()` no longer blacklist every column whose
  name ends in `type`.** `genotype`, `treatment_type` and `sample_type` were
  discarded, so a perfectly confounded batch went unseen.
- **`CheckComposition()` pairs on every covariate the DE used** -- sample keys use
  all covariates and the pseudobulk sample ids, and `sample_keys` is exposed on
  the result so the pairing is auditable -- **and by the contrast's actual level
  names**: the paired test hardcoded `prop.ctrl`/`prop.stim`, so a
  `treated`/`untreated` design reported `composition_stable` with `p = NA`.
- **A failed environment probe is no longer cached.** `probe_status` is recorded
  and only successful version probes are cached, so a timeout or a broken Python
  cannot leave `available = TRUE` with empty versions.
- **CPM dilution is detected in either contrast direction.** A genome-wide median
  log2FC of +0.1 is the same takeover artifact as -0.1 with `ident.1`/`ident.2`
  swapped; the affected side is recorded.
- **`Read10X(backend = "HDF5")` keeps its backing store.** It wrote into a
  session tempfile, so a saved object pointed at missing data; `backend_dir` makes
  the directory persistent and the temporary default warns.
- **Shipped workflows stopped using deprecated spellings** --
  `RunTrajectoryWorkflow()` passed `n_components` and `CompareCommunication()`
  passed `group`, so ordinary calls warned -- and **`AuditDesign()` accepts the
  canonical `group_by`**, with `group` as a deprecated alias.
- **`GetCompositionCheck()` reads a composition check back from the ledger**, the
  getter `CheckComposition()` needed.

## Changed -- what the Milo GLMM path reproduces, pinned

- **`RunMilo(glmm = TRUE)` now has a reproducibility pin**, and the pin states
  the limit rather than hiding it. The neighbourhoods and the nhood counts
  reproduce on every run; a fresh process at a fixed OpenMP thread count
  (`OMP_NUM_THREADS = 1`) reproduced the whole fit bit for bit on the datasets
  measured -- a reduced version of the book's Milo chunk and a synthetic
  fixture, while the full-size chunk was only measured at the default thread
  count. A re-run inside the same session does **not** reproduce `logFC` and
  `PValue`: miloR's solver starts from random values and its Fisher step falls
  back to NNLS on a knife edge, so the `seed` in a Milo record covers the graph
  and the neighbourhoods, not the GLMM fit. `test-milo-glmm-reproducibility.R`
  pins both halves, and `?RunMilo` now says what `seed` does and does not make
  reproducible.
- **`?RunMilo` documents the contrast form `glmm = TRUE` needs.** The GLMM design
  has an intercept, so `contrasts` must name the coefficient
  (`paste0(condition_col, level)`); the level form `"treat2 - treat1"` is
  translated to a pair of coefficients of which one does not exist in that
  design, and miloR stops with `solve(): solution not found`. The GLM path takes
  either form.

## Changed -- five usability fixes from the post-release audit

- Naming debt, second tranche: `FindVariableFeatures()` and `RunPCA()` now take
  `n_features` / `n_pcs`; `nfeatures` / `ncomponents` warn once per session and
  every internal call and example uses the canonical spelling. The getters
  `get_detest()`, `get_enrichment()`, `get_cellchat()` and `get_milo()` (and
  their `has_*` counterparts) accept typed record selectors such as `detest_id`
  and `milo_id`; a bare `id` still works but warns once.
- `RunBasicWorkflow()` now says when it reorders `steps` into dependency order
  or clamps `n_pcs` to what the object can support.
- The `gene_summary_table()` example builds its own marker table instead of
  referring to an undefined `pbmc.markers`; the `ServeMCP()` example builds a
  temporary RDS instead of pointing at an unshipped `data/pbmc3k.rds`.
- The README now includes the MCP path (`aisdk.mcp >= 0.1.4`, skills, client
  command) and points at the new book chapters for CNV and multimodal scope;
  the book has a CNV chapter and an AI refusals cheat sheet.

## Added -- the first naming-deprecation bridges

- Canonical argument spellings are `assay`, `group_by`, `name` (output records),
  `<type>_id` (input records), `n_features` and `n_pcs` (decision D1). A
  once-per-session warning now marks the first use of a legacy spelling;
  supplying both spellings is an error rather than a silent choice. The first
  tranche covers `RunStandardPipeline()` (`nfeatures`/`npcs`),
  `RunDiffusionMap()` (`n_components`), `AggregateExpression()`/`RunSingleR()`
  (`assay.type`) and `RunCellChat()` (`assay_name`/`group`). See
  `.dev/plan-2026-12-naming-deprecation.md` for the full vocabulary and the
  remaining tranches.
- `RunDiffusionMap()` keeps the `n_components` fields in its analysis records
  and the AI registry's action schema; only the R function argument changed.

## Changed -- the design audit now chooses the DE unit by default

- `RunDEtest(sce, group = )` no longer treats cells as independent by default.
  It computes the design audit on the contrast, uses the paired unit it names
  (e.g. `donor`) for the pseudobulk test, and records `unit`, `audit_verdict`,
  `audit_scope` and any recorded `audit_id` beside the result. If the contrast
  only exists inside one stratum, that stratum is used and recorded rather than
  silently mixed with the rest.
- `unit = "cell"` keeps the cell-level table, but records
  `pseudoreplication = TRUE` and downgrades the result to `role = "hypothesis"`:
  it describes the cells without supporting an inferential claim. The same
  downgrade happens when the audit finds no paired unit. `SetDERole()` and the
  AI report understand the new role. Explicit `covariates` still wins.
- First-run documentation: the README install list now names the packages its
  quickstart actually needs, the version badge reads from `DESCRIPTION`, the
  five-part book map is current, and a `getting-started` vignette ships with the
  source to accompany the online book. The AI chapters now use the GitHub
  install, name the `aisdk.mcp` prerequisite, and describe the real
  `RunAIAnalysis()` registry; a routine book render no longer embeds an error
  chunk.

## Changed -- GPU by default when a card is visible

- **`device` now defaults to `"auto"`** (it was `"cpu"`), and `"auto"` resolves against the
  environments rather than only the dedicated one: `sclet_gpu_status()` reports, per
  environment, whether torch sees a card, and `device = "auto"` uses whichever can. On this
  machine the scVI, RegVelo and cell2location environments already carry the CUDA build of
  torch, so those steps run on the card; an explicit `device = "cuda"` with nothing available
  is still an error, never a silent downgrade.
- **Every record says which device produced it** (`device = "cuda"` or `"cpu"` in the
  analysis record, and `environment` for scVI): a latent from a card and from the CPU are not
  bit-identical, and a reader cannot tell from the numbers.
- `sclet_gpu_status()` gained `environments`, `usable` and `would_use`; its old fields are
  unchanged.
- `sclet_gpu_env` is built and reports `torch 2.13.0`, `scvi 1.5.1`, `scvelo 0.3.4`,
  `cellrank 2.3.3`, `scanpy 1.12.3` on Python 3.12.16 (RTX 4090, 24 GB): `scVI`'s 400 epochs
  take about 25 s there.
- **Not every Python backend can use a card, and the environments say so.** Counting
  `torch.cuda`/`.cuda()` references in each stack: scvi 1698, regvelo 1340, cell2location 1709
  -- against 1-2 for cellrank (VelocityKernel + GPCCA are CPU implementations), celloracle,
  scenic and cellphonedb. Those four keep CPU environments: pinning CUDA torch into them would
  change the spec fingerprint and the download size without changing the speed, and
  `sclet_env_device()` reports `"cpu"` for them so their records say so.

## Added -- measured parity with a plain TMM + voom pipeline

- On Kang IFNB, sclet's paired default and a hand-written TMM + voom pipeline (same pseudobulk,
  same `filterByExpr`, same `~ condition + donor`) produce the **same statistics**: log2 FC
  Spearman 1.0000, zero sign disagreements, 46 of the top 50 shared, and on the 5,854 genes both
  tested, 1,978 vs 1,976 significant at |log2FC| >= 0.5 (835 vs 835 at >= 1).
- The remaining difference is sclet's post-hoc `min.pct`/`logfc.threshold` row filter, which
  removes rows *after* testing (both are recorded in the detest params). Setting them to 0 gives
  the plain pipeline's row set.
- `test-default-parity.R` pins this: a hand-rolled pipeline in the test, compared gene by gene,
  so a future change to the default cannot silently drift away from it.

## Fixed -- the reflection from running real data

Writing a 16-piece series meant sixteen real runs, and real objects are not `mockSCE()`. The
defects that surfaced are listed in `.dev/reflection-2026-12-real-data.md`; these are the
fixes:

- **The analysis store is keyed by the record id** (`"cellphonedb::run_a"`), not by the engine
  name. Two runs of one engine used to overwrite each other; the bare engine key still resolves
  to the newest run so older objects keep working.
- **`GetAnalysisResult()` and `ListAnalysisResults()` are exported** -- the public door to the
  store. Scripts and agents no longer need `sclet:::`.
- **`NormalizeData()` adopts gene symbols from `rowData` when the row names are empty**, and says
  so when neither exists. Two real objects in the series arrived that way.
- **A session that outlives an install refuses at the next call** ("sclet 1.3.0 loaded, 1.4.0
  installed: restart the MCP server") instead of dying inside lazy-load. The server's version is
  also what the handshake reports.
- **`run_scenic` and `run_in_silico_perturbation` are visible to the planner.** Hiding an action
  that needs user-supplied files stops a plan from asking for them; the handlers still refuse
  without the parameters.

Tests: test-dirty-objects.R (4), test-default-parity.R (3), test-mcp-session-lifecycle.R (3),
test-planner-visibility.R (2), and a two-run case in test-communication-compare.R.

## Fixed -- a record's structural fields are sendable

The outbound ledger payload refused `runtime`, then `analyses.<id>.type`, then `inputs` and
`artifacts`: every new structural field needed an allowlist entry, and its absence made the
whole payload un-sendable rather than merely incomplete (2026-12-05). `type`, `inputs` and
`artifacts` are classified as record structure now; the fail-closed default is unchanged for
anything that is not.

## Added -- a between-condition test for communication

- **`CompareCommunication()`** runs a communication engine on each condition and then tests the
  union of inferred ligand-receptor pairs at the donor level: the per-donor joint expression of
  the pair in its sender and receiver cell types, paired across the conditions, BH-adjusted.
  The engines' own p-values are permutations over cells and are **not** used for the
  between-condition claim -- the record says so.
- Pairs that cannot be tested are reported with the reason instead of being dropped: a complex
  ligand/receptor name is not a gene, and fewer than three donors cannot support a paired test.
- `GetCommunicationComparison()` reads it back; the record type `communication_compare` holds
  the two engine runs' ids, so the comparison points at the two tables it compared.
- This closes the gap a planning experiment exposed (2026-12-05): `run_cci` had no `condition`
  argument, so "compare the two groups" could only be two runs read side by side.

Tests: test-communication-compare.R (2).

## Added -- expression change or composition change?

- **`CheckComposition(sce, id, cell_type_col =)`** tests each cell type's share across the
  paired samples of a recorded contrast and measures how much of the contrast's gene list
  consists of markers of the types whose share moved the same way. The label column is
  required: a composition check without a label would have to invent one.
- Reported in three tiers, because the honest answer is often "suggestive": a share change is
  a finding when it survives BH over the cell types (`composition_contributes`), a hypothesis
  when it is consistent in at least 80% of the donors but does not (`composition_suggested`),
  and nothing when it does not move (`composition_stable`). The paired t-test falls back to a
  paired Wilcoxon when the differences are constant (a 0% -> 100% shift has no variance).
- On Kang IFNB the check reports `composition_suggested`: CD14+ monocytes -2.1 pp (paired
  p 0.018, BH 0.071, 88% of donors the same direction), NK +1.6 pp. The plain-R arm called the
  monocyte drop "consistent" without testing it; it is consistent, not significant.

Tests: test-composition-check.R (4).

## Added -- a batch correction that would also correct the biology is refused

- **`RunIntegration()` refuses when the `batch` column is (nearly) collinear with a design
  column.** On Kang IFNB every stim cell came from one 10x library and almost every control from
  another, so "first correct the batch" was the same operation as "remove the treatment"
  (2026-12-05). The refusal is a typed error (`sclet_batch_confounded`) that names the level and
  the share -- "`condition` = ctrl is 50% of the cells and 0% of them are in `batch` = b2" -- and
  points at `AuditDesign()` for the stratum where the contrast is identifiable.
  `allow_confounded_batch = TRUE` records the correction anyway.
- `sclet_batch_confounders()` is the computation behind it, shared with the identifiability
  check: a level holding a real share of the cells but almost none of one level of another
  column.

Tests: test-batch-identifiability.R (4).

## Added -- which contrast is the answer

- A run holds several `detest` records -- the paired analysis, a TMM/CPM re-check, a naive
  cell-level version kept to show the cost. `RunDEtest(role =)` now tags each one: the first
  contrast of a given question is `primary`, a later run of the same question is `sensitivity`,
  and `role = "naive"` / `SetDERole()` marks a deliberate wrong version. The role is in the
  record's params and summary, and [RenderAIReport()] opens with a **Primary contrast** section:
  with nothing marked primary it says so instead of presenting a conclusion.
- The report also lists a `detest` record's `role`, `group`, `covariates`, `normalization`,
  `gene_filter`, `median_log2fc` and `composition_suspected`, so the question, the unit and the
  scale are readable from the report itself.

Tests: test-de-role.R (3).

## Changed -- the paired pseudobulk default is TMM + voom

- **`RunDEtest(group =, covariates =)` now fits TMM-normalised counts with `limma-voom` and
  filters genes with `edgeR::filterByExpr`, not log2 CPM with a flat CPM>=1 rule.** The old
  default was measurably worse: on Kang IFNB it reported 3,745 genes with 2,690 "down" and a
  genome-wide median log2FC of -0.30, against 2,468 balanced under TMM -- a plain-R run found
  this against our own default (2026-12-05). Both choices are recorded (`normalization`,
  `gene_filter`, `median_log2fc`, `composition_suspected`) and remain selectable with
  `normalization = c("tmm", "cpm")` and `gene_filter = c("filterByExpr", "cpm")`, so an older
  record can be reproduced exactly.
- `CheckNormalization()` now reads the recorded scale and reports the dependence in the
  direction the record used: `primary`, `n_primary`/`n_other`, and the up/down retention of the
  recorded scale's calls in the other one.

## Changed -- the DE call reports when the scale is driving the answer

- The paired pseudobulk path (`RunDEtest(group =, covariates =)`) records
  `normalization = "cpm (log2(CPM + 0.5))"`, the genome-wide `median_log2fc` and
  `composition_suspected` in its design attributes, and warns when the median is at or below
  -0.1: the signature of a few genes taking over the libraries, which depresses every other
  gene and manufactures a "down" side. A plain-R run found this against sclet's own default on
  Kang IFNB (2026-12-05): 3,745 genes with 2,690 "down", median -0.30, against 2,468 balanced
  under TMM. The numbers are unchanged; the tool now says which scale produced them.

## Fixed -- the audit picked a QC label as the replicate

`AuditDesign()` chose the coarsest eligible column as the independent unit, so a QC label with
three levels (`multiplets`: singlet/doublet/amb), each carrying both conditions, beat `donor`.
An agent reading the audit for a Kang IFNB run reported it (2026-12-05): the unit it offered was
`multiplets`, and a contrast on it would have been meaningless. The unit is now the **finest**
eligible column (a coarser label answers nothing), and QC/derived columns (`multiplets`,
`doublet`, `qc`, `nCount`, `nFeature`, `percent.mt`, `phase`, ...) are not candidates at all.
On Kang the audit then reports `identifiable_within`, `within = batch`, `unit = donor`, 8/8.

## Added -- does the normalisation decide the answer?

- **`CheckNormalization(sce, id)`** recomputes a recorded pseudobulk contrast on the CPM scale
  and under TMM + limma-voom, and reports how much the answer depends on that choice:
  `spearman`, `jaccard`, `up_retained`/`down_retained`, and the signature of composition
  dilution -- a genome-wide downward shift in log2 FC when a few genes take over the libraries
  (`verdict = "composition_effect"`). Read it back with `GetNormalizationCheck()`; recorded as
  a `normalization_check` state beside the `detest` it checks.
- On the Kang IFNB contrast of 2026-12-04 the check reproduces the finding by itself: median
  log2 FC -0.297, 37% of the treated counts in genes that go up, CPM calls 3,960 genes against
  2,951 under TMM, with 99.6% of the up calls retained and 44.2% of the down calls. The "down"
  side is a normalisation artefact, and it is now a number, not an anecdote.
- `sclet_pseudobulk_counts()` is the shared builder (pairing rules, excluded combinations,
  minimum cells) behind both the DE path and the check, so the two cannot disagree about which
  cells entered the contrast.

Tests: test-normalization-check.R (4).

## Added -- a design audit: is this contrast identifiable, and at which unit?

Two experiments (2026-12-04, pseudoreplication and batch-vs-condition) showed that the
judgements which decide whether an analysis means anything were left to the agent: both runs
found the donor pairing, and each missed one thing the other caught (library confounding,
normalisation dilution). Those judgements are contingency tables, so they are now computed:

- **`AuditDesign(sce, group)`** answers the contrast's `verdict` (`identifiable`,
  `identifiable_within`, `not_identifiable`), the `unit` the data offers (the replicate) and
  its count per group, the `within` stratum when the contrast only exists inside one level of
  another column, and the `confounders`. Recorded as a `design_audit` state, bound to the
  fingerprint, read back with `GetDesignAudit()`.
- A **declared design role outranks the heuristic**: `ConfirmAIDesignSemantics(subject =)` is
  the unit even when another column happens to vary inside it.
- **`RunDEtest()` now asks the audit before a cell-level test** and warns when the data has an
  independent unit: "Cells are not replicates: the independent unit is `donor` (8/8). Pass
  covariates ...". The warning does not change the numbers; it stops a cell-level p-value from
  being read as if cells were independent.
- The state type `design_audit` is registered, so the audit is a first-class ledger record.

Tests: test-design-audit.R (5): paired design, a contrast only identifiable inside one batch,
one sample per condition, the recorded audit, and the warning.

## Added -- a check for a contrast that is also a batch difference

- **`CheckAnalysis()` gained `contrast_without_confounding`.** A contrast whose group column is
  nearly collinear with another design column cannot be separated from it: in Kang IFNB every
  `stim` cell came from one 10x library and almost every `control` from another, so the
  treatment effect and the library effect are the same contrast, and pairing by donor does not
  remove it. An agent reported the donor pairing and the excluded ctrl-only batch1 donors but
  missed this (2026-12-04); the loss-of-significance direction was visible in the numbers it
  reported (1,836 "down" genes against 850 "up").
- **The `detest` record now says which column was contrasted.** The condition path kept
  `group`/`covariates` in `inputs` and the simple path kept neither, so the record could say
  "pseudobulk limma, paired by donor" without saying *what* was paired. The check reads both
  places; the params table keeps `min.pct`/`logfc.threshold`/`min_cells`.

## Added -- which Python environment produced a number

- **`sclet_env_provenance()`** reports an environment's directory (the spec fingerprint), its
  Python version and the versions of the packages it exists for, and
  `sclet_record_env_provenance()` puts that into the object's `runtime` block. Every
  Python-backed record now carries it: SCENIC, CellOracle, RegVelo, CellRank, CellPhoneDB,
  scVI and cell2location. Before this a record said `method = "pySCENIC"` and nothing about
  which pySCENIC (asked by an auditor, 2026-12-04).
- `sclet_env_check()` gained `python` and `packages` columns: the same table now says what
  each environment contains, not only that it imports.

## Fixed

- **`RunCellPhoneDB()` needed gene symbols and got whatever the row names were.** On an
  object read by `read10xCounts()` the row names are Ensembl IDs, so CellPhoneDB filtered
  every gene away and the Python side stopped with `AllCountsFilteredException: All counts
  filtered`. Row names that are feature IDs are now mapped through `rowData`'s symbol column,
  summing duplicate symbols; symbols already present are left alone.

## Fixed -- what the ledger was not recording

Found by asking two agents the same six questions about one object, one with its ledger and one
without (the second question set is in `sclet-demo/comparison/ledger-qa/`). The ledger answered
most of them, and the audit then found what it was missing:

- **The runtime is recorded**: sclet, R, the platform and the versions of the packages whose
  numbers are stored on the object (SingleCellExperiment, SummarizedExperiment, scuttle, scater,
  bluster, igraph, presto, scran, basilisk, reticulate). Written once, on the first state write,
  and returned as `ledger$runtime`. Without it a record cannot say which version produced it.
- **`RunPCA()` records its seed**, and applies it: `irlba` starts from a random basis, so two
  runs of the same input differed by ~1e-4 and a UMAP rebuilt from raw data sat 14 units away
  from the stored one while correlating at .99.
- **The DE record carries what shapes the table**: `return.thresh`, `only.pos`, the test
  (`presto::wilcoxauc`), the p adjustment and the assay, alongside `min.pct` and
  `logfc.threshold`. The evidence node's `pvalue_threshold` is now read from that record instead
  of a hard-coded 0.05, which had disagreed with a table cut at 0.01.
- **Execution records keep the plan's rationale** (`inputs$rationale` and per-step
  `inputs$step_rationale`), not only what ran.
- **A file a step says it wrote is checked when the step is recorded**
  (`artifacts$declared_outputs`), and `CheckAnalysis()` reports the missing ones
  (`declared_outputs_present`).

## Fixed

- **`RunPCA()` on the scaled layer used every gene, including the unscaled ones.**
  `ScaleData(features = hvg)` scales only those rows; the rest of the `scaled` assay is
  the unscaled source spliced back in. Without `subset_row`, the PCA ran over all of it --
  mostly unscaled log expression. On pbmc3k that changed the components (PC5 |r| = 0.38
  against the HVG PCA) and dims 1:30, k = 20, resolution 0.8 gave 5 clusters instead of 9.
  Found when an external agent's MCP run omitted `subset_row`. With no `subset_row` on the
  scaled layer, `RunPCA()` now uses the rows `ScaleData()` scaled, as Seurat's `RunPCA()`
  uses its variable features. **Migration**: a pipeline that relied on the all-gene PCA
  after an HVG-only `ScaleData()` changes; pass `subset_row = rownames(object)` to keep it.
- The MCP `report` tool wrote a finding's citations as `evidence_ids`, but the engine reads
  `evidence_refs`, so every citation reached the report as a missing field and printed as
  `FALSE`. It writes `evidence_refs` and accepts either name.

## Added -- open R code over MCP, recorded and checked

- **`ServeMCP()`** serves sclet to an external agent over MCP (stdio, via
  `aisdk.mcp` >= 0.1.4) with a resident R session. The registry path let an agent
  do only what had been registered, so in the PBMC comparison it could neither
  filter cells nor sweep a resolution, which plain Seurat code did in a few lines.
  Here `run_r` runs any R code; what sclet adds is the record. Every call is
  written into the ledger of each object it changes as an `ai_code` record: the
  code, the parameters the agent declared, the object diff (cells and genes before
  and after, columns, assays, reductions, state records), printed output and time.
  A failed call leaves the objects as they were and is recorded as failed. Tools:
  `load_object`, `inspect_object`, `run_r`, `start_job`/`job_status`/`collect_job`
  (callr), `get_ledger`, `check_analysis`, `report`, `run_action`/`list_actions`
  (registered actions as tested recipes), `list_skills`/`read_skill`; skills are
  also served as `sclet://skills/<name>` resources.
- **`CheckAnalysis()`** reads the recorded steps back after the fact: cells removed
  without declared thresholds, cluster columns without parameters, cell-type-like
  labels without a recorded reference, failed steps. Checks report; they do not
  refuse.
- `RenderAIReport()` renders the code steps and the checks, and its result line
  counts check warnings; `ai_code` records are never picked as the report's
  record.
- `WriteAIAgentInstructions()` and the `sclet-driver` skill point an agent at the
  MCP server first and the registry path second.


## Changed -- clustering results will differ from 1.2.x

- **The shared-nearest-neighbour graph is now Jaccard-weighted, not rank-weighted.**
  `FindNeighbors()` builds its graph with `bluster::makeSNNGraph()`, whose `"rank"`
  weighting runs from 0 to `k - 0.5`. That made `FindClusters(resolution =)` depend on
  `k` as well: on pbmc3k the same `resolution = 0.8` returned 9 clusters at `k = 5`,
  9 at `k = 10` and **5 at `k = 20`**, while Jaccard returned 11 / 9 / 9. Jaccard weights
  are bounded in `[0, 1]`, so `resolution` means the same thing at any `k` and lands on
  Seurat's scale (Jaccard + `igraph::cluster_louvain()` at 0.8 gives 9 clusters on
  pbmc3k, where Seurat's own `FindClusters()` gives 9-10 at 0.5-0.8). Measured 2026-11-28
  after an external agent's plan produced 5 clusters where the user expected 9.
  `FindNeighbors(snn_type = "rank")` reproduces the old graph, and the type used is
  recorded in the graph record either way. **Migration**: a clustering made with 1.2.x
  will not be reproduced by 1.3.0 under the same parameters unless `snn_type = "rank"`
  is passed; the analysis records say which type produced the labels.

# sclet 1.2.3

Everything here comes from preparing the package for an **external agent** (Claude Code,
Codex, Cursor): the agent is the planner, `ValidateAIPlan()` / `ExecuteAIPlan()` are the
authority, and no provider key is needed anywhere.

## Added

- **`WriteAIAgentInstructions()`** -- a skill only fires if the agent knows it is in play.
  Asked "analyse this single-cell data" with nothing else, an agent writes its own
  Seurat/scanpy pipeline: it is not looking for a single-cell package at all. The fix is a
  line in the file the tool reads at start-up (`AGENTS.md`, `CLAUDE.md`), written between
  markers so a re-run updates it and the user's own content survives.
- **The two skills' descriptions now name the user's vocabulary** -- "single-cell RNA-seq",
  "clustering", "annotation", "integration", "trajectory", "spatial" -- so a skill catalog
  can match the request before the user has said the package's name.
- **`CloseAIRound()`** -- ending a round is two writes, not one. `ExecuteAIPlan()` writes the
  `ai_execution` record; the `ai_report` record the next round reads is separate, and an
  agent that skips it sees `first_round` for ever while `RenderAIReport()` has nothing to
  render (measured 2026-11-28, writing the external-agent loop: the skill said "render the
  report" without saying how the record comes to exist). `CloseAIRound()` writes it with the
  id the engine pairs on (`ai_report_<plan_id>`, `execution_id` carried through) and renders
  the report; a round whose execution did not complete is refused.
- **`ReadAIPlan()` / `WriteAIPlan()`** -- a plan travels as JSON. An agent is usually much
  better at emitting JSON than at writing nested R lists inside a shell command, and a file
  is easier to keep and re-run than a command line. The round trip keeps what the plan is
  judged on (action names, `params` including `"${step_id.output.field}"` references,
  `depends_on`, criteria, the context fingerprint) and drops the derived fields: a plan file
  is a proposal, and the validation belongs to the object it runs against.
- **`WriteAISkills()`** -- the four shipped skills written to a directory in the layout an
  agent tool reads (`.claude/skills/<skill>/SKILL.md`, Cursor rules, or an `AGENTS.md`
  paste), with the three target paths printed. Existing files are kept unless
  `overwrite = TRUE`.
- **`GetAIAgentPayload(what = "previous_round")`** -- the previous round is TWO records (an
  `ai_execution` and an `ai_report`); pairing them is the engine's job, not the agent's. The
  payload says `first_round` when there is nothing to compare against.
- **`GetAIAgentPayload(what = "registry")`** -- the actions this object can run with the
  parameter names each accepts, so an agent does not have to read the ledger to plan.

## Changed

- **A misspelt action name now gets a suggestion and the list of keys that exist.** Measured
  2026-11-28: `normlize_data` was told only "must be an exact registry key" -- no near match,
  no available names -- and an external agent burns a round on that. The error now says
  "did you mean 'normalize_data'?" and names up to twenty actions available on this object.
- The outbound privacy allowlist names the new structural fields (`actions`, `report_id`,
  `execution_id`, `previous_round`, `blocked`, `unexplored_*`); record ids and action names
  are structure, not results.

## Fixed

- A helper inserted between `ValidateAIPlan()`'s roxygen block and its definition hijacked
  the block (the trap recorded in `AGENTS.md`): the export and its Rd vanished and
  `roxygenise()` deleted `man/ValidateAIPlan.Rd`. The helper is above the block now.

# sclet 1.2.2

Fixes from executing, for the first time anywhere, every registry action that had
only ever run against stubs, and from the AI-layer completeness review. sclet is
distributed on GitHub only; the release gate is the local `make release-check`.

Behaviour changes that can alter an existing script are marked **Migration**.

## Fixed

- **`RunSymphonyMapping()` reported a confidence for no cell.** It read
  `symphony_predicted_confidence`; symphony writes `symphony_predicted_prob`, so every
  query cell got `symphony_confidence = NA` while the step completed and wrote its
  evidence node. It now reads the real column, and stops with the columns it found if a
  future symphony renames it.
- **`RunSymphonyMapping()` dropped the query's genes.** The query was subset to the
  reference's genes and that copy was returned, so a mapping also removed features
  (pbmc4k 33,694 -> 30,205 in the measured run). The full query is kept; only the
  matrices handed to symphony are subset.
- **`RunInSilicoPerturbation()` could not run with celloracle 0.20.0**, for three
  reasons, each found only by running it: it passed an `ndims=` argument that no longer
  exists and omitted the required `embedding_name`; the AnnData it built had var_names
  `"0","1",...` because `reticulate::r_to_py()` drops dimnames, so no base-GRN TF could
  match a gene; and the perturbation condition was built with the literal key `"tgt"`
  instead of the target gene's name. All three are fixed.
- **`RunPhenotypeAssociation()` failed for every input**: scPAS defaults to
  `assay = "RNA"` and `as.Seurat()` names the converted assay after the SCE's
  (`"originalexp"`). It now passes the assay that exists. On scPAS 0.2.0 with Seurat 6
  the call then fails inside scPAS (`GetAssayData(slot=)` is defunct; its KNN imputation
  expects a graph nothing builds), and that is reported as a classed
  `sclet_scpas_incompatible` error naming the cause and the way out, instead of a
  `lifecycle_error_deprecated` from three call levels down.
- **`as.Seurat()` / `AggregateExpression()` are masked once Seurat is attached** -- which
  any scPAS call does (`library(Seurat)` inside the package). The roxygen now says so and
  points at `sclet::as.Seurat()`; the tests call the qualified name.

## Changed (AI layer)

- **Migration: the object fingerprint is now a data identity, not a ledger checksum.**
  `ledger$fingerprint` is `sclet-ai-<16 hex>` (xxhash64) over the ledger state **and** a
  sampled digest of the object's dimnames and main assay, so a permuted or re-counted
  copy of the same state is no longer the same object. Plans validated before this change
  are refused as stale. `ledger$fingerprint_basis` says what went into it, including
  `data_digest = "unavailable: <class>"` for matrix classes that are not read (a change
  in an unsampled position of a very large matrix is not guaranteed to be caught).
- **Columns derived from the clustering are no longer offered as design levels.**
  `capabilities$contrast_levels` withholds any column determined by the active identity,
  and any column an analysis record wrote as its output labels, unless the user confirmed
  it as a design column; `contrast_levels$withheld` names what was withheld and why, and a
  `guidance` line says a contrast on one needs the user to confirm it first.
- **The privacy layer can see the object.** Result labels (identity levels, derived
  annotation levels, analysis output labels) are redacted from any outbound string value,
  naming the path and the rule -- while a level that is also a design level stays visible.
- **`AIInvestigate()` runs the readiness checks its question needs.** It used to run only
  `check_integration_readiness()` whatever was asked; it now selects among the readiness
  checks from the question and `scope`, runs a documented default battery when nothing
  matches, and reports `diagnostics_run`.
- **The answer-style entry points have a stated division of labour.**
  `?sclet-ai-entry-points` is a decision table (what you have -> what you get -> which
  function) covering `scletAI()`, `RunAIAnalysis()`, `RunAIPlan()`,
  `ValidateAIPlan()`/`ExecuteAIPlan()`, `AskAI()`, `AIStatus()`, `AIReviewQC()`,
  `AIRecommendNextStep()`, `AIExplainAnalysis()` and `AIInvestigate()`; they share one
  `@family`. **Migration: `AuditAnalysisChain()` is deprecated** in favour of
  `AIAuditAnalysisChain()` (it warns once per session and still returns the answer text).
- `run_de_test`, `run_umap`, `run_diffusion_map`, `find_neighbors`, `find_clusters`,
  `scale_data`, `find_variable_features` and `run_integration` refuse with a named gate
  (the engine's own vocabulary) like every other action.
- `RenderAIReport()` renders CNV, malignancy, sample-level, preprocess, metacell and
  Augur records, and its default id keeps selecting the analysis rather than the new
  round record.

## Tests

- `RunSymphonyMapping()` and `RunPhenotypeAssociation()` have real-backend tests for the
  first time (three planted populations for the mapping; the scPAS compatibility message).
- Two KEGG tests skip when `rest.kegg.jp` is unreachable, with that reason, instead of
  failing a suite on a machine with no route.

# sclet 1.2.1

Fixes found by the acceptance test of 1.2.0 and a completeness review of the
package. sclet is distributed on GitHub only.

Behaviour changes that can alter an existing script are marked **Migration**.

## Fixed

- **The AI loop's "continue" step was broken.** Two `RunAIAnalysis()` calls in a
  row did not see each other: the second round reported "first_round: no
  previous round", and the first round's warnings never reached the planner.
  Each recorded round now writes an `ai_report_<plan_id>` record (its warnings,
  the execution it reports on, and `continue_blocked` when set), and the next
  planner receives a bounded `analysis_story$previous_round` and is asked to
  respond to each warning.
- **Migration: `RunAIAnalysis()` refuses to continue from a blocked round.** When
  the newest round report has `continue_blocked` set (failed execution or failed
  report self-check), the next call stops with class `sclet_ai_continue_blocked`
  before any model call. Pass `force = TRUE` to proceed; the override is recorded
  in `report$forced_over_blocked`.
- `analysis_story$design_confirmations` was empty in every planning context even
  after `ConfirmAIDesignSemantics()`; the planner now sees them.
- Clarification questions were matched to a refusal by substring, so a
  `logcounts_assay_missing` refusal produced the advice for a missing counts
  assay ("read raw data with `Read10X()`"). They are now matched by the gate's
  exact name, and the blocked action is the step that was actually refused.
- `find_variable_features`, `scale_data`, `run_umap`, `run_diffusion_map`,
  `find_neighbors`, `find_clusters`, `run_integration` and `run_de_test` refused
  with an unnamed sentence; every refusal now starts with a gate name
  (`graph_missing:`, `reduction_missing:`, `dims_out_of_range:`, ...) like the
  other actions, which is what the repair loop and the clarification step read.
- `RenderAIReport()` had no section for CNV, malignancy, the four sample-level
  Milo records, preprocessing, metacells or Augur priority; it now renders their
  key numbers. Without an `id` it keeps showing the newest analysis (plan or
  interpretation), not the new round record.
- **Migration: `as.Seurat()` failed on an ordinary object.** On any object with an
  alternative experiment that lacks `logcounts` (for example spike-ins), Seurat
  stopped with "No data in provided assay - logcounts"; with `data = NULL` the
  default assay became the alternative experiment. The main experiment is now the
  default assay, alternative experiments without the requested assays are skipped
  with a warning, and the active identity becomes `Idents()`. `as.Seurat()` has
  explicit arguments (`counts`, `data`, `altexps`, `project`) instead of `...`.
- `as.SCE()` lost sclet's analysis state, rowData, reduction names and gene names
  on a round trip through Seurat. `as.Seurat()` now keeps them in
  `misc$sclet` and `as.SCE()` restores them when the cells are unchanged (and says
  so once when they are not).
- **Migration: `FindMarkers_pseudobulk()` failed on any normalised input** with
  "the sizeFactor column in colData contains NA": `AggregateExpression()` carried
  the per-cell `sizeFactor` into the pseudobulk samples. Its output now has one
  shape from both backends: the summed assay is named after `assay.type`
  (`counts`, previously `sums` with scrapper), the cell count column is `ncells`
  (previously `counts`), and the `factor.*` and `sizeFactor` columns are gone.
- **GSVA scoring broke later analyses in the same session.** GSVA's `.onLoad` sets
  `options(Matrix.warnDeprecatedCoerce = 2)`, which turns every deprecated Matrix
  coercion into an error for the rest of the session; `RunDiffusionMap()`
  (destiny) uses one. sclet now restores the option after it loads GSVA.
- AUCell scoring warned "nCores is no longer used" on every call, and GSVA
  silently ignored `ncores` on GSVA >= 1.50; both now take `BPPARAM`.
- `get_*(element =)` errors are classed: `sclet_element_not_found`,
  `sclet_element_ambiguous`, `sclet_element_invalid` (all `sclet_accessor_error`).
- `new_sclet_ai_plan()` has a runnable example.
- `SeuratObject` is declared in `Suggests` (it was used without being declared).

## Tests

- Real round-trip tests for `as.Seurat()`/`as.SCE()` and reading `.h5ad` with
  `reader = "R"` replace an empty test; a full pseudobulk DESeq2 chain on planted
  genes replaces another; AUCell and GSVA scoring are tested for the first time.
- The round-progression test no longer depends on a file under `/tmp` that
  existed on one machine.

## Release process

- The GitHub check workflow runs only when dispatched by hand. The release gate
  is local: `make release-check` (clean tree, roxygen in sync, `make check`
  0/0/0, install, full book render).

# sclet 1.2.0

Behaviour changes that can alter an existing script are marked **Migration**.

## New

### Sample-level analysis for Milo

- `RunSampleEmbedding()` places the *samples* of a `RunMilo()` run in a PCA (or
  diffusion-map) space built from the neighbourhood x sample counts.
  `normalization` is `"nb_residual"` (default), `"log_cpm"` or `"chi_square"`.
- `RunSampleEmbeddingStability()` redraws the Milo neighbourhoods over a grid of
  `seeds`, `prop` and `k`, and reports the between-run distance correlation next
  to the number of significant neighbourhoods in each run.
- `RunSampleTrajectory()` fits a slingshot curve through the sample embedding and
  records whether the root was supplied or chosen automatically
  (`root_source`). The number of clusters is never guessed: give `group` or
  `n_clusters`.
- `RunSampleTrajectoryAssociation()` correlates the sample pseudotime with an
  external per-sample measurement and reports the coefficient before
  (`raw_correlation`) and after (`adjusted_correlation`) adjusting for
  `covariates`, such as cells per sample.
- Readers: `get_sample_embedding()`, `get_sample_embedding_stability()`,
  `get_sample_trajectory()`, `get_sample_trajectory_association()` and the
  matching `has_*()` functions.
- All four take `sce` first, name the input record `milo_id`, `embedding_id` or
  `trajectory_id`, and name the output record `name`. A record stores the ids it
  consumed under `inputs`.
- `RunSampleEmbedding(adjust =)` takes sample-level covariates and matches them to
  samples by row name, not by position; names that do not fit stop the call with
  `sclet_sample_adjust_misaligned`.
- `RunSampleEmbeddingStability()` stops with `sclet_sample_milo_mismatch` when the
  `milo` object is not the run of the selected Milo record, and with
  `sclet_sample_contrast_untestable` when a contrast was supplied that cannot be
  tested, instead of recording `tested = FALSE`.
- `RunMilo()` now keeps the neighbourhood x sample counts, the design table, the
  formula and the model contrasts in its record, so `RunSampleEmbedding(sce)`
  works without passing the Milo object.
- Three AI actions run the chain: `run_sample_embedding`,
  `run_sample_trajectory` and `run_sample_trajectory_association`.

### Everything else

- `GetAIAgentPayload()` is the one public door for data an external agent sends
  to a model: a `"ledger"`, `"profile"` or `"report"`, returned as
  `list(what, payload, policy)`. A report is free text and always has
  `policy$requires_user_consent = TRUE`.
- `sclet_env_check()` reports, for each of the eight Python environments, whether
  it exists, carries its completion marker, and imports the modules sclet needs
  from it. It builds nothing.
- Python environments are built on first use, under a lock, and a `.sclet-built`
  marker is written only after the build and an import check of the
  environment's modules succeed. `sclet_env_path(envname, create = TRUE)` does
  the same explicitly.
- `element =` in the `get_*()` record getters now finds a name inside the
  record's `artifacts`, `summary`, `params` or `inputs`, not only at its top
  level, so `get_sample_embedding(sce, element = "embedding")` replaces
  `get_sample_embedding(sce)$artifacts$embedding`. A path such as
  `"params$method"` names one place. (`get_cci()`, `get_detest()`,
  `get_enrichment()` and `get_program()` have no `element =`.)
- `has_cellrank()`, `has_spatial()` and `has_perturbation()` take `id`.
- `RunDoubletFinder()` takes `seed` (default `1L`) and records it.
- `RunDiffusionMap()` writes a `reduction` record (id `dm`) that names its source
  space.
- `RunSpatialColocalization()` and `RunSpatialNiche()` take `weight_method`
  (default `"voronoi"`; `"knn"` needs at least 600 spots), and `features` may be
  numeric `colData` columns, such as cell-type proportions, as well as genes.
- `RecordAIEvidence()` takes `optional`: the evidence keys for which `NA` is a
  legitimate value.
- Eight new AI actions, 54 in total: `run_diffusion_map`, `run_kegg_scoring`,
  `run_multimodal_registration`, `run_spatial_colocalization`,
  `run_spatial_niche` and the three sample-level actions above.

## Changed

- **Migration: computing functions no longer default to the active reduction.**
  `FindNeighbors()`, `RunIntegration()` (Harmony and other reduction-based
  methods), `RunUMAP()`, `RunDiffusionMap()`, `RunVelocity()` and
  `RunTrajectoryWorkflow()` now default to a computation space: PCA, or an
  integrated embedding such as `HARMONY`. They never default to UMAP, tSNE or a
  diffusion map. After PCA -> UMAP, Harmony used to integrate the 2-D UMAP and
  `FindNeighbors(dims = 1:2)` built the graph on it. To compute on a display
  embedding, pass `reduction =`.
- `DefaultReduction()` is unchanged and still means the embedding sclet shows.
  The velocity and CellRank plot functions default to the display embedding when
  the analysis ran on PCA.
- `FindNeighbors()` stops when `dims` asks for more dimensions than the reduction
  has.
- **Migration: `element =` is strict.** An element that exists nowhere in an
  existing record is an error that lists what the record holds (it used to return
  `NULL`), and a name that appears in several places with different values is an
  error that asks for `"params$name"`. A record that does not exist still gives
  `NULL`, so `has_*()` is unaffected.
- **Migration: `ExecuteAIPlan()` needs a validation made against an object.** A
  validation from `ValidateAIPlan(plan, object = NULL)` has `object_bound = FALSE`,
  carries no confirmation token and cannot authorise a non-dry run. Pass the
  result of `ValidateAIPlan(plan, object = sce)` as `validation =`, together with
  its token as `confirmation =`; a token without `validation =` is an error of
  class `sclet_ai_confirmation_without_validation`.
- **Migration: validations made before 1.2.0 are refused.** A validation without
  a registry fingerprint is not accepted, and the fingerprint now also covers each
  action's prerequisites, `output_schema` and `allowed_state_types`; validate the
  plan again.
- `ExecuteAIPlan()` re-checks each step's prerequisites against the live object
  just before the step runs. A refused step is reported as `failed` with
  `error_class = "sclet_ai_prerequisite_not_met"` and the `gate` name, and no later
  step runs.
- A design confirmation is a role-to-column map: confirming `condition` no longer
  satisfies `run_integration(batch = "Treatment")`.
- **Migration: evidence values must be finite.** `RecordAIEvidence()` raises
  `sclet_ai_evidence_nonfinite`, naming the node and the key, for an `NA`, `NaN`
  or `Inf` that is not listed in `optional =`.
- **Migration: `RunDoubletFinder()` is now seeded.** The same object gets the same
  scores on every call, and they differ from unseeded 1.1.0 runs; `seed = NULL`
  restores the unseeded behaviour.
- **Migration: `sclet_gpu_env` is rebuilt once.** `cell2location` was removed from
  it (it could not be imported there; `sclet_cell2location_env` is what runs
  cell2location), which changes the environment's directory name. The old
  `sclet_gpu_env-9786b9df1405` directory can be deleted by hand.
- **Migration: `RunCCI(keep_object = TRUE)` is an error** for `"CellPhoneDB"` and
  `"NicheNet"`, where it used to be ignored; only the CellChat backend keeps a
  backend object.
- `RenameIdents()` renames the levels of the active identity and leaves the active
  identity where it was.
- A privacy-scan refusal names the field and the rule that refused it.
- A round whose execution did not complete cleanly has `verification_passed =
  FALSE` and a non-`NULL` `continue_blocked`; `report$execution_ok` says why.
- The ledger fingerprint (`GetAnalysisLedger()$fingerprint`) no longer depends on
  `include_artifacts` or `include_data`, so a plan written against the
  fingerprint a user was shown validates.
- `check_cnv_readiness()` fills the `status`, `checks`, `blocked_actions` and
  `questions` fields that the other readiness checks share.

## Deprecated

- `RunStandardPipeline()` prints a once-per-session message pointing to
  `RunBasicWorkflow()`. It still works. `RunBasicWorkflow()` has no equivalent of
  the `npcs`/`dims` split (compute 50, consume 30); set `n_pcs` to the number of
  components you consume.
- `sclet_copilot()` is deprecated in favour of `AskAI()`. It forwards to
  `AskAI(sce, question, ...)` and returns the answer text, and warns once per
  session.

## Fixed

- Every Python-backed function failed on a machine where its environment had not
  been built, and after any change to a pin. The `.onLoad` hook that caused this
  is gone, and with it the `unlockBinding` R CMD check NOTE.
- `sclet_cell2location_env` could not be imported (an unsatisfiable `scvi-tools`
  pin, then missing `lamindb` and `tiledbsoma`, then `pyro` 1.9.2). It now pins a
  set that imports.
- `sclet_regvelo_env` and `sclet_celloracle_env` could not be built at all. The
  first pinned `pytorch=2.5.1`, which pip reads as the PyPI placeholder project
  `pytorch` (versions 0.1.2 and 1.0.2 only); it now pins `torch`. The second
  pinned `pandas=2.2.2` although `celloracle` 0.20.0 requires `pandas<=1.5.3`, and
  its `velocyto` dependency needs a build step pip's isolated environment cannot
  run. `celloracle` is now installed in a second step, without build isolation
  and, on Linux, linked against `libmvec`. Built from an empty directory,
  `import celloracle` works. Both environments change directory name.
- `scletAI("cluster the cells and find markers")`, the example in the README and
  `?scletAI`, could not work: the default action catalog was the clustering spine
  and `run_de_test` lives in the `annotation` group, so the plan was refused with
  "action is not registered". In 1 of about 12 real runs on pbmc3k it completed.
  `RunAIAnalysis()` and `scletAI()` now include `annotation` by default; on the
  same example 5 of the next 6 runs completed. **Migration:** pass `include =` to
  restore a narrower catalog.
- `find_neighbors` and `run_umap` accept `dims = c(1, 30)` and built the graph on
  PC 1 and PC 30, not 1 to 30; two of three real model plans wrote it that way and
  nothing reported it. A two-element, non-consecutive `dims` is now refused at
  validation with the way to write the range.
- A model plan's `stop_conditions` fire when their check is TRUE, but models wrote
  them with a success criterion's polarity ("halt if the state is NOT X" as
  `equals state X`) and halted plans that worked. The planning instruction and the
  `sclet-analysis` skill now say so. One plan in six still does it; see the
  backlog entry B44.
- The planning instruction's own example action was `run_de_test`, which a catalog
  without the `annotation` group does not have; it names `run_pca` now, and says
  that an action known from a skill or from memory is not available unless it is a
  key of `context$available_actions`.
- A model response that broke the result schema (an invalid `claim_level`) raised
  an exception out of `scletAI()` before any plan existed; it is now returned to
  the model as a validation error, and `invalid_plan` says why if every round
  fails.
- `sclet_copilot()` never sent the user's question to the model.
- `get_malignancy()` and `has_malignancy()` read the state records, so they find
  the result of both `ClassifyMalignantEpithelium()` and `CallMalignantCells()`,
  and `get_malignancy(id =)` selects one.
- `get_annotation(id = "typo")` and `has_annotation(id = "typo")` no longer
  return a SingleR record built from `colData`.
- `plan -> run_milo` is accepted when an earlier step of the same plan runs
  `confirm_design`; the Milo design gate used to refuse it.
- `confirm_design(individual = "donor")` promised the record id `design;=` and
  wrote `design;subject=donor`; the two now agree.
- `ExecuteAIPlan()` evaluates `stop_conditions` after each step; a plan that stops
  has status `stopped_by_condition`. They used to be validated, stored and never
  evaluated.
- The AI privacy scan dropped fields a planner needs: compound
  `"type::id"` record keys, `design.<role>` keys, `state_records` entries,
  `*_included` flags and `n_*` counts. Local paths and secrets are still
  redacted.
- `RunSpatialColocalization()` and `RunSpatialNiche()` could not succeed for
  colData features, `RunSpatialNiche()` ignored the feature it was given, and
  `weight_method = "knn"` failed at every size (the coordinates had no row names).
- The `run_decontx` gate checked for `celda`, whose `decontX()` became a stub
  for the separate `decontX` package in celda 1.30; it now checks what the call
  uses, and `decontX` is in Suggests.

# sclet 1.1.0

## Tool results pass the privacy scanner (audit F7)

`sclet_ai_call()` sanitized the initial context and nothing else: the
read-only tool handlers (`get_ledger(detail = "full")`, `get_status`, ...)
were handed to the model verbatim, mid-loop, outside the privacy layer. A
probe confirmed the leak was real, not theoretical — a clustering record
whose `summary` carried `barcode` / `patient_id` fields was returned
unchanged through `get_ledger`, deny-listed names and all.

Every tool handler is now wrapped at the one place that builds them
(`sclet_ai_tool()`), so a future tool cannot ship raw by forgetting the
wrapper at its call site. The wrapper preserves the handler's own signature
because `aisdk::tool()` infers the parameter schema from the execute
function's formals when none is supplied — a `function(...)` wrapper broke
every empty-schema tool with "z_object requires at least one property"
(measured, then fixed). `options(sclet.ai.enforce_privacy = FALSE)` keeps
returning the raw record as the documented escape hatch.

Two small consequences, both deliberate:

- The privacy allowlist admits `active`, `n_commands` and `last_command`
  (command-history provenance, the same class as the already-allowed
  `method` / `software` fields); without them the sanitizer hollowed out
  `get_status` to `health` alone.
- The pin test plants sentinel strings in a record's `summary` and asserts
  they reach none of the tool results, that the bounded numeric summary
  survives, and that the escape hatch still returns the raw record.

Pins: `test-ai-integration.R` ("tool results go through the privacy
scanner"). Review: `.dev/gap-review-2026-10-24.md` (G4).

## The record-only mainlines get actions (46 in total)

The coverage audit after the previous milestone found eight exported functions
that write a `sclet` state record and that no AI action could reach. Six are
closed here; two are not, because the callee cannot succeed and a wrapper over
it could only be tested dishonestly.

**Added (all `returns = "sce"`, recorded, one numeric evidence node each):**

| action | function | record | planner |
|---|---|---|---|
| `run_imputation` | `RunImputation` | `preprocess::imputation` | visible |
| `classify_malignant_epithelium` | `ClassifyMalignantEpithelium` | `malignancy::<name>` | visible |
| `map_reference_knn` | `RunKNNPredict` | `mapping::<name>` | driver |
| `map_reference_symphony` | `RunSymphonyMapping` | `mapping::<name>` | driver |
| `run_spatial_deconvolution` | `RunSpatialDeconvolution` | `spatial::<name>` | driver |
| `run_regvelo` | `RunRegVelo` | `velocity::<name>` | driver |

- `run_imputation` writes the assay the function actually writes
  (`alra_imputed`, not `ALRA`) and forwards `k`: ALRA's automatic rank selection
  can pick one that does not fit the matrix (measured on both a tall and a wide
  fixture), and without the parameter the step fails.
- `run_regvelo` gates on the prior shapes `RunRegVelo` accepts — a matrix/Matrix
  with dimnames, or a data.frame with `target`/`regulator(/weight)`. A named list
  is what the callee rejects; the first draft had the contract backwards and a
  mock hid it.
- `classify_malignant_epithelium` takes **two** gene vectors (`seed_tumor`,
  `seed_normal`) because that is what the classifier accepts — a flat vector
  matches none of its seed branches — and its evidence id is
  `ev:malignant_iterative_<name>` so it cannot collide with the
  `call_malignant_cells` node. Synthetic cell-type calls are `associated`.
- Four actions are `planner_visible = FALSE`: each needs a second object (a
  reference SCE, twice), a GRN prior, or a reference SCE plus a group column.
  The privacy layer denies `*_path`/`*_file` field names, so a path parameter is
  not an escape hatch either.
- `sclet_ai_goal_action_map()` gains only `run_imputation`; the malignant
  classifier deliberately gets no entry, because `call_malignant_cells` already
  matches "malignant" and two requirements would make goal coverage demand both.

**Two support-text defects fixed in the same change:** the ambient remedy table
claimed "there is still no imputation action", and the spatial suggestion looked
for a `spatial_deconvolution` record *type* that is never written (records are
typed `spatial` with `analysis_key = "spatial_deconv"`), so it fired on every
spatial object.

**Not closed, and recorded rather than hidden:** `RunSpatialColocalization` and
`RunSpatialNiche` reject gene features (`features %in% colnames(colData)`) yet
pass them to `SVP::runGLOBALBV(features1=)`, which indexes assay rows — measured
on a real `SpatialExperiment`, no input shape works. Registering an action over
that callee would ship a step that cannot succeed, so the callee's feature
contract is the next change, with the action after it.

Two existing expectations were updated deliberately, not weakened:
`length(AIDefaultExecutionRegistry(sce, include = "all"))` 40 → 46, and the
paused-domain guard in `test-ai-execution.R` now names the two reviewed
mutating actions instead of asserting none exists.

## Coverage: the six remaining mainlines get AI actions

`AIDefaultExecutionRegistry(sce, include = "all")` had 34 actions. Six exported
mainlines had none, so a plan naming them died with "action is not registered"
for a function that ships with the package: gene-set scoring, metacells,
perturbation priority (Augur), phenotype association (scPAS), regulon inference
(pySCENIC) and in-silico perturbation (CellOracle). That count is now 40.

**Registered is not the same as plannable.** Five of the six need an input a
language model cannot supply — a gene set, an external bulk/phenotype matrix, a
database path, a base GRN plus a target gene. They are registered, gated,
recorded and evidence-bearing, and marked `planner_visible = FALSE`, so
`sclet_ai_describe_registry()` leaves them out of `available_actions` while
`ValidateAIPlan()` / `ExecuteAIPlan()` still accept them. The driver path (a
person or an external agent writing the plan) is how they are used; a plan
proposing one of them would fail on a parameter no model can fill. The one
exception is `run_perturbation_priority`, which is planner-visible: its external
input is a colData column name the planner can already read.

- **`run_supercell` replaces the object, and the planner is told so.** Measured:
  60 cells → 6 metacells and the prior state records are gone
  (`sclet_rebuild_internal_state()`). It is driver-only, its description says so
  in the first sentence, and `AIAction(replaces_object = TRUE)` makes
  `ValidateAIPlan()` refuse a plan in which it shares the round with another
  step — otherwise the earlier steps' records would be silently discarded while
  the round reported "completed".
- **The identity sentinel is resolved, not trusted.** `ActiveIdent()` returns
  `"colLabels"`, which is not a colData column on the objects this package
  produces (the labels live in `label`). `run_in_silico_perturbation` resolves
  the real column and passes `cluster_key` explicitly; both identity gates now
  mirror their callee (an explicit key must exist, an absent one falls back to
  `ActiveIdent()`).
- **Gates name the missing input**, not the action: `gene_sets_not_found`,
  `logcounts_assay_missing`, `too_few_metacells` (`gamma` is cells per
  metacell, so the bound is `2 * gamma`), `condition_col_missing`,
  `condition_levels_insufficient`, `group_column_missing`,
  `optional_package_missing`, `scenic_files_missing`, `base_grn_missing`,
  `target_gene_not_found`, `cluster_identity_missing`, `reduction_missing`.
- **One evidence node each**, numeric or logical values only, under an `ev:`
  id. The two whose result is a model estimate say so in the node rather than
  in prose: `simulated = TRUE` (in-silico perturbation, claim level
  `associated`) and `external_inputs = TRUE` (phenotype association, claim
  level `observed`). A simulated perturbation recorded as a measurement would
  let a report over-claim, which is the failure the claim ladder exists to stop.
- **Five name-keyed tables updated together**: the `include` validator, the
  "which group holds this action" hint, the roxygen group list, the registry
  composition, and — in `R/ai-planning.R` — the goal→action map and the
  planned-state-record projection. A new invariant test asserts that every one
  of the 40 actions is discoverable through `sclet_ai_action_groups()`, which is
  the drift those tables invite.
- **The skill** now names the five hidden actions, says not to propose them, and
  adds their inputs to the existing "modelling choices belong to the user"
  list.

One existing expectation changed on purpose: `available_actions` no longer
equals the whole registry, because the catalog is the planner's view. The test
that asserted equality now asserts the planner-visible subset and that the five
driver-only actions are absent.

Two audit findings after the first round of review:

- **Identity gates read the plan, not only the object.** Validation runs before
  execution, so `find_clusters -> run_perturbation_priority` had no identity yet
  and was refused — making the only planner-visible new action unusable in the
  round that creates its prerequisite. The gates now consult
  `planned$active_ident`, as the other gate-consuming actions already did.
- **Every state-record writer stamps `created_at`.** The trace diff detects a
  same-id rewrite by that stamp; without it a re-run produced no `refreshed`
  edge and the graph kept attributing the changed record to the old producer
  (measured on the CellOracle and failed-CNV records).

Spec: `.dev/spec-ai-action-coverage-mainlines.md` (rev 2, after a fact-check and
a design review). Pins: `tests/testthat/test-ai-registry-mainlines.R`.

## The execution trace is a graph (M13-c)

Two corrections after the first trace-graph audit: a step that returns a
different object now records `replaces_object`, and the graph reports
`meta$object_replaced = TRUE` (the earlier rounds are gone from the object, not
unprojected); and a same-id rewrite is detected from `created_at`, which four
state-record writers omitted — fixed for CellOracle and the failed-CNV record.

A plan is a DAG (`depends_on`, `${step_6.output.reduction}`), and the trace of
running it was a flat array: `depends_on` appeared nowhere in
`R/ai-execution.R`, and no step was linked to the records it wrote. A finished
round could be read back as a list of steps and a list of results, never as a
path — "which step produced this result, and which step consumed which earlier
step's output" had no answer on the object at all, only in the return value
that dies with the session.

The record now keeps the topology:

- **`params$steps` carries `depends_on`, `record_ids`, `refreshed_ids` and
  `attempts`.** The ids come from a record-store diff taken at the point the
  step's value is committed, not around `do.call()`: a value the output/state
  contract gate discards must not produce edges, and ten registered actions
  return a plain value (an S4 error if you ask their result for state).
- **`refreshed` is decided by `created_at`, not by intersecting ids** — every
  pre-existing record intersects, which reports the whole ledger as refreshed on
  every step.
- **`AnalysisGraph(object)`** projects rounds, steps, records and evidence onto
  one node/edge table (`step_of`, `depends_on`, `produced`, `refreshed`,
  `consumed`, `source_of`, `derived_from`), with
  `graph_neighbors()`, `graph_producers()` and `graph_consumers()`.
- **Record→record edges come only from ids a record already declares**
  (`inputs$graph`, `inputs$detest_id`); nothing is inferred. Evidence `parents`
  are sometimes record ids, so `derived_from` resolves by id and records
  `parent_kind`.
- **Legacy rounds are marked, not deleted.** A round recorded before these
  fields existed has `complete = FALSE`; its evidence edges — the ones that
  already worked — stay present.
- **Node attributes are a whitelist, not a copy of the record.** The evidence
  deny-list is a *value* whitelist (numerics and `group_N` strings) and would
  reject ids and timestamps, so it cannot guard node attributes; the projection
  copies ten named columns and nothing else.

What this is not: a storage rewrite, a graph database, version history (both
record stores still overwrite by id, so a re-run shows two producers and the
node holds the latest values), or a planning-accuracy improvement. The
frozen-tree reliability numbers are unchanged and unrelated.

Spec: `.dev/spec-ai-execution-graph.md` (rev 2, after a factual audit and a
design review). Pins: `tests/testthat/test-ai-trace-graph.R` (25 cases) and one
topology assertion in `test-ai-execution.R`.

## M12: making "reliable" measurable

M1–M11 proved the single-cell spine runs end to end on real data. M12 addresses the
next question: **is it reliable, and how would a reader know?** The answer was not a
number — it was the absence of one. Nine repeats produced "5 of 9" with no
denominator, no interval, and no way to tell *what* failed. Nothing could be
repaired on that evidence, and "reliable" was a feeling.

This milestone does not add analysis capability. It gives reliability a
denominator, gives "a good plan" four measurable dimensions, and closes the loop
between a run and the report the next round plans from. Plan and forensics:
`.dev/spec-m12-plan-quality-and-reliability.md` (§13 records what was actually
built and where it deviates from that plan).

### Reliability now has a denominator

- **Twelve same-tree trials** of the Kang goal on one commit (`5947e4b`),
  classified by a closed-set `failure_class` enum into eight shapes across five
  layers (`plan_empty`, `plan_shape`, `plan_knowledge`, `plan_refused`,
  `execute_failed`, `report_unverifiable`, `record_error`, `not_measured`).
  **11 of 12 completed (91.7%, Wilson 95% CI [64.6%, 98.5%]).** The historical
  42-trial aggregate across 19 commits stands at 66.7% [51.6%, 79.0%]. The two
  intervals overlap: the improvement is directional, **not a demonstrated
  difference**, and the cross-commit aggregate must not be quoted as the current
  tree's rate because it contains defects already fixed.
- The classifier (`sclet-benchmark-ai/R/actions/classify-reliability.R`) is
  mechanical — same record, same bucket, no hand grading — and self-checks that
  every code it recognises exists in the engine's own error messages
  (`classify-reliability-selfcheck.R`). The count that matters is the shape
  table, not the rate: fix one shape, re-run, and watch it leave the table.
- `validation_errors` holds a single error string per record, not a structured
  array, so the shapes are classified by rule rather than by parsing a code —
  the self-check is what makes that trustworthy, and it now covers the 12 codes
  the engine actually emits.

### What the data can support is no longer the planner's guess

- **`analysis_story$data_support`** (new, schema 1.1) records what this object
  can and cannot answer: `shapes` (counts present *and integral*,
  spliced/unspliced, replicates per condition, spatial, multimodal, candidate
  design columns), `supports`/`blocked` (per question class, with the **existing
  gate name** as the reason), `unconfirmed_semantics`, and `unexplored` — the
  analyses this object can support that the ledger has **never run**.
  `evidence_gaps` says an analysis lacks evidence; `unexplored` says the data was
  never analysed at all. That distinction is the input for choosing the next
  round.
- Every `reason` reuses a gate name the registry already uses, pinned by a test
  that calls the live prerequisites, so the block cannot drift into a private
  vocabulary that disagrees with the real gates.
- Verified on the six M1–M11 objects (`.dev/m12-question-bank.R`, 6/6): no object
  is told to redo finished work, and each empty suggestion list is *justified*
  rather than silently produced. The pancreas object, which has no `clustering`
  record because it went from the embedding straight to a trajectory, was
  wrongly reported `cluster_identity_missing` and had its whole suggestion list
  suppressed; grouping evidence is now read from any analysis that presupposes
  one, not from a record literally typed `clustering`.

### A round ends with a rendered report, not with execution returning

- **`RunAIAnalysis(render_report = TRUE, verify_before_continue = TRUE)`** (new
  arguments, both default) renders the round's report from the ledger and carries
  its self-check into `report$rendered` / `report$verification_status`. When the
  self-check fails, `report$continue_blocked` states it, so a caller cannot
  mistake "the analysis ran" for "the numbers can be carried forward".
  Rendering was previously an optional finishing move, which in practice meant
  it did not happen — and without it the self-check that makes a failure visible
  never ran, while the next round was left reading a ledger that grows with every
  round.
- Reliability is defined operationally in this milestone: **not "never wrong" but
  "always visible when wrong"** — the ledger catches it, the report says it, and
  an independent process recomputes it. Three failure classes now exist that
  used to be silent by construction.

### Validation errors say what to change

- `plan_empty`, `depends on unknown step(s)`, `references unknown step(s)`,
  `contrast_invalid` and `contrast_missing` now carry a `fix:` clause naming the
  repair. The 4 failures in 9 earlier trials were all correctly refused shapes
  that the messages did not tell the model how to clear.
- **`capabilities$contrast_levels`** (new): the levels of the colData columns a
  `group` contrast can name. The one failure in the 12 same-tree trials was
  `contrast_invalid: ident.1/ident.2 must be levels of 'condition': ctrl, stim` —
  not a validator defect. The prompt sent group-valued parameters to
  `identity_levels$codes`, which describes the **clustering**, while a condition
  contrast needs the levels of a **design column**, a set with no representation
  in the context at all. Both prompts now state which is which, and
  `contrast_invalid` names the invalid value you wrote alongside the valid ones.

### The design/result boundary, made explicit

- **Design semantics may be exposed; analysis results may not.** The privacy
  layer is not "no colData values leave": a `group` contrast cannot be planned
  without its column's levels, and withholding them is exactly what forced the
  model to invent one. `ActiveIdent` (the clustering) is the result the analysis
  exists to discover and stays anonymised as `group_N`; a design column
  (`condition`, `Treatment`, `donor`) is the user's own experiment and its levels
  must be present. `contrast_levels` therefore **excludes the active identity
  column by name** — a mock object whose clusters were named `treat1`/`treat2`
  had those labels re-emitted through `contrast_levels` until it did.
- Two traps found implementing it, both pinned: `levels` must be a character
  *vector* (an unnamed list of scalars is redacted as "unnamed nested values are
  not bounded"), and `note` is on the privacy deny list, so explanatory text
  belongs in `guidance`.

### Skills

- `sclet-analysis` gained the four plan-quality dimensions (goal coverage, data
  fitness, round progression, evidence increment) and a **data-shape → exploration
  order** table: which shape plans which route first, and what has to be recorded
  before the next stage is claimable. `sclet-provenance` documents reading
  `data_support`, with `unexplored` as the main input to "what should the next
  round do". `sclet-driver` gained the three measured failure shapes as
  right/wrong pairs, and the rule that a round ends with a rendered, self-checked
  report.
- Selection widened: a planning goal with no reporting vocabulary
  ("what else can this data support") now receives the provenance skill, which
  carries `data_support`. Every one of these sections is pinned by an assertion
  that it reaches the prompt, because `options(sclet.ai.use_skills)` is a switch
  and an edit that never reaches the model is invisible in every other test.

### Tests

- New files: `test-ai-data-support.R` (63 assertions; the determinism pin caught
  a `return()` inside `tryCatch` that collapsed an entire `shapes` block to a
  bare `TRUE`), `test-ai-round-report.R` (14), `test-ai-plan-error-guidance.R`
  (41). `test-ai-skills.R` grew to 68 and `test-ai-ident-groups.R` to 48. Full
  suite: **5951 passing, 0 failures**; `make check` 0 errors / 0 warnings /
  0 notes.

### Known gaps, stated rather than smoothed

- **Round progression (dimension 3 of 4) has no computed metric.** It needs two
  plans in view at once and this milestone plans from a single round's context;
  it exists in `sclet-analysis` as guidance a model can read, not as a number.
  Carried to M13.
- **`report_unverifiable` is currently empty** — M12-e came after every record in
  the bench set. Zero occurrences is not "self-checks never fail"; it is
  "the checks had not started running".
- Suggestion coverage in `unexplored` is deliberately conservative (9 classes).
  An omitted suggestion is silence, not an error, but silence is also not
  completeness.


Eleven closed loops (M1–M11) drove every single-cell action against real data.
Each loop produced a rendered report re-derived from the ledger alone, and the
defects below are what that surfaced — nearly all of them invisible to the
existing test suite because they were *first-execution* problems or semantics
that were wrong while every test passed. Per-defect forensics live in `notes/`
(backlog B1–B26, the per-milestone reports and verification records).

## Real-data loops

**M1–M11 ran the whole single-cell spine end to end**, and each action's first
real execution is what found the defects listed below.

- **PBMC 10k (33,538 × 11,769)**: normalize → HVG → scale → PCA → neighbors →
  clusters → markers → GO + KEGG, then annotation and doublet/rare-cell scoring.
- **Kang IFN-β (43,095 cells, 2 batches, 8 paired donors)**: design
  confirmation → fastMNN/Harmony routes → route comparison → paired pseudobulk
  DE → differential abundance.
- **GSE144735 CRC (1,400 cells)**: inferCNV copy-number inference → four-state
  malignant call.
- **scVelo pancreas (3,696 cells)**: velocity → slingshot trajectory → CellRank
  fate on real spliced/unspliced counts.
- All 33 registered actions now have an execution record; spatial and
  multimodal remain deliberate typed refusals.

## Report layer

- **`RenderAIReport()`** (new export) renders a recorded result from the ledger
  and **re-checks it**: every cited evidence id must resolve and every recorded
  claim level is re-derived from the evidence, so a report that cannot be
  verified says so in its own verification section. It calls no model and
  includes no raw values.
- The current milestone reports in `notes/` are renderer output, so `notes/` has
  one source of reports. Recorded analyses render method, design, cutoffs and
  size (clustering seed, detest thresholds, enrichment database), route
  comparisons render as a table, and each finding's stated limitations and
  uncertainty are printed beside its claim instead of staying in the record.
- `RecordAIResult()` now records the result's `warnings`; previously a
  ledger-rendered report could not show caveats the run itself raised.

## Evidence integrity

- **A re-run used to leave a stale evidence node behind, and every recorder did
  it.** An evidence id derives from the analysis name, so running the same
  action twice reproduces it; `RecordAIEvidence()` refuses the duplicate and
  every recorder wrapped that in `tryCatch(error = function(e) object)`, so the
  second run returned an object whose `colData` disagreed with the citable node
  — a node describing an older run, citable and rendering with no warning.
  `sclet_ai_record_evidence_for_run()` is now the single recorder: identical
  values are a no-op, different values without `replace = TRUE` raise
  `evidence_id_conflict`, and `replace = TRUE` refreshes. All ten recorders
  route through it and a test asserts each one's routing.
- **The clarification transcript reported intent, not outcome**:
  `recorded = TRUE` was written even when the recorder threw, so a later round
  could read a decision the ledger never stored. `recorded` now reports whether
  the write happened and carries `record_error`.
- **`ResolveAIClarifications()` collision fix**: a second answer to the same
  question silently overwrote nothing and was dropped; later answers now gain a
  distinct id instead of losing to the first.
- **Evidence nodes no longer carry fields that were never measured**
  (`top_up_ranks` was `1:10` by construction, `top_up_fractions` was ten `NA`s,
  `n_significant` restated the table's own pre-filter, two opaque integer codes
  had no consumer, `top_label_ranks` was positional).
- **Fate evidence distinguished two different populations**: the terminal-state
  share was among the cells CellRank *labels* terminal (≈1/k by construction)
  and read as "where cells go". The node now also carries
  `destination_fractions` (argmax over every cell's absorption probabilities,
  flagged `destination_fractions_are_argmax`), `n_terminal_state_cells` and
  `fate_dimension_mean_absorption`.
- **CNV and malignant nodes record the operating point** (`parameter_hmm`,
  `parameter_cutoff`, `signature_cut_value`, `signature_cut_is_median`,
  `cnv_reference_threshold`, `n_cnv_positive`, `n_pre_demote_supported`), so a
  four-state result can be re-derived or challenged from the ledger.
- **A write path that swallows its error yields a citable artifact describing an
  older run.** Measured: after a stricter re-run the record held 0 marker rows
  while the node still reported the previous `n_rows` and `min_pct`. Never wrap
  a write in `tryCatch(error = function(e) object)`;
  the audit of all 225 handlers in the package found three instances of this
  class and all are fixed.

## Claim discipline

- **The competing-hypothesis test was circular**: it defined the cells under
  discussion as those the signature had selected, so the competing programme was
  guaranteed to separate them, and its demotion swept `refuted` cells into
  `undetermined` — a refusal could be overturned by the check meant to
  challenge affirmative calls. Groups are now defined by the evidence
  (`in_scope` = at least one line positive), and `refuted` is never demoted.
- **The identity demote is dataset-level** and no longer overwrites the verdict:
  `<name>_call_pre_demote` keeps what the evidence said, so a report can show
  both. A single separation statistic could otherwise make `malignant`
  unreachable on a whole cohort.
- **`transcriptomic_cut` defaults to the pool median**, so "signature positive"
  is a relative statement that lands near half the cells by construction; the
  evidence now flags it (`signature_cut_is_median`) rather than letting a
  near-half fraction read as biology.
- **Independence rests on declaration, and is now enforced**: providers sharing
  a `source` count as one line, and re-registering an existing provider name is
  refused instead of silently replacing it.
- **The causal ceiling is enforced at record time**; `causal` is refused rather
  than silently clamped, and an unresolvable citation is an error for the writer
  and a flagged `unresolved_evidence_refs` for an audit-only caller — they used
  to disagree, so an audit-only path showed a quiet downgrade.
- `k-means` always returns two groups, so a degenerate split is reported as
  `split_degenerate` with a warning instead of returned as a classification, and
  a flipped k-means assignment is the same partition (agreement is
  `max(same, swapped)/n`).
- `AddModuleScore` control bins collapse every score to 0 when the scored matrix
  holds only signature genes, so scoring runs against the full feature set with
  both signatures excluded from each other's controls.

## Execution and validation

- **Documented spellings that could not execute.** `run_milo`'s own error
  message and the skill both said to write `contrasts = "stim - ctrl"`, but the
  string reached `miloR::testNhoods()`, which parses coefficient names; the
  contrast is now translated where the design is known and both spellings are
  recorded. The `run_milo` handler also assumed an SCE return where its callee
  returns a list, so every execution died after the expensive part.
- **Prerequisites now check what the handler actually needs**: `run_velocity`
  requires the `counts` assay its engine reads (`counts_assay_missing`; it used
  to validate and die inside Python), `run_enrichment` refuses KEGG with a
  SYMBOL table at validation instead of spending a run to return nothing
  (`key_type_incompatible`), and a non-count assay is refused rather than
  silently truncated.
- **`run_integration` could never execute** — the handler forwarded an argument
  the API does not have, and nothing had ever run the action through
  `ExecuteAIPlan()`.
- **Deferred projection across sequential steps**: a plan may reference the
  reduction, variable-feature set or identity its own earlier step produces,
  including list-valued outputs projected to multi-element vectors, which
  previously produced an unactionable "condition has length > 1".
- **The route comparison measured the wrong embedding** — it always read the
  uncorrected PCA, so three routes reported identical batch mixing while the
  per-route numbers differed 19-fold. Metrics now read each route's own
  embedding and record which one, and the comparison names a batch-mixing
  versus condition-signal trade-off instead of recommending the largest number.
- **Clustering was not reproducible**: `FindClusters()` neither seeded nor
  recorded the random stream, so two runs of one plan returned different cluster
  counts at the same resolution. It now takes `seed` (default `1L`), seeds
  locally, restores the caller's stream, and records the seed.
- **An internal `.dimred` reduction survived every run** — an unexplained
  duplicate of the PCA visible to every later step that enumerates reductions.
- **`run_enrichment` chose the annotation database for the user** (`%||% "GO"`)
  although every sibling action refuses to fill in such a choice.
- **An empty enrichment run reported `completed`** with `n_enriched = 0` and no
  result; it now fails with `enrichment_no_result` and registers no evidence.
- **Marker evidence recorded thresholds the run was not given** (constants
  instead of the plan's own `min.pct`/`logfc.threshold`), so the artifact
  described a different analysis than the one that executed.
- Pinning `FindAllMarkers` cutoffs into the detest record, so `get_detest()`
  alone says what produced its table.
- `ValidateAIPlan()` gained stop conditions, a data-scale check, human
  confirmations, success criteria and a repair loop that keeps the plan with the
  fewest validation errors and stops when a round stops improving.

## Ledger and privacy

- The AI-facing ledger carries `sclet_version` and the install timestamp, so
  "which build produced this" is answerable from the ledger; a stale install had
  previously been indistinguishable from a current one at the same version.
- The ledger records each executed step's parameters and duration, so a run is
  reproducible from its record rather than only from the driver script.
- `analysis_story$conflicts` no longer fires on every multi-round analysis: the
  append-only AI log types are excluded while genuine state conflicts still
  report.
- Payload allowlist extended for the new structural fields; the classifier's
  scope guard now also exempts `output_schema` paths, so schema metadata is not
  mistaken for group-label data.

## New and documented API

Features that landed between 1.0.2 and this release, each with the commit that
introduced it (this section is what issue #29 asked the changelog to carry).

- **Multi-route integration** — `RunIntegrationRoutes()` is the documented entry
  point: it registers the raw baseline, runs the requested strategies through
  `RunIntegration()`, and records a uniform metric contract per route (batch
  mixing, biological preservation, cluster stability, runtime), storing a
  missing metric as `status = "not_available"` with a reason instead of
  fabricating it. `CompareAIAnalyses()` orders routes by the requested
  criterion, detects batch-versus-biological trade-offs, and never
  auto-selects a best route. (`92e9351`)
- **Read-only diagnostics**, one per analysis stage, each reporting whether its
  prerequisites are present and naming what is missing: `check_enrichment_readiness()`
  (`0638704`), `check_communication_readiness()` (`7eb59ee`),
  `check_fate_readiness()` (`ff2073e`), `check_fate_drivers_readiness()`
  (`d972242`), plus `check_spatial_readiness()` and
  `check_multimodal_readiness()` (`b5398c6`).
- **Read-only comparison layers**: `check_claim_ceiling()` answers "how high may
  a claim citing these evidence ids go" without recording anything
  (`118b699`); `compare_trajectory_roots()` compares completed trajectory runs
  (`dc576af`); `summarize_spatial_evidence()`, `compare_spatial_analyses()`,
  `summarize_multimodal_evidence()` and `compare_multimodal_evidence()` cover
  the spatial and multimodal catalogs (`b5398c6`).
- **Interpretation auditing** reaches the read-only facades: `AIInvestigate()`,
  `AIExplainAnalysis()` and `AIRecommendNextStep()` audit claims the same way
  the write gate does, so advice cannot assert more than the ledger supports.
- **Advanced chains are plannable end to end**: `ValidateAIPlan()` checks each
  step against the outputs earlier steps declare, not only against the object as
  it exists before execution.


## Correctness outside the AI layer

- `RunSCENIC()` called `prune2df()` with the raw database paths and the
  GRNBoost2 adjacency in place of the ranking databases and modules; it now
  builds modules from the adjacency, wraps the ranking databases, and passes
  them correctly. It also passes `num_workers` into GRNBoost2, gained
  checkpoint/resume support so a late failure no longer reruns the multi-hour
  step, pins a complete tested dependency set, and restores `np.object` on
  numpy ≥ 1.24.
- `source = "auto"` now works across program/regulon accessors instead of
  failing with a misleading message after the real cause was swallowed.
- inferCNV integration: a gene order with no id overlap is a named error rather
  than a zero-row crash, chromosome coverage is checked (a window slides along
  a chromosome, so genes piled onto one chromosome are not ready), duplicated
  gene rows merge into one interval, and named provider states are matched by
  name rather than positionally.
- `n_cnv_regions` was written to `colData` and the state record but never
  computed, so a promised measurement did not exist; the column is gone.
- Sparse-assay gene curves and heatmaps no longer omit structural zeros, and
  `ScaleData` computes true per-row variance instead of one scalar for the whole
  matrix.

# sclet 1.0.2

+ **R-native AI integration — Phase 1**: Added a bounded, versioned `GetAnalysisLedger()` / `sclet_ai_context()` view for `SingleCellExperiment` analysis state, together with the provider-neutral `sclet_ai_call()` adapter and structured `sclet_ai_result` contract. AI responses now retain findings, evidence references, warnings, recommendations, and conservative claim levels; causal claims require explicit evidence references. The existing `sclet_copilot()` and `AuditAnalysisChain()` entry points remain available through the unified adapter.
+
+  + **aisdk native integration**: Uses YuLab-SMU `aisdk` native models, tool descriptors, `z_*` schemas, and structured-output support without requiring users to leave R. Full expression matrices are not included in the AI-facing context by default.
+
++ **R-native AI integration — Phase 2**: Added a read-only AI tool registry for deterministic status, ledger, capability, analysis-record, lineage, and quality-check queries. Added `AIStatus()`, `AIReviewQC()`, `AIExplainAnalysis()`, `AIRecommendNextStep()`, `AIAuditAnalysisChain()`, and explicit `RecordAIResult()` ledger recording without changing the active computational state.
+
+  + **Dual-stage structured summaries**: High-level AI functions can run an `aisdk::create_agent()` tool loop followed by `aisdk::generate_object(mode = "tool")` and `z_*` schema validation. If the structured-summary stage is unavailable, the tool-loop response is retained with an explicit fallback warning; strict callers can disable fallback.
+  + **Safety and maintenance**: Execution tools remain disabled in this phase; the registry is read-only, AI results are not written back implicitly, and Makefile-based package checks are documented in `AGENTS.md`.
+  + Added mock coverage for native tool conversion, structured summaries, causal-claim validation, fallback behavior, and ledger recording.
+
 # sclet 1.0.1

+ **`source = "auto"` now works across program/regulon accessors** (reported in [#28](https://github.com/YuLab-SMU/sclet/issues/28)): `sclet_resolve_program_activity()` never handled `source = "auto"`, so the documented `plot_program_dotplot(..., source = "auto")` call failed with a misleading `No program activity data could be resolved.` message (the underlying `Unsupported program activity source 'auto'` was swallowed by a `tryCatch`). `source = "auto"` now tries `geneset_scoring` then `scenic` and returns the first source that supplies the requested program, so `get_program()`, `plot_program_dotplot()`, `plot_program_heatmap()`, and `has_program()` all honor it. `plot_program_dotplot()` also collects per-program resolution failures and reports them instead of hiding the real cause when nothing resolves.

+ **`RunSCENIC()` correctness, dependency pinning, and resume support** (reported in [#27](https://github.com/YuLab-SMU/sclet/issues/27)):
  + **Fixed the incorrect `prune2df()` call.** pySCENIC expects `prune2df(rnkdbs, modules, motif_annotations_fname, ...)`, but sclet was calling `prune2df(dbs, motif_f, adj, ...)` (passing the raw database paths and the GRNBoost2 adjacency in place of the ranking databases and the modules). `RunSCENIC()` now builds co-expression modules from the adjacency via `pyscenic.utils.modules_from_adjacencies()`, wraps each `.feather` cisTarget ranking database as a `ctxcore.rnkdb.FeatherRankingDatabase`, and calls `prune2df(db_objects, modules, motif_annotations_path, ...)` before `df2regulons()`.
  + **Passed `num_workers` into GRNBoost2.** GRNBoost2 is driven by a thread-based `dask.distributed.LocalCluster` when `num_workers > 1` (and falls back to arboreto's default scheduler otherwise), so GRNBoost2 and motif pruning/AUCell no longer run with mismatched parallelism. Motif pruning uses `client_or_address = "custom_multiprocessing"` to bypass the Dask scheduler entirely, avoiding the `Nanny failed to start` / `diagnostics_port` regressions.
  + **Checked-point / resume support.** `RunSCENIC()` gained `output_dir`, `save_intermediate`, and `resume` arguments. With `save_intermediate = TRUE` the GRNBoost2 adjacency and the pruned motif data frame are persisted as parquet checkpoints; with `resume = TRUE` completed steps are reloaded from `output_dir`, so a failure in motif pruning or AUCell no longer forces GRNBoost2 (the multi-hour step) to rerun. AUCell is always recomputed against the SCE.
  + **Pinned a full, tested SCENIC dependency set** instead of only the top-level packages. `sclet_scenic_env` now also pins `setuptools==80.9.0` (keeps `pkg_resources` importable; removed in setuptools >= 81), `arboreto==0.1.6`, `dask==2024.2.1`, `distributed==2024.2.1`, `dask-expr==0.5.3`, and `pyarrow==20.0.0` (used for the parquet checkpoints). This resolves the `No module named 'pkg_resources'` and the `Nanny failed to start` / `Server.__init__()` / `diagnostics_port` failures.
  + **Restored `np.object` for pySCENIC 0.12.1.** numpy >= 1.24 removed `np.object`, which pySCENIC 0.12.1 still references (`AttributeError: module 'numpy' has no attribute 'object'`). Every basilisk run now re-adds `np.object = object` in the launched process before any callback imports pySCENIC (a no-op on numpy versions that still ship it).
  + **Actionable environment-setup errors.** When `sclet_scenic_env` (or any basilisk environment) fails to create/activate, sclet now raises a typed `sclet_env_setup_failed` error explaining that basilisk deletes the partially-created environment and pointing at the documented external-Python repair (e.g. `Sys.setenv(BASILISK_CUSTOM_PYTHON_3_10 = ..., BASILISK_EXTERNAL_DIR = ..., BASILISK_NO_PYENV = '1')` plus a manually created virtualenv) instead of a generic R-side message.

+ **BiocNeighbors Compatibility Fix**: `RunKNNPredict()` (and thus `RunReferenceMapping(method = "KNN")`) no longer fails with `unable to find an inherited method for function 'queryKNN' for signature 'X = "dgCMatrix"'` on BiocNeighbors 2.0.x-2.4.x (Bioconductor 3.20-3.22, R 4.4/4.5), as reported in [#25](https://github.com/YuLab-SMU/sclet/issues/25). Matrices reaching `BiocNeighbors::queryKNN()`/`findKNN()` now pass through a dispatch-aware helper that keeps sparse inputs sparse on BiocNeighbors >= 2.6 and transparently falls back to ordinary matrices where sparse dispatch is unavailable, so no user-side version management is needed. Also fixed the `RunSymphonyMapping()` install hint: symphony has been removed from CRAN, so the message now points to `remotes::install_github('immunogenomics/symphony')`.
+ **fastMNN / `BatchRemover` semantic alignment**: `BatchRemover()` (and thus `RunIntegration(method = "fastMNN")`) now graft the correction artifacts back onto the *original* object instead of replacing it with the stripped batchelor output. This fixes three issues reported in [#24](https://github.com/YuLab-SMU/sclet/issues/24):
  + The `corrected` embedding (fastMNN's intended clustering/UMAP artifact) is kept in `reducedDim("corrected")`, registered as a `reduction` state, and made the active reduction, so `RunUMAP` / `FindNeighbors` consume it directly.
  + The original `counts`/`logcounts` and **all genes** are preserved, so marker detection and differential expression work again after integration.
  + The "corrected" layer is no longer backed by the low-rank `reconstructed` matrix (which batchelor marks *not for quantitative analysis* and which spans only the HVGs when `correct.all = FALSE`). It now points to the full gene-resolution `reconstructed` assay when `correct.all = TRUE`, otherwise to the original source expression; the integration record reports `corrected_expression` and `embedding_only` flags so downstream tools can distinguish an expression-corrected integration from an embedding-only one.
+ **In-Silico Perturbation State Contract**: `RunInSilicoPerturbation()` now registers results through the unified `analysis-state` contract: each run creates a typed `perturbation` state record (id `celloracle_<gene>`) with inputs/artifacts/params plus a command log entry, while the shift reduction stays in `reducedDim`. `get_perturbation()` reads typed records by id, keeps the most recent record active across multiple target genes, and falls back to legacy metadata for old objects.
+ **RegVelo GPU Backend**: Added `RunRegVelo()` as an RNA velocity backend that runs RegVelo through either the packaged Python stack or a user-managed `reticulate` Python, stores the inferred velocity as a `SingleCellExperiment` assay, and registers it in the standard velocity state layer.
+ **RegVelo to CellRank Workflow**: Extended `RunCellRank()` so CellRank can consume velocity assays produced by `RunRegVelo()`, including the GPU/SLURM-friendly `reticulate` path. Added CellRank diagnostics via `CellRankSummary()`, `VelocityFateCorrelation()`, and `plot_velocity_fate_correlation()`.
+ **RegVelo Smoke-Test Kit**: Added a self-contained `inst/regvelo-smoke-test` workflow for pyenv-based server setup, small h5ad preparation, SLURM RegVelo execution, and CellRank-after-RegVelo validation without conda/mamba.
+ **Basilisk Python Environment Reliability**:
  + Fixed `RunCellFate()`/`RunCellRank()` failing with an unsatisfiable conda dependency: `sclet_cellrank_env` pinned `python=3.12` together with `scvelo=0.3.2`, whose conda build requires `scikit-learn <1.2.0`, but no such scikit-learn build exists for Python 3.12. Bumped `scvelo=0.3.4`, which relaxed the `scikit-learn` upper bound.
  + **`GLIBCXX_... / CXXABI_... not found` — clarified host requirement.** A `GLIBCXX_3.4.31 not found` (or the `CXXABI_...` sibling, e.g. `CXXABI_1.3.15`) import failure is a **host/toolchain** problem, not a sclet bug: a compiled Python extension was built against a newer C++ runtime than the executing process provides. sclet cannot upgrade a system `libstdc++` (that needs root), so it makes every basilisk run (a) **fully activate** the environment (`full.activation = TRUE`) and (b) prepend the environment's own `lib`/`lib64` to `LD_LIBRARY_PATH` for the launched Python process. When the environment actually *bundles* a newer `libstdc++` (conda-backed basilisk environments ship `libstdc++-ng`), this makes the extension resolve the environment's library instead of an outdated system one — including when the import runs inside a basilisk worker (fork/PSOCK cluster). It is a harmless no-op for the default pip/venv backend, which bundles no `libstdc++`. Running these backends therefore still requires the host to satisfy **either** of: (a) a system C++ runtime providing the required symbol — e.g. Ubuntu ≥ 22.04 with GCC ≥ 12 (Ubuntu **20.04 and 22.04 do not** provide `GLIBCXX_3.4.31`/`CXXABI_1.3.15` by default), **or** (b) a conda-backed basilisk environment, which bundles its own newer `libstdc++`. A failed Python import now raises an actionable `sclet_glibcxx_not_found` error (matching both symbol families) pointing to these two options instead of a raw `ImportError`.
  + Fixed `RunSCENIC()` failing with `PackagesNotFoundError` for `pyscenic=0.12.1` and `loompy=3.0.7`, as reported in [#23](https://github.com/YuLab-SMU/sclet/issues/23). Neither is resolvable from conda-forge (pyscenic is a bioconda/PyPI package; `loompy=3.0.7` only exists on PyPI), so `sclet_scenic_env` now installs both via `pip`. This lets them resolve on both the conda and the pip/venv basilisk backends.
  + Added an internal `.env()` accessor so the documented troubleshooting command `basilisk::obtainEnvironmentPath(sclet:::.env("sclet_cellrank_env"))` actually works (the earlier guidance referenced a helper that did not exist).
  + Fixed `RunCellRank()`/`RunCellFate()` failing with `'Categorical' object has no attribute 'get_values'` on pandas >= 2.2, which removed the legacy `get_values()` API from `Series`/`Categorical`/`Index` (reported in [#23](https://github.com/YuLab-SMU/sclet/issues/23)). Every basilisk run now restores `get_values()` as an alias for `to_numpy()` in the launched Python process — a no-op on older pandas — so any dependency in the sclet Python stack that still calls it keeps working on current pandas.
+ **Sparse-assay gene curve / heatmap fix**: `plot_genecurve()` (`genecurve_plot`) and `pseudo_heatmap()` no longer fail with `t.default(...): argument is not a matrix` (or `cannot coerce class 'dgCMatrix' to a data.frame`) when the expression assay is a sparse `dgCMatrix` (the default `logcounts` sclet produces on large datasets), as reported in [#26](https://github.com/YuLab-SMU/sclet/issues/26). The requested feature block is now materialized with `as.matrix()` before the transposition, which keeps zero-expression cells in the data (so the smoothed/GAM gene curves are not biased upward) while preserving the fast positional `cbind` + `melt` reshape. The same latent bug in `pseudo_heatmap()` is fixed alongside it.

# sclet 1.0.0

+ **State Priority & Perturbation Sensitivity Mainline**: Introduced `RunPerturbationPriority()` wrapping the Augur framework for ranking cell types by perturbation responsiveness, `RunRareCellDetection()` as a reserved interface for rare-cell identification, and `RunStatePriorityWorkflow()` as the semantic shell over the state-priority analysis mainline. Added `get_perturbation_priority()` / `has_perturbation_priority()` and `get_rare_cells()` / `has_rare_cells()` accessors.
+ **Spatial Context & Niche Mainline**: Modernized `RunSpatialDeconvolution()` with `name` parameter, typed state record, and command logging. Introduced `RunSpatialColocalization()` and `RunSpatialNiche()` as reserved interfaces for colocalization and niche detection, and `RunSpatialWorkflow()` as the semantic shell over the spatial-context mainline. Updated `get_spatial()` to support id-based retrieval across deconvolution, colocalization, and niche records. Added `get_colocalization()` / `has_colocalization()` and `get_spatial_niche()` / `has_spatial_niche()` accessors.
+ **Multimodal Expansion Mainline**: Introduced `has_multimodal_adt()` / `has_multimodal_atac()` as modality detection helpers, `register_multimodal_adt()` / `register_multimodal_atac()` to record altExp ADT/ATAC metadata in the typed state layer, and `RunMultimodalWorkflow()` as the semantic shell that auto-detects and registers available modalities. This mainline is intentionally reserved — the object contract is established now so that modality-specific analysis backends can be plugged in later without breaking the navigation model.
+ **Visualization Layer Additions**: Added `plot_perturbation_ranking()` to visualize Augur perturbation priority AUCs as a ranked bar chart. Added `plot_program_dotplot()` for program activity summarized across groups (dot size = percent expressed, color = mean activity). Added `get_program()` / `has_program()` as a unified program-level accessor that transparently resolves signatures, pathways, and regulons from gene set scoring and SCENIC sources.
+ **Unified GRN Entry Point**: Added `RunGRN()` as a semantic frontend for gene regulatory network analysis. Currently dispatches to `RunSCENIC()`, keeping "GRN analysis" as the user-facing concept and leaving room for future backends (decoupleR, FigR, etc.) through the same interface.
+ **Spatial Visualization Layer**: Added `plot_spatial_deconvolution()` (ranked bar chart of mean cell type proportions from cell2location) and `plot_spatial_composition()` (heatmap of cell type proportions across spatial spots). Both consume the typed spatial state records produced by `RunSpatialDeconvolution()`.
+ **Velocity Latent Time Visualization**: Added `plot_velocity_latent_time()` to color cells on an embedding by velocity pseudotime (latent time), showing the predicted temporal ordering inferred by scVelo's dynamical mode.
+ **Symphony Reference Mapping**: Added `RunSymphonyMapping()` as a full Symphony backend for `RunReferenceMapping(method = "Symphony")`. The workflow builds a harmonized reference atlas from the reference SCE with `symphony::buildReference()`, maps query cells with `symphony::mapQuery()`, and predicts labels with `symphony::knnPredict()`. Supports batch variable integration (`vars` parameter) and confidence scoring. Predicted labels are stored in `colData$symphony_predicted` and confidence scores in `colData$symphony_confidence`, fully integrated with the analysis-state contract.
+ **Rare Cell Detection with Density**: Replaced the `RunRareCellDetection()` RareQ/Seurat backend with a fully SCE-native `"density"` method. The algorithm builds a kNN graph via `BiocNeighbors`, computes mutual connectivity Q-values, identifies high-density seeds, propagates labels, and flags small clusters as rare. No external package dependencies beyond `BiocNeighbors`. The RareQ backend has been removed.
+ **Spatial Colocalization with SVP**: Replaced the `RunSpatialColocalization()` stub with a full SVP backend. `SVP::runGLOBALBV()` computes global bivariate spatial autocorrelation between feature columns (e.g., deconvolution-derived cell type proportions), producing a pairwise correlation matrix. Features are auto-detected from prior deconvolution results if available, or specified explicitly. The correlation matrix is stored in the colocalization state record.
+ **Spatial Niche Detection with SVP LISA**: Replaced the `RunSpatialNiche()` stub with a full SVP backend. `SVP::runLISA()` computes Local Indicators of Spatial Association for each feature, categorizing spots as High-High (hotspot/niche), Low-Low, High-Low, Low-High, or not significant. LISA categories are stored in `colData` with a `lisa_` prefix. Features are auto-detected from prior deconvolution results.


# sclet 0.99.7

+ **Data Cleaning**: Introduced `RunDoubletFinder()` to detect doublets using `scDblFinder`, and `RunDecontX()` to remove ambient RNA contamination using `celda::decontX`. Both functions natively support the `SingleCellExperiment` object and integrate seamlessly with the `analysis-state` architecture, storing clean matrices safely as new assays (e.g., `decontXcounts`) without overwriting raw data.
+ **Imputation**: Added `RunImputation()` to perform zero-preserving imputation using the `ALRA` method. The function handles sparse matrices and integrates with the analysis-state machine by storing the imputed results in a separate assay (`alra_imputed`).
+ **Diffusion Map**: Added `RunDiffusionMap()` as a robust dimensional reduction alternative for complex trajectory inference. It uses the `destiny` package to calculate diffusion components, storing them in `reducedDim(sce, "DM")`.
+ **Integration**: Refined `RunIntegration(method = "scVI")` to avoid dense matrix materialization, converting sparse matrix inputs directly to `scipy.sparse.csr_matrix` via `reticulate` for improved performance and reduced memory usage on large datasets.
+ **Memory Safety**: Audited other large-matrix workflows and now keep sparse representations as long as possible in `RunSpatialDeconvolution()`, `RunSCENIC()`, `RunCellRank()`, `RunInSilicoPerturbation()`, `RunKNNPredict()`, while also avoiding full-assay transpose in `pseudo_heatmap()` and `genecurve_plot()` unless only the requested features are needed.
+ **Phenotype Association**: Added `RunPhenotypeAssociation()` to directly link single-cell transcriptomics with bulk clinical data (e.g., survival analysis) using the `scPAS` package. Supports Cox regression, binomial, and gaussian models, tracking the association results and parameters directly in the `analysis-state`.
+ **Fate Mapping Workflow**: Refined the `velocity -> fate` chain around `SingleCellExperiment` state records. `RunVelocity()` now registers velocity outputs through the standard `analysis-state` contract, `RunCellRank()` stores terminal states, named fate probabilities, and lineage driver statistics in a structured way, and `RunCellFate()` provides a thin user-facing entry point that currently dispatches to `CellRank`.
+ **Fate Visualization**: Added native fate plotting helpers following the `plot_<module>_<type>` convention: `plot_fate_probability()`, `plot_fate_terminal_states()`, and `plot_fate_driver_trends()`. These functions consume the stored CellRank artifacts directly and expose fate probabilities, terminal state assignments, and lineage driver expression trends on top of the tracked reductions/layers.
+ **Mainline Workflow Shells**: Introduced three high-level `Run<Mainline>Workflow()` entry points as semantic shells over existing atomic interfaces: `RunTrajectoryWorkflow()` (diffusion map + Slingshot + velocity + CellRank/CellFate), `RunProgramWorkflow()` (gene-set scoring + SCENIC regulon inference), and `RunReferenceWorkflow()` (SingleR/KNN reference mapping). These shells are designed to make the recommended analysis path easier to follow and document without hiding the underlying methods.
+ **Reference Mapping Layer**: Added `RunReferenceMapping()` as a unified entry point for reference-based annotation, dispatching to `SingleR` or lightweight `KNN` label transfer with a consistent state contract and accessor layer. Added `plot_reference_label_transfer_heatmap()` and `plot_reference_label_confidence()` for downstream inspection of label transfer quality across query groups.
+ **Program & Regulon Activity Visualization**: Added `plot_program_activity()` and `plot_program_heatmap()` to unify the visualization layer across `RunGeneSetScoring()` and `RunSCENIC()` outputs. Both consumers resolve program-level activity from the typed state records, making the source (geneset scoring vs. regulon) transparent to the plotting call. Added `plot_scenic_activity()` for regulon-level embedding visualization, and `plot_trajectory_overview()` as the first native overview plot for the trajectory mainline.
+ **State Contract Refinements**: `RunGeneSetScoring()` now writes a typed `geneset_scoring` state record; `RunSCENIC()`, `RunVelocity()`, `RunSingleR()`, and `RunCellRank()` all accept a `name` parameter and register results through the unified analysis-state layer instead of ad hoc metadata slots. `get_geneset_scoring()` now reads both new typed records and legacy formats transparently.

# sclet 0.99.6

+ **Pathway Scoring & Marker Detection**: Enhanced `RunGeneSetScoring()` with `as_altExp = TRUE` to store pathway scores as an alternative experiment. Added `FindMarkerPathways()` to detect cell-type specific pathways robustly using `FindAllMarkers`.
+ **KEGG Integration**: Added `RunKEGG()` as a one-stop wrapper to download KEGG pathways via `clusterProfiler`, score cells, and perform differential marker pathway analysis seamlessly.
+ **Cell-Cell Communication**: Introduced `RunCCI()` as a unified interface for cell-cell communication analysis, seamlessly supporting `CellChat`, `CellPhoneDB`, and `NicheNet` backends. This eliminates the need for manual data formatting and environment setup (using `basilisk` for Python backends), storing results in a standardized format within the analysis state.
+ **Cell-Cell Communication Visualization**: Added two native CCI visualization methods: `plot_cci_sigmoid` (S-curve connection plot) and `plot_cci_arrow` (bidirectional arrow plot with dynamic expression mapping). These native functions eliminate the need for heavy third-party visualization dependencies.
+ **Unified Plotting Names**: Established a `plot_<module>_<type>` naming convention for visualizations (e.g., `plot_cci_bubble`, `plot_velocity`, `plot_lineage`), while retaining classic aliases like `DimPlot` for Seurat users.

# sclet 0.99.5

+ **AI Copilot & Evidence Governance**: Introduced `sclet_copilot()` as an intelligent diagnostic agent. Powered by the `aisdk` framework, it reads the complete `analysis-state` provenance of the `SingleCellExperiment` object to provide context-aware diagnostics.
+ **Cross-Chain Auditing**: Added `AuditAnalysisChain()` to perform rigorous cross-chain error control. It calculates a "State-Dependency Confidence Score" to help distinguish true biological signals from computational artifacts (e.g., over-alignment during integration), actively combating "Transcriptomic Overload".
+ **Spatial Deconvolution**: Added `RunSpatialDeconvolution()` to leverage the `cell2location` deep learning model via `basilisk`. It maps single-cell references onto spatial transcriptomics spots for high-resolution abundance inference.
+ **In-Silico Perturbation**: Added `RunInSilicoPerturbation()` to wrap the `celloracle` framework. This allows for predictive simulation of cell fate trajectory shifts following virtual gene knockouts.
+ **Advanced Fate Mapping**: Added `RunCellRank()` to combine directed RNA velocity with transcriptomic similarity, enabling robust inference of terminal states and fate probabilities for complex developmental processes.

# sclet 0.99.4

+ **Python Interoperability**: Introduced `basilisk` infrastructure (`sclet_env`) to seamlessly manage Python environments and dependencies, enabling robust integration with the Python single-cell ecosystem without polluting user's local environments.
+ **RNA Velocity**: Added `RunVelocity()` and `VelocityPlot()` to support RNA velocity analysis via `velociraptor` (`scVelo`), with results seamlessly integrated into the `velocity` analysis state.
+ **Gene Regulatory Networks**: Added `RunSCENIC()` to run the complete `pySCENIC` pipeline (GRN inference, motif enrichment, and AUCell scoring) via `basilisk`. The resulting AUC matrix is stored as an `altExp` and tracked in the `scenic` analysis state.
+ **Gene Set Scoring**: Added `RunGeneSetScoring()` to calculate gene set or pathway activity scores using `UCell`, `AUCell`, or `GSVA`. Scores are added to `colData` and registered in the `geneset_scoring` analysis state.
+ **State Management**: Updated `Status()` and accessors (`get_velocity()`, `get_scenic()`, `get_geneset_scoring()`) to fully support the newly added high-level analysis modules.

# sclet 0.99.3

+ `analysis-state contract`: Introduced a unified, lightweight analysis-state registry to manage downstream analysis states (annotation, integration, mapping, trajectory, communication, detest, enrichment) and their dependencies.
+ **Integration Workflow**: Added `RunIntegration()` as a unified entry point for multi-backend data integration, currently supporting `fastMNN` and `Harmony`. Downstream functions like `FindNeighbors` and `RunUMAP` can now automatically perceive and consume the integration states.
+ **Reference Mapping**: Added `RunKNNPredict()` and `RunReferenceMapping()` for lightweight label transfer based on `BiocNeighbors::queryKNN`. Added `ProjectionPlot()` for query-reference visualization.
+ **DE & Enrichment**: Added `RunDEtest()` (wrapping `FindMarkers`/`FindAllMarkers`) and `RunEnrichment()` (wrapping `clusterProfiler`). Included corresponding visualization tools: `DEtestPlot()` (volcano plot) and `EnrichmentPlot()` (dotplot).
+ **Visualization Ecosystem**: Enhanced visualization capabilities by leveraging the `ggsc` package. Added `CellDimPlot()`, `FeatureDimPlot()`, `GroupHeatmap()`, and `CellStatPlot()`.
+ **Technical Debt & Bug Fixes**:
  - Migrated to `scrapper::aggregateAcrossCells.se` for pseudobulk aggregation and `scrapper` for HVG selection to eliminate deprecated warnings from `scuttle` and `scran`.
  - Fixed missing dependencies (`enrichplot`, `scran`) and non-ASCII character warnings, achieving a clean `R CMD check` (0 errors, 0 warnings, 0 notes).

# sclet 0.99.2

+ Performance improvement: `FindAllMarkers()` uses `presto` for faster calculation (2026-02-06, Fri)
+ Bug fix: `BatchRemover()` robustness improvements (2026-02-06, Fri)
+ Internal: Renamed source files from `.r` to `.R` (2026-02-06, Fri)
+ `RunMilo` and `refit_milo` for Milo differential abundance analysis (2026-01-30, Fri)

# sclet 0.99.1

+ `RunSuperCell` for metacell construction (2026-01-16, Fri)
+ `RunSlingshot` for trajectory inference
+ `RunEnrichment` for functional enrichment analysis
+ `RunExplorer` for interactive data exploration using iSEE

# sclet 0.99.0

+ `ReadH5AD` and `WriteH5AD` for AnnData interoperability (2025-06-04, Wed)
+ `as.Seurat` and `as.SCE` for object conversion (2025-06-04, Wed)
+ Performance improvements: support DelayedMatrix in normalization (2025-06-04, Wed)

# sclet 0.1.0

+ `AggregateExpression` for pseudobulk analysis (2025-06-03, Tue)
+ `FindMarkers` supports pseudobulk DE via `DESeq2` (2025-06-03, Tue)
+ `BatchRemover` now records parameters in metadata (2025-06-03, Tue)

# sclet 0.0.9

+ `DimPlot` wrapper for `ggsc::sc_dim` (2025-06-02, Mon)
+ `RunSingleR` wrapper for automatic cell type annotation (2025-06-02, Mon)

# sclet 0.0.8

+ Fix `Idents` and `FindClusters` consistency (2025-05-30, Fri)
+ Fix `subset_cell` bug (2025-05-30, Fri)
+ Fix `gene_summary_table` bugs (2025-05-30, Fri)
+ Add Suggests package checks (2025-05-30, Fri)
+ Improve `NormalizeData` and `FindVariableFeatures` (2025-05-30, Fri)

# sclet 0.0.7

+ `RunSuperCell()` to merge similar cells to metacell (2025-05-28, Wed)

# sclet 0.0.6

+ `sc_merge()` to merge a named list of SingleCellExperiment objects to a single one (2025-04-17, Thu)
+ `BatchRemover()` for batch correction (2025-03-20, Thu)
+ `FindVariableFeatures()` and `VariableFeatures()` supports `method = 'scran'` (2025-03-17, Mon)

# sclet 0.0.5

+ Slingshot supports (2025-03-12, Wed)
    - genecurve_plot
    - RunSlingshot
    - lineage_plot
    - pseudo_heatmap
    - pseudo_plot

# sclet 0.0.4

+ re-export `scuttle::logNormCounts()` and `scuttle::perCellQCMetrics(()` (2024-10-08, Tue)
+ Import 'Matrix' for calculate stats of SparseMatrix (2024-10-07, Mon)
+ re-export `aplot::plot_list()` (2024-10-06, Sun)

# sclet 0.0.3

+ Adding cell-cell communication module. (2024-10-06, Sun)
    - `RunCellChat()` wrapper function for running CellChat.
+ `gene_summary_table()` to add gene summary information to marker gene table (2024-10-02, Wed)

# sclet 0.0.2

+ `FindMarkers()` and `FindAllMarkers()` (2024-10-02, Wed)
+ remove vignettes and host online book (2024-10-01, Tue)
    - <https://yulab-smu.top/sclet>
+ re-export `scater::plotColData()` 
+ `QCMetrics()` function to add seurat-like QC metrics ('nFeature_RNA' and 'nCount_RNA' to 'SingleCellExperiment' object)

# sclet 0.0.1

+ Seurat-like functions for SingleCellExperiment (2024-09-20, Fri)
    - `Read10X()`
    - `PercentageFeatureSet()`
    - `VlnPlot()`
    - `FeatureScatter()`
    - `subset()`
    - `NormalizeData()`
    - `FindVariableFeatures()`
    - `VariableFeatures()`
    - `VariableFeaturePlot()`
    - `ScaleData()`
    - `ElbowPlot()`
    - `FindNeighbors()`
    - `FindClusters()`
    - `Idents()`
    - `RenameIdents()`
    - `RunUMAP()`
    - `RunPCA()`
+ re-export:
    - `SummarizedExperiment::colData()`
    - `SummarizedExperiment::rowData()`
    - `SummarizedExperiment::assay()`

## M13: what a dirty dataset asks of the planner

M12 gave "reliable" a denominator and gave "a good plan" four dimensions. All of
that was measured on data this package had already analysed. M13 asks the next
question — **given a dataset nobody has seen, does the planner make a judgement it
could not make before?** — and pays a debt M12 left: it never proved the model
*uses* `analysis_story$data_support`, only that the field was correct.

Spec and forensics: `.dev/spec-m13-dirty-data-judgement.md` (§10–12 record what was
actually built and where it deviates). Reports: `notes/m13-ambient-report.md`,
`notes/m13-data-support-adoption.md`.

### Round progression now has a number (closing M12's B18)

- **`sclet_ai_round_progression()`** judges two rounds against each other and
  returns `advanced` / `confirmatory` / `no_progress` / **`regressed`**, plus
  `first_round` when there is no previous round. Four judges, all relations between
  the previous plan, the previous report's own fields, and the current plan:
  warnings answered (by an action that remedies them, or explicitly carried with a
  reason), unchanged steps repeated, evidence gaps closed, recorded user decisions
  actually used.
- **`regressed` is the class that had to exist.** A dimension that can only report
  "good" or "average" cannot report "worse", and re-deriving an answer the previous
  round already discarded is the most expensive move a plan can make. On the real
  M7 object the judge returns `regressed`, and correctly: that report said cluster
  12's label came from a doublet-dominated population, and a plan that re-annotates
  without decontaminating is re-deriving a discarded answer. Two independent paths
  — the engine's calculation and M7's own human-written warning — agree on the
  shape.
- `report$round_progression` carries it into `RunAIAnalysis()`'s result.
- A previous round is **two records, not one**: the plan comes from the newest
  `ai_execution` record's `params$steps`, the report from the newest `ai_report`
  record whose warnings live in `artifacts` (not `summary`). Looking for either
  half in the other place returns `not_comparable` on every real object, which
  reads exactly like "D3 was never computed here".

### Ambient RNA: the correct answer was not a plannable action

- **`run_decontx` is a new action (33 → 34).** `RunDecontX()` has been exported
  while having no AIAction, which meant the one correct response to ambient
  contamination — clean before interpreting — was not a step a planner could
  choose. M13 measured that gap and closes it. This is the first new action since
  M11, taken deliberately and recorded as an exception.
- It wraps `celda::decontX`, writes `decontXcounts` and `decontX_contamination`,
  and **removes no cell and switches no active assay** — downstream steps must name
  the cleaned matrix explicitly. A non-integer or negative `counts` assay is
  refused (`counts_assay_not_count`) rather than silently estimated from.
- The evidence node records a distribution (q25/median/q75/q95/max), never
  per-cell values, and states `contamination_call_is_model_estimate = TRUE`.
- **decontX is deterministic** on a fixed input (two runs, identical vectors, max
  abs diff 0), so an identical re-run is an idempotent no-op — the recorder's
  no-op path is the correct outcome here, not a missed conflict. A *changed* input
  under the same node name is a conflict, and that branch is pinned separately.
  Worth recording because the temptation runs the other way: a stochastic-looking
  estimator is assumed to vary, and a test asserting "a re-run conflicts" would be
  pinned to a false premise.

### The data now says how dirty it is

- **`sclet_ai_ambient_pressure()`**: two screens reported **separately and not
  multiplied** — a low-UMI tail share and the detection uniformity of the top 200
  genes — each with its own threshold, plus a coarse `label`. Multiplying two soft
  signals produces a figure with two decimal places and no meaning, and hides
  which half moved. The function states its own limits in its return value: a high
  detection rate is also what housekeeping genes look like, so `high` means
  "cleaning is worth considering", not "contamination was measured".
- On the GSE158055 sample the screen reads **high** (low-UMI tail 0.0335,
  uniformity 0.9139, both thresholds crossed), and `data_support` reports
  `ambient_cleaning: TRUE` with **`run_decontx` as its single `unexplored`
  suggestion**, carrying the screen's own numbers as the reason.
- The fixture is one sample of GSE158055 (27,943 × 8,129), not the 1,462,702-cell
  cohort: the full matrix makes decontX unrunnable here, and pooling samples would
  confound ambient signal with between-sample differences so the screen would
  measure the wrong thing. Extraction scans 12% of the file by exploiting the fact
  that barcodes are grouped by sample and the mtx is column-sorted, and it
  **fails loudly** if a sample's columns are ever not contiguous rather than
  returning a partial matrix.

### Does the planner use `data_support`? Directionally yes, not demonstrably

Two arms, same fixture, same goal (deliberately **not** mentioning contamination,
or the test would measure compliance with the goal text instead of use of the
context): 6 planning trials each.

| arm | planned `run_decontx` | rate | Wilson 95% |
|---|---|---|---|
| control (no `data_support`) | 0 / 6 | 0% | [0%, 39%] |
| treatment (with) | 2 / 6 | 33.3% | [9.7%, 70%] |

- **The zero baseline is the more persuasive half**: `run_decontx` is a registered
  action, so the planner could have reached for it unprompted, and never did in six
  tries. It is not the model's default habit.
- **Fisher exact p = 0.455.** The intervals overlap heavily. The honest sentence
  is "directionally consistent, not distinguishable from chance at 12 trials" —
  **not** "`data_support` improved planning by 33 points".
- Injection was verified 12/12 against the arm, because otherwise `adoption = 0`
  could just be a switch that never fired.
- **The finding that matters more than the rate:** of the four trials that did not
  adopt, **none mentioned ambient anywhere in its rationale**. They are not
  "considered and deliberately declined" (which the spec treats as legitimate —
  `unexplored` is a claim about the data, the goal is the user's intent). The
  suggestion was in the context and did not reach the reasoning. That is a
  visibility problem of the same kind as M12's skill-topic gap, and it is recorded
  as B20 rather than papered over. One adopting trial also changed `run_decontx`
  without saying why (B21).

### Packaging defects found while closing out

- **The committed `DESCRIPTION` could not build**: `Collate` listed 84 of 95 R
  files, missing all eleven `ai-registry-*.R`. `make check` had been passing only
  because `devtools::check()` regenerates documentation first and that run added
  them. `make check` is now **`devtools::check(document = FALSE)`** — documentation
  regeneration is `make rd`, which `make all` already runs.
- Two exported objects (`ValidateAIEvidenceRefs`, `sclet_ai_evidence_independence`)
  had roxygen blocks but no committed Rd; their documentation is now tracked.
- A stray 21 KB file named `--args` had been left at the package root and is gone.

### Tests

New: `test-ai-decontx.R` (42), `test-ai-round-progression.R` (58).
AI suite **6074 passing, 0 failures**. `make check`: **0 errors, 0 warnings, 1
note** — the note is the intentional `unlockBinding()` in `R/zzz.R` that patches a
basilisk internal, unchanged by this milestone.

### Known gaps

- **`unexplored` still does not reliably reach the reasoning** (B20). Until that is
  fixed, `data_support`'s product value is smaller than its correctness suggests.
- **12 trials cannot separate direction from chance.** More trials or a stronger
  design would be needed to claim an effect.
- Ambient pressure was screened on **one sample**, so mixed-sample ambient is
  untested.

### B20: a suggestion that never reached the reasoning

`data_support$unexplored` was delivered in the context while **not one line of
the planning prompt mentioned that the block exists** — data without a covering
instruction. Measured: of six trials on the ambient fixture, four ignored the
suggestion and not one mentioned ambient anywhere in its rationale.

Two layers, both pinned:

- **A response requirement** in both prompts (`sclet_ai_unexplored_prompt_line()`):
  each entry must be PLANNED as a step or DECLINED in the rationale **naming the
  action**, and a suggestion appearing in neither is treated as an oversight.
  Declining stays legitimate — `unexplored` is a claim about the data, the goal is
  the user's — but the choice must be stated, not silent.
- **A judge makes it checkable**: the plan snapshots the suggestions the context
  carried, and round progression now counts `n_unexplored_planned / declined /
  unmentioned` with `unmentioned_suggestions` named. Declining is matched by the
  action's own name as a substring of the rationale, which cannot be gamed —
  you cannot decline `run_decontx` without writing "decont" somewhere.

Post-fix measurement (6 trials): adoption 2/6 → 3/6 (not significant, sample
unchanged), every adopting trial now explains itself (was 1 of 2), and silent
ignoring fell from 4 to 2. The instruction moved **quality**, not quantity —
consistent with the design that says adoption should track the user's goal, not
the suggestion list.
