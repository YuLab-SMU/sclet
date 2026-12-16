# AGENTS.md — sclet workspace

Each directory is its own checkout of its own branch: entering a directory means
being on that branch, and a file in one directory is not the same version as in
another.

| Directory | Branch | Contents |
|---|---|---|
| `.` (top) | `devel` | R package source (`R/`, `man/`, `NAMESPACE`, `DESCRIPTION`, `tests/`) |
| `bookdown/` | `docs` | Bookdown source (`*.Rmd`, `_bookdown.yml`, `references.bib`) |
| `bookdown/docs/` | `gh-pages` | Published site (built `.html`; push to publish) |

`bookdown/` is git-ignored at the top level. Package work happens on `devel`;
book edits in `bookdown/`; never run bookdown builds from the wrong directory.

### Building the book

Render on this machine, not in CI: ~25 min here versus a queue on a 4-core
runner, and the local box has the Python environments and the packages that
the compromises were invented to avoid. From `bookdown/`:

```bash
SCLET_BOOKDOWN_EVAL=true R_BOOKDOWN_RENDER=1 \
  Rscript -e 'library(bookdown); render_book("index.Rmd", "gitbook", output_dir = "_book_full")'
```

- `SCLET_BOOKDOWN_EVAL` — execute the ordinary chunks (default true).
- `SCLET_BOOKDOWN_EVAL_AI` — also execute the AI chapters, which call a
  language model through `aisdk`. Off unless set; that is deliberate, so a
  machine with no provider skips them instead of failing, and CI does not spend
  credits producing prose that changes with the model's mood. Requires
  `aisdk::get_model()` to resolve.
- `R_BOOKDOWN_RENDER` — makes `bookdown/.Rprofile` redirect the per-chunk knitr
  cache into the ignored `docs/sclet_cache/` instead of the book root (it had
  accumulated ~1 GB there). The Makefile targets export it.

`_book_full/` is ignored. Never render into `docs/` — that is the gh-pages
checkout, and writing there dirties the published-site working tree.

**The book is built and published locally; there is no bookdown workflow in CI**
(it was removed 2026-11-27: a hosted runner has neither the Python environments
nor the cached data, so it could only build a cut-down book — and it deployed
with `force_orphan`, which replaces the whole gh-pages history). From
`bookdown/`:

```bash
make data      # only when a data-raw/ script changed (Python-backed, slow)
make gitbook   # render to _book_full/ + render-record.md
make publish   # copy into docs/ and COMMIT there; it does not push
git -C docs push origin gh-pages   # the one step that is a decision
```

`make publish` (`bookdown/publish-book.R`) refuses to run when `_book_full/` is
older than any `.Rmd`, when it contains an `## Error` chunk, or when `docs/` is
not on `gh-pages`; and it replaces the published tree wholesale, so a renamed
chapter leaves no orphan page. Read `render-record.md` after a render: it names
the chunks each chapter actually ran.

**A heading-shaped line is a heading even when you meant a comment.** Three
chapters carried `# An explicit id: ...` lines (a note to the maintainer) outside
code fences; pandoc made each one a numbered top-level chapter, and the
published site had pages titled "An explicit id: the auto-generated
visualization collides with the". Use an HTML comment. Check the built site's
file list (`ls _book_full`) against the chapter list after a render.

**A slow chunk is not a hung chunk.** `run-SC` (RunSuperCell on pbmc4k) sits
without log output for ~20 min at ~500% CPU. Check
`ps -eo pcpu,comm | grep " R"` before killing anything.

**Heading ids must not collide.** pandoc reports only ONE duplicate per run, so
these recur silently: a `## Visualization` section and a `# ... {#visualization}`
chapter generate the same id. Every section heading whose auto-slug equals a
chapter anchor needs an explicit `{#chapter-section}`. Scan for them before
blaming the build.

## R package development

`make check` (full), `make check2` (tarball), `make clean` (`*.Rcheck/`).

### Release gate: local `make release-check`; CI is manual

sclet is distributed **on GitHub only** (no Bioconductor/CRAN submission;
decided 2026-11-27). The gate before a release push is local:
`make release-check` (`.dev/release-check.sh`) refuses unless the tracked tree
is clean, `roxygenise()` changes nothing, `make check` is 0/0/0, the package
installs into `~/Rlib`, and the full book renders with no `## Error` chunk.
About an hour. This machine has every backend and Python environment.

What local cannot see, and why the CI workflow still exists (manual dispatch
only): other platforms (a macOS-only `/var` vs `/private/var` test failure was
caught there on 2026-11-27) and **dependency drift** — `~/Rlib` is a frozen,
curated library, so a new upstream release that breaks a fresh install (rjags
5-5 requires JAGS 5; the runners have JAGS 4) is invisible locally. Dispatch the
workflow after a dependency upgrade or before announcing a release, and read a
red cell as "a platform or dependency changed", not as a blocker.

### CI (`R-CMD-check.yaml`, `workflow_dispatch` only)

Four cells: ubuntu release/devel, macOS and Windows, R release + Bioc release.
**A red cell is usually a platform gap, not a code bug** — read which step
failed before reading the tests. rjags is pinned to 4-18 for the Linux cells;
on Windows the archived 4-18 has no binary and its source build cannot find
the JAGS headers in the extracted installer (unresolved; infercnv is the only
consumer and its tests mock it).

- **`BiocManager::install(version =)` takes a number or `"devel"` only.**
  `"release"` is not a value and throws `invalid version specification`; the
  workflow resolves the matrix tag through `as.character(BiocManager::version())`
  first. R's release ships the matching `BiocVersion`, so that is the release
  number, not devel's.
- **macOS is arm64 and `alabaster.base` has no arm64 binary** in the Bioc index
  (its siblings do), so pak compiles it from source, and it links `Rhdf5lib`'s
  static HDF5, which records `-lssl -lcrypto`. Apple ships LibreSSL with no
  `libssl.dylib`, so the workflow points `~/.R/Makevars` at Homebrew OpenSSL.
  Use `Makevars`, not `LDFLAGS=` in `GITHUB_ENV`: R's `Makeconf` bakes its own
  `LDFLAGS`, and an environment assignment may never reach a package build.
- **Windows**: `rjags` consults `JAGS_HOME` and the registry, never `PATH`, and
  SourceForge answers GitHub runners with a ~144 KB HTML interstitial instead
  of the installer — hence the hash-checked copy in `.github/ci-assets/`.
  `argparse` (R) needs the *Python* `argparse` module, plus `PYTHON` pointing
  at the interpreter that has it.
- **`mclapply` rejects any `mc.cores > 1` on Windows** — a wall, not a limit,
  so `_R_CHECK_LIMIT_CORES_` handling alone does not cover it.
- **The macOS cell is the newest; its failures are usually first-contact
  portability bugs** (a test relying on S4 class-registration order, on locale
  collation, or on a Python package version) rather than regressions. Check
  whether that platform ever ran before blaming the last commit.
- **Add a runtime probe to a failing assertion instead of guessing** — three
  macOS rounds went to install plumbing before the suite could speak at all.

**Three tiers — `make check` is the outer loop, not the inner one.**

```bash
# 1) ~15 s, after every edit
Rscript -e 'devtools::load_all(".", quiet=TRUE); testthat::test_file("tests/testthat/test-x.R")'
# 2) ~28 min, when a change is done (filter = "^ai-" is ~8 min for one area)
Rscript -e 'devtools::test()'
# 3) ~45 min, milestone close-out / before commit only (the whole release gate
#    is ~53 min: this plus install, README smoke and the book render)
make check
```

`Makefile` 已提供等价的短命令，优先用它们（2026-12-16 加，均已实跑验证 ~11 s）：

```bash
make test FILES="tests/testthat/test-a.R tests/testthat/test-b.R"  # 一个进程内跑指定文件
make test-grep PAT="ai-evidence|ai-claims"                          # 按文件名过滤一批
make check-tests                                                    # 整套测试（慢）
```

No single test file dominates: **183 files (1458 `test_that` blocks)** as counted
on 2026-12-14, and the test phase inside `R CMD check` took ~28 min that day. The
`devtools::test()` wall time was last measured at 22 min 12 s on the 128-file
suite (2026-11-27, `time -v`); the suite has since grown ~40%, so **that figure is
stale — re-measure before quoting it**. The slowest areas are
`test-ai-execution.R` (~58 s as of 2026-11-27) and `test-ai-execution-gates.R` (a
real fastMNN run), and `test-malignancy-cnv.R` is ~29 s (its cases mock
`inferCNV`; nothing runs JAGS). Do not add `SLOW_TESTS` gates — filter by area
if you need it faster. **A timing claim in a doc is a claim: re-measure it
before repeating it.**

- **Long runs go through the job system, not `nohup ... &`** — the shell returns
  in seconds, the harness watches that dead shell, and the completion notice
  never fires. Use `run_in_background: true` then `job_output(wait: true)`.
- **Sparse assays break reshape/plot code.** Never transpose the full assay;
  materialize just the requested features:
  `as.data.frame(t(as.matrix(assay(sce, a)[features, , drop = FALSE])))`.
- **Keep zero-expression cells in plot/fit data** — sparse `summary()` triplets
  omit structural zeros and bias curves upward.
- **Prefer positional alignment over key joins**: `cbind` + melt is ~20x faster
  than `merge(by = "cell")` on large cell counts.

### Test mocks and roxygen2

- **Mock the shared wrapper, don't build envs**: `with_mocked_bindings` on
  `sclet_basilisk_run`; with `export_all = FALSE` internal `sclet_*` calls fail
  — harness misconfiguration, not a bug.
- **`roxygen2::roxygenise()` regenerates NAMESPACE, DESCRIPTION's Imports and
  Collate, and every public Rd — let it, and commit the result.** Do NOT
  hand-edit NAMESPACE or `man/*.Rd`: the generated files are outputs, and a
  hand edit is invisible to the next run, which is how exports went missing in
  the first place. To add an export, add the roxygen block (`#' @export` on the
  line above the function) and re-run; to add a file, add it under `R/` and let
  roxygen write the `Collate` entry.
  Two things `roxygenise()` does that look like damage and are not: it
  reformats NAMESPACE alphabetically and rewrites unrelated Rd files. Both are
  noise in the diff, not behaviour change — check the diff, don't revert it.
- **A roxygen block binds to the NEXT object in the file.** An inline helper
  inserted between a block and its definition hijacks the whole block, so the
  function silently loses its export and its Rd, and `roxygenise()` then
  *deletes* the tracked Rd as "no longer generated" (2026-10-21: this happened
  to `RecordAIEvidence`, `check_cnv_readiness` and `RunMilo` in one afternoon).
  The fix is to move the helper ABOVE the block — never to restore the deleted
  Rd by hand. After moving anything in a file, run `roxygenise()` and check the
  output contains no `Deleting '<name>.Rd'`.
- **Write roxygen in markdown, never in LaTeX.** `Roxygen: list(markdown = TRUE)`
  is on, so backticks/asterisks/`----`/`[text](fn)` are the source of truth and
  roxygen converts them. **LaTeX commands are the legacy form and there is no
  reason to write new ones**: `\code{x}` → `` `x` ``, `\emph{x}` → `*x*`,
  `\strong{x}` → `**x**`, `\dQuote{x}`/`\sQuote{x}` → `*x*`,
  `\verb{x}` → `` `x` `` — but **when the text contains `$`, `{` or `}`
  (Rd reads them as markup), write `$\{x\}` in the source**: roxygen then emits
  `\verb{$\\\{x\\\}}`, which parses. Do NOT reach for doubled backticks
  there — `` `` `${x}` `` `` produced `\code{`${x}`}`, a backtick inside
  `\code`, and on 2026-10-22 an unterminated quoted string that failed the
  build. Verified with `tools::parse_Rd()` on the generated file. `\code`, `\dontrun`, `\item`
  and `\describe` are still auto-converted, so existing ones need no rewrite —
  but do not add new ones.
  What appears in the generated `man/*.Rd` is NOT a smell: `\verb{...}` and
  `\code{...}` in the Rd are roxygen's output format, not hand-written LaTeX,
  and `\dontrun{}` has no markdown equivalent so it stays.
- **An exported function whose Rd has no `% Generated by roxygen2` header is
  skipped, not regenerated** — roxygen reports "already exists and was not
  generated by roxygen2" and leaves it. A hand-written Rd is therefore a
  permanent source of drift; delete it once so roxygen takes ownership.
- **`devtools::load_all()` and `library(sclet)` are two different trees** —
  verify against `library()` only after `R CMD INSTALL .`.
- **`Collate` must list every file in `R/`.** The committed `DESCRIPTION` listed
  84 of 95 and omitted all eleven `ai-registry-*.R`; the package could not build
  (`R CMD check` dies at install with "files ... missing from 'Collate'"), and it
  had gone unnoticed because `devtools::check()` regenerates docs first and that
  pass re-added them. **`make check` is now `devtools::check(document = FALSE)`**,
  so the tree stays clean; document with `make rd`, which `make all` already runs
  before `check`.
- **An exported object with roxygen but no committed Rd breaks the build.**
  `ValidateAIEvidenceRefs` and `sclet_ai_evidence_independence` were in that
  state. Public Rd is tracked; only internal `man/sclet_ai_*.Rd` is deliberately
  untracked, and that rule does not cover exported functions.

### Basilisk / Python

Read [`.dev/python-notes.md`](.dev/python-notes.md) before touching
`R/basilisk.R`, a Python-backed action, or a Python env. Short version: pins are
paid for by failures (don't tidy a version number), `full.activation = TRUE` on
conda envs, callbacks must be package-scope, `convert = FALSE` when threading
Python objects, and **the env path is keyed on the environment spec, NOT on the
package version** — so a `DESCRIPTION` bump does not rebuild anything. Changing
the pins does. Do not "fix" this back to a version-keyed path: the old behaviour
moved the tree on every upgrade *and* `dir.expiry` deleted the previous
release's environments after `BIOC_DIR_EXPIRY_LIMIT` (30) days.

`sclet_env_path("<envname>")` returns the directory; `sclet_env_run()` runs a
script in it with `LD_LIBRARY_PATH` cleared (R's own loader path makes a venv
python resolve the system `libpython`, which fails as an obscure `_ctypes`
import error). Root is `SCLET_ENV_ROOT`, else
`BASILISK_EXTERNAL_DIR/sclet-envs`, else `R_user_dir("sclet","cache")/envs`.
There is no `.onLoad` shim: `sclet_basilisk_run()` calls
`sclet_env_path(envname, create = TRUE)` and passes that directory to
`basiliskStart()` as a plain path. `create = TRUE` builds lazily under a lock
and writes `<envdir>/.sclet-built` only after the build AND an import of the
modules listed for that env in `sclet_env_registry()` (the one table of the
eight environments) succeed; a directory without the marker is adopted if it
imports, otherwise rebuilt. `sclet_env_check()` reports without building.

## AI-layer rules

Every rule below was found by a real failure and will bite again if ignored.

### Standing workflow

- **Records and coverage update in the same commit** — an under-reporting
  coverage table invites re-running done work and hides gaps.
- **A fix without a pinned test/benchmark case is a claim.**
- **When a run contradicts a record, re-grade the record** honestly.

### Running AIAction benchmarks (each rule cost a billed call)

- **`ExecuteAIPlan()` must receive `validation =` explicitly** — passing only
  `confirmation =` makes the engine re-validate and mint a token that can never
  match. After `AIPlanAnalysis()`, take both from ONE fresh strict
  `ValidateAIPlan()` result; the token is never on `plan$validation`.
- **`record_result()` gets fully named flat lists**: nested `c()` loses fields
  (jsonlite invents keys), `do.call(c, ...)` stringifies everything, and
  unnamed condition lists make loops iterate zero times while the runner prints
  ALL DONE.
- **Pre-flight for billed runs**: `compgen -G ~/Rlib/00LOCK-*` (library quiet),
  `timeout --signal=KILL`, and an out-of-process heartbeat on record count — a
  silent no-op is visible there and invisible in the log.

### Measured engine facts

- **Row-subset assignment on a `dgCMatrix` can hang or lie** (hung 20 min, and
  the "scaled" layer held one scalar sd for the whole matrix). A hang on a
  benchmark run means a data-shape-dependent handler pathology, not the provider.
- **Absurd-on-its-face results mean check the algorithm before writing anything
  up** (rare-population seeding once produced one label per cell).
- **Message–artifact disagreement is a defect class**: assert the artifact, not
  the printed message.
- **A write path that swallows its error yields a citable artifact describing an
  older run.** Evidence ids derive from the analysis name, so a re-run collides;
  `sclet_ai_record_evidence_for_run()` is the one recorder — identical values are
  a no-op, different values without `replace = TRUE` raise
  `evidence_id_conflict`. Never wrap a write in `tryCatch(error = function(e)
  object)`.
- **Empty plans can validate and run to `status = "completed"`** — treat
  zero-action executions as suspicious.
- **velociraptor's `dimred=` passthrough has an upstream shape bug** (scvelo
  recomputes its own PCA; the prerequisite gate still guards). Don't re-debug.
- **Synthetic velocity fixtures need amplitude** (amplitude 8 gives a zero-edge
  velocity graph and an opaque concat error). Working shape:
  `../sclet-benchmark-ai/R/fixtures_velocity.R`.

### AI-layer architecture

- **Design semantics may be exposed; analysis results may not.** The privacy
  layer's job is not "no colData values leave" — a `group` contrast cannot be
  planned without the levels of the design column, and withholding them is what
  made one of twelve same-tree trials die with `contrast_invalid` (2026-10-21).
  The line is: **`ActiveIdent` (the clustering) is the result the analysis is
  meant to discover** — it goes out only as `group_N` codes; **a design column
  (`condition`, `Treatment`, `donor`) is the user's own experimental setup** —
  its levels must be present, or the planner has to invent them. Concretely,
  `capabilities$contrast_levels` lists design levels and **must exclude the
  active identity column by name**, and `capabilities$identity_levels` stays
  anonymised. Two traps found while implementing it: `levels` must be a
  character *vector* (an unnamed list of scalars is redacted as "unnamed nested
  values are not bounded"), and `note` is on the privacy deny list, so
  explanatory text belongs in `guidance`.
- **Test fixtures for label-leak tests must not collide with design columns.**
  `test-ai-ident-groups.R` used `treat1`/`treat2` as cluster names, which are
  also `mockSCE()`'s `Treatment` levels — so once design levels were legitimately
  exposed, the "the string appears nowhere" assertion failed on the *design*
  value, not on a leak.

- **The export surface is the external-agent contract** — when adding an
  AI-layer function, ask whether the sclet-driver path (external agent, no
  aisdk) needs it; if yes, export with a documented example.
- **Skills (`inst/skills/`) are injected domain knowledge; the engine stays the
  authority.** Knowledge-type failures (ordering, parameter vocabulary) go into
  a skill, not the inline prompt. Gated by `options(sclet.ai.use_skills)`.
- **One plan is one round; starting the next round is the caller's job.**
  `ExecuteAIPlan()` walks `plan$actions` in order with per-step retry — nothing
  in execution rewrites later steps, and `AIPlanAnalysis()` repairs fire before
  execution against validation errors and goal coverage, never against results.
  A multi-stage analysis is therefore a sequence of plans, each validated against
  the fingerprint of the object it runs on; recording a round changes that
  fingerprint, so the previous plan is refused afterwards by design. The fix for
  "it doesn't adapt" is a new round, not conditional steps.
- **Test mocks must use the real schema keys** (`proposed_actions`, not
  `actions`) — a wrong-key mock feeds a normalizer that silently ignores it and
  the test ends up asserting the bug.
- **A previous round is TWO records, never one.** The plan comes from the newest
  `ai_execution` record's `params$steps`; the report from the newest `ai_report`
  record, whose `warnings` live in `artifacts$warnings` (a list of character
  vectors) and whose cited decisions are `summary$cited_user_decisions`. Reading
  either half from the other place yields `not_comparable` on every real object —
  which is indistinguishable from "the judge was never run".
- **`RunDecontX()` writes its record under the fixed id `"decontX"`**, and
  `RecordAIEvidence(source = )` requires a record id that exists. An evidence
  node's name and the record id it derives from are two different things: the
  node can vary by `name`, the source cannot.
- **celda's decontX is deterministic** on a fixed input (identical contamination
  vectors, max abs diff 0), so an identical re-run is an idempotent no-op and that
  is correct — do not pin "a re-run conflicts" for it. A *changed* input under the
  same node name is the case that must conflict.
- **Evidence values admit no free-text strings** — the privacy layer rejects them
  as unbounded. A structural fact such as a written assay name belongs in the
  record's methods section, not in a finding.

- **A pin test that reads files by relative path is testing the directory, not
  the code.** `list.files("../../R")` passes under `devtools::test()` and fails
  under `R CMD check`, where `R/` does not exist beside the tests (13 assertions
  failed this way, 2026-10-21). Assert against the live function instead — a
  prerequisites call that returns the gate name is both location-independent and
  a stronger check than scanning source text. And `devtools::test()` passing is
  not `make check` passing: any change that adds an export or a parameter needs
  the outer loop once, because codoc and Rd checks only run there.

### Outbound payload: the tool loop is a second door (2026-10-24)

`sclet_ai_call()` sanitizes the context it is handed and nothing else, so every
**tool result** is a separate outbound channel. The read-only handlers return
`GetAnalysisLedger(object, detail = "full")` verbatim, and the model pulls that
mid-loop. The fix lives in `sclet_ai_tool()` (one wrapper, every tool) — not at
the call sites, so a new tool cannot ship raw by forgetting it.

Two traps found while fixing it:

- **`aisdk::tool()` infers the parameter schema from the execute function's
  formals.** A `function(...)` wrapper has none, so every empty-schema tool died
  with `z_object requires at least one property` while the ones with declared
  parameters kept working. The wrapper rebuilds the handler's own formals
  (`sclet_ai_wrap_tool_handler()`); if you wrap a handler again, keep them.
- **The allowlist is a *value* allowlist, and redaction is not free.** Without
  `active` / `n_commands` / `last_command` on it, `get_status` came back as
  `health` alone. When you sanitize a new surface, diff the payload against the
  raw value and decide what the model legitimately needs, rather than accepting
  the hollowed-out result.

The pin plants sentinel strings in a record's `summary` and asserts they reach
**none** of the tool results, that the bounded numeric summary survives, and
that `sclet.ai.enforce_privacy = FALSE` still returns the raw record.

### Naming for new functions (decision D1, 2026-11-27)

The package has `object`/`sce`, `name`/`id`, five spellings of the assay and six
of the grouping column (audit 2.2–2.5); do not add to the pile. For any new
function that writes an analysis record: name it `Run*`, take `sce` first, call
the OUTPUT record `name`, and call every INPUT record selector `<type>_id`
(`milo_id`, `embedding_id`, `trajectory_id`) — never a bare `id`, which means
"the output" in the getters. Existing drift is tracked in the 1.2.0 plan §6.4;
it needs a deprecation cycle, so it is not fixed piecemeal.

### Execution is re-gated; a validation is bound to an object (2026-11-27)

`ExecuteAIPlan()` re-runs each step's prerequisites against the LIVE object
before the step runs (promises from earlier steps have, by then, actually been
fulfilled), and reports a refusal as a failed step with
`error_class = "sclet_ai_prerequisite_not_met"` and the `gate` name. A validation
made with `object = NULL` has `object_bound = FALSE`, mints no token and cannot
authorise a non-dry run; a validation without a registry fingerprint is refused.
A design promise is a role→column map, not a boolean — confirming some other
column does not satisfy `batch = "Treatment"`. Two gates must agree through
`sclet_ai_design_confirmed()`, not by each reading the object.

Evidence values must be finite: a non-finite value on a key not declared
`optional =` raises `sclet_ai_evidence_nonfinite` naming the node and key.
Declare `optional` only where absence is a legitimate state (an empty quantile),
and read counts with `sclet_ai_require_number()` so a wrong path is an error.

### Optional-package gates must test what runs, not what is installed (2026-11-27)

`requireNamespace("celda")` said "ready" for `run_decontx` while `celda::decontX`
had become a stub forwarding to the separate `decontX` package (celda 1.30,
upgraded on the dev machine the day before): six tests errored and the action
would have failed at run time. When a gate guards a call, ask the same question
the call will ask — `sclet_decontx_available()` — and when the dev library is
upgraded, rerun the offline execution sweep before trusting an old result.

### Count the registry, do not grep it (2026-10-24)

Twice in one session a "the registry has N actions" claim was wrong because it
came from grepping `R/ai-registry-*.R` (40) instead of asking:
`length(AIDefaultExecutionRegistry(sce, include = "all"))` is **54**
(counted 2026-12-14; it was 46 on 2026-10-24). Grep also
misses actions registered through a helper and counts commented-out ones. The
same applies to "does X have a test" — `grep` found the mock half of
`test-ai-registry-mainlines.R` and missed the real UCell case 20 lines later.
When the claim will end up in a doc, compute it.

Cross-repo drift needs its own guard: `sclet-benchmark-ai`'s coverage table
stalled three times (17→29, 32→34, 32→46) because `make check` cannot see
another checkout. `sclet-benchmark-ai/R/actions/registry_snapshot_check.R`
compares **the table itself** against the live registry (no snapshot file — a
second copy of the truth is a second thing to forget); run it from that repo's
root when the registry changes.

### Python env: "it built" is not "it works" (2026-10-24)

Building `sclet_cell2location_env` took four attempts, and **every one of them
reported success until the environment was imported**. (That was before
`sclet_env_path(create = TRUE)` ran the import check; `sclet_env_check()` is how
to ask the question now.)

The four layers, in the order they surfaced — each hidden behind the previous:

1. The pin was unsatisfiable: cell2location 0.1.5 requires `scvi-tools>=1.3.0`,
   and scvi-tools 1.3+ requires `anndata>=0.11`, while the pin said 1.2.2 /
   0.10.7. pip: `ResolutionImpossible`.
2. A resolving combination built fine, then `import cell2location` died on
   `No module named 'lamindb'` — scvi-tools 1.3.1 imports it at module scope in
   `scvi/dataloaders/_custom_dataloders.py`, and cell2location's own
   `requires_dist` does not list it.
3. Adding lamindb surfaced `tiledbsoma` from the same module.
4. Adding tiledbsoma surfaced `cannot import name 'deep_getattr'`: **pyro 1.9.2
   removed it** and cell2location still imports it. pyro must be held at 1.9.1.

So: **a Python environment's acceptance test is an actual `import` of the
package you added it for**, not a successful build. Check the pin against the
package's real `requires_dist` (`pypi.org/pypi/<pkg>/<ver>/json`) before writing
it, and iterate in a throwaway `uv venv` — seconds per round instead of the ten
minutes a basilisk rebuild costs.

Related fact worth not rediscovering: `sclet_gpu_env` used to list
`cell2location=0.1.5` and had it on disk, but it failed to import on the same
pyro conflict; the pin was removed (decision D3) because nothing runs
cell2location there. "The package is in the environment" and "the package runs"
are different claims.

### When a callee indexes assay rows, promote instead of wrapping the caller (2026-10-24)

`RunSpatialColocalization`/`RunSpatialNiche` asserted `features %in% colnames(colData)`
and passed those names to SVP, which does `x <- assay(data); x[features, ]`. The
two contracts were irreconcilable, so the functions could not work for any
input. The fix belongs in the callee (build the object SVP needs), not in a
wrapper around it — a wrapper would only ever be reached by a dishonest test.

Three properties of the object you hand SVP, each a SILENT failure when broken:
the assay must be named `logcounts`; `spatialCoords` must come along; and
**`sample_id` must be preserved**, or a multi-slice object is analysed as one
sample and returns a smaller result that looks correct. Pin all three
separately — the third one especially, because nothing errors.

**SVP's kNN graph hardcodes `knn.k.use = 600`**, so `weight.method = "knn"` on
fewer spots dies inside `findKNN` with `'i' and 'j' must be positive`. That is
SVP's bug, not the caller's, and passing `k` does not help; default to
`"voronoi"` and refuse a too-small `knn` with the bound in words.

### A handler that reads the wrong field returns NA or 0, not an error (2026-10-24)

Writing three actions cost this lesson three times in one afternoon. Counts live
under `summary` in the spatial records and under `artifacts` in the multimodal
one, and reading the top level yields a silent `NA` (`n_features`) or `0`
(`features_promoted`) that then renders as a confident number in a report.

When an evidence node shows `NA` or `0`, suspect the read path before the data.
Pin the actual values (`n_features == 2`, `== 5L`), not `not NA` — a
wrong-path read passes a null check and fails a value check.
