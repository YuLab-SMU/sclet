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

## Analysis state: the registry, records, revisions (2026-12 redesign)

The state contract is now three things with one owner each. Adding an analysis
means adding a **row** and a writer, not editing five files.

- **`R/registry.R` is the single source of truth.** One row per record type:
  `label`, `accessor`, `extra_accessors`, `predicates`, `writers`, `artifacts`,
  `status` (`active` / `retired`). `sclet_state_types()` is the row names, in
  row order, and the record validator reads the same table. `?sclet-api`, the
  book's function index and the AI action tables are meant to derive from it.
- **`tests/testthat/test-registry-completeness.R` keeps the table true.** It
  fails when a record type has no row, when a row names a function the package
  does not install, and when an exported `get_*` / `Get*` / `predicate` is
  named by no row and is not in `sclet_non_record_accessors()`. A new accessor
  without a row is a red test, by design — that is the whole mechanism.
- **`R/record.R` gives every record one shape.** `sclet_complete_record()` is
  the single gate: it validates the type against the registry, fills absent
  fields (`method`, `inputs`, `artifacts`, `params`, `summary`), checks that
  `artifacts` is a named list, and attaches class `c("ScletRecord", "list")`.
  Records stay lists, so `$`, `identical()` and old `.rds` files keep working.
  The 80-odd call sites were **not** rewritten; they still build a list and the
  writer completes it.
- **`R/record-access.R` is the single read path.** `sclet_record_get()` owns the
  resolution order — typed record, else the newest record matching an engine
  filter, then the display wrapper. There is no legacy branch left in it: the
  old `sclet_record_fallback()` was deleted in stage 6, and old objects are
  migrated by `upgrade_state()` instead. Before this, four different read paths
  were in use at once and `get_rare_cells()` read a table its writer wrote but
  nobody refreshed.
- **A record carries a `revision`, and only one previous version is kept**
  (`states$previous[[type]][[id]]`). The old `states$superseded` grew one full
  copy per re-run and warned every time; it is dropped on the next write. An
  identical re-run is not a revision (`revision` is excluded from the
  comparison), and `replace = FALSE` still refuses a different value.
- **A result belongs in the record.** `RunCellChat()` and the spatial writers
  used to leave `interactions` / `matrix` in the flat `analyses` table while
  the typed record carried only an engine name, so the two could disagree. If a
  writer computes a result, it goes in `artifacts`; the flat table is a
  compatibility view scheduled for removal, not a second home.

- **Readiness gates are registry data, their wording is not.** Each row names
  its gate in `check` (`check_trajectory_readiness`, …). The gate functions stay
  hand-written because they carry the sentence a user acts on ("Available
  colData columns: …"); the completeness test asserts every declared gate
  exists and every exported `check_*` is declared or in
  `sclet_ungrouped_readiness()` (the three that grade an analysis rather than
  answer "can this run": the two fate gates and `check_claim_ceiling`).

### Stages 4–6: measured starting points, do not re-derive these

- **Not everything in `metadata` is baggage.** `state$graphs[[name]]$object`
  holds the igraph and the `graph` record holds only its name, so
  `get_graph()` is a native-slot reader and is correctly listed in
  `sclet_non_record_accessors()`. The registry's `native` column now records
  that relationship (`graph -> "state$graphs"`), and a test asserts every
  declared slot is populated after a minimal pipeline.
- ~~`state$features$hvg`~~ **done in stage 4**: the HVG selection is now a
  `preprocess`/`hvg` record (`sclet_set_hvg_state()` writes it,
  `sclet_hvg_record()` reads it, `get_hvg()` and `sclet_ai_hvg_features()` go
  through that). The legacy key is still read as a fallback and is the stage-6
  deletion target. `state$layers` is a live cache, not a result.
- **The derive branches are gone (stage 6, part 1).** `annotation`, `mapping`
  and `integration` are no longer synthesised at read time;
  `upgrade_state()` (`R/upgrade.R`) materialises them once. Ordering trap worth
  keeping: `upgrade_state()` must trim `states$superseded` **before** it writes
  any record, because every record write drops that key on purpose — doing it
  after silently loses the history it was meant to preserve.
- **`sclet_record_fallback()` is deleted (stage 6, part 2).** Readers consult
  the typed store and nothing else. `upgrade_state()` now also moves every
  legacy flat `analyses` entry across (`sclet_upgrade_flat_keys()` is the
  key→type table; the flat value becomes the record's `artifacts`), so an old
  object keeps its results. **Consequence to know:** a flat-only object answers
  `FALSE`/`NULL` from the typed getters until `upgrade_state()` has been run,
  including in tests that seed `sclet_set_analysis()` directly.
- ~~Two accessor engines~~ **done in round 5**: all 27 typed getters read
  through `sclet_record_get()`; `sclet_get_analysis_by_type()` and
  `sclet_legacy_analysis()` are deleted. The `legacy_key` metadata slots are
  migrated by `upgrade_state()` under id `legacy_<type>`, and
  `sclet_upgrade_flat_records()` now sets `artifacts$analysis_key` from the flat
  key it migrated — without that, an engine-filtered read (`get_milo()` asks for
  engine `"milo"`) cannot see the record it just migrated.
- **The flat table is `state$cache` now, and it is working state, not a result
  home (round 6).** `sclet_set_analysis()` / `sclet_get_analysis()` became
  `sclet_cache_put()` / `sclet_cache_get()`; `sclet_cache_clear()` exists so the
  invariant can be tested. The rule: **no exported accessor may read the
  cache**, `GetAnalysisLedger()` does not report it, and nothing may prefer it
  to a record. `tests/testthat/test-record-contract.R` enforces it by planting
  decoys under the accessors' own keys and requiring the record to win, before
  and after clearing. `get_batch()` was the last exported accessor reading it
  and now reads the `integration`/`batchcorrect` record that `BatchRemover()`
  writes.
- **What is left of it:** ~40 `sclet_cache_put()` sites in 26 files and ~14
  `sclet_cache_get()` sites in the AI layer and malignancy/phenotype code. They
  are *cache* uses now — a per-run map keyed by name — so removing them is not
  a correctness fix but a size one.

### Stage 5, step 1 done (2026-12-21): the device/error seam is cut

`R/conditions.R` now owns `sclet_error()` (alias `sclet_ai_error`) and
`sclet_python_device()` (alias `sclet_ai_device`). They were two ordinary
utilities living in the wrong layer: the error helper was defined in
`ai-result.R` but called from `basilisk.R` and every Python-backed `Run*`, and
the device helper was defined in `basilisk.R` but is about torch, not Python
environments. While one package held everything that was untidy; as soon as
`sclet.backends` exists it is a cycle (backends -> ai, ai -> core, core ->
backends). The aliases are transitional and go when the AI layer moves out.

### Stage 5, step 2 plan: `sclet.backends` first, via a dispatcher table

Core's dependence on `basilisk.R` is **10 functions**, counted 2026-12-21:
`sclet_basilisk_run`, `sclet_env_path`, `sclet_gpu_env_for`, `sclet_gpu_status`,
`sclet_env_device`, `sclet_gpu_scan`, `sclet_env_check`, `sclet_env_clean_vars`,
`sclet_env_entry`, `sclet_env_python` — called from `cci.R`, `celloracle.R`,
`cellrank.R`, `regvelo.R`, `scenic.R`, `spatial.R`, `integration.R`,
`env-provenance.R`, `conditions.R`, `zzz.R`.

The contained move:

1. core keeps those 10 names as **dispatchers** into a hook table
   (`sclet_backend_hook$run`, `$env_path`, …), each erroring with "install
   sclet.backends" when the table is empty. No call site changes.
2. `../sclet.backends` takes `R/basilisk.R` + `R/install-backends.R`, Imports
   `sclet`, and fills the table in `.onLoad`.
3. core's `.onLoad` does `if (requireNamespace("sclet.backends", quietly =
   TRUE)) sclet.backends::sclet_register()`; `basilisk` moves from **Imports**
   to **Suggests**. That is the user-visible win: installing sclet stops
   dragging in basilisk and the conda machinery.
4. `make check` on sclet must stay 0/0/0 with sclet.backends **absent** (it is a
   Suggests then), which is also the test of the error message.

### Stage 5, step 3a done: one hatch instead of 29 exports

`sclet_internals()` (exported, `R/internals.R`) hands a satellite package the 30
state/record/readiness helpers it needs as one named list. It is documented as
**not a stable API**, and `tests/testthat/test-record-contract.R` pins it: a
rename in core fails that test instead of failing the other package's check.
The alternative — exporting 29 internals — was rejected because the package's
API is deliberately tiered and 29 new entry points on the top tier says "these
are for you" to every user; `:::` in the satellite package was rejected because
an ignored NOTE is how the next NOTE gets ignored.

### Stage 5, step 3b: the partition corrected — the ledger pulls the catalogue

Two measurements on 2026-12-21, both of which change the plan:

1. **`markers.R` and `zzz.R` do not *call* the moving half.** The earlier
   "`RenderAIReport` / `scletAI` are called by core" was a grep artifact: one is
   a `[RenderAIReport()]` cross-reference inside a roxygen block, the other sits
   inside a startup **string**. In code, core calls exactly **two** AI files:
   `ai-context.R` (the ledger) and `ai-fate.R` (a gate).
2. **But `ai-context.R` needs `AIDefaultExecutionRegistry()`**, and that is what
   pulls in the planner: the ledger's `capabilities` section is derived from the
   action catalogue (54 actions, the twelve `ai-registry-*.R` files). Transitively
   the ledger reaches **38 of the 50** AI files, so nothing can move until the
   catalogue is recognised for what it is: **data about what could be analysed**,
   not execution code.

The partition that follows:

| goes | contents |
|---|---|
| **stays in core** | the ledger (`ai-context.R`), evidence (`ai-evidence.R`), claim grading (`ai-claims.R`), design confirmation (`ai-design-confirmation.R`), every `check_*_readiness()` gate, and the **action catalogue** (the twelve `ai-registry-*.R` + `AIDefaultExecutionRegistry`) |
| **moves to `sclet.ai`** | planner (`ai-planning.R`), executor (`ai-execution.R`), report (`ai-report.R`), skills (`ai-skills.R`), tools (`ai-tools.R`), MCP (`mcp-server.R`), copilot, entry points, rounds, plan IO, payload, profile, instruction, investigate, agent kit, comparison, trace graph, and the five files that exist only to serve those |

That is ~15 files moving and ~35 staying — the opposite of the naive "move all
`ai-*.R`", and it is a *behaviour* split, not a file move: the ledger must stop
reaching into the executor for `capabilities`, which means the catalogue's
lookup (`AIDefaultExecutionRegistry`) has to live where the ledger can see it
without importing the engine.

### Stage 5, step 3c: the trial move — stage 5 is not a file move

I tried it: moved 21 candidate files out (`ai-planning`, `ai-execution`,
`ai-report`, `ai-skills`, `ai-tools`, `ai-functions`, `ai-entry-points`,
`ai-round`, `ai-plan-io`, `ai-payload`, `ai-profile`, `ai-instruction`,
`ai-investigate`, `ai-agent-kit`, `ai-comparison`, `ai-trace-graph`, the two
cross-check files, `mcp-server`, `copilot`, `next-ai`), regenerated Collate, and
asked R what broke. **23 remaining files** referenced a moved symbol. The
defining files were:

| symbol | defined in | needed by |
|---|---|---|
| `AIAction`, `AIExecutionRegistry`, `AIDefaultExecutionRegistry` | `ai-execution.R` | `ai-context.R` + **all twelve** registry files |
| `sclet_ai_vector_param`, `sclet_ai_gene_selector`, `sclet_ai_*_selapsed` helpers | `ai-execution.R` | the registry files |
| `CheckAnalysis` | `mcp-server.R` | `next-steps.R`, `print-checks.R`, `status.R` |
| `scletAI` | `ai-functions.R` | `zzz.R` (a startup string) |

So the file that has to move the executor's engine (`ExecuteAIPlan`) is the same
file that holds the catalogue and the parameter-helper vocabulary — 2374 lines,
42 functions. `ai-context.R` has the same problem in the other direction: 1572
lines, and `sclet_ai_previous_round_summary()` is round logic sitting in the
ledger.

**Conclusion: stage 5's remaining half requires hand-splitting two of the
package's most intricate files** (`ai-execution.R`: ~1900 lines of catalogue and
parameter helpers vs ~900 of executor; `ai-context.R`: the ledger vs the
round summary), *before* any packaging can happen. The tree was restored
unchanged after the trial and remains green.

### Stage 5, step 3d: the file split was attempted and reverted — why, and the canary

I scripted the split of `R/ai-execution.R` (42 functions → 20 catalogue + 22
engine) by extracting each function's preceding `#'` run as its block. The files
parsed, the package loaded, and **`NAMESPACE` came back corrupted**:
`export("Non-dry")`, `export("action,")`, `export(AI)`, `export(Actions)`,
`export(An)` — fragments of the prose bullets inside a documentation block.
Cause: a roxygen block is bound to the *next object in the file*, and when a
script moves a block without the object it documented (or the reverse, because
the run-detection is textual), roxygen reinterprets what is left as tags. The
tree was restored byte-identically from `/tmp/sclet-snapshot/pre-stage5-1918.tar.gz`
(`diff -rq` clean on `R/`, `tests/`, `NAMESPACE`, `DESCRIPTION`).

**The canary for any scripted R refactor:** after moving functions, run
`roxygen2::roxygenise()` and then `diff` `NAMESPACE` against the pre-move copy.
A script that keeps the code parsing can still destroy the export surface, and
only the NAMESPACE diff shows it — the package will even load.

### Stage 5, step 4 done: the catalogue hook

`R/ai-hooks.R` adds `sclet_ai_catalogue_register(fn)` and
`sclet_ai_catalogue(object, include)`. `ai-context.R` now calls the hook instead
of `AIDefaultExecutionRegistry()` directly, so **the ledger no longer depends on
the executor**. While one package holds both, the hook falls back to the
catalogue in the namespace and nothing changes; when `sclet.ai` moves out, its
`.onLoad` registers and the fallback becomes unreachable. The documented
degradation is explicit in the file: with no AI layer, `capabilities`' action
list (`available_actions`) is empty and everything else in the ledger still
answers. Pinned by a test in `test-record-contract.R`: the real catalogue is
non-empty, a registered stub empties it, and unregistering restores it.

Note for the field name: the catalogue reaches the ledger as
**`ledger$available_actions`**, not `capabilities$actions` — the earlier note in
this file said the latter and was wrong.

### Stage 5, step 6 done: the move happened — two packages

`sclet.ai` now exists at `../sclet.ai` and installs. **35 source files** moved by
`git mv` (planner, executor, report, skills, tools, entry points, rounds, plan
IO, payload, profile, instruction, investigate, agent kit, comparison, trace
graph, both cross-checks, MCP, copilot, `next-ai`, and all twelve
`ai-registry-*.R`), plus `inst/skills` and `inst/ai`. `sclet` went from 332 to
293 exports; `sclet.ai` has 42.

Three things that had to be built for the move, all now in place:

- **`R/aaa-bridge.R` in `sclet.ai`** binds `sclet::sclet_internals()` into its
  namespace, so the moved code keeps calling `sclet_get_state()` and friends
  unqualified. If a name disappears from the hatch, the package fails at load —
  which is the loud failure you want.
- **`R/zzz.R` in `sclet.ai`** registers the catalogue in `.onLoad` and
  unregisters in `.onUnload`.
- **`sclet/R/zzz.R`** now advertises the AI entry points only when `sclet.ai` is
  not installed — and it asks with `nzchar(system.file(package = "sclet.ai"))`,
  NOT `requireNamespace()`.

**The bug that made the split a lie for one commit:** `requireNamespace()` in
`.onAttach` *loads* the package. The first version therefore loaded `sclet.ai` —
and the whole planner — in every session, which is what the split exists to
avoid; the symptom was `available_actions == 54` in a "sclet only" process. With
the `system.file()` check the contract is measurable:
**`sclet` alone → 0 actions and only `sclet` in `loadedNamespaces()`; `sclet` +
`sclet.ai` → 41.** Always verify a "optional package" claim by looking at
`loadedNamespaces()`, not at whether the feature works.

### Stage 5, step 7: `make check` on the split tree — where it stands

Two full `R CMD check` runs after the move. The first: 8 failing files. After a
sweep that qualified 1,048 call sites in 102 test files (`sclet.ai::name` for
exports, `sclet.ai:::name` for internals, chosen from
`setdiff(ls(asNamespace("sclet.ai")), ls(asNamespace("sclet")))`), the second:
**4 files left** — `test-mcp-server.R`, `test-mcp-tool-schemas.R`,
`test-next-ai.R`, `test-sample-level-ai-actions.R`.

**The diagnostic that matters, and it is the project's own rule again:**
`testthat::test_file("...")` against the *installed* packages puts the tests in
an environment whose parent is the attached packages, so **internals are
invisible** — reproducing the check failure that way produces
"could not find function `sclet_set_analysis_state`", which is a false lead
because that name *is* in `ls(asNamespace("sclet"))`. Under `R CMD check`,
`test_check()` runs the tests with the package namespace in scope, so the same
call resolves. Reproduce a check failure with `test_check()`, not `test_file()`,
or you will chase a symptom that only exists in your repro.

### Stage 5, step 8: the hatch is derived, and the mock rule

Third check run exposed two root causes, both now fixed.

1. **The hatch was incomplete, and typing it out does not work.** 58 core
   internals that `sclet.ai` calls were missing from `sclet_internals()`
   (`sclet_ai_call`, `sclet_ai_param`, …). It has been typed out and then
   extended twice; both times the failure surfaced only at run time, inside a
   subprocess. It is now **derived from the namespace**: the curated state list
   plus every non-exported object whose name matches the AI/shared prefixes,
   filtered to callables (259 names). Handing over
   `sclet_ai_catalogue_hook` — an environment — would let a satellite write
   core's hook table, so the filter is not cosmetic.
2. **A mock must live in the CALLER's namespace, not the definer's.** Tests
   mocked `sclet_ai_call` with `.package = "sclet"`; the caller is now
   `sclet.ai`, so the binding had no effect and the real aisdk call ran — the
   symptom was `Invalid model ID format: mock`. 18 test files retargeted to
   `.package = "sclet.ai"`.

**Reproduce a check failure the way check does it** — `testthat::test_file(f,
env = new.env(parent = asNamespace("sclet")))`. `test_file()` alone puts the
tests in an environment whose parent is the attached packages, so internal
calls look missing when they are not.

### Stage 5, step 9: the `.package` retarget was too coarse

Fourth check run: the 9 failures from run 3 are gone, and **6 files** now fail —
`test-ai-fate.R`, `test-ai-simple-entry.R`, `test-ai-run-analysis-registry.R`,
`test-ai-registry-mainlines.R`, `test-ai-privacy-result-labels.R`. That is the
signature of an over-broad rule: step 8 retargeted `.package = "sclet"` →
`"sclet.ai"` **per file** (18 files), but the correct answer is **per mock**:

> `.package` is the namespace whose *code calls* the mocked function — not the
> one that defines it, and not the file's topic.

A test file can legitimately hold both kinds: `test-ai-fate.R` mocks a gate that
**core** calls (→ `"sclet"`) and an entry point that **sclet.ai** calls
(→ `"sclet.ai"`). Retargeting the whole file moved the first kind, which is why
fate/registry/privacy now fail where they passed before.

To finish: for each failing mock, find the caller (`grep` the function name in
`R/` of both packages; the caller is the package that contains the call), and set
`.package` to that. Do not decide it from the test file's name.

### Stage 5, step 10: mocks whose function is called from BOTH packages

A mechanical rule ("set `.package` to the caller") settles only the unambiguous
cases. Measured on the five remaining failures: **13 mocks** name a function that
is called from both packages (`RunCellFate`, `RecordAIEvidence`,
`sclet_ai_aisdk_installed`, and ten others in `test-ai-registry-mainlines.R`).
For those, one `.package` cannot be right, and the fix is to **nest two
`with_mocked_bindings()` — one per namespace** — because a binding only shadows
calls that resolve in that namespace.

The one unambiguous case found (`sclet_ai_result_labels`, defined and called only
in core) was flipped back to `"sclet"` and its file is green.

### Stage 5, step 11: `with_mocked_bindings()` cannot shadow an IMPORTED binding

Tried the obvious fix for the dual-namespace mocks — retarget to `"sclet"` when the
name is absent from `ls(asNamespace("sclet.ai"))` — and it **made things worse in a
way worth recording**: `test-ai-fate.R` then ran for **70+ minutes** and had to be
killed, because `sclet.ai`'s fate action resolves
`sclet_run_cellrank_backend` through its **import** of `sclet`, so binding the mock
in `sclet` left the caller pointing at the real backend (which tried to build a
Python environment).

The rule that follows, and it constrains the whole test split:

> `with_mocked_bindings(..., .package = P)` can only bind a name that lives in P's
> **own** namespace. A name P merely *imports* is not shadowed — and the failure
> mode is silent-in-the-wrong-direction: the real function runs.

So for a function defined in `sclet` whose call site is in `sclet.ai`, there are
only two honest options: change the call site to `sclet::fn(...)` /
`sclet:::fn(...)` so a core-side mock is seen, or give the satellite its own
binding through the hatch. Retargeting the mock is not one of them.

**Kill signal to watch for:** a `test-ai-fate.R` run that exceeds ~2 minutes is
not slow, it is running CellRank for real. `ps -eo pcpu,comm | grep " R"` and
`ls -d ~/Rlib/00LOCK-*` before assuming the suite is just heavy.

### Stage 5, step 12: a suite-wide refusal to build Python environments

Two runs of `test-ai-fate.R` sat for **over an hour each** because a mock missed
its call site and the real CellRank backend ran ("First run will take several
minutes to set up the Python environment"). `timeout` did not end them either:
R dies, but the Python child inherits stdout and the pipe never closes.

`sclet_env_path(create = TRUE)` now refuses when `SCLET_TEST_NO_PYTHON` is set,
and `tests/testthat/helper-ai-fixtures.R` sets it for the whole suite. Every
path to a build goes through that one function, so the failure is immediate and
names the cause. Measured effect on the same file: **70+ minutes → under 5
minutes**, with one real assertion failure left (`test-ai-fate.R:347`) instead of
silence.

Two operational notes worth keeping:
- **"timeout fired but the job still runs"** means a child process holds the
  pipe. `ps -eo pid,etime,args | grep tc.R` and kill the tree, or you will
  `job_output(wait=)` forever.
- **The test harness loads the INSTALLED package**, so a guard added to `R/` is
  invisible until `devtools::install()` runs. Check the guard is live with
  `deparse(body(sclet:::sclet_env_path))` before believing a test run.

### Stage 5, step 13: the fix that works — qualify the call site

The first real casualty of step 11's rule is fixed, in **product code**:
`ai-registry-trajectory-velocity-fate.R` called `RunCellFate(...)` bare, which
resolved through sclet.ai's load-time **import** binding and could not be mocked.
It is now `sclet::RunCellFate(...)` — a namespace lookup at call time, which a
mock bound in `sclet` does shadow. `test-ai-fate.R` went from a 70-minute hang to
**green**, with one line changed and no test edits.

**The general answer for every remaining mock problem in this split:** if a
satellite file calls a core function, write `sclet::fn(...)` (exported) or
`sclet:::fn(...)` (internal). Do not hunt for the right `.package` value — for an
imported name there isn't one.

### Stage 5, step 14: the last four files, and what each needed

All five files that failed check #4 are now green, each for a different reason —
the list is the taxonomy of this split's mock problems:

| file | cause | fix |
|---|---|---|
| `test-ai-privacy-result-labels.R` | mock bound in the wrong namespace | `.package = "sclet"` (defined and called only in core) |
| `test-ai-simple-entry.R` | one name called from BOTH packages | nested `with_mocked_bindings()`, one per namespace |
| `test-ai-fate.R` | satellite called a core function through its import binding | **product code**: `sclet::RunCellFate(...)` |
| `test-ai-registry-mainlines.R` | `sclet_basilisk_run` is core's, block targeted sclet.ai | `.package = "sclet"` |
| `test-ai-run-analysis-registry.R` | `local_mocked_bindings()` with **no `.package`** | `.package = "sclet"` |

The last one is its own trap: **`local_mocked_bindings()` without `.package`
errors "No packages loaded with pkgload" under `R CMD check`** (it defaults to
whatever pkgload has loaded, which is nothing there). It passes under
`load_all()` and fails only in the outer loop.

Ten `sclet_ai_call()` call sites in `sclet.ai` are now `sclet:::sclet_ai_call()`
for the same reason as `RunCellFate`. That is the shape the satellite should have
had from the start: an explicit `::`/`:::` at every core boundary, so a mock has
somewhere to land.

### Stage 5, step 15: the guard's placement, and a repro caveat

`SCLET_TEST_NO_PYTHON` was first checked in `sclet_env_path()`, then in
`sclet_env_ensure()` — both wrong. `test-env-lazy-build.R` and
`test-env-path-version-free.R` mock `sclet_env_build` and `sclet_env_import_check`
to exercise the lazy-build bookkeeping, and they still reached the guard. It
belongs in **`sclet_env_build()`**, the innermost function: every real build
passes through it, every mock replaces it. With that move those two files went
to **0 failures**.

Its first version also called `sclet_error(message)` positionally — the signature
is `sclet_error(class, message, parent)`, so the guard died with "argument
"message" is missing" instead of refusing. A guard that errors for the wrong
reason looks identical to a guard that works, in a log.

**Repro caveat, measured:** `test_file(f, env = new.env(parent = asNamespace(P)))`
is faithful for mock-attribution questions but **not** for testthat's own binding
machinery — the two env files report 10 failures under it even when restored
byte-identically to HEAD. Judge `.env =`/`local_mocked_bindings()` behaviour only
under `R CMD check`; use `devtools::test(filter = )` as the middle tier.

### Stage 5, step 16: check #6 — the failures moved again

`test-ai-skills.R` was fixed by the same rule (its two mock blocks targeted
`"sclet.ai"` while the call site is now `sclet:::sclet_ai_call`, i.e. core).
Check #6 then reported **4 files**:

- `test-env-post-install.R:68` — the `SCLET_TEST_NO_PYTHON` guard still fires.
  That test mocks the *base* build and exercises the post-install step, so the
  guard must move one level deeper still, into whatever actually launches conda.
  The rule this keeps teaching: **put a guard at the innermost point that every
  real call reaches and every mock replaces** — not one level up, and not at the
  entry point.
- `test-ai-simple-entry.R` (the "control" block) — my nested-binding edit passes
  under `test_file()` and fails under check; treat that file's binding work as
  unverified until a check run says otherwise.
- `test-ai-privacy-result-labels.R:214` — the `.package = "sclet"` flip is right
  in principle and still fails; cause not yet identified.
- `test-ai-single-cell-chain.R:402-406` — four failures, not previously seen.

Six check runs, six different failure sets, none repeating a cause. That pattern
is itself the finding: **the split's test surface has more independent binding
subtleties than one cause can explain**, and each 45-minute check buys one layer.

### Stage 5, step 17: ownership measured for the last three (grep, not guess)

One `grep -l` per name settles what three rounds of guessing did not:

| name | defined | called from | so `.package` |
|---|---|---|---|
| `sclet_ai_require` | `sclet/R/ai-adapter.R` | core only | `"sclet"` |
| `sclet_ai_aisdk_installed` | `sclet/R/ai-adapter.R` | core + `sclet.ai/R/ai-functions.R` | both |
| `sclet_ai_result_labels` | `sclet/R/ai-privacy.R` | core only | `"sclet"` |

That **disproves** my working assumption that `sclet_ai_require` lived in the
satellite: it is core-only, so every mock in `test-ai-simple-entry.R` should be
`"sclet"` and the nested form is unnecessary there. Since the two assertions
*still* fail with the outer binding in `"sclet"`, the remaining cause is **not**
namespace ownership — it is evaluation or state inside the block (an earlier
option, or `with_mocked_bindings()` evaluating its `code` argument eagerly
enough that the outer binding is not yet in force). Diagnose that with a probe
inside the test, one run, before editing anything else.

`test-ai-privacy-result-labels.R:214` has the same shape: the ownership is right,
so the cause is behavioural, not a binding target.

### Stage 5, step 18: the probe that disproved the nesting

Measured in a clean session, three ways:

```r
# 1. flat core binding — CORRECT
with_mocked_bindings(tryCatch(sclet:::sclet_ai_require(), error = \(e) class(e)[1]),
                     sclet_ai_aisdk_installed = function() FALSE, .package = "sclet")
#> "sclet_ai_missing_dependency"

# 2. the nested form I had written — BROKEN
with_mocked_bindings(
  with_mocked_bindings(tryCatch(sclet_ai_require(), error = \(e) class(e)[1]),
                       sclet_ai_aisdk_installed = function() FALSE, .package = "sclet.ai"),
  sclet_ai_aisdk_installed = function() FALSE, .package = "sclet")
#> "simpleError"
```

So binding the probe in `sclet.ai` is not merely unnecessary — it is **harmful**:
that namespace's copy of the helper chain reports a plain error instead of the
classed condition. `sclet_ai_require` is core-only, so one flat binding is the
whole fix. The nested idiom from step 10 is correct only where a name genuinely
has a call site in **both** namespaces, and this name has one in core only.

The file was restored to HEAD and left with the flat binding; it still shows its
original 2 failures, so there is a further context-dependent cause (state from an
earlier test in the same file, or double attachment) that an isolated repro does
not show. Diagnose with `test_file()` on the file plus a probe, not on a snippet.

### STATUS (2026-12-22): where this work stands, for whoever picks it up

Verified by running, not by memory:

| fact | value |
|---|---|
| `sclet` exports | 353 (351 + AIAction + sclet_backend_register) |
| `sclet.ai` exports | 42 |
| `GetAnalysisLedger()$available_actions` with `sclet.ai` attached | 41 |
| same, with **only** `sclet` loaded | 0 (and `loadedNamespaces()` shows only `sclet`) |
| `sclet_internals()` | 263 names, all callable |
| registry rows (`sclet:::sclet_state_types()`) | 35, internal by design |
| both packages install and load together | yes |

**Stages 0–4 and 6 are complete.** Stage 5 is complete as a *split* (two
packages, one-way dependency, the catalogue registered through the hook) and
**incomplete as a test partition**.

Remaining, in order:

1. **7 assertions in 3 files**: `test-ai-simple-entry.R` (2),
   `test-ai-privacy-result-labels.R` (1), `test-ai-single-cell-chain.R` (4).
   Their ownership is settled (step 17) and their binding form is settled
   (step 18); what is left is context-dependent state inside each file.
   **Method: a probe run under `test_file()`, not another 45-minute check.**
2. `make check` on `sclet` → 0/0/0.
3. `make check` on `sclet.ai`.
4. `make check` on `sclet` **without** `sclet.ai` installed — the real test of
   "optional" (today 105 test files attach it).
5. `sclet.backends`: the env table is eight `BasiliskEnvironment` objects; verify
   the spec fingerprint is unchanged in a throwaway rig before touching it.

Nothing is committed. `/tmp/sclet-snapshot/pre-move-1950.tar.gz` is the
pre-move snapshot; `/tmp/sclet-snapshot/pre-stage5-1918.tar.gz` the earlier one.

### Stage 5, step 19: the bridge changes runtime resolution (this invalidates step 17)

`test-ai-simple-entry.R:45` finally names the real mechanism. `scletAI()` lives
only in `sclet.ai` and its guard is
`if (!sclet_ai_aisdk_installed()) sclet_ai_error(... install.packages("aisdk"))`.
With the mock bound in `"sclet"` the assertion still saw the **core** message
("required for AI calls"), which means the mock did not apply and execution fell
through to a later core call.

Why: `sclet.ai`'s `aaa-bridge.R` assigns every hatch name **into its own
namespace** at load. So when satellite code calls `sclet_ai_aisdk_installed()`,
it resolves to sclet.ai's **own** copy — not through the import of `sclet`. A
grep of the *source* cannot see that (the call is bare in `ai-functions.R`, which
step 17 read as "core only").

**Corrected rule:** the bridge makes the hatch names sclet.ai's own bindings, so
for every name in `sclet_internals()`, the mock target is **`"sclet.ai"`** —
regardless of which package defines the function. Names *not* in the hatch keep
the source-level rule.

That also explains step 18's probe: binding in `"sclet.ai"` produced a
`simpleError`, because the bridged copy is a different function object whose
inner calls resolve in sclet.ai, where the classed constructor is reached
differently. **Both observations are consistent once the bridge is accounted
for, and both contradicted the table in step 17.**

Left as-is this round: `test-ai-privacy-result-labels.R` went green (its mock
targeted `"sclet"` and passed — because `sclet_ai_result_labels` is called from
*core* code, not from the satellite). `test-ai-simple-entry.R` keeps its 2
failures. **The next attempt must re-derive every mock target with the bridge in
mind, not per file, and re-run the probe before editing.**

### Stage 5, step 20: what the bridge theory did NOT explain

Tested it. `test-ai-simple-entry.R` with the probe bound in **both** namespaces
(correct nesting order) still reports the short core message at line 45, and the
file restored to HEAD shows the same 2 failures — so the mock target is not what
is wrong, and the bridge is not the whole story either. Something in
`scletAI()`'s guard does not see any binding of `sclet_ai_aisdk_installed`.

Do not theorize further from the source; the next step is a **probe inside the
test**: print the value the guard actually receives

```r
with_mocked_bindings(print(sclet_ai_aisdk_installed()), ...)
```

and read where it resolves from (`environmentName(environment(...))`). Two
rounds have now been spent on theories that the run contradicted; one probe
settles it.

**Net state of the split's test partition: 6 assertions in 2 files**
(`test-ai-simple-entry.R` 2, `test-ai-single-cell-chain.R` 4). Everything else
in the suite is green under `devtools::test()` per area, and the two packages are
coherent and installed.

### Stage 5, step 21: the probe answer (finally decisive)

```r
sce <- SingleCellExperiment::SingleCellExperiment(list(counts = matrix(1, 5, 4)))
with_mocked_bindings(tryCatch(scletAI(sce, "cluster"), error = \(e) conditionMessage(e)),
                     sclet_ai_aisdk_installed = function() FALSE, .package = "sclet.ai")
#> "scletAI() needs the optional package 'aisdk' ..."      <- the LONG message
with_mocked_bindings(..., .package = "sclet")
#> "The optional package 'aisdk' is required for AI calls." <- the SHORT one
```

So `scletAI()`'s guard resolves the probe in **sclet.ai** and `sclet_ai_require()`
(core) resolves it in **sclet**: the two assertions in
`test-ai-simple-entry.R` genuinely need different namespaces. Nesting does not
achieve that (it failed twice), because `scletAI`'s binding is created at load
time and the inner mock is installed later.

**The fix is to split the block, not to nest it**: one `with_mocked_bindings(...
.package = "sclet.ai")` around the `scletAI()` assertions and one `(... .package
= "sclet")` around the `sclet:::sclet_ai_require()` assertion. Same for the
control block. That is a restructure of the test body, not a `.package` edit —
which is why every `.package` edit so far left the count at 2.

### Stage 5, step 22: `test-ai-simple-entry.R` is GREEN — the split was the fix

Restructured exactly as step 21 prescribed (two `with_mocked_bindings()` blocks,
one per namespace, instead of one nested) plus `.package = "sclet.ai"` on the
`RunAIAnalysis` mock. The file went from 2 failures to **0**. Four rounds of
`.package` edits had not moved it; one restructure did.

### The last failure class is BEHAVIOURAL, not a binding problem

`test-ai-single-cell-chain.R` (4 assertions) is a different animal from
everything else in this list:

| assertion | expected | actual |
|---|---|---|
| `executed$status` | `"failed"` | `"completed"` |
| error text | contains `cluster_identity_missing` | absent |
| `has_enrichment(object, "bad_enr")` | `FALSE` | present |

A chained plan whose DE table lacks cluster identity **should be refused at
execution** and now completes. That is a product-behaviour question — a
prerequisite gate in the satellite registry that stopped firing — not a mock
target. **Do not try to fix it with `.package`.**

Where to look: the gate that names `cluster_identity_missing`, and whether the
split left it registered only for one of the two paths.

### FINAL HANDOFF (2026-12-22, round 39)

**One test file, four assertions, and it is a behaviour question.**

`test-ai-single-cell-chain.R:402-406` expects a chained plan whose DE table lacks
cluster identity to be **refused at execution**; it completes instead
(`status == "completed"`, no `cluster_identity_missing`, the downstream
`bad_enr` enrichment recorded).

Where the pieces are (all measured today):

- the gate text lives in **core**: `R/ai-data-support.R:39,234` and
  `R/ai-enrichment.R:445`;
- the action's `prerequisites` closure lives in **sclet.ai**
  (`ai-registry-*.R`, one per action) and calls
  `sclet_ai_enrichment_marker_problem()`, which the bridge binds into sclet.ai;
- `ExecuteAIPlan()` re-runs each step's prerequisites against the live object
  before the step (documented in the AI-layer rules above).

So the chain to check is: does the enrichment action's `prerequisites` closure
still call that helper, and does `ExecuteAIPlan` still invoke the closure for a
**chained** step (one whose inputs come from an earlier step's promise)? A
promise resolved after the fact is exactly where a re-gate can be skipped —
that is the first thing to instrument, with a `print()` in the closure, not a
reading of the source.

**Everything else is green.** `test-ai-simple-entry.R`,
`test-ai-privacy-result-labels.R`, `test-ai-fate.R`, `test-ai-skills.R`,
`test-ai-registry-mainlines.R`, `test-ai-run-analysis-registry.R`,
`test-env-lazy-build.R`, `test-env-path-version-free.R`,
`test-env-post-install.R`, `test-mcp-server.R`, `test-mcp-tool-schemas.R`,
`test-next-ai.R`, `test-sample-level-ai-actions.R` were each fixed and verified
with `devtools::test(filter=)` or `test_file()`.

Then, in order: `make check` on `sclet` → on `sclet.ai` → on `sclet` with
`sclet.ai` **uninstalled** (the real test of "optional") → `sclet.backends`
(last, because the env table's eight `BasiliskEnvironment` objects make a spec
hash change an orphan-everything event).

### Stage 5, step 23: `test-ai-single-cell-chain.R` was the same rule again

The "behavioural" failure at `:402-406` turned out to be the **import-binding
rule** once more. The satellite registry called `RunDEtest(...)` bare
(`ai-registry-annotation.R:45`), so the mock in `with_mocked_bindings(...,
.package = "sclet")` did not shadow it: the *real* `RunDEtest` ran, produced a
DE table **with** cluster identity, and the chain completed (and even wrote
`bad_enr`). Qualified to `sclet::RunDEtest(...)`; the file went from 4 failures
to **0**.

That is the third instance of the same fix (`RunCellFate`, `sclet_ai_call` ×10,
`RunDEtest`). **The rule is mechanical, not behavioural:** every core function a
test mocks must be called as `sclet::fn()` / `sclet:::fn()` from the satellite.
A check that fails in a "behavioural" way after a split is a symptom of a mock
that did not land — verify the mock by its effect before reading product logic.

### Stage 5, step 24: `make check` #7 — 17 failures, two more instances of the same rule

The first check after `sclet::RunDEtest` still failed 17 assertions. The visible
ones were three more instances of the **import-binding rule** (qualify the
satellite's call site) plus the **mock-target rule**:

- `test-ai-plan-error-guidance.R` and `test-ai-copilot-forward.R` mocked
  `sclet_ai_call` with `.package = "sclet.ai"`; since the call sites are now
  `sclet:::sclet_ai_call()`, the binding must be in `"sclet"`. 5 mocks moved;
  both files green.
- `test-ai-interpretation-gaps.R` mocked `RunMilo` in `"sclet"` while
  `ai-registry-enrichment-communication-milo.R:461` called it bare -> the real
  `RunMilo` ran. Qualified to `sclet::RunMilo(...)`; the file went green.
- Qualified in the same sweep (mocked-in-tests-and-exported names with bare
  satellite call sites): `RecordAIEvidence` (3), `RunDiffusionMap`,
  `RunIntegration` (`ai-execution.R`, `ai-functions.R`,
  `ai-registry-annotation.R`, `ai-registry-dimred-graph.R`,
  `ai-registry-integration.R`).

`RecordAIEvidence` is worth calling out: it is **exported** by core, so the
`aaa-bridge.R` hatch does NOT bind it in sclet.ai (the hatch only takes the
non-exported names). A test that mocks it therefore has to be paired with a
`sclet::RecordAIEvidence()` call site.

Also verified (from the sclet.backends read-only survey): the 8 environment
fingerprints computed by `R/basilisk.R` match the 8 on-disk directories
(`sclet_scenic_env-7ab7eee7f694`, `sclet_scvi_env-481fba5f0b6e`,
`sclet_cellrank_env-fb0eaefae617`, `sclet_regvelo_env-2097dcd29280`,
`sclet_cell2location_env-a33b632bc185`, `sclet_celloracle_env-2c94925642a1`,
`sclet_cellphonedb_env-ae73a6daa5ca`, `sclet_gpu_env-0ad31e68580d`) — a code
move that leaves the pins untouched does not orphan them.

### Stage 5, step 25: check #8 — tests OK, the *example* was the last ERROR

Check #8 (after fixing the `RunMilo`/`RecordAIEvidence`/`RunIntegration`/
`RunDiffusionMap` call sites and the `sclet_ai_call` + `AIExplainAnalysis` mock
targets) reported **tests OK** (50m/34m) and two leftovers, both from the split:

- ERROR in the `AIExecutionRegistry` example: it called `AIAction()`, which now
  lives only in `sclet.ai`; and
- NOTE `AIExecutionRegistry: no visible binding for global variable 'AIAction'`.

Root cause: **`AIExecutionRegistry` in core calls `AIAction`** (the plain-list
conversion branch, `do.call(AIAction, ...)`), so `AIAction` never belonged to
the moving half. Fixed by moving the `AIAction` constructor (with its roxygen
block) to `R/ai-shared.R` in core, exporting it from sclet, and leaving a
re-export in sclet.ai:

```r
#' @export
sclet::AIAction
```

Roxygen2 turns that into `export(AIAction)` + `importFrom(sclet, AIAction)` +
`man/reexports.Rd` in sclet.ai, so `sclet.ai::AIAction()` keeps working (all 106
test references unchanged). The roxygenise canary: sclet `NAMESPACE` gained only
`export(AIAction)` and a new `man/AIAction.Rd`; sclet.ai `NAMESPACE` gained only
`importFrom(sclet,AIAction)`.

**Rule from this**: when a helper moves, the *transitive closure* must include
calls made through `do.call(FN, ...)` / `get(...)` — a name used as an object is
not a call site, so the earlier closure scan missed `AIAction`. Check the
`R CMD check` example run for "could not find function" on any symbol that the
closure says never moved.

### Stage 5, step 26: check #9 — 0 notes, 2 errors left; the examples hunt

After the `AIAction` move check #9 had **0 warnings / 0 notes** and two errors:

1. `new_sclet_ai_plan` example called `AIDefaultExecutionRegistry()` (now in
   sclet.ai). R CMD check stops the example run at the first error, so this was
   only visible once the earlier example was fixed — **after fixing an example,
   check the other examples in the same pass**: a static scan of every `@examples`
   block for names in `setdiff(getNamespaceExports("sclet.ai"),
   ls(asNamespace("sclet")))` found exactly one file (`R/ai-shared.R`). The
   example is now guarded by `if (requireNamespace("sclet.ai", quietly = TRUE))`
   and uses `sclet.ai::` for both calls.
2. `test-milo-glmm-reproducibility.R:118-119`: `all(is.finite(a$logFC))` /
   `all(is.finite(a$PValue))` failed in the full check run but **passes when
   the file runs alone** (12 assertions). The file's own header documents
   miloR's GLMM solver instability ("5 out of 75 neighbourhoods did not
   converge"); treat this as a **flaky numerical test** until it reproduces
   in isolation. Do not loosen the assertion without a failing standalone run.

Note: `devtools::run_examples()` **without arguments** is the right proxy for
R CMD check's example run; `run = TRUE` also executes `\dontrun` (the
CompareCommunication example then tries to run CellPhoneDB and dies with
"All counts filtered") — that error is not a check failure.

### Stage 5, step 27: `make check` on sclet is 0/0/0 (2026-12-22, check #10)

`make check` (`devtools::check(document = FALSE)`) on the split tree:
**0 errors, 0 warnings, 0 notes, 43m 9s**. 11,457 passing assertions, 12 skips.

What closed the last gap after check #9:

- the `new_sclet_ai_plan` example (uses `sclet.ai::AIDefaultExecutionRegistry` /
  `sclet.ai::ValidateAIPlan` under `if (requireNamespace("sclet.ai", ...))`);
- `test-milo-glmm-reproducibility.R:118-119` did not recur (flaky numerical
  test; it also passes standalone).

Next: `make check` on sclet.ai → `make check` on sclet with sclet.ai
**uninstalled** → `sclet.backends`.

### Stage 5, step 28: `make check` on sclet.ai is 0/0/0 (5m 12s)

`devtools::check(".", document = FALSE)` on `../sclet.ai`: **0 errors, 0 warnings,
0 notes**. It had 1 ERROR, 2 WARNINGs, 1 NOTE; all fixed in the satellite, not in
core:

- **`@import sclet` → explicit `@importFrom sclet <81 names>`** (`zzz.R`). The
  blanket import made R CMD check's `.check_packages_used` see every *exported*
  sclet function as sclet.ai's own code, so sclet's dependencies (Matrix,
  S4Vectors, SingleCellExperiment, SummarizedExperiment, SpatialExperiment,
  yulab.utils, digest, methods, callr) were reported as undeclared imports of
  sclet.ai. The 81 names are `intersect(all.names(parsed R/), exports(sclet))`
  minus sclet.ai's own objects — recompute with that one-liner if it drifts.
- **DESCRIPTION**: Imports gained digest, Matrix, methods, S4Vectors,
  SingleCellExperiment, SummarizedExperiment; Suggests gained callr, scuttle,
  SpatialExperiment, yulab.utils, basilisk, celda, celldex, decontX, harmony,
  infercnv, limma, zellkonverter. (LoadNamespace calls in the moved code are
  `requireNamespace`, so Suggests is the right field for them.)
- **Examples that called core functions unqualified**: `sclet::RunIntegrationRoutes`,
  `sclet::GetAnalysisLedger`, `sclet::new_sclet_ai_plan`,
  `SummarizedExperiment::colData`. R CMD check's example env attaches ONLY
  sclet.ai, and `importFrom`'d names are not on the search path — an example
  must write `sclet::fn()` for anything that stayed in core.
- `stats::setNames`, `SingleCellExperiment::altExp` qualified (codetools NOTE).
- `mcp-server.R`'s callr closure did `library(sclet)` → `attachNamespace("sclet")`
  (check flags `library()` of an Imports package even inside a closure).

Impact: check after this is 0/0/0 for BOTH packages.

### Stage 5, step 29: the `sclet.backends` split landed (2026-12-22)

`../sclet.backends` now holds the Python-environment layer; `sclet` installs
without `basilisk`. Three packages, one-way edges: sclet.ai -> sclet,
sclet.backends -> sclet.

- **Core `R/backends.R`** owns the hook table (`sclet_backend_hook`), the
  exported `sclet_backend_register(hooks = NULL)`, a lazy `sclet_backend_get()`
  that uses `system.file()` (never `requireNamespace()`) and only
  `loadNamespace()`s on first real call, the 10 dispatchers, and the two
  functions that stay public in core (`sclet_env_run`, `sclet_env_python_path`).
  Dispatchers keep the original signatures; `sclet_basilisk_run`'s `fork`/`shared`
  defaults are `NULL` sentinels now.
- **`R/basilisk.R` moved** to `../sclet.backends/R/basilisk.R` (git history
  not tracked across repos — copy + `git rm`). The implementations keep their
  names (internal, `@export` doc blocks dropped); `sclet_basilisk_run` coerces
  a character `env` (`.env(env)`) and resolves NULL fork/shared inside.
  `sclet_env_check` calls `sclet::sclet_env_provenance(n)`.
- **Call sites**: the 8 places that passed a `BasiliskEnvironment` object now
  pass the env NAME as a string (`cci.R`, `celloracle.R`, `cellrank.R`,
  `integration.R` (2), `regvelo.R`, `scenic.R`, `spatial.R`). The
  `requireNamespace("basilisk")` guards became `sclet.backends` guards, and
  `ai-communication.R`'s `CellPhoneDB -> "basilisk"` mapping is now
  `"sclet.backends"`.
- **Hatch**: `sclet_internals()` gained `sclet_error`, `sclet_progress`,
  `sclet_progress_start`, `%||%` (263 names). sclet.backends' `aaa-bridge.R`
  binds them; `zzz.R` registers the hooks in `.onLoad`, clears them in
  `.onUnload`.
- **DESCRIPTION**: `basilisk` left sclet's Imports; `sclet.backends` is in
  Suggests. `NAMESPACE`: `+export(sclet_backend_register)`, `-importFrom(basilisk, ...)`,
  `-importFrom(digest, digest)`.
- **Tests moved** to `sclet.backends/tests/testthat`: `helper-env-fake.R`,
  `test-env-check.R`, `test-env-lazy-build.R`, `test-env-path-version-free.R`,
  `test-env-pins-installable.R`, `test-env-post-install.R`, `test-gpu-device.R`,
  plus the backend blocks split out of `test-device-selection.R`
  (`test-device-env.R`) and `test-scenic.R` (`test-backends-env-blocks.R`).
  `sclet:::sclet_env_*` → bare (own namespace); mocks of moved functions target
  `.package = "sclet.backends"`; `sclet_env_run`/`RunIntegration` from the
  moved tests are `sclet::`-qualified; `asNamespace("sclet")` in the "every
  declared env is in the table" test became `asNamespace("sclet.backends")`.
- **Fingerprints**: the 8 environment fingerprints are unchanged (verified
  against the on-disk dirs before the move).

Checks so far: `sclet.backends` 0/0/0 (3m 51s: 0 errors, 0 warnings, 0 notes;
needs Matrix/methods/S4Vectors/SingleCellExperiment/SummarizedExperiment in
Imports and SpatialExperiment/aisdk/celda/celldex/decontX/yulab.utils + test
deps withr/scuttle in Suggests because the bridged hatch functions are scanned
as sclet.backends code). `sclet` check re-running.

### Stage 5, step 30: check #11 — one dynamic lookup broke the explicit imports

After the sclet.backends split, `make check` #11 was 1 ERROR / 0 warnings / 0 notes
with 4 failures in ONE file: `test-ai-entry-points.R` (AIInvestigate readiness
routing).

Cause: `sclet_ai_investigate_run_check()` does
`get(paste0("check_", name, "_readiness"), mode = "function")` — a **dynamic**
lookup. The explicit `@importFrom sclet` list (81 names at the time, derived by
parsing `R/` with `all.names`) had the `check_*_readiness` functions that are
called by name, but not the ones reached through `get(paste0(...))`. With the
blanket `import(sclet)` gone, those names are no longer bound in sclet.ai, so
`get()` failed and the tests' `local_mocked_bindings(..., .package="sclet.ai")`
could not find the binding either.

Fix: add ALL core `^check_` exports to the sclet.ai `@importFrom sclet` list
(94 names now). The lesson is the same as step 25: a static scan of `R/` misses
names reached via `do.call(FN, ...)`, `get(paste0(...))`, or a list of strings —
check for `get(`/`match.fun(` when tightening `import(sclet)` to `importFrom`.

### Stage 5, step 31: check #12 green after the backends split, and the optionality guards

`make check` on `sclet` after the sclet.backends split: **0 errors, 0 warnings,
0 notes, 44m 3.8s**.

Optionality guards were then added to the core test suite (tests/testthat only):

- **109 files** got a top-level `testthat::skip_if_not_installed("sclet.ai")`
  (every file that references `sclet.ai::`, `sclet.ai:::`, or calls
  sclet.ai-only functions unqualified — including `test-ai-instruction.R` and
  `test-ai-simple-entry.R`, which call sclet.ai exports unqualified).
- **7 files** got a top-level `testthat::skip_if_not_installed("sclet.backends")`:
  `test-device-selection.R`, `test-env-provenance.R`,
  `test-env-provenance-failure.R`, `test-scenic.R`, `test-celloracle.R`,
  `test-ai-fate.R`, `test-ai-registry-mainlines.R`. These reach a real
  dispatcher (or an upfront `requireNamespace("sclet.backends")` guard in the
  Run* function) before any mock can shadow it; a file that only mocks
  `sclet_basilisk_run` needs no guard.
- Left alone: `test-record-contract.R` (already has a conditional
  `requireNamespace`), `helper-ai-fixtures.R` (helper), `test-progress.R`
  (core only), and the env tests already moved to sclet.backends.

Verified with temp libraries built by symlinking ~/Rlib minus the package:
109/109 ai-guarded files skip in the no-sclet.ai lib and 7/7 backend-guarded
files skip in the no-sclet.backends lib, with no leaked failures; with both
installed the same files run with zero skips. **`--vanilla` plus explicit
`.libPaths()` is required** because `~/.Rprofile` hardcodes `.libPaths("~/Rlib")`.

### Stage 5, step 32: the optionality check is 0/0/0 (no sclet.ai, no sclet.backends)

`make check` on `sclet` with BOTH optional packages absent (temp lib =
symlinks of ~/Rlib minus sclet.ai and sclet.backends; `R_PROFILE_USER=/dev/null`,
`R_LIBS_USER=<tmp>`): **0 errors, 0 warnings, 0 notes, 18m 37s**.

The first such run had 5 failures + 1 NOTE; all fixed:

- `test-status-print.R` — split the AI print test: the `sclet_ai_result` half
  stays unguarded (core's `print.sclet_ai_result`), the `sclet_ai_execution`
  half is its own `test_that` with `skip_if_not_installed("sclet.ai")` (its
  print method lives in sclet.ai).
- `test-record-contract.R:157` — the ledger's `available_actions` is 0 without
  sclet.ai by design; the `> 0` assertion is conditional on
  `requireNamespace("sclet.ai")`, else `== 0`.
- **Rd xref NOTE** "Unknown package 'sclet.ai' in Rd xrefs": the core roxygen
  `[ServeMCP()]` / `[RenderAIReport()]` produced `\link[sclet.ai:...]` links.
  Changed to backticked code (`` `ServeMCP()` ``) in `R/ai-shared.R`,
  `R/env-provenance.R`, `R/markers.R`; regenerated `CheckAnalysis.Rd`,
  `sclet_env_provenance.Rd`, `SetDERole.Rd`.
- `test-milo-glmm-reproducibility.R:118-119` — **flaky numerical test**, root
  cause measured: miloR's GLMM solver (`scrapper::fitGLMM` via bplapply) is
  thread-count dependent. At OMP=1 all 75 neighbourhoods converge; at default
  threads 22-26 of 75 do not, and miloR writes NA logFC/PValue for failed fits.
  Fix (test only): keep `Converged` in the fixture's columns and assert
  finiteness on `a[["logFC/T..."]]`? precisely: `a$logFC[a$Converged]` and
  `a$PValue[a$Converged]`, plus `sum(a$Converged) > 0`; the a/b identity of
  Nhood/logCPM and `lane_variance > 0` stay untouched. Verified 3 standalone
  runs (unset, unset, OMP=1) all 12 assertions green.

### Stage 5, remaining: the test split

191 test files, **105 touch a moved export**. The prefixes have been repointed
(`sclet:::` → `sclet.ai:::` for 43 files, 43 symbols) and `tests/testthat.R`
attaches `sclet.ai` when installed, so the suite runs; but the per-assertion
split (which tests belong to which package) is not done. `make check` on
`sclet` currently needs `sclet.ai` installed.

### Stage 5, step 5 done: the shared helpers are extracted — the move is unblocked

`R/ai-shared.R` now holds every function the staying half needs from the moving
half: 15 of them, found by **transitive closure** rather than by inspection. The
loop that did it, and the reason it worked on the third attempt:

1. list the move set (35 files: planner, executor, report, skills, tools, entry
   points, rounds, plan IO, payload, profile, instruction, investigate, agent
   kit, comparison, trace graph, the two cross-check files, MCP, copilot,
   `next-ai`, and all twelve `ai-registry-*.R`);
2. for each staying file, find every symbol it calls that is defined only in a
   moving file;
3. move those definitions — **block plus function, by line index** — into
   `ai-shared.R`;
4. repeat until nothing is missing (it took two iterations: the first seven
   pulled in `sclet_ai_coerce_integer`);
5. after every iteration run `roxygenise()` and `diff NAMESPACE`.

Result: **0 broken references in 0 files**, `NAMESPACE` byte-identical to before
the extraction, and the staying-half test groups green. Moving the 35 files is
now a `git mv` plus a DESCRIPTION, not a surgery.

Why the first attempt (last round) failed and this one did not, in one line: the
first moved definitions *without* their `#'` blocks and used character offsets;
this one moves block+function together and works in line indexes. The canary
(`diff NAMESPACE`) confirmed both — that is what it is for.

### Stage 5, the earlier note: one extraction, then the move

Left before `git mv` can happen: the six helpers `ai-execution.R` exports to the
files that stay (`sclet_ai_vector_param`, `sclet_ai_gene_selector` and the four
selector/evidence-recording helpers used by `ai-fate.R`,
`ai-design-confirmation.R` and the registry files) must move to a core file.

**Technique that works, given two failures:** copy the exact function text
(definition only, **no `#'` block**) into the new file and delete those lines
from the source, then run `roxygenise()` and `diff NAMESPACE` against the
pre-move copy. Do not move roxygen blocks — that is what corrupted NAMESPACE on
2026-12-21 and it is not detectable by `parse()` or by `load_all()`.

### Stage 5, the earlier plan: cut the behaviour, not the file

Given the failed split, the seam to cut is behavioural and small: `ai-context.R`
calls `AIDefaultExecutionRegistry()` for its `capabilities` section. Replace that
call with a **catalogue hook** (`sclet_ai_catalogue()`, empty list when nothing
is registered), let `sclet.ai` register its catalogue at load, and the twelve
`ai-registry-*.R` files plus `ai-execution.R` move together — no hand surgery on
either file. The cost is the documented degradation "capabilities are empty when
`sclet.ai` is not installed", which is exactly what a split means.

### Stage 5, step 3 (original): the partition, as first measured

Files whose functions **core** calls (excluding the AI-side files that move
anyway: `copilot.R`, `mcp-server.R`, `next-ai.R`, `docs-layers.R`):

| core caller | AI function it needs | partition |
|---|---|---|
| `result.R`, `state.R` | `GetAnalysisLedger` (`ai-context.R`) | **stays** (ledger) |
| `result.R` | `RecordAIEvidence` (`ai-evidence.R`) | **stays** (evidence) |
| `registry.R` | `check_claim_ceiling` (`ai-claims.R`) | **stays** (claim grading) |
| `registry.R` | `check_fate_readiness`, `check_fate_drivers_readiness` | **stays** (gates) |
| `annotation.R`, `integration.R` | `ConfirmAIDesignSemantics` (`ai-design-confirmation.R`) | **stays** (writes a record) |
| `annotation.R`, `integration.R`, docs | `check_*_readiness` (`ai-diagnostics.R`) | **stays** (gates) |
| `markers.R` | `RenderAIReport` (`ai-report.R`) | **moves** — hook it |
| `zzz.R` | `scletAI` (`ai-functions.R`) | **moves** — hook it |

So the cut is: **evidence / ledger / claims / design confirmation / readiness
gates stay in core** (they are properties of a record), **planner, executor,
report, skills, MCP, copilot, agent kit move**. `markers.R` and `zzz.R` reach
the moving half through two hooks (`sclet_ai_hook$render_report`,
`sclet_ai_hook$entry`), no-ops when `sclet.ai` is absent — same pattern as the
backends dispatcher.

### Stage 5, step 3 (historical): the cost was 29 internal helpers

The AI layer calls **29 core functions that are not exported** (`sclet_get_state`,
`sclet_get_state_record`, `sclet_get_state_records`, `sclet_get_active_state`,
`sclet_cache_put`, `sclet_cache_get`, `sclet_log_command`,
`sclet_set_analysis_state`, `sclet_get_commands`, `sclet_get_graph`,
`sclet_hvg_record`, `sclet_get_hvg_cols`, `sclet_get_hvg_nfeatures`,
`sclet_readiness_result`, `sclet_pkg_installed`,
`sclet_resolve_expression_source`, `sclet_resolve_hvg_method`,
`sclet_get_active_assay`, `sclet_get_active_ident`,
`sclet_get_legacy_analysis_record`, plus five annotation/cellrank/spatial
helpers). A satellite package cannot call them without `:::`, and `R CMD check`
reports that as a NOTE.

So the AI split needs a **decision the maintainer owns**: export a documented
state/extensions API (what any satellite package needs, and what the
"export surface is the external-agent contract" rule already implies), or let
`sclet.ai` use `:::` and accept one NOTE. Do not start moving the 50 `ai-*.R`
files before that is settled — the tests are 107 files deep.

### Stage 5: measured blockers

Do not start with `mv`. The dependency graph is **not** the one the plan assumed;
these are the edges counted on 2026-12-21 that have to be cut first.

- **The AI layer is not a leaf.** 12 core files call AI helpers:
  `annotation.R` and `integration.R` call `ConfirmAIDesignSemantics()` and
  `check_*_readiness()`; `markers.R` calls `RenderAIReport()`;
  `result.R` and `state.R` call `GetAnalysisLedger()`; `result.R` also calls
  `RecordAIEvidence()`; `zzz.R` calls `scletAI()`. The seam that works is the
  one the design already implies: **evidence + ledger stay in core** (a record's
  claim grade is a property of the record), **planner / executor / report /
  skills / MCP go to `sclet.ai`**. Those seven call sites then point at core,
  and `sclet.ai` Imports `sclet` with a one-way edge.
- **`sclet.backends` cannot simply be moved out either.** `R/basilisk.R` uses
  `sclet_ai_device()` / `sclet_ai_error()` (AI-layer helpers) and core's 38
  `sclet_basilisk_run()` / `sclet_env_path()` call sites live in `cci.R`,
  `celloracle.R`, `cellrank.R`, `integration.R`, `regvelo.R`, `scenic.R`,
  `spatial.R`, `zzz.R`; `env-provenance.R` writes a state record, so it needs
  core's `sclet_init_state()`. Two workable orders:
  1. move `sclet_ai_device`/`sclet_ai_error` into core first (they are device and
     error utilities, not AI), then move `basilisk.R` + `install-backends.R`
     (+ the env table) to `sclet.backends`, and have core call the runner
     through a **registration hook** (`sclet_python_run()`, erroring helpfully
     when the backend package is absent) rather than importing it — that keeps
     the edge one-way and makes the Python stack genuinely optional;
  2. keep the runner in core and split only `sclet.ai`.
- **`registry.R` names AI gates** (`check_claim_ceiling`, `check_fate_readiness`,
  `check_fate_drivers_readiness`) in `sclet_ungrouped_readiness()`, and
  `test-registry-completeness.R` asserts every gate is installed. Whichever
  package owns those gates, the test needs to look them up across both — or the
  three move to core alongside the ledger.
- **The `Seurat`-verb question is settled and must survive the split:** the
  verbs stay in core (they are the entry point for Seurat users) and stay out of
  the mainline documentation; a `sclet.compat` package is not worth a third
  split.
- **Acceptance gate reached (2026-12-21):** `R CMD check` on the migrated tree
  is **0 errors / 0 warnings / 0 notes** (44 min, `devtools::check(document =
  FALSE)`). Two things that blocked it are worth keeping in mind for any future
  example or helper: (1) `altExp()` is **SingleCellExperiment**, not
  `SummarizedExperiment` — `R CMD check` reports that as *"Missing or
  unexported object"* under "dependencies in R code", which reads like a
  DESCRIPTION problem and is a namespace typo; (2) an `@examples` block that
  seeds `metadata(sce)$sclet$analyses` silently seeds a key nothing reads, so
  the example fails only at check time. Seed a typed record, or call
  `upgrade_state()` and let it migrate.
- **Test hygiene rule that cost a whole round to find:** a bare `NormalizeData()`
  / `RunPCA()` / `DefaultAssay()` / `VariableFeatures()` in a test resolves to
  **Seurat's** version once some other file in the same process has attached
  Seurat, and the whole-run result then depends on file order. Every test call
  to a name that collides with a Seurat/SeuratObject export is now
  `sclet::`-qualified (483 + 132 + 20 + 1 call sites). Keep doing that: derive
  the list with `intersect(getNamespaceExports("sclet"),
  c(getNamespaceExports("SeuratObject"), getNamespaceExports("Seurat")))`.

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
