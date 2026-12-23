# Plan: open R code over MCP, recorded and checked (2026-12)

## Why change

The 2026-11-29 comparison (same PBMC 3k task, same model, two fresh agents):

| | registry path (sclet) | plain Seurat, no sclet |
|---|---|---|
| clusters / panels recovered | 9 / 6 of 6 | 9 / 6 of 6 |
| QC filtering | **not possible** -- no action filters cells | done (2,700 -> 2,638) |
| resolution sweep | **not possible** -- one resolution per plan | done (6/9/9/9/11/11) |

Both losses were missing verbs, not a weaker model. The registry is a closed
world: the agent can only do what was registered, so its ceiling is our
foresight, and every new experiment finds the next missing verb. A package
cannot make a model smarter; it can supply knowledge the model lacks and check
what the model cannot see. Capability should not be closed. Guarantees should
stay hard.

| keep hard (the asset) | open up |
|---|---|
| ledger, state records, fingerprint, evidence and claim levels, report self-check, privacy, user-owned decisions (reference, design roles) | what code may run |

## Shape

1. **Skills carry knowledge, not API.** When to do what, traps, calibration
   (`resolution` scale), which decisions belong to the user. Served as MCP
   resources and through a `read_skill` tool.
2. **MCP gives tools and a resident R session** (`aisdk.mcp` >= 0.1.4, the
   same `aisdk::tool()` type sclet already builds). `sclet.ai::ServeMCP()` (when the AI layer was still in `sclet` this was `sclet::ServeMCP()`);
   clients launch `Rscript -e 'sclet.ai::ServeMCP()'`.
3. **`run_r(code, rationale, params)` runs any R code and records it**: an
   `ai_code` analysis record with the code, the declared parameters, the object
   diff (cells/genes before and after, colData columns added/removed, assays,
   reductions, state records written by sclet functions), the printed output
   (bounded) and the time. A failed call is recorded too, and the session
   object is left as it was.
4. **Gates become checks, run after the fact.** `check_analysis` reads the
   ledger and reports: cells removed with no thresholds declared; a cluster
   column with no recorded parameters; cell-type-like labels with no reference
   annotation recorded; code steps that failed. Pre-execution refusal stays
   only for user-owned decisions and a stale fingerprint, i.e. inside the
   registry path, which remains available.
5. **Registry actions become tested recipes** (`run_action`), fast and known
   good, no longer the boundary. No new registry actions are added for
   capability gaps; the open path covers them.
6. **Long steps run as jobs** (`start_job` / `job_status` / `collect_job`, via
   callr): the object is written to disk, the code runs in a child R process,
   the result comes back and is recorded exactly like `run_r`.

## Tools

| tool | does |
|---|---|
| `load_object(path, name)` / `save_object(name, path)` / `list_objects` | session objects |
| `inspect_object(name)` | dims, assays, reductions, colData columns (type, n levels), active identity, records |
| `run_r(code, name, rationale, params)` | execute + record (`ai_code`) |
| `start_job` / `job_status` / `collect_job` | the same, in a background R process |
| `get_ledger(name)` | bounded ledger summary |
| `check_analysis(name)` | post-hoc checks |
| `report(name, answer, findings)` | record the result, render the report with its code-step table and self-check |
| `read_skill(skill)` / `list_skills` | knowledge |
| `run_action(name, action, params)` | a registry recipe, validated and executed |

Privacy: the MCP client is the user's own agent and `run_r` can print anything,
so the outbound sanitiser does not apply to `run_r` output. Structural tools
(`inspect_object`, `get_ledger`) stay bounded: level counts, not level values,
for the active identity.

## Acceptance

1. aisdk.mcp 0.1.4: real stdio round trip, stdout isolation, ping (done,
   `c169aef`).
2. sclet: `ServeMCP()` + tools with a real stdio test; `make check` 0/0/0.
3. Third arm of the PBMC comparison through MCP. Pass = it does the QC filter
   and the sweep (capability >= baseline) **and** every step is in the ledger
   (provenance >= registry arm). If it does not, that is a finding about this
   design, recorded as such.
4. Then trap tasks (replicated DE, confounded batch), where "better than plain
   code" has to be shown, not assumed.

## Result of the third arm (2026-12-04)

Full table: `../sclet-demo/comparison/three-arms.md`.

- Run 1 (sclet `3813fc2`): 7 clusters, 5/6 panels, no QC. Exposed two defects, fixed in
  `38593de`: RunPCA over an HVG-only scaled assay used the unscaled rows too (5 clusters
  instead of 9 at dims 1:30), and the MCP report wrote `evidence_ids` instead of
  `evidence_refs` (citations printed FALSE).
- Run 2 (fixed): QC 2700 -> 2638 with declared thresholds, resolution x seed sweep,
  9 clusters, 6/6 panels, mean coverage 0.720 (registry 0.720, plain Seurat 0.598), every
  step in the ledger, report self-check passed.
- Acceptance 3 met on this task. Acceptance 4 (trap tasks, "better than plain code") is open.
