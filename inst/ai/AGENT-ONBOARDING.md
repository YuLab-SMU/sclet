# sclet external-agent onboarding

This is the only setup note you need to drive the R package **sclet** from an external agent. It was produced by `sclet::ai_instruction()`. Do not read the whole README or book to get started.

You do **not** need an LLM provider key just to drive sclet from an agent. The agent is the planner; sclet validates and records the work.

The one sentence a user needs to give you is:

```text
Run sclet::ai_instruction() and follow the path it prints.
```

## 1. Write the shipped skills into the project

```r
sclet::WriteAISkills(".sclet/skills", overwrite = TRUE)
```

This writes four skills: `sclet-driver`, `sclet-analysis`, `sclet-claims`, `sclet-provenance`. Read `sclet-driver` first. Depending on the agent, skills are discovered from `.claude/skills/`, `AGENTS.md`, or `.cursor/rules/`; `WriteAISkills()` prints the layout. If your agent only reads a prompt file, paste the path to `.sclet/skills/sclet-driver/SKILL.md` into the prompt.

## 2. Tell the agent that this project uses sclet

```r
sclet::WriteAIAgentInstructions(".")
```

This writes a managed block into `AGENTS.md` and `CLAUDE.md`. It says not to fall back to an ad-hoc Seurat/scanpy pipeline and gives the first calls in order. Re-running updates the block between its markers; it does not overwrite the rest of the file.

## 3. Connect the MCP server

Register this command with your MCP client as the sclet server:

```text
Rscript -e 'sclet::ServeMCP()'
```

No provider key is needed for the server itself. The session holds the `SingleCellExperiment` objects; `load_object` / `list_objects` put an object in that session. Skills written in step 1 are also reachable through the `list_skills` / `read_skill` MCP tools.

## 4. Use the short loop

After an object is in the session:

```text
next_steps -> result_data/plot -> run_action (or run_r) -> check_analysis -> report
```

`next_steps` is the first call: it returns the object summary, design verdict, readiness gates, a recommended action shortlist, and the full JSON for machine readers. The five tools above are marked `[core]`; the other MCP tools are `[advanced]` and remain available when needed.

Rules that matter most:

- Prefer a registered action (`run_action`) over arbitrary R. Use `dry_run = true` to preview.
- Use `run_r` only when no action fits; declare `params`, `name`, and `rationale` so the step is reproducible.
- Ask the user for decisions that belong to them: annotation reference, batch column, contrast, which engine.
- Every finding in `report` needs a real evidence id from `list_evidence` and a claim level supported by that evidence.
- Finish with `check_analysis`; report any warning instead of hiding it.

## 5. Verify setup

Setup is complete when: `.sclet/skills/sclet-driver/SKILL.md` exists, `AGENTS.md`/`CLAUDE.md` contain the `<!-- sclet:begin -->` block, and the MCP client can call `next_steps` on a loaded object. A correct `next_steps` output starts with the `Core tools:` line and a `Recommended actions now:` shortlist.

## 6. Optional in-R AI

If the user wants sclet's own model-backed entry points (`scletAI()`, `NextAI()`), install the optional `aisdk` package and set a provider key. This is **not** required for the external-agent/MCP path above.

## 6. Where to go deeper

- `?sclet-ai-loop` — the five-tool contract.
- `?sclet-recipes` — goal -> first function -> readiness gate -> result accessor.
- `?sclet-api` — tiered function map.
- `?sclet-internals` — ledger, evidence and claim concepts.

Do not modify this file; it ships with the package.
