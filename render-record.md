# Book render record

- Rendered: 2026-12-23 08:28:10 CST
- sclet version: 1.3.0.4
- sclet library: /home/wang/Rlib
- sclet commit (the package checkout the book was rendered against): 561ff23 (working tree has uncommitted changes)
- book commit: 5d128e1 (working tree has uncommitted changes)
- R: R version 4.6.2 (2026-10-29)
- Platform: x86_64-pc-linux-gnu
- SCLET_BOOKDOWN_EVAL: (unset, defaults to true)
- SCLET_BOOKDOWN_EVAL_AI: (unset, AI chunks skipped)
- aisdk available: TRUE

Counts are per chapter, over three groups:

- **executed** — no `eval=` option, or `eval=TRUE`. Always runs.
- **conditional** — `eval=` is a variable. `eval_chunks` (the
  `SCLET_BOOKDOWN_EVAL` switch) defaults to TRUE, so most of these DO run;
  `eval_ai` defaults to FALSE; `svp_ready` / `pipeline_ready` /
  `file.exists` / `requireNamespace` depend on data this machine may not
  have.
- **off** — `eval=FALSE`. Never runs.

**A record is only comparable to another record taken on a machine with
the same data.** The point of the record is the diff: a chapter whose
numbers drop means something stopped running.

| chapter | chunks | executed | conditional | AI-gated (ran?) | off |
|---|---|---|---|---|---|
| ai-driver.Rmd | 13 | 0 | 13 | 9 (skipped) | 0 |
| ai-evidence-governance.Rmd | 3 | 0 | 3 | 0 (-) | 0 |
| ai-foundations.Rmd | 3 | 0 | 2 | 1 (skipped) | 1 |
| ai-in-package.Rmd | 8 | 3 | 5 | 5 (skipped) | 0 |
| ai-quickstart.Rmd | 11 | 0 | 7 | 6 (skipped) | 4 |
| B-references.Rmd | 0 | 0 | 0 | 0 (-) | 0 |
| cell-cell-communication-microenvironment.Rmd | 19 | 17 | 0 | 0 (-) | 2 |
| cell-fate-dynamics.Rmd | 26 | 9 | 14 | 0 (-) | 3 |
| cell-identity-reference-mapping.Rmd | 8 | 4 | 1 | 0 (-) | 3 |
| cnv-malignancy.Rmd | 3 | 0 | 1 | 0 (-) | 2 |
| core-single-cell-workflow.Rmd | 18 | 18 | 0 | 0 (-) | 0 |
| data-ingress-interoperability.Rmd | 0 | 0 | 0 | 0 (-) | 0 |
| differential-analysis-interpretation.Rmd | 7 | 4 | 2 | 0 (-) | 1 |
| index.Rmd | 2 | 2 | 0 | 0 (-) | 0 |
| integration-batch-correction.Rmd | 13 | 4 | 6 | 0 (-) | 3 |
| interactive.Rmd | 3 | 1 | 0 | 0 (-) | 2 |
| judgment-checks.Rmd | 8 | 0 | 7 | 0 (-) | 1 |
| judgment-claim-levels.Rmd | 1 | 0 | 1 | 0 (-) | 0 |
| judgment-ledger.Rmd | 6 | 0 | 6 | 0 (-) | 0 |
| judgment-refusals.Rmd | 4 | 0 | 4 | 1 (skipped) | 0 |
| milo.Rmd | 10 | 10 | 0 | 0 (-) | 0 |
| multimodal-expansion.Rmd | 16 | 2 | 13 | 2 (skipped) | 1 |
| part-01-foundations.Rmd | 0 | 0 | 0 | 0 (-) | 0 |
| part-02-core-workflow.Rmd | 0 | 0 | 0 | 0 (-) | 0 |
| part-03-judgment.Rmd | 0 | 0 | 0 | 0 (-) | 0 |
| part-04-ai-assisted.Rmd | 0 | 0 | 0 | 0 (-) | 0 |
| part-05-inference.Rmd | 0 | 0 | 0 | 0 (-) | 0 |
| phenotype-association.Rmd | 2 | 1 | 0 | 0 (-) | 1 |
| pipeline-logs.Rmd | 4 | 0 | 4 | 0 (-) | 0 |
| program-regulon-mechanism.Rmd | 15 | 11 | 0 | 0 (-) | 4 |
| spatial-context-niche.Rmd | 7 | 3 | 0 | 0 (-) | 4 |
| start-here.Rmd | 0 | 0 | 0 | 0 (-) | 0 |
| state-aware.Rmd | 3 | 2 | 1 | 0 (-) | 0 |
| state-priority-perturbation-sensitivity.Rmd | 13 | 5 | 8 | 2 (skipped) | 0 |
| svp.Rmd | 16 | 0 | 16 | 0 (-) | 0 |
| three-doors.Rmd | 4 | 0 | 1 | 0 (-) | 3 |
| visualization.Rmd | 24 | 22 | 0 | 0 (-) | 2 |

**Totals**: 270 chunks, 118 executed, 115 conditional, 37 off; of the 26 AI-gated chunks, 0 ran.

