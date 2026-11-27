# B19 / B-4: a model's plan against a careful human's, judged on the object (2026-11-27)

Goal `"cluster the cells and find markers"`, pbmc3k (2,700 cells, raw integer counts),
`deepseek:deepseek-chat`. One hand-written reference plan and nine model plans, each
executed offline on a fresh copy of the fixture and graded on what it left behind.
Instrument: `sclet-benchmark-ai/R/actions/b4_agent_vs_reference.R`; plans and grades:
`results/b4_plans/` (`graded.json`). Plans were billed once and are graded from files.

## Two populations

- **before** (3 plans, sclet `d0da08c`): collected before anything below was fixed.
- **after** (6 plans, sclet `0b5c944`): collected after the two fixes.

`fully_correct` = execution `completed`, every step completed, the neighbour graph built
on >= 20 PCs, >= 2 clusters, a marker table on the object. It is about the data, not the
plan's wording.

| | plans | fully correct |
|---|---|---|
| reference | 1 | 1 / 1 (30 PCs, 5 clusters) |
| before | 3 | **0 / 3** |
| after | 6 | **5 / 6** |

**n is 3 and 6; read these as "the failure shapes were real and are now rarer", not as rates.**
B-5 showed a single batch of 6 can swing from 5/6 to 2/6 on the same code.

## What was wrong, found by executing the plans (neither was visible in the plan or the status)

1. **`find_neighbors(dims = [1, 30])`, 2 of 3 plans.** A numeric pair was taken literally: the
   graph was built on PC 1 and PC 30. The plan validated, the step completed, nothing said so.
   Fix: `find_neighbors` and `run_umap` refuse a two-element non-consecutive `dims` at
   validation and say how to write the range. After the fix the model wrote a valid range in
   6/6 plans (all graphs on 30 PCs).
2. **`stop_conditions` with a success criterion's polarity, 2 of 3 plans.** The evaluator fires
   when the check is TRUE; the model wrote "halt if the state is NOT X" as `equals state X`
   and "halt if the table does NOT exist" as `exists detest_id`. They fired on the step that
   worked. One round ended before the marker step ran. The prompt never said when a condition
   fires, and the checks have no negation. Fix: the instruction and the skill now state the
   polarity and the missing negation. **After: 1 of 6 plans still inverted** (plan 4, `exists
   detest_id` on the last step: all seven steps ran and the markers exist, but the round is
   reported `stopped_by_condition`, which also blocks the next round). Not fixed; see B44.

## Where the model's plan differs from the reference

| | reference | model plans (9) |
|---|---|---|
| steps | 7 | the same 7 in all nine; no step missing or added |
| parameters | nfeatures 2000 (scran), 50 PCs, 30 dims, resolution 0.8 | identical choices in all nine, except the `dims` shape above |
| `risks` | 2 | **0 in all nine** |
| `assumptions` | 3 | **0 in all nine** |
| stop conditions | none (the only failure worth halting on is not expressible) | 4 plans wrote some: 3 inverted or unevaluable, 1 inert |
| success criteria that test a result | 0 | 0 |

**The parameter agreement is not independent evidence.** I wrote the reference after reading
the first agent plans. What it does establish is that the model chose a conventional pipeline;
it cannot show the model would have found one a blind expert would not.

Machine-readable dimensions (spec M12-b):

- **D1 goal coverage**: both intents (cluster, markers) are covered by `find_clusters` and
  `run_de_test` in the reference and in all nine plans; `uncovered_silent` = 0.
- **D2 data fitness**: every plan validated against the object (after the dims gate: the three
  `before` plans that wrote `[1, 30]` are now refused, which in real use starts a repair round).
- **D3 stage progression**: single round; declared a skill-layer requirement (B18), not graded.
- **D4 unexplored**: **vacuous here.** pbmc3k's `data_support$unexplored` is empty, so there was
  nothing to adopt or decline. D4 was measured on the ambient fixture instead (B20/B21).

## Two things the comparison showed that are the engine's, not the model's

- **No plan, reference included, can write a success criterion that tests a result.** The
  output a step reports carries `state`, `reduction`, `active_graph`, `n_cells` and the like;
  `find_clusters` reports no cluster count and `run_de_test` no row count. Every criterion is
  therefore "a record exists". "At least two clusters" is the check a reader wants and nobody
  can write (B43).
- **Zero `risks`/`assumptions` across nine plans** is a plan-schema fact: the fields are
  optional, the instruction asks only for success criteria and stop conditions, and a model
  that is not asked leaves them empty. The reference fills them in; whether to require them is
  a product choice, not a defect.
