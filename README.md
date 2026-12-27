<!-- README.md is generated from README.Rmd. Please edit that file -->

# `sclet`: A State-Aware Single-Cell & Spatial Toolkit for SingleCellExperiment

[![License:
Artistic-2.0](https://img.shields.io/badge/license-Artistic--2.0-blue.svg)](https://cran.r-project.org/web/licenses/Artistic-2.0)
[![](https://img.shields.io/badge/devel%20version-1.3.1-blue.svg)](https://github.com/YuLab-SMU/sclet)
[![](https://img.shields.io/github/languages/code-size/YuLab-SMU/sclet.svg)](https://github.com/YuLab-SMU/sclet)
[![](https://img.shields.io/github/last-commit/YuLab-SMU/sclet.svg)](https://github.com/YuLab-SMU/sclet/commits/devel)
[![R-CMD-check](https://github.com/YuLab-SMU/sclet/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/YuLab-SMU/sclet/actions/workflows/R-CMD-check.yaml)

`sclet` is a single-cell and spatial analysis toolkit built around
`SingleCellExperiment`.

> **One object in, one object out.** You call a `Run*()` verb on an
> `SCE`; the returned `SCE` carries both the data and a record of what
> was done.

This page is a landing page: enough to get a result, and a map to the
next step. Concepts, mainline catalogs and internals are linked, not
pushed at you.

## First five minutes

Install once:

``` r
install.packages("remotes")
remotes::install_github("YuLab-SMU/sclet")
```

Then run this **as-is**. It needs no data file and no optional package:

``` r
library(sclet)
sce <- scuttle::mockSCE(ncells = 60, ngenes = 50)
sce <- RunBasicWorkflow(sce, n_features = 50, n_pcs = 5, verbose = FALSE)
Status(sce)
DimPlot(sce, reduction = "UMAP")
```

Your own 10X data works by replacing the second line with
`sce <- Read10X("filtered_feature_bc_matrix/")` and using
`n_features = 2000, n_pcs = 30`; that route plus DE/enrichment needs
four optional packages (`DropletUtils`, `presto`, `clusterProfiler`,
`org.Hs.eg.db`, installed under [Installation](#installation)).

### The short cheat sheet

The five verbs below cover the first session. Everything else is one
step away.

| You want to…                         | Call                                                                                               |
|--------------------------------------|----------------------------------------------------------------------------------------------------|
| run QC → clusters → UMAP in one call | `RunBasicWorkflow()`                                                                               |
| see what is on the object            | `Status(sce)`                                                                                      |
| ask what to do next                  | `Next(sce)` / `Doctor(sce)`; `sclet.ai::NextAI(sce, question = ...)` for an explicit model reading |
| get a result by task name            | `Result(sce, "de")`, `Result(sce)` lists tasks                                                     |
| draw the obvious plot                | `Plot(sce)`, `Plot(sce, what = "feature", features = ...)`                                         |
| check the recorded work              | `CheckAnalysis(sce)`                                                                               |

### Choose your path

Tell sclet what you want to do. It will name the first function and the
check that comes after.

| I want to…                          | First stop                                         |
|-------------------------------------|----------------------------------------------------|
| load 10X counts                     | `Read10X()`                                        |
| QC → clusters → UMAP                | `RunBasicWorkflow()`                               |
| find marker genes / test a contrast | `RunDEtest()` then `CheckNormalization()`          |
| do enrichment                       | `RunEnrichment()`                                  |
| correct batch effects               | `RunIntegration()`                                 |
| annotate cell types                 | `RunSingleR()` or `RunReferenceMapping()`          |
| infer trajectory / velocity / fate  | `RunSlingshot()`, `RunVelocity()`, `RunCellRank()` |
| study cell-cell communication       | `RunCCI()`                                         |
| find rare states or CNV             | `RunRareCellDetection()`, `RunCNVInference()`      |
| analyse spatial or multimodal data  | `RunSpatialWorkflow()`, `RunMultimodalWorkflow()`  |
| have AI drive one round             | see the agent path below                           |

The full index is `?sclet-recipes`. The tiered function map is
`?sclet-api`.

### Human or AI?

Two audiences, two short paths, one object:

- **Human** — `Status(sce)` → `Next(sce)` → `Result(sce, ...)` /
  `Plot(sce)` → `Run*()` → `CheckAnalysis(sce)`.
- **Agent** — tell your agent to run `sclet.ai::ai_instruction()`; its
  one line points to the shipped setup note for skills and MCP. Then use
  `next_steps` → `result_data` / `plot` → `run_action` (or `run_r`) →
  `check_analysis` → `report`. See `?sclet-ai-loop`.

For most users, the shortest safe path is:

1.  `Status(sce)` — what is already on the object?
2.  `Next(sce)` — what should I do now?
3.  `Plot(sce)` / `Result(sce, ...)` — look at the current state or a
    stored result.
4.  `Run*()` — do one analysis step.
5.  `CheckAnalysis(sce)` — did I record enough to trust and report it?

A fresh object gives a grouped brief, not a wall of checks:

``` text
sclet: 50 genes x 60 cells | assays: counts | plots: none
Design: not audited
Start here:
  - Run RunBasicWorkflow(sce)

Ready to run: none

Needs your input (5):
  - differential expression: No group identity is resolvable, and a marker test compares groups against each other; ...
  - functional enrichment: Enrichment is computed from a differential-expression marker table, and no completed de...

  ... and 3 more
Can wait: 7 optional mainlines (str(x) to list)
More: str(x) or ?sclet-api for the full map.
```

Use `Next(sce, max_recommendations = 20)` to print more, or
`str(Next(sce))` for every item and the full design audit.

### A safe path for the first run

Three habits keep a newcomer out of trouble:

1.  **Assign the result back**: `sce <- RunSomething(sce, ...)`. R does
    not modify your object in place.
2.  **Ask before running**: `check_*_readiness(sce)` names the missing
    assay, column, record or package; `Status(sce)` says what is already
    there.
3.  **Check after running**: `CheckAnalysis(sce)` prints a short review
    of what was recorded and what still lacks parameters or a reference.

You can keep the object you started with. A mistaken call costs one
line, not the dataset. Long steps (Python environment builds, SuperCell,
Milo, inferCNV) print short `sclet:` progress lines; set
`options(sclet.quiet_progress = TRUE)` to silence them.

## Going further with your own data

``` r
sce[["percent.mt"]] <- PercentageFeatureSet(sce, "^MT-")
sce <- subset_feature(sce, mincell = 3, peek = FALSE)
clusters <- levels(Idents(sce))
sce <- RunDEtest(sce, ident.1 = clusters[[1L]], ident.2 = clusters[[2L]])
Result(sce, "de")$artifacts$result
sce <- RunEnrichment(sce, id = "detest", keyType = "SYMBOL", ont = "BP")
EnrichmentPlot(sce, showCategory = 5)
```

Anything that needs a class the object does not yet record tells you
what is missing rather than guessing — `check_de_readiness()`,
`check_enrichment_readiness()`, `check_fate_readiness()` and eleven more
cover every analysis stage.

### Argument names (when you start writing mainline verbs)

The argument vocabulary is being unified: write `assay`, `group_by`,
`n_features`, `n_pcs`, `name` for an output record and `<type>_id` for
an input record; a legacy spelling still works but warns once per
session. On verbs that have not been bridged yet, follow the function’s
own formals.

| Concept             | Prefer                | Still seen in                                                                                                                       |
|---------------------|-----------------------|-------------------------------------------------------------------------------------------------------------------------------------|
| grouping column     | `group_by`            | `group` (`RunDEtest`, `RunSlingshot`), `batch` (`RunIntegration`), `condition_col`/`sample_col` (`RunMilo`, `CompareCommunication`) |
| assay / layer       | `assay`               | `layer` or `exprs_values` (`RunPCA`), legacy `assay.type`/`assay_use` on some verbs                                                 |
| output record       | `name`                | bare `id` in older getters                                                                                                          |
| input record        | `<type>_id`           | bare `id` in older getters and plots                                                                                                |
| feature / PC counts | `n_features`, `n_pcs` | `nfeatures`, `ncomponents`, `n_components` (deprecated aliases warn)                                                                |

### The words sclet uses

| Word           | Meaning for a newcomer                                                                                                                                                                        |
|----------------|-----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------|
| `SCE`          | `SingleCellExperiment`: the object that carries your counts and every analysis result.                                                                                                        |
| assay / layer  | A named expression matrix on the SCE (`counts`, `logcounts`, `scaled`). “Layer” is the older word for the same idea.                                                                          |
| reduction      | A coordinate matrix for plotting or neighbours, e.g. `PCA` or `UMAP`.                                                                                                                         |
| graph          | The cell-neighbour graph used by clustering; sclet names it `knn_graph`.                                                                                                                      |
| identity       | The cluster labels are read with `Idents(sce)` (a factor; use `levels(Idents(sce))` for group names). `ActiveIdent(sce)` is the *source* of the identity, e.g. `"colLabels"`, not the labels. |
| state record   | A structured log entry on the SCE: which function ran, with which parameters.                                                                                                                 |
| artifact       | A result object inside a state record; the marker table is `Result(sce, "de")$artifacts$result`.                                                                                              |
| ledger         | `GetAnalysisLedger(sce)`: the bounded view of records, capabilities and evidence an agent can read.                                                                                           |
| readiness gate | A `check_*_readiness()` call that names the assay, column or package still missing.                                                                                                           |
| claim level    | How strongly a finding may be worded (`observed` … `hypothesis`), derived from evidence, not confidence.                                                                                      |

## Analysis Mainlines

The package is organized around 13 user-facing mainlines, each answering
a concrete question in a single-cell or spatial project.

1.  **Data ingress & interoperability** — `Read10X()`, `ReadH5AD()`,
    `WriteH5AD()`, `as.SCE()`, `as.Seurat()`. Move between `SCE`,
    `Seurat`, and `AnnData` without losing the object story.
2.  **Core single-cell workflow** — `QCMetrics()`, `NormalizeData()`,
    `FindVariableFeatures()`, `RunPCA()`, `FindNeighbors()`,
    `FindClusters()`, `RunUMAP()`. QC through clustering in one coherent
    pipeline. `RunBasicWorkflow()` chains the whole route, and its
    `steps` argument runs any subset of it. (`RunStandardPipeline()` is
    the older spelling of the same seven steps: still working, marked
    deprecated.)
3.  **Quality control & data cleaning** — `RunDoubletFinder()`,
    `RunDecontX()`, `RunImputation()`. Remove doublets (scDblFinder),
    strip ambient RNA (DecontX), and fill dropouts with zero-preserving
    imputation (ALRA) before the results travel downstream.
4.  **Integration & batch correction** —
    `RunIntegration(method = c("fastMNN", "Harmony", "scVI"))`, plus
    `RunIntegrationRoutes()` to run several strategies and compare them
    on a uniform metric contract instead of eyeballing two UMAPs.
5.  **Cell identity & reference mapping** — `RunReferenceMapping()`,
    `RunSingleR()`, `RunKNNPredict()`, `RunSymphonyMapping()`. Annotate
    cells through multiple backends with confidence inspection.
6.  **Cell fate & dynamic processes** — `RunDiffusionMap()`,
    `RunSlingshot()`, `RunVelocity()`, `RunCellRank()`, `RunRegVelo()`,
    `RunCellFate()`. Trajectory, RNA velocity, and fate probability in
    one dynamics route.
7.  **Program, regulon & mechanistic interpretation** —
    `RunGeneSetScoring(method = c("UCell", "AUCell", "GSVA"))`,
    `RunGRN()`, `RunSCENIC()`, `RunKEGG()`. From gene-set scoring to
    full regulon activity networks.
8.  **Differential analysis & functional interpretation** —
    `RunDEtest()`, `FindMarkers_pseudobulk()`, `RunEnrichment()`. Marker
    discovery, pseudobulk testing, and enrichment in one chain.
9.  **Cell-cell communication & microenvironment** —
    `RunCCI(method = c("CellChat", "CellPhoneDB", "NicheNet"))`.
    Ligand-receptor signaling with multiple backend adapters.
10. **State priority & perturbation sensitivity** —
    `RunPerturbationPriority()`,
    `RunRareCellDetection(method = "density")`. Prioritize
    perturbation-sensitive (Augur) or rare cell states with SCE-native
    algorithms.
11. **Malignant & CNV inference** — `RunCNVInference()`,
    `ClassifyMalignantEpithelium()`, `CallMalignantCells()`,
    `FindMalignantSeedGenes()`. Infer copy-number profiles from
    expression with inferCNV, then call malignant cells through an
    explicit four-state decision rather than a single threshold.
12. **Spatial context & niche analysis** — `RunSpatialDeconvolution()`,
    `RunSpatialColocalization()`, `RunSpatialNiche()`. Spatial
    deconvolution (cell2location), colocalization (SVP GLOBALBV), and
    niche detection (SVP LISA).
13. **Multimodal expansion** — `RunMultimodalWorkflow()`. Currently the
    object contract for ADT / ATAC / multiome (detect the modality,
    register a typed state record); modality-specific analysis is not
    implemented yet, as the book chapter states.

The `Run<Mainline>Workflow()` shells sequence the modules of one
mainline and record the result as a single journey:
`RunBasicWorkflow()`, `RunReferenceWorkflow()`,
`RunTrajectoryWorkflow()`, `RunProgramWorkflow()`,
`RunSpatialWorkflow()`, `RunStatePriorityWorkflow()`,
`RunMultimodalWorkflow()`.

Before starting a mainline, run its readiness gate:
`check_de_readiness()`, `check_integration_readiness()`,
`check_spatial_readiness()`, `check_cnv_readiness()` and the other
`check_*_readiness()` functions answer “what is missing” with the exact
assay, column, record or package, instead of letting a deep call fail.
`Status(sce)` tells you what the object already has.

## The State Contract, and how to read it

This section is for when you want to know *where a result lives* and how
an agent reads the object. You do not need it for the first session.

Results live in a record’s `artifacts`, not in ad hoc slots —
`Result(sce, "de")$artifacts$result` is the marker table,
`get_enrichment(sce)$artifacts$result` the enrichment result. `sclet`
deliberately keeps two views of the same analysis:

- **Human view** — what the console prints. `Status()`, `Next()`,
  `Result()`, `Plot()` and `CheckAnalysis()` are the preferred first
  doors: short, plain-language, and explicit about the next action.
- **Machine view** — the structure behind that summary. Use `str(x)` for
  any printed result, `GetAnalysisLedger(sce)` for the bounded
  agent-facing ledger, and the `*_data` MCP tools for JSON without prose
  rounding or clipping.

A result that is easy to read is never a result that lost information.

`Status()` gives the one-screen summary. Everything below it is a paired
accessor: `has_*()` answers whether a result exists, `get_*()` returns
it.

``` r
Status(sce)                    # active assay/layer/reduction/graph/ident, analyses present, command count
get_analysis_context(sce)      # the full provenance DAG
has_integration(sce)           # TRUE/FALSE guard, one per analysis type
get_integration(sce)           # the recorded run, with its parameters and artifacts

ActiveIdent(sce)               # current clustering identity
PipelineSummary(sce)           # human-readable log of every command, in order
CommandLog(sce)                # the same log as a data.frame
GetAnalysisLedger(sce)         # bounded AI context: fingerprint, dataset, analyses, capabilities, ...
```

**Start here:** `help("sclet-ai-entry-points", package = "sclet.ai")` is
the triage table for which AI call fits your question, and
`sclet.ai::AnalysisGraph()` reads a finished round back as a graph. For
a first runnable tour see the [Start
Here](https://yulab-smu.top/sclet#start-here) chapter, or
`vignette("getting-started", package = "sclet")` if you installed with
`build_vignettes = TRUE`; the full set of chapters is in the [online
book](https://yulab-smu.top/sclet).

## AI layer

The recorded state is what makes an analysis plan verifiable, and the
optional `sclet.ai` package builds an AI layer on top of it:

- `sclet.ai::scletAI()` — the one call: describe what you want, approve
  the plan, the analysis runs.
- `sclet.ai::RunAIAnalysis()` — the same engine with its switches
  exposed.
- `sclet.ai::AskAI()` — a read-only question about the object, nothing
  executes.
- `sclet.ai::AnalysisGraph()` — read a finished round back as a graph.
- `sclet.ai::AIPlanAnalysis()` — ask a model for a step-wise plan
  against the object’s state; it does not execute.
- `sclet.ai::RunAIPlan()` — validate and execute a plan you wrote
  yourself, in one call.
- `sclet.ai::ValidateAIPlan()` — check every step against the outputs
  that earlier steps declare, not only against the object as it stands.
- `sclet.ai::ExecuteAIPlan()` — run the plan against the execution
  registry, recording each result as an evidence node.
- `sclet.ai::RenderAIReport()` — render a report from the ledger and
  re-check it; a claim that the evidence cannot support is reported as
  such rather than printed as a finding.
- `check_claim_ceiling()` (in `sclet`) — ask how strong a claim the
  recorded evidence permits, without recording anything.
- `sclet.ai::AIStatus()`, `sclet.ai::GetAIProfile()`,
  `sclet.ai::AISkills()` — inspect coverage, the object profile the
  planner sees, and the domain knowledge injected into planning.

To use it, install `sclet.ai` and `aisdk`, then set a provider key:

``` r
remotes::install_github("YuLab-SMU/sclet.ai")
install.packages("aisdk")
# then in ~/.Renviron (restart R afterwards):
#   OPENAI_API_KEY=...
```

Then describe what you want in one call:

``` r
sclet.ai::scletAI(sce, "cluster the cells and find markers")
```

`sclet.ai::scletAI()` prints the proposed plan and asks for approval in
an interactive session.

If you already use an IDE agent, the same engine is available over MCP
instead. Install `aisdk.mcp` from GitHub (`YuLab-SMU/aisdk.mcp`, version
\>= 0.1.4), then:

``` r
sclet.ai::WriteAISkills(".sclet/skills")
sclet.ai::WriteAIAgentInstructions(".")
# Register this command with your MCP client:
#   Rscript -e 'sclet.ai::ServeMCP()'
```

**What to tell the agent, and what to check.** Give it a goal in your
own words (“cluster these cells and tell me what each group is”) plus
the path to a saved `.rds`, and ask it to show the plan before
executing. Expect it to inspect the object, read its skills, propose an
action list, and sometimes refuse a step with a named reason. Before
trusting the result, check three things yourself: the plan’s steps and
parameters, `CheckAnalysis(sce)` for missing provenance, and the
report’s Verification and Claim ceiling sections. The agent records code
and parameters; it does not decide what your experiment means.

The layer is inert unless used: no model is called during normal
analysis, and `aisdk` is a `Suggests` dependency, not a `Depends`.

Python-backed analyses run through `pywork` (the sole Python engine),
which manages the pinned environments declared in `inst/env/*.lock`. Build an
environment on first use with `sclet_env_path("<envname>", create = TRUE)`
or let the first analysis do it. The former `sclet.backends` package is no
longer needed.

## Documentation

Start with the short indexes, then go deeper only where needed:

- `?sclet-recipes` — goal → first function → readiness check → result
  accessor.
- `sclet.ai::ai_instruction()` — the one command to give an external
  agent.
- `?sclet-ai-loop` — the five-tool agent path and its evidence rule.
- `?sclet-api` — the tiered function map.
- `?sclet-internals` — concepts such as state records, ledger and claim
  levels.
- `vignette("getting-started", package = "sclet")` — a data-free
  runnable tour, when the package was installed with
  `build_vignettes = TRUE`.

The [online book](https://yulab-smu.top/sclet) opens with a task-first
[Start Here](https://yulab-smu.top/sclet#start-here) chapter and then
covers the mainlines in five parts:

- **Part I — How sclet Thinks** (4 chapters): the three ways in, the
  two-command AI tour, the state contract and provenance-aware
  automation.
- **Part II — From Data to Discovery** (11 chapters): the analysis
  mainlines in project order. QC, doublet/ambient cleanup and imputation
  share the core workflow chapter rather than having one of their own.
- **Part III — The Judgment Layer** (3 chapters): the judgment ledger,
  checks and refusals — does the data support this sentence? Claim
  levels close the AI part instead.
- **Part IV — AI-Assisted Analysis** (5 chapters): foundations, driving
  sclet from an external agent, the in-package AI entry points, evidence
  governance, and the claim-level chapter.
- **Part V — Specialized Techniques** (7 chapters, plus a references
  appendix): visualization, metacells (SuperCell), differential
  abundance (Milo, including sample-level embedding and trajectories),
  phenotype association (scPAS), interactive exploration (iSEE), spatial
  variance (SVP), and copy-number evidence for malignant cells.

Malignant/CNV inference now has a [book
chapter](https://yulab-smu.top/sclet#cnv-malignancy) as well as the
reference manual (`?RunCNVInference`, `?CallMalignantCells`,
`?ClassifyMalignantEpithelium`). Multimodal support currently supplies
the object contract and typed state records, not modality-specific
analysis; the [book
chapter](https://yulab-smu.top/sclet#multimodal-expansion) says exactly
what is and is not there.

The book is rendered on the maintainer’s machine, not by CI: the full
render executes the mainline code chunks against real data and the
Python environments, so it acts as both a tutorial and a regression
suite, and every render writes a record of how many chunks each chapter
ran. Pre-prepared demo data (PBMC, Hermann spermatogenesis, DLPFC
Visium, SCENIC references) is built from Bioconductor data packages by
the scripts in `bookdown/data-raw/`. sclet is distributed on GitHub; its
release gate is a local `make release-check` (full `R CMD check`, the
whole test suite and the full book render), and the GitHub check
workflow is run by hand.

## :writing_hand: Authors

Guangchuang YU, Kaijia HUANG, Nan HE, Ming LI, Junrui LI

School of Basic Medical Sciences, Southern Medical University

<https://yulab-smu.top>

## :arrow_double_down: Installation

Get the development version from github:

``` r
## install.packages("pak")
pak::pkg_install("YuLab-SMU/sclet")
```

`pak` resolves CRAN, Bioconductor and the GitHub sources listed in
`Remotes` together, and tells you which system libraries a build needs.
A clean install pulls on the order of 150 packages, most of which are
compiled from source when your repository serves sources only; pointing
`options(repos = )` at a binary repository (for example Posit Package
Manager’s Linux binaries) turns most of those into downloads. Without
`pak`, `remotes::install_github("YuLab-SMU/sclet")` works too, provided
Bioconductor repositories are configured
(`options(repos = BiocManager::repositories())`) — `remotes` looks for
dependencies only in `getOption("repos")`.

The `getting-started` vignette ships with the source but is not built by
this command. To install it as well:

``` r
pak::pkg_install("YuLab-SMU/sclet", build_vignettes = TRUE)
```

which needs `knitr`, `rmarkdown` and pandoc; the same tour is in the
[online book](https://yulab-smu.top/sclet#start-here) either way.

`sclet` declares a large set of packages in `Suggests` (see
`DESCRIPTION`) and 1 in `Enhances`, so the analysis verbs that wrap them
are opt-in: `RunGeneSetScoring()` needs `UCell`/`AUCell`/`GSVA`,
`RunPerturbationPriority()` needs `Augur`, `RunPhenotypeAssociation()`
needs `scPAS`, `RunMilo()` needs `miloR`, and so on. Each one stops with
a `Please install ...` message naming the package it needs, so nothing
fails silently. `sclet_backends()` lists them with the source they come
from, and `sclet_install_backend()` installs one — nothing is installed
while an analysis runs:

``` r
sclet_backends()                       # what is optional, and where it comes from
sclet_install_backend("miloR")         # CRAN/Bioconductor
sclet_install_backend("CellChat")      # GitHub-only packages work the same way
```

For a batch, `BiocManager::install()` still works for the
CRAN/Bioconductor ones:

``` r
BiocManager::install(c("scDblFinder", "miloR", "SingleR", "slingshot", "infercnv",
                       "DropletUtils", "presto", "clusterProfiler", "org.Hs.eg.db"))
```

## :book: Vignette

For more details, please refer to the online documents:

- Installed vignette (with `build_vignettes = TRUE`):
  `vignette("getting-started", package = "sclet")`
- [online book](https://yulab-smu.top/sclet)
