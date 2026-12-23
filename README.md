# RNAseq-Templates

![Smoke Test](https://github.com/yelu61/RNAseq-Templates/actions/workflows/smoke-test.yml/badge.svg)
![Version](https://img.shields.io/badge/version-0.11.1-blue)

Bulk RNA-seq **downstream** analysis templates, with a shared General workflow
for notebook and command-line execution (`RNAseq_lib/`).

The development workflow supports [locked General runs and categorical
interactions](references/PRODUCTION_GENERAL.md) from either a paired-end
handoff or independent raw counts. The guide covers paired changes, contrast
direction, the omnibus LRT, local delivery and the synthetic cross-repository test.

For [human-in-mouse xenografts](references/XENOGRAFT.md), run two matched
General analyses and an optional cross-species comparison. Both the paired
FASTQ handoff and separate vendor counts are supported in development.

> **Release status:** the released `v0.11.x` baseline is feature-frozen. It accepts bug,
> security, compatibility, database-adaptation, test, and documentation fixes;
> new analysis modules are deferred to a future development line.
> The `v0.11.1` maintenance update corrects WGCNA hub exports, TME species/ssGSEA
> routing, GSEA result quality and run provenance. The
> [freeze audit](references/FREEZE_AUDIT.md) distinguishes validated paths from
> project-specific scientific review and environment restoration still required.
> Current development also includes the unreleased General workflow and
> two-skill integration described in the [workflow contract](references/GENERAL_WORKFLOW.md)
> and [validation record](references/validation/2026-09-07-workflow/README.md).
> The unreleased [2026-09-17 scientific repairs](references/SCIENTIFIC_REPAIR_2026-09-17.md)
> correct reference identity, sample/model alignment, statistical summaries and
> report attribution. The record separates regression results from statistical
> calibration, including observed limits of nominal FDR in small simulations.

Start from a count or TPM matrix and get reproducible, publication-oriented
results. In real projects, let `bulk-rnaseq-analysis` inspect the data and
research design, select the workflow, then adapt a project configuration. Use
`RNAseq_General.ipynb` for interactive, stage-by-stage analysis or the CLI for
batch execution; both call one General implementation. Reusable validation,
DEG thresholding, enrichment, plotting and delivery code stays in the backend.

> **Scope:** downstream analysis from expression matrices. Upstream steps
> (FASTQ QC, alignment, quantification, MultiQC) belong to the separate
> Upstream-Pipelines project. General accepts an optional verified
> [bulk-rnaseq-handoff/v1](templates/General/README.md#general-handoff)
> from the paired-end HISAT2/featureCounts workflow.

Use the [captured R environment](environment/README.md) for version provenance
and the [scientific benchmark](tests/benchmark/README.md) for repeatable numeric
checks. Neither a passing software test nor a successful run certifies a real
project's design, biological conclusions or nominal error-rate calibration.

## 🔄 How it works

```mermaid
flowchart TB
    accTitle: RNAseq-Templates Workflow
    accDescr: Counts or normalized expression and metadata are routed by research question into standard differential expression, specialized local analysis, or public-cohort analysis. Shared helpers support every path, which produces one reproducible result bundle.

    data["1 · Input<br/>counts · TPM/VST · metadata"]
    router{{"2 · Choose by question"}}

    standard["Standard DEG<br/>General · limma-voom"]
    specialized["Specialized analysis<br/>TimeCourse · TME · WGCNA"]
    public["Public cohorts<br/>TCGA · GEO"]

    engine[["3 · Run selected template<br/>RNAseq_lib shared helpers"]]
    output["4 · Result bundle<br/>tables · PDF figures · optional HTML report"]

    data --> router
    router --> standard & specialized & public
    standard & specialized & public --> engine
    engine --> output

    classDef input fill:#eff6ff,stroke:#3b82f6,stroke-width:1.8px,color:#1e3a5f
    classDef decision fill:#fff7ed,stroke:#f97316,stroke-width:2.2px,color:#7c2d12
    classDef path fill:#f5f3ff,stroke:#8b5cf6,stroke-width:1.6px,color:#3b0764
    classDef helper fill:#ecfeff,stroke:#0891b2,stroke-width:1.8px,color:#164e63
    classDef result fill:#ecfdf5,stroke:#10b981,stroke-width:2.2px,color:#14532d

    class data input
    class router decision
    class standard,specialized,public path
    class engine helper
    class output result
```

Templates support **human or mouse where biologically applicable** (TCGA cohorts
are human) and ship bundled-data demos under `examples/`. General records
requested network/reference failures explicitly. For offline work, provide a
frozen reference or explicitly disable the corresponding analysis; IOBR
integration needs network access or the relevant local reference cache.

## 🤖 Codex / Claude Code Skill

The reusable
[`bulk-rnaseq-analysis`](https://github.com/yelu61/agent-ready-research-skills/tree/main/skills/bulk-rnaseq-analysis)
Skill is maintained in the public
[`agent-ready-research-skills`](https://github.com/yelu61/agent-ready-research-skills)
collection. It acts as the single agent entry point for bulk RNA-seq
downstream analysis, inspects the data source and requested analysis, and
routes work to:

- **Upstream-Pipelines** via the separate `bulk-rnaseq-upstream` skill for
  paired-end bulk FASTQ. Stop after the requested upstream work or verify
  the [handoff](references/GENERAL_WORKFLOW.md#bulk-rnaseq-handoff-v1)
  before General analysis.
- **RNAseq-Templates** for generic local/GEO matrix workflows.
- **[TCGA](https://github.com/yelu61/TCGA)** for TCGA/TARGET/GTEx,
  pan-cancer, mutation, multi-omics, prognostic, and external-validation tasks.

Invoke it in Codex or Claude Code:

```text
Use $bulk-rnaseq-analysis to inspect these counts and metadata,
choose the correct workflow, and run a reproducible DEG + enrichment analysis.
```

Install or link the Skill from its canonical collection directory. The Skill
bridges this repository and TCGA through explicit backend contracts; it does
not copy or merge either analysis implementation.

## 🧭 Which template should I use?

| I want to... | Use this template | Input | Key outputs |
| --- | --- | --- | --- |
| Standard DE across 2+ groups | `RNAseq_General.ipynb` for interactive execution; General CLI for batch execution of the same stages | raw counts or a saved General workflow | multi-threshold DEG, ORA/GSEA/GSVA, QC, portable results |
| Prefer limma-voom / batch covariate | Limma_Voom CLI runner; notebook for exploration | raw counts | voom DEG, volcano, GO ORA |
| Analyze a time series / repeated measures | TimeCourse CLI runner; notebook for exploration | VST matrix + optional raw counts | Mfuzz clusters, time-point DEG |
| Quantify immune / stromal infiltration | TME CLI runner; notebook for exploration | counts + gene lengths (TPM internal) | IOBR/ESTIMATE/ssGSEA scores, heatmaps |
| Find co-expression modules | WGCNA CLI runner; notebook for exploration | VST/rlog/log2(TPM+1) | modules, module-trait cor, hub genes |
| Mine TCGA / GEO public data | TCGA_GEO CLI runner; notebook for exploration | TCGA/GEO download or local matrix | Tumor-vs-Normal DEG, KM/Cox survival |

See [references/TEMPLATE_SELECTION.md](references/TEMPLATE_SELECTION.md) for a
decision flow and workflow combinations. **General** is the standard counts
workflow; notebook and CLI can both produce formal runs. General exports
`vsd_matrix.csv` / `colData.csv` for WGCNA and TimeCourse. Its shared stage,
derivative and delivery contract is documented in
[GENERAL_WORKFLOW.md](references/GENERAL_WORKFLOW.md); the five topic workflows
retain their existing execution interfaces.

> ⚠️ **Input contract:** TME deconvolution requires TPM (computed internally from raw counts + gene lengths). It **rejects VST/rlog**, which cannot be inverted to TPM.

## Quick Start (No Programming Experience Needed)

1. Install **R** and **RStudio** ([instructions in GETTING_STARTED.md](GETTING_STARTED.md)).
2. Install all analysis dependencies:
   ```r
   Rscript install_dependencies.R
   ```
3. Validate the installation with the smoke test:
   ```r
   Rscript examples/run_demo_smoke_test.R
   ```
   The smoke test runs the six template demos on bundled or regenerated data.
   Enrichment results are data-dependent; inspect the General stage and job
   records to distinguish empty outputs, disabled modules and actual failures.
4. Open the General notebook and set its project configuration, run directory
   and backend library path:
   ```
   notebooks/RNAseq_General.ipynb
   ```
5. Execute its cells in order, inspecting QC and intermediate results.
6. Check `workflow_status.csv` and the generated `1-DEG/`, `2-GSEA/`, and
   `3-Visualization/` folders, then export the portable delivery.

For a step-by-step guide, see [GETTING_STARTED.md](GETTING_STARTED.md).

<details>
<summary>📁 Repository layout</summary>

```text
notebooks/
  RNAseq_General.ipynb                  # standard DESeq2 DE (start here)
  RNAseq_General_RunReview.R/.ipynb     # optional review notebook + paired Jupytext source
  RNAseq_limma_voom_Template.ipynb      # limma-voom alternative
  RNAseq_TimeCourse_Template.ipynb      # Mfuzz time-series clustering
  RNAseq_TME_Deconvolution_Template.ipynb  # immune/stromal deconvolution
  RNAseq_WGCNA_Template.ipynb           # co-expression network
  RNAseq_TCGA_GEO_Template.ipynb        # TCGA/GEO mining + survival
RNAseq_lib/                # shared R helpers and General workflow engine
  io_utils.R  deg_utils.R  enrichment_utils.R  plot_utils.R
  tme_utils.R  tcga_utils.R  limma_voom_utils.R  timecourse_utils.R
  survival_utils.R  batch_utils.R  design_utils.R  geo_utils.R
  data_utils.R  report_utils.R  narrative_utils.R  run_utils.R
  general_workflow.R  delivery_utils.R
templates/                 # one CLI runner trio per template
  General/  Limma_Voom/  WGCNA/  TME/  TimeCourse/  TCGA_GEO/
    config.R                 #   edit per-project parameters
    run_analysis.R           #   Rscript entry point (same as notebook)
    visualize_results.R      #   General: derived downstream stages from saved state
  General/pipeline.R         #   shared General stage implementation
tools/notebook_to_runner.R   # notebook param cell -> config.R + runner draft
tools/build_run_registry.R   # per-run manifests -> project RUN_REGISTRY.csv
tools/render_report.R        # re-render + validate a completed run report
tools/export_results.R       # portable module delivery; optional derivative overlay
reports/analysis_report.qmd  # unified HTML report template
examples/
  run_demo_smoke_test.R    # runs every demo and validates outputs
  demo_data/               # shared demo counts + metadata
  demo_RNAseq_*/           # one bundled-data demo per template
references/                # parameters, function catalogue, template selection,
                           # report/visual/output-layout contracts and troubleshooting
GETTING_STARTED.md         # zero-programming-experience guide (Chinese)
ROADMAP.md  CHANGELOG.md  install_dependencies.R
```

All six `demo_RNAseq_*` demos are exercised by the CI smoke test on every push.

</details>

## Recommended Usage

> For General, use the shared
> [workflow contract](references/GENERAL_WORKFLOW.md) for execution, saved-state
> reuse and delivery. Project-wide registration and scientific review remain
> part of the [project lifecycle](BEST_PRACTICES.md).

### Option A — command line (reproducible / batch)

For running a pipeline without opening a notebook (scheduling, batch across
many projects, headless servers), use the script runner. **Every template —
General and all five topic templates — ships a `config.R` + `run_analysis.R` +
`visualize_results.R` trio under `templates/`.**

Keep the backend at a recorded commit, copy only `config.R` into the analysis
project, and invoke the central General runner with an explicit fresh output:

```bash
export RNASEQ_LIB_DIR="/path/to/pinned/RNAseq-Templates/RNAseq_lib"
Rscript /path/to/pinned/RNAseq-Templates/templates/General/run_analysis.R \
  /path/to/project/workflows/bulk-rnaseq/config/config.R \
  /path/to/project/analysis/runs/primary
```

Swap `General` for `Limma_Voom`, `WGCNA`, `TME`, `TimeCourse`, or `TCGA_GEO` to
run that pipeline instead, following its documented output arguments; each `run_analysis.R` shares the same bootstrap,
numbered `0-Config/1-DEG/...` output layout, config snapshot, session record and
run manifest. General notebook cells and CLI use the same 14-stage engine, so
changing the interface does not select a different statistical implementation.

General accepts `run_analysis.R CONFIG [RUN_DIR]`. Input/reference paths in its
configuration resolve against `RUN_DIR`; absolute paths are recommended. The
invocation directory remains the output default only when `RUN_DIR` is omitted.
Topic runners retain their own `OUTDIR` behavior. Never write project outputs
into the shared backend or notebook source directory.

`run_analysis.R` also supports optional TME deconvolution (`RUN_TME`, output to
`4-TME/`) and caches `gseaResult` objects to `2-GSEA/gsea_results.rds`. After a
run, the central `visualize_results.R RUN_DIR OUT_DIR OVERRIDES.R` invokes a
saved-state derivative. Threshold changes recalculate their dependent DEG/ORA
outputs; selected-gene changes recalculate selected-gene analysis. The fitted
model is reused. See [templates/General/README.md](templates/General/README.md).

Every completed production run writes `run_manifest.csv`, `run_inputs.csv` and
`run_runtime.csv`: primary/auxiliary/reference checksums, loaded package and R
versions, analysis/backend signatures, git revision/dirty state, lifecycle role,
parent run and retention class. Runners reject existing native output artifacts
before writing a new config snapshot. After running one or more
bundles, rebuild the non-destructive registry:

```bash
Rscript /path/to/backend/tools/build_run_registry.R /path/to/project/analysis/runs
```

`RUN_REGISTRY.csv` marks candidate duplicates through `duplicate_of`; it recommends
review but never deletes an output automatically. Only schema-v2 runs with
complete declared input/reference checksums and matching analysis, code and
runtime signatures are eligible. Uncaptured online references (including KEGG),
missing checksums and older manifests are ineligible. This remains a review
hint, not proof of identical results or permission to delete a run.

The legacy notebook converter can help draft a separate, new pipeline:

```bash
Rscript tools/notebook_to_runner.R path/to/custom_notebook.ipynb out_dir --topic Custom
```

It extracts a parameter cell and creates a runner draft requiring manual review.
Do not use it to duplicate the shared General implementation or to certify a
notebook run as formal.

After execution acceptance, export all saved standard tables and figures into
a module-oriented delivery, then review the scientific interpretation:

```bash
Rscript /path/to/backend/tools/export_results.R \
  /path/to/project/analysis/runs/primary /path/to/project/results
```

`results/README.html` links physical files under `01_qc/`, `02_degs/`, `03_ORA/`,
`04_GSEA/` and `05_custom_genes/`; tables and figures share threshold names.
`MANIFEST.tsv` records their sources and checksums. The complete folder can be
shared independently of `analysis/runs/`. A third argument composes an explicit
derivative with its parent, removing stale outputs from recomputed stages.
The destination may be absent, empty, or contain only a regular scaffolded
`README.md`, which is preserved verbatim; other populated destinations are
refused.

The module layout is a default, not a panel or manuscript structure. Use
`describe_results(run_dir, derivative_dir = NULL)` from `delivery_utils.R` to
inspect the effective saved artifacts without writing. An optional `--layout
layout.tsv` maps `source_run_id`, `source_path`, `path` to freely named delivery
locations; unspecified files retain their default locations and provenance is
preserved. It does not rerun analyses or change the set of exported thresholds.

For ongoing projects, use the shared registry and explicit result selection to
update the current `results/`, retain a rollback, and freeze milestone releases.
The two backends keep their own native bundles; the bulk skill adapts their
metadata and the project manager owns current-result operations. See
[result lifecycle and backend boundaries](references/RESULTS_LIFECYCLE.md).

### Option B — notebook (primary interactive interface)

Use `RNAseq_General.ipynb` to execute and inspect the shared stages in order.
Set `CONFIG_FILE`, `RUN_DIR` and `LIB_DIR` to the project configuration, explicit
output directory and pinned backend. Keep configurations in the project and
helper implementations in the backend; no copied helper library or generated
runner is needed. The core API is:

```r
source(file.path(lib_dir, "general_workflow.R"))
wf <- create_general_workflow(config_file, run_dir, lib_dir)
run_general_stage(wf, "input")
run_general_stage(wf, "qc")
run_general_workflow(wf)  # complete remaining stages
```

`RNAseq_General_RunReview` is an optional compatibility/review tool, not a
required second notebook. Formal notebook runs and CLI runs use the same
configuration snapshot, execution-status gate and portable exporter.
Its `.R` file is the notebook's paired Jupytext source for review and tests;
see [notebook file roles](notebooks/README.md).

Before running, set and print an explicit output root. Do not execute with
`notebooks/` as the working/output directory: relative paths such as `1-DEG/`
otherwise create hundreds of native outputs beside the notebook.

The general notebook writes analysis outputs to:

```text
1-DEG/
2-GSEA/
3-Visualization/
Analysis_summary.txt
sessionInfo.txt
workflow_state.rds
workflow_status.csv
```

All major visualizations are saved as editable PDF files under `3-Visualization/`.
Selected manuscript-facing plots can additionally be exported as SVG/TIFF with
`save_plot_bundle()`. Final-size typography, label placement, and QA rules are
defined in [Publication Figure Standard](references/VISUALIZATION_STYLE_GUIDE.md).
Threshold-specific ORA figures are written to `3-Visualization/<threshold>/`.
GSEA outputs have explicit roles:

```text
3-Visualization/GSEA/overview/        dotplot, NES and ridge summaries
3-Visualization/GSEA/theme_maps/      theme-level exploratory maps
3-Visualization/GSEA/running_curves/  one explicitly selected term per PDF
3-Visualization/SingleGene/           one sample-level expression plot per selected gene
```

`RNAseq_General.ipynb` also exports reusable intermediate files for analyses that require variance-stabilized expression:

```text
1-DEG/vsd_matrix.csv
1-DEG/colData.csv
```

WGCNA and time-course clustering can use the exported VST matrix. TME deconvolution does **not** use VST as TPM: it defaults to the original raw counts plus gene lengths and computes TPM internally. VST/rlog cannot be inverted to TPM.

## General Bulk RNA-seq Workflow

`RNAseq_General.ipynb` includes:

- raw count loading and validation
- protein-coding filtering when annotation is available
- stable feature-ID modelling with separate gene-symbol annotation and post-model display collapse
- low-count filtering based on the smallest group size
- DESeq2 differential expression with `lfcShrink(type = "ashr")`
- full all-gene DESeq2 result tables preserving raw and shrunken log2FC
- multi-threshold DEG outputs with `THRESHOLD_GRID`
- PCA and sample distance QC
- optional batch-effect PCA diagnostics and variance-explained summary
- optional paired/repeated-measures design support
- volcano plots and annotated DEG heatmaps
- key-gene and custom gene-set heatmaps
- legacy GO/KEGG or registry-driven GO/Reactome/KEGG/Hallmark ORA with explicit eligible-feature background, complete threshold/direction status, and summary plots
- multi-collection GSEA from full ranked gene lists, including dotplot, journal-style
  NES barplot, ridgeplot, and explicitly selected single-term running curves
- GSVA for custom gene sets with heatmap, combined boxplot, and per-signature violin/box/jitter PDFs
- single-gene expression plots with mean bar, SEM, sample points, and layered pairwise P values
- optional DoRothEA/VIPER TF activity analysis
- optional TME deconvolution (ESTIMATE / IOBR / ssGSEA; `RUN_TME` switch, output to `4-TME/`)
- DEG set overlap visualization (UpSet plot + Jaccard heatmap) across comparisons and thresholds
- optional three-group expression-reversal analysis with directional candidates, recovery fractions, quadrant plots and candidate heatmaps
- optional multi-threshold DEG Excel export (`1-DEG/DEG_results.xlsx`)
- optional unified HTML report (`RNAseq_report.html`) summarizing DEG/ORA/GSEA/QC outputs

## Unified HTML report

Set `GENERATE_HTML_REPORT <- TRUE` in the project configuration to request
`RNAseq_report.html` from saved CSV/PDF outputs. Rendering uses
`reports/analysis_report.qmd` through Quarto, with the bundled R Markdown twin
as fallback. A requested report failure must be resolved; disabling the report
is an explicit configuration decision. Portable delivery builds its own
navigation and excludes original HTML/Rmd and model caches, rather than copying
a report with potentially broken run-relative links.

The report follows a machine-checkable [RNA-seq HTML Report Contract](references/REPORT_CONTRACT.md): every analysis domain is marked as covered, not applicable, intentionally omitted, or unresolved in `report_coverage_manifest.csv`. Project-specific biological conclusions can be supplied through a validated `claim_evidence_ledger.csv`; without that ledger the generic report remains descriptive and does not invent mechanism claims. Set `SCAFFOLD_REPORT_INTERPRETATION <- TRUE` once to create durable, per-section reviewed annotations under `report_interpretation/`; never edit the generated HTML or shared report template. PDF figures are rendered to embedded PNG previews for browser reliability while the editable PDF masters remain unchanged.

Edit the project-owned Markdown files and re-render without rerunning RNA-seq:

```bash
Rscript tools/render_report.R analysis/runs/<run_id> --scaffold
# after completing report_review_checklist.csv:
Rscript tools/render_report.R analysis/runs/<run_id> --publish
```

Draft rendering permits pending review items. `--publish` requires resolved
coverage plus signed scientific review of design, QC, contrast direction,
FDR/effect-size choices, enrichment interpretation, evidence calibration,
limitations and figure integrity. Validation is written to
`report_validation.csv`.

## Multi-threshold DEG + ORA

The general notebook supports threshold grids such as:

```r
DEG_PVALUE_COLUMN <- "padj" # "padj" recommended; use "pvalue" only for exploratory screening
DEG_LFC_COLUMN <- "log2FoldChange_raw" # DEG statistics/volcano/heatmap/ORA
GSEA_RANK_COLUMN <- "stat" # recommended for preranked GSEA; independent of DEG_LFC_COLUMN
PAIRWISE_P_ADJUST_METHOD <- "BH" # adjusted P labels for GSVA/single-gene plots
THRESHOLD_GRID <- data.frame(
  name     = c("strict", "standard", "loose"),
  p_cutoff = c(0.01, 0.05, 0.10),
  log2fc   = c(1.5, 1.0, 0.5),
  p_column = c("padj", "padj", "padj"),
  stringsAsFactors = FALSE
)
DEFAULT_THRESHOLD <- "standard"
```

Multi-threshold output applies to:

- full all-gene result tables under `1-DEG/all_genes/` are saved once per comparison and are not threshold-filtered
- DEG result tables using the selected `DEG_LFC_COLUMN`
- DEG count summaries using the selected `DEG_LFC_COLUMN`
- raw-vs-shrunken DEG count comparison in `1-DEG/DEG_lfc_strategy_summary.csv`
- GO ORA
- KEGG ORA
- ORA summary plots
- volcano and top-DEG heatmaps for every threshold
- ORA theme maps and enabled compareCluster for every threshold
- applicable overlap, UpSet and Jaccard outputs for every threshold
- threshold-specific PDFs under `3-Visualization/<threshold>/`

`DEFAULT_THRESHOLD` selects the initial view; it does not limit execution to
one tier. Empty result tables and explicit inapplicable/disabled states remain
visible. `workflow_status.csv` must resolve all 14 stages, with `finalize`
completed and no failed ORA job, before a portable delivery can be exported.

GSEA is intentionally not repeated by DEG threshold because it uses the full ranked gene list. The default rank is the DESeq2 Wald statistic (`stat`), while DEG calls, volcano plots, DEG heatmaps, ORA, and compareCluster follow the selected `DEG_LFC_COLUMN`. The default `DEG_LFC_COLUMN` is raw DESeq2 LFC to avoid under-calling DEG sets; shrunken LFC is still saved for every gene and can be selected for more conservative reporting or visualization.

For low-DEG projects, append a clearly labelled exploratory row such as `name = "exploratory", p_cutoff = 0.05, log2fc = 0.5, p_column = "pvalue"`. This preserves the adjusted-P tiers while enabling hypothesis-generating ORA; it must not be used as the headline threshold or support a claim beyond E0/E1 without confirmation from adjusted-P or rank-based evidence.

## Three-group expression reversal

For a normal, disease and intervention design, General can screen genes whose
disease effect and intervention effect point in opposite directions. Configure
the three oriented comparisons and enable the submodule.

```r
COMPARISONS <- list(
  c("Disease_vs_Normal",       "Disease",       "Normal"),
  c("Intervention_vs_Disease", "Intervention",  "Disease"),
  c("Intervention_vs_Normal",  "Intervention",  "Normal")
)
RUN_REVERSAL <- TRUE
REVERSAL_ANALYSES <- list(
  list(name = "intervention_rescue", normal = "Normal",
       disease = "Disease", intervention = "Intervention")
)
```

The module uses the existing DESeq2 fit and runs for every threshold. It writes
auditable tables under `1-DEG/reversal/` plus a four-quadrant PDF and a
candidate heatmap under `3-Visualization/<threshold>/Reversal/`. The two-effect
intersection is a candidate screen. `rescue_fraction` and the direct
intervention-vs-normal effect describe recovery magnitude. A non-significant
intervention-vs-normal comparison does not prove equivalence.

For a threshold-free directional ranking, set `RUN_REVERSAL_DPM <- TRUE`. The
General workflow then calls ActivePathways DPM once per configured triplet,
using raw DESeq2 `pvalue` values and log2FC values from `Disease vs Normal` and
`Intervention vs Disease`. The fixed constraint vector is `c(1, -1)`, so the
two effects are expected to point in opposite directions. Single-comparison
cutoffs are not applied. BH correction is applied after p-value merging, and
`REVERSAL_DPM_PADJ_CUTOFF` controls the candidate view only. The
`Intervention vs Normal` contrast remains available for recovery description.

```r
RUN_REVERSAL_DPM <- TRUE
REVERSAL_DPM_PADJ_CUTOFF <- 0.05
```

DPM results are written under `1-DEG/reversal_dpm/<analysis>/`, with a
four-quadrant PDF under `3-Visualization/Reversal/<analysis>/`. ActivePathways
is included in `install_dependencies.R` and `environment/renv.lock`. Existing
environments that were installed before this dependency was added should
restore the lock or install ActivePathways before enabling the switch. DPM
candidates are a directional ranking and do not establish equivalence or
mechanism.

## Topic Templates

- `RNAseq_TME_Deconvolution_Template.ipynb`: raw counts + gene lengths to TPM, ssGSEA immune/stromal signatures, native ESTIMATE, **IOBR multi-algorithm deconvolution (CIBERSORT/EPIC/xCell/ESTIMATE)**, optional native CIBERSORT, group comparisons, and heatmaps. Expression-file fallback accepts only TPM or log2(TPM+1), never VST/rlog.
- `RNAseq_WGCNA_Template.ipynb`: expression filtering, sample QC, soft-threshold selection, module detection, module-trait correlation, hub gene export.
- `RNAseq_TCGA_GEO_Template.ipynb`: TCGA data download via TCGAbiolinks or local GEO matrices, counts/TPM preparation, Tumor vs Normal DESeq2 DEG, single-gene expression, **KM survival (median/quartile), univariate and multivariate Cox regression**, clinical-variable KM, ORA/GSEA. **GEO SeriesMatrix auto-download** is also supported.
- `RNAseq_limma_voom_Template.ipynb`: `edgeR` + `limma-voom` alternative DEG workflow with optional batch correction (`BATCH_VECTOR`) and multi-contrast analysis.
- `RNAseq_TimeCourse_Template.ipynb`: Mfuzz soft clustering of time-series expression, trend plots, cluster heatmaps, per-cluster ORA, and **time-point vs baseline DEG with optional paired design**.

## Documentation

- [references/README.md](references/README.md): current guides versus dated audit/validation evidence.
- [references/GENERAL_WORKFLOW.md](references/GENERAL_WORKFLOW.md): shared General stages, notebook/CLI APIs, derivatives, threshold coverage and portable delivery.
- [BEST_PRACTICES.md](BEST_PRACTICES.md): the canonical end-to-end project lifecycle (configure → run → register → report → publish → curate) and the definition of done.
- [references/FREEZE_AUDIT.md](references/FREEZE_AUDIT.md): historical v0.11.1 maintenance acceptance; use the current workflow guide for execution.
- [GETTING_STARTED.md](GETTING_STARTED.md): zero-programming-experience guide (Chinese).
- [references/PARAMETER_REFERENCE.md](references/PARAMETER_REFERENCE.md): glossary of all notebook parameters.
- [references/FUNCTION_CATALOG.md](references/FUNCTION_CATALOG.md): index of `RNAseq_lib` helpers.
- [references/TEMPLATE_SELECTION.md](references/TEMPLATE_SELECTION.md): how to choose a template.
- [references/TROUBLESHOOTING.md](references/TROUBLESHOOTING.md): common errors and fixes.
- [references/VISUALIZATION_STYLE_GUIDE.md](references/VISUALIZATION_STYLE_GUIDE.md): color palette, figure sizes, and PDF conventions.
- [ROADMAP.md](ROADMAP.md): completed and planned features.
- [CHANGELOG.md](CHANGELOG.md): version history.

## GitHub Sync

After creating an empty GitHub repository, connect and push:

```bash
git remote add origin <GITHUB_REPO_URL>
git branch -M main
git push -u origin main
```

## Notes

- This is not a formal R package. The helper library is deliberately lightweight so notebooks remain readable.
- For publication figures, edit the saved PDFs from `3-Visualization/`.
- For project-specific models with batch, paired design, or covariates, edit the project config's `DESIGN_FORMULA`, `BATCH_VECTOR`, or `PAIR_ID` as appropriate.
- Run `Rscript install_dependencies.R` once to install all required CRAN, Bioconductor, and GitHub packages.
- Run `Rscript examples/run_demo_smoke_test.R` to verify the installation and core pipeline.
