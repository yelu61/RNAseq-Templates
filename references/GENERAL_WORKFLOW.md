# General workflow contract

This page defines the shared General execution and delivery interface. It does
not assert that a particular dataset, environment or scientific conclusion has
passed review. Release and integration acceptance are tracked in [ROADMAP](../ROADMAP.md).
For existing project results, use the [historical-result review](HISTORICAL_RESULT_REVIEW.md)
to distinguish numerical defects from output and layout changes before reuse.

## Responsibilities

| Component | Responsibility |
|---|---|
| RNAseq-Templates | Shared analysis implementation, saved state, complete threshold outputs, execution status and portable export |
| TCGA toolkit | Public-cohort acquisition/preparation, clinical and multi-omics tasks, native input/output manifests |
| bulk-rnaseq-analysis | Input/design checks, project configuration, workflow selection, execution acceptance and biological interpretation |
| manage-research-project | Project structure, protected source data, provenance, current-result registration and archival |

Inputs begin at expression matrices. FASTQ QC, alignment and quantification
belong to the separate Upstream-Pipelines project. General differential
expression requires raw counts; TPM/VST inputs are routed to appropriate
downstream workflows rather than passed to DESeq2 as counts.

## One implementation, two execution interfaces

`notebooks/RNAseq_General.ipynb` is the primary interactive interface. Its cells
call the same stage engine as `templates/General/run_analysis.R`. Either can
produce a formal run; acceptance depends on the configuration, saved execution
record and review. A notebook does not need to be converted into another
project script to make its results formal.

The stage order is:

```text
input → qc → model → thresholds → deg_plots → ora → gsea → gsva
      → single_genes → overlap → tf → tme → report → finalize
```

The implementation lives in `RNAseq_lib/general_workflow.R` and
`templates/General/pipeline.R`. Project notebooks and the CLI call it; they do
not maintain separate statistical implementations. Keep the backend at a
recorded commit. Put project configuration and genuinely project-specific
methods in the research project, rather than copying the helper library,
runner or standard result-packaging code.

For a newly scaffolded v2 project, a typical layout is:

```text
workflows/bulk-rnaseq/config/config.R
workflows/bulk-rnaseq/config/overrides.R  # only when a derivative is needed
workflows/bulk-rnaseq/notebooks/RNAseq_General.ipynb
analysis/runs/<analysis_id>/           # full original analysis
analysis/runs/<derivative_id>/         # only changed downstream stages
results/                              # current portable delivery
```

Existing projects keep their established configuration/script locations unless
a migration is explicitly needed. Run IDs should identify an analysis or change
(for example, `primary` or `key_genes_review`) instead of accumulating unexplained
`v1`, `v2`, `v3` names. Register the source of the current delivery in the project
index; sharing results never requires recipients to navigate the run history.

## Run from a notebook or R session

Use absolute input/reference paths in project configuration. Relative input and
reference paths are resolved against the declared run directory, not the
notebook location. The output directory must not contain an earlier analysis.

```r
lib_dir <- "/path/to/pinned/RNAseq-Templates/RNAseq_lib"
source(file.path(lib_dir, "general_workflow.R"))
wf <- create_general_workflow(
  config_file = "/path/to/project/workflows/bulk-rnaseq/config/config.R",
  run_dir = "/path/to/project/analysis/runs/primary",
  lib_dir = lib_dir
)

# One call per notebook cell; inspect wf$data and saved outputs between stages.
run_general_stage(wf, "input")
run_general_stage(wf, "qc")
run_general_stage(wf, "model")

# Complete the remaining stages using the same engine.
run_general_workflow(wf)
```

`run_general_stage()` checks prerequisites and does not repeat completed stages.
`load_general_workflow(run_dir)` reads `workflow_state.rds` and verifies recorded
input/config/backend checksums. Continue unchanged work from that checkpoint;
do not modify saved files or turn off verification to conceal a source change.
Changed samples, inputs or model design require a new complete analysis.

CLI equivalent:

```bash
export RNASEQ_LIB_DIR="/path/to/pinned/RNAseq-Templates/RNAseq_lib"
Rscript /path/to/pinned/RNAseq-Templates/templates/General/run_analysis.R \
  /path/to/project/workflows/bulk-rnaseq/config/config.R \
  /path/to/project/analysis/runs/primary
```

`run_analysis.R CONFIG [RUN_DIR]` retains the invocation directory as the output
default when `RUN_DIR` is omitted. Specify it explicitly in real projects.
`RNAseq_General_RunReview` remains an optional compatibility/review interface;
it is not a required second notebook for every project.

## Thresholds and result semantics

`THRESHOLD_GRID` declares the full threshold matrix. `DEFAULT_THRESHOLD` chooses
the initial report/view, not which tiers are executed. Each row can select
`p_column = "padj"` or `"pvalue"`; nominal-P results remain exploratory in the
interpretation even though their tables and figures are fully generated.

| Calculation | Threshold behavior |
|---|---|
| Input/QC, DESeq2 fit, all-gene statistics | Calculated once |
| Filtered DEG tables, counts, Excel, volcano and top-DEG heatmaps | Every declared tier |
| GO/KEGG ORA, all/up/down results, ordinary plots, theme maps, enabled compareCluster | Every declared tier and applicable comparison/direction |
| DEG overlap, UpSet and Jaccard | Every declared tier where sets make the calculation applicable |
| GSEA | Once per comparison using the full ranked gene list; independent of DEG screening tiers |
| GSVA and fixed custom-gene analysis | Shared across tiers; recalculate when the corresponding gene sets change |

All-gene statistics remain under `1-DEG/all_genes/`. Files named
`DEG_results_<comparison>.csv` inside `1-DEG/<threshold>/` contain the filtered
DEG set. An empty set is a valid header-only table, not a missing calculation.
Full per-tier classification tables are retained under `1-DEG/marked/<threshold>/`.
Shared native paths remain `1-DEG/`, `2-GSEA/`, `3-Visualization/`; threshold
plots are grouped below `3-Visualization/<threshold>/`.

`RUN_ORA`, `RUN_GSEA`, `RUN_GSVA` and `RUN_KEGG` explicitly control execution.
`RUN_COMPARECLUSTER`, `RUN_TF_ANALYSIS` and `RUN_TME` control their respective
analyses. Requested calculations that fail must not be silently relabelled as
empty or disabled. Frozen references can be provided through `GO_REFERENCE`
and `KEGG_REFERENCE`; the exact input contracts are documented alongside the
enrichment helpers.

## Reuse saved results through a derivative

A derivative holds only recalculated downstream outputs and its lineage. It
does not copy the complete source run. The original fitted model and baseline
remain unchanged.

```r
wf <- load_general_workflow("/path/to/project/analysis/runs/primary")
derive_general_workflow(
  run_dir = wf$run_dir,
  output_dir = "/path/to/project/analysis/runs/key_genes_review",
  overrides = list(KEY_GENES = c("STAT1", "IRF7"))
)
```

| Change | Recalculation |
|---|---|
| Threshold grid, default tier, DEG P/LFC column | Threshold tables, DEG plots, ORA and overlap for the full current grid; reuse the fitted model and ranked GSEA |
| `KEY_GENES` | Selected-gene analysis |
| `custom_gene_sets` | GSVA and custom-gene analysis |
| `GROUP_COLORS` | Standard DEG, selected/custom-gene and GSVA figures; saved GSVA scores are reused. Optional TME figures are outside this color override |
| `REPORT_TITLE` | Summary text; reuse scientific calculations |
| Input/sample/design/model settings | New full analysis; rejected as derivative overrides |

The CLI wrapper accepts `visualize_results.R RUN_DIR OUT_DIR OVERRIDES.R`.
The overrides file contains a named `overrides <- list(...)`; it is project
configuration, not a copied plotting implementation. Derivatives retain the
original comparisons, pair IDs and statistical methods.

`derivative_manifest.csv` identifies the source run, source-state checksum,
recomputed stages and current thresholds. Unchanged stages are marked `reused`.
A derivative is not a complete standalone run bundle: create its delivery by
explicitly composing it with the verified parent.

## Execution status and acceptance

`workflow_status.csv` records all 14 stages. `workflow_jobs.csv` and
`2-GSEA/ORA_job_status.csv` provide finer task detail where applicable. States
distinguish `completed`, `empty`, `not_applicable`, `disabled`, `failed`,
`pending` and `running`; only derivative stages may be `reused`.

Export requires all stages to be resolved, `finalize` to be completed, and no
failed/incomplete ORA job. Older runs without the new stage record are not
automatically certified by the exporter. Do not fabricate status rows to make
an old run pass; use the legacy review path or validate a new run.

Execution acceptance and scientific review are separate. Check QC decisions,
design/contrast direction, multiplicity, effect sizes, pairing and enrichment
backgrounds before using results to support a research claim. The generic HTML
report and project-authored biological narrative retain distinct roles.

New native schema-v2 manifests and input inventories declare `path_base=run`.
Their relative paths resolve against the native run directory, including `..`
segments for project inputs or external frozen references. Delivery manifest
`path` instead resolves against the delivery root; `source_path` resolves
against the identified native source run. These bases must not be interchanged.
The bulk skill maps native metadata into the generic manager's registration
format, verifying referenced inputs; legacy records without an explicit base
require a unique checksum-matching resolution rather than path guessing.

## Portable results delivery

```bash
# Original run
Rscript /path/to/pinned/RNAseq-Templates/tools/export_results.R \
  /path/to/project/analysis/runs/primary /path/to/project/results

# Compose parent and derivative into a new delivery directory
Rscript /path/to/pinned/RNAseq-Templates/tools/export_results.R \
  /path/to/project/analysis/runs/primary /path/to/project/results_updated \
  /path/to/project/analysis/runs/key_genes_review
```

The R interface is `export_results(run_dir, output_dir, derivative_dir = NULL, layout = NULL)`
after sourcing `RNAseq_lib/delivery_utils.R`. The destination must be absent,
empty, or contain only a regular `README.md` from project scaffolding. That
README is preserved byte-for-byte and linked from the new navigation. A
directory containing other files is refused; existing deliveries are never
overwritten automatically.

```text
results/
  README.html
  MANIFEST.tsv
  00_report/provenance/
  01_qc/{tables,figures}/
  02_degs/{tables,figures}/<threshold>/
  03_ORA/{tables,figures}/<threshold>/
  04_GSEA/{tables,figures}/
  05_custom_genes/{tables,figures}/
  06_TME/{tables,figures}/             # when present
```

The exporter copies physical saved files, verifies checksums and builds a local
navigation page. `MANIFEST.tsv` records each relative delivery `path`, native
`source_path`, `source_run_id`, module, stage, threshold and checksum. Parent and
derivative files retain their individual provenance. All files from a
recomputed stage are replaced as a group, so empty recalculations or removed
tiers cannot leave stale parent plots in the delivery.

Copy the entire delivery directory to share it. No symbolic links, source run,
R installation or backend checkout are needed to browse the exported files.
Caches and original report HTML/Rmd are excluded from this package; the
generated navigation does not claim to be a new biological narrative report.
Separately authored reports should be reviewed and packaged with their own
self-contained resources before being added to a final research handover.

## Freely organized current results

`describe_results(run_dir, derivative_dir = NULL)` is the public read-only
inventory behind export. It returns effective artifacts, stage status, source
directories and `scientific_readiness="not_assessed"`; parent/derivative checks
are identical to export, including removal of superseded empty-stage outputs.

For a one-time export, pass a data.frame `layout` with `source_run_id`,
`source_path`, `path`, or a TSV through CLI `--layout`. This remaps chosen saved
files into arbitrary presentation folders without removing other artifacts or
recalculating statistics. Provenance keeps stable locations. Unknown sources,
traversal, reserved navigation names and destination collisions are refused.
Neither panel IDs nor figure numbering are required.

For recurring updates, the bulk skill maps native RNAseq/TCGA runs to the shared
RUNS/ARTIFACTS registries. The manager's result lifecycle tool selects immutable
artifact IDs and publishes physical copies into the project's mapped results
root. Explicit selections can combine several runs/backends and research
questions. A new completed run is a candidate until selected; time ordering
does not make it current. Current results, a single previous snapshot and frozen
releases have distinct purposes. See [RESULTS_LIFECYCLE](RESULTS_LIFECYCLE.md) for
operations, migration boundaries and archive protection.
