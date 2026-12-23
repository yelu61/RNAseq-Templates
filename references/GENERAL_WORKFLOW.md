# General workflow contract

This page defines the shared General execution and delivery interface. It does
not assert that a particular dataset, environment or scientific conclusion has
passed review. Release and integration acceptance are tracked in [ROADMAP](../ROADMAP.md).
For existing project results, use the [historical-result review](HISTORICAL_RESULT_REVIEW.md)
to distinguish numerical defects from output and layout changes before reuse.

## Responsibilities

For the development command-line path, see [锁定执行与交互设计](PRODUCTION_GENERAL.md).
It documents direct count input, one categorical interaction, subject blocks,
numeric Wald contrasts, the optional omnibus LRT and verified local export.
The standard additive workflow remains the default.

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

<a id="bulk-rnaseq-handoff-v1"></a>

## Optional upstream handoff

The paired-end bulk workflow in Upstream-Pipelines and its independently
distributed `bulk-rnaseq-upstream` skill can publish `bulk-rnaseq-handoff/v1`.
For a [General configuration example](../templates/General/README.md#general-handoff)
use `HANDOFF_FILE` in either interface. NULL keeps the legacy matrix path.

The [JSON Schema](bulk-rnaseq-handoff-v1.schema.json) defines manifest fields.
`tools/bulk_handoff.py` also checks the 11 local members and SHA-256 digests,
completion, reference identity, paired fragment units, strand settings, sample
and feature order, integer counts, assigned totals and QC status. General invokes
this local reader with Python 3.9+ and parses its result with `jsonlite`.
Keep the directory intact within the research project and outside the run.
The reader never sources transferred files.

| Members | Use |
|---|---|
| `counts.tsv`, `samples.tsv`, `features.tsv` | Unnormalized integer counts, authoritative design metadata, feature IDs, symbols and length in bp |
| `sample_qc.tsv`, `multiqc_report.html` | Review alignment, assignment, optional measured rRNA, duplication estimates and individual reports |
| `sample_manifest.tsv`, `fastq_sha256.tsv` | Sample, read-pair and BAM identities and input fingerprints |
| `reference.meta.tsv`, `strandedness_evidence` | Version-2 reference fingerprints and reviewed strand evidence |
| `run_manifest.tsv`, `tool_versions.tsv` | Upstream parameters, file identities and tool versions |

QC failures block publication. Warnings identify samples for review and
never remove them. Missing optional measurements remain NA. Protect QC,
sample and path information when sharing results. A verified bundle alone
does not assess confounding, biological replication or statistical power.

For `bulk-rnaseq-analysis`, set `inputs.handoff` relative to the spec,
`backend=rnaseq-templates`, `task=deg`, `input_scale=raw-counts` and
`workflow.entry_interface=general-shared-stages`. Match `experimental_unit`
and the feature ID type. Preflight binds the manifest and member hashes.
General records a receipt at `0-Config/upstream_handoff.json` and the source
inventory in `run_inputs.csv`. Native audit rechecks those against the bundle.
Retain original reads and references for upstream replay.

### Cross-repository engineering test

Run from the RNAseq-Templates root with both skills available. Supply the
directory containing both packages, either the shared discovery directory
or the skills repository's `skills/`. The test needs Python 3.11+, Bash,
HISAT2 including hisat2-build, SAMtools, featureCounts, FastQC, MultiQC,
a SHA-256 utility and the General R environment including DESeq2.

```bash
python3 tests/integration_bulk_handoff.py \
  --upstream ../Upstream-Pipelines --skills "$HOME/.agents/skills"
```

The test creates an isolated directory or accepts an empty `--project`.
It builds a synthetic index, generates six paired-end libraries, checks
both upstream implementations against the known fragment counts, verifies
the analysis spec in audit mode and runs General directly on development
code. It checks the paired design, effect directions, native audit and input
registration. Audit mode retains `execution_ready=false`. Production use
still requires the ordinary reviewed backend lock and capability binding.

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
| ORA, all/up/down results and collection summaries | Every declared tier × comparison × configured collection × direction |
| DEG overlap, UpSet and Jaccard | Every declared tier where sets make the calculation applicable |
| Expression reversal submodule | Every declared tier and every configured normal/disease/intervention triplet |
| ActivePathways/DPM reversal ranking | Once per configured triplet, independent of `THRESHOLD_GRID` |
| GSEA | Once per comparison using the full ranked gene list; independent of DEG screening tiers |
| GSVA and fixed custom-gene analysis | Shared across tiers; recalculate when the corresponding gene sets change |

All-gene statistics remain under `1-DEG/all_genes/`. Files named
`DEG_results_<comparison>.csv` inside `1-DEG/<threshold>/` contain the filtered
DEG set. An empty set is a valid header-only table, not a missing calculation.
Full per-tier classification tables are retained under `1-DEG/marked/<threshold>/`.
Shared native paths remain `1-DEG/`, `2-GSEA/`, `3-Visualization/`; threshold
plots are grouped below `3-Visualization/<threshold>/`.

## Expression reversal submodule

General can screen a three-condition normal/disease/intervention design for
directional expression reversal without fitting another model. Set
`RUN_REVERSAL <- TRUE` and define one or more entries in
`REVERSAL_ANALYSES`.

```r
COMPARISONS <- list(
  c("Disease_vs_Normal",       "PS19",       "WT"),
  c("Intervention_vs_Disease", "CgAKO_PS19", "PS19"),
  c("Intervention_vs_Normal",  "CgAKO_PS19", "WT")
)

RUN_REVERSAL <- TRUE
REVERSAL_ANALYSES <- list(
  list(name = "CgA_rescue", normal = "WT",
       disease = "PS19", intervention = "CgAKO_PS19")
)
REVERSAL_NORMALIZATION_MARGIN <- NULL
```

The module orients the effects as follows.

```text
D = log2FC(Disease vs Normal)
I = log2FC(Intervention vs Disease)
R = log2FC(Intervention vs Normal)
```

A directional candidate has opposite signs for `D` and `I`, passes the
configured P-value and LFC cutoffs in both source contrasts, and is recorded as
`reversed_up` or `reversed_down`. The table also reports
`rescue_fraction = -I / D`. Set a prespecified non-negative
`REVERSAL_NORMALIZATION_MARGIN` to label `abs(R)` within that margin as
`near_normal_estimate`. A non-significant intervention-vs-normal result alone
does not establish equivalence.

Every configured threshold writes the following native outputs.

```text
1-DEG/reversal/<analysis>/<threshold>/reversal_all_genes.csv
1-DEG/reversal/<analysis>/<threshold>/reversal_candidates.csv
1-DEG/reversal/<analysis>/<threshold>/reversal_set_sizes.csv
1-DEG/reversal/<analysis>/<threshold>/reversal_contrasts.csv
3-Visualization/<threshold>/Reversal/<analysis>/Reversal_quadrant.pdf
3-Visualization/<threshold>/Reversal/<analysis>/Heatmap_reversal_candidates.pdf
```

The two-contrast intersection is a candidate screen. It does not provide a
single unified FDR-controlled rescue test or establish mechanism. Use the
stored effect sizes, sample-level heatmap, design metadata and orthogonal
validation when interpreting a candidate.

### Threshold-free DPM reversal ranking

General can run ActivePathways DPM for each configured reversal triplet by
setting `RUN_REVERSAL_DPM <- TRUE`.

```r
RUN_REVERSAL_DPM <- TRUE
REVERSAL_DPM_PADJ_CUTOFF <- 0.05
```

DPM integrates the raw DESeq2 `pvalue` columns from the oriented contrasts
`Disease vs Normal` and `Intervention vs Disease`. The `scores_direction`
matrix contains their log2FC values and the constraints vector is
`c(disease = 1, intervention = -1)`. This encodes the expected opposite
direction for an expression rescue. The `Intervention vs Normal` contrast is
retained in the table for recovery description and is not merged into DPM.

The analysis does not apply per-comparison P-value or LFC cutoffs. It records
the merged DPM P value, BH-adjusted value, rank, direction consistency and
direct recovery fields for every feature. `reversal_dpm_candidates.csv` uses
direction consistency plus `REVERSAL_DPM_PADJ_CUTOFF` as a reporting view. It
does not turn the DPM ranking into an equivalence or mechanistic test.

Native outputs are written to:

```text
1-DEG/reversal_dpm/<analysis>/reversal_dpm_all_genes.csv
1-DEG/reversal_dpm/<analysis>/reversal_dpm_candidates.csv
1-DEG/reversal_dpm/<analysis>/reversal_dpm_summary.csv
1-DEG/reversal_dpm/<analysis>/reversal_dpm_set_sizes.csv
1-DEG/reversal_dpm/<analysis>/reversal_dpm_contrasts.csv
3-Visualization/Reversal/<analysis>/Reversal_DPM_quadrant.pdf
```

ActivePathways is a CRAN dependency recorded by `install_dependencies.R` and
`environment/renv.lock`. The DPM branch remains opt-in. Enabling it in an
older environment that has not restored the lock produces a failed `overlap`
stage with an actionable installation message.

`RUN_ORA`, `RUN_GSEA`, `RUN_GSVA` and `RUN_KEGG` explicitly control execution.
`RUN_COMPARECLUSTER`, `RUN_TF_ANALYSIS` and `RUN_TME` control their respective
analyses. Requested calculations that fail must not be silently relabelled as
empty or disabled. Frozen references can be provided through `GO_REFERENCE`
and `KEGG_REFERENCE`; the exact input contracts are documented alongside the
enrichment helpers.

## Stable identifiers and display labels

The model key and the human-readable label are separate. Set `FEATURE_ID_COL`
to the unique, stable identifier used for count modelling, set `FEATURE_ID_TYPE`
to `symbol`, `ensembl`, `entrez` or `other`, and set
`FEATURE_SYMBOL_COL` to the gene-symbol column used for figures and enrichment.
`FEATURE_ENTREZ_COL` and `FEATURE_ANNOTATION_FILE` are optional frozen
annotation inputs.

General never replaces the DESeq2 row key with a non-unique symbol. All-gene
and threshold tables retain `feature_id`, `gene_symbol`, `entrez_id` and
`annotation_status`. Duplicate symbols are collapsed only in the VST
display/scoring matrix, after model fitting, by retaining the feature with the
highest mean transformed expression; model statistics remain feature-level.
Unmapped rows remain auditable in DEG tables and are omitted from symbol-based
enrichment and plot labels. The backward-compatible default is `symbol`;
Ensembl input must use `FEATURE_ID_TYPE <- "ensembl"` and provide a symbol
column or annotation file.

`1-DEG/vsd_feature_matrix.csv` always retains stable IDs.
`1-DEG/vsd_matrix.csv` uses symbols when symbol annotation is present;
otherwise its first column is named `feature_id` rather than claiming symbols.

## Multi-collection ORA and GSEA

`ENRICHMENT_COLLECTIONS` is the module-level registry for frozen GO branches,
Reactome, KEGG, Hallmark or other Entrez TERM2GENE/GSON collections. `NULL`
keeps the legacy `GO_REFERENCE`/`KEGG_REFERENCE` behavior. For example:

```r
ENRICHMENT_COLLECTIONS <- list(
  GO_BP = list(type = "GO", reference = "/refs/go.rds", ontology = "BP", version = "frozen-2026"),
  REACTOME = list(type = "CUSTOM", reference = "/refs/reactome.rds", version = "2026-10"),
  KEGG = list(type = "KEGG", reference = "/refs/kegg.rds", version = "2026-10"),
  HALLMARK = list(type = "CUSTOM", reference = "/refs/hallmark.rds", version = "MSigDB-H-2026.1")
)
ORA_UNIVERSE_MODE <- "eligible_tested"
```

Custom references are mandatory and use Entrez IDs. General writes
`2-GSEA/ORA_collection_status.csv` for the complete threshold × comparison ×
collection × all/up/down grid and `2-GSEA/GSEA_collection_status.csv` for the
comparison × collection grid. `eligible_tested` builds each ORA universe from
features with a finite tier-specific P/FDR and a usable symbol; `fixed` uses
the filtered display-expression universe. Frozen references are checksummed,
snapshotted under `0-Config/`, and included in the native manifest.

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
| Enrichment registry/reference, ORA universe, `RUN_ORA`/`RUN_GSEA`/`RUN_KEGG` | Recalculate affected ORA/GSEA stages plus report/finalize; reuse the model |
| `KEY_GENES` | Selected-gene analysis |
| `custom_gene_sets` | GSVA and custom-gene analysis |
| `GROUP_COLORS` | Standard DEG, selected/custom-gene and GSVA figures; saved GSVA scores are reused. Optional TME figures are outside this color override |
| `RUN_REVERSAL`, `REVERSAL_ANALYSES`, `REVERSAL_NORMALIZATION_MARGIN` | Recalculate the `overlap` stage and report/finalize; reuse the fitted model and all-gene contrast tables |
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

`workflow_status.csv` records all 14 stages. `workflow_jobs.csv`, the legacy
`2-GSEA/ORA_job_status.csv`, and collection-mode
`2-GSEA/ORA_collection_status.csv` / `GSEA_collection_status.csv` provide finer
task detail. States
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
