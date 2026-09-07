# Template Selection Guide

Use the decision table below to select the analysis. General's notebook is the
formal interactive entry; its CLI calls the same implementation for batch work.
The other five topic interfaces retain their own behavior and require separate
parity checks when changing entry points.

For existing results, check the [historical-result review](HISTORICAL_RESULT_REVIEW.md).
Current General adds pairing to the configured formula and preserves extra
terms; confirm that the resulting design is estimable. TimeCourse does not implement
treatment-by-time interactions or a general mixed-effects model. Template
selection does not replace a design review.

## Quick Decision Table

| Your research question | Recommended template | Key features |
|------------------------|----------------------|--------------|
| Two or more groups, simple differential expression | General notebook or CLI | DESeq2, multi-threshold DEG, ORA/GSEA/GSVA, QC plots |
| Same as above but prefer limma-voom | Limma_Voom CLI runner | edgeR + limma-voom, batch covariate |
| Time-series / drug treatment over time | TimeCourse CLI runner | Mfuzz clustering + time-point vs baseline DEG |
| Tumor microenvironment / immune infiltration | TME CLI runner | IOBR (CIBERSORT/EPIC/xCell/ESTIMATE), ESTIMATE, ssGSEA |
| Co-expression network / module discovery | WGCNA CLI runner | WGCNA soft threshold, module-trait correlation, hub genes |
| TCGA or GEO public data mining | TCGA_GEO CLI runner | TCGA download, GEO download, Tumor vs Normal DEG, survival KM/Cox |

## Detailed Decision Flow

```mermaid
flowchart LR
    accTitle: Template Selection Decision Flow
    accDescr: Select an RNA-seq template from the primary research question. Public cohort mining, longitudinal change, immune deconvolution, and co-expression analysis route directly to specialized templates; differential expression routes to a choice between DESeq2 and limma-voom.

    question{{"What is your primary research question?"}}
    engine{{"Which differential-expression engine?"}}

    tcga["TCGA / GEO<br/>public cohorts · DEG · survival"]
    timecourse["TimeCourse<br/>Mfuzz · time-point DEG"]
    tme["TME Deconvolution<br/>IOBR · ESTIMATE · ssGSEA"]
    wgcna["WGCNA<br/>modules · traits · hub genes"]
    general["General<br/>DESeq2 · full visualization"]
    limma["limma-voom<br/>contrasts · batch covariate"]

    question -->|"Mine public cancer cohorts"| tcga
    question -->|"Model change over time"| timecourse
    question -->|"Estimate immune / stromal signals"| tme
    question -->|"Discover co-expression modules"| wgcna
    question -->|"Compare groups"| engine
    question -.->|"Not sure · start here"| general

    engine -->|"DESeq2 + ORA/GSEA/GSVA"| general
    engine -->|"limma-voom or batch-heavy design"| limma

    classDef decision fill:#fff7ed,stroke:#f97316,stroke-width:2.4px,color:#7c2d12
    classDef specialty fill:#f5f3ff,stroke:#8b5cf6,stroke-width:1.8px,color:#3b0764
    classDef default fill:#eff6ff,stroke:#2563eb,stroke-width:2.4px,color:#1e3a5f

    class question,engine decision
    class tcga,timecourse,tme,wgcna,limma specialty
    class general default
```

> **Default starting point:** inspect the inputs and design for General suitability.
> Use `RNAseq_General.ipynb` for interactive execution or the CLI for batch work;
> both may produce a formal run under the [shared contract](GENERAL_WORKFLOW.md).

## Typical Workflow Combinations

1. **General pipeline first, then topic template**
   - Run General through either shared entry to generate `1-DEG/vsd_matrix.csv` and `1-DEG/colData.csv`.
   - WGCNA uses the VST export. TME reuses metadata but computes TPM from the original raw counts plus gene lengths; it never treats VST as TPM.

2. **Time-course from raw counts**
   - Run General once for QC and VST export.
   - Run the TimeCourse CLI runner for Mfuzz clustering and time-point DEG.

3. **Public data mining**
   - Use TCGA_GEO for its lightweight Tumor/Normal or local-file workflow. Route advanced TCGA/TARGET/GTEx, pan-cancer or multi-omics studies through `bulk-rnaseq-analysis` to the separate TCGA toolkit. Inspect GEO preprocessing first: a normalized microarray SeriesMatrix is not input for DESeq2 or limma-voom.

## Notes

- Keep the backend external and bind its version. Put source notebooks under
  the project's declared workflow root and point `RNASEQ_LIB_DIR` to the backend;
  do not copy the shared helper library into each project.
- Inspect the research question and design before choosing General or a topic workflow.

## Non-interactive / batch execution

If you want to run a pipeline without opening a notebook (scheduling, batch
across projects, headless servers), use the command-line runner instead. **Every
template — General plus the five topic templates — ships a
`config.R` + `run_analysis.R` + `visualize_results.R` trio under `templates/`.**

- `templates/General/run_analysis.R` + `config.R` runs the same General pipeline via `Rscript`, with optional switches for TF analysis, TME deconvolution (`RUN_TME`, output to `4-TME/`), Excel export, and the HTML report.
- `templates/Limma_Voom/`, `templates/WGCNA/`, `templates/TME/`, `templates/TimeCourse/`, and `templates/TCGA_GEO/` each provide the equivalent runner for their pipeline (same bootstrap, numbered `0-Config/1-DEG/...` output layout, config snapshot, and summary/sessionInfo tail).
- General's `visualize_results.R RUN_DIR OUT_DIR OVERRIDES.R` creates a verified
  derivative, reusing the fitted model and recalculating only affected downstream
  stages. The five topic wrappers retain their documented saved-result plotting
  behavior; they do not acquire General's derivative contract automatically.

Each `run_analysis.R` takes the config as its first trailing argument
(`Rscript templates/<Topic>/run_analysis.R path/to/config.R`, defaulting to the
template's own `config.R`), so a single template directory serves many projects.
The runner preserves the directory from which it was invoked: relative input
paths and relative `OUTDIR` values are resolved from that run root, while the
config argument is made absolute before loading. For production, create and
enter `analysis/runs/<run_id>/` first, then invoke the central runner with a
project config; the runner never changes into the template source directory.

General additionally accepts an explicit `RUN_DIR` after the config argument.
See [templates/General/README.md](../templates/General/README.md)
for the canonical walkthrough.

**Developing a new runner from a legacy notebook.** `tools/notebook_to_runner.R` extracts a
notebook's `## 1. Parameter Configuration` cell into a `config.R` and flattens
the remaining code cells into a `run_analysis.R` draft, plus a
`conversion_report.txt` flagging patterns that need manual refinement:

```bash
Rscript tools/notebook_to_runner.R path/to/legacy_notebook.ipynb out_dir --topic Custom
```

The current General notebook loads an external config and shared stages, so it
does not use the legacy parameter-cell structure. Use its existing runner;
conversion is not part of a routine project workflow.
