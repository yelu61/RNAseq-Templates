# RNAseq_Limma_Voom — analysis template

Limma-voom differential-expression pipeline with a command-line runner and an
interactive [notebook](../../notebooks/RNAseq_limma_voom_Template.ipynb). Both use
the same sample alignment, additive design, expression filtering, contrast,
threshold-summary and tested-gene ORA background rules. The runner additionally
records the native run manifest and lifecycle; the notebook presents the stages
directly. Numeric regression tests execute the input/model code from both entries.

## Files

| File | Purpose |
|------|---------|
| `config.R` | **The only file you edit.** Paths, samples, groups, comparisons, thresholds. |
| `run_analysis.R` | Full pipeline: counts → voom → contrasts → volcano/heatmap → ORA + GSEA → theme maps. |
| `visualize_results.R` | Cheap re-plotting from saved results (no voom/GSEA recompute). |

## Usage

```bash
# 1. Copy this folder into your project, then edit config.R.
# 2. Run the standard analysis:
Rscript run_analysis.R                    # uses ./config.R
Rscript run_analysis.R path/to/config.R   # uses a different config

# 3. (Optional) iterate on figures without re-running the pipeline:
Rscript visualize_results.R
```

The runner preserves the invocation directory. Relative inputs and `OUTDIR`
resolve from that run root, while a relative config argument is resolved before
loading. For production, invoke it from a fresh `analysis/runs/<run_id>/`.

`RNAseq_lib` is located automatically (env `RNASEQ_LIB_DIR`, a `./RNAseq_lib`
next to the script, the repo root via `rprojroot`, or `../RNAseq_lib`).

For notebook use, edit its parameter cell or set `CONFIG_FILE` to the same
project configuration used by the runner. Use a separate fresh output directory
for each analysis. Notebook result objects are saved to
`1-DEG/limma_voom_results.Rdata`, which the re-plotting entry can also read.

## Sample metadata and supported designs

Named `GROUPS` and `BATCH_VECTOR` values are aligned to the count sample names;
unnamed vectors follow the count-column order. Alternatively set
`SAMPLE_METADATA_FILE` to a CSV/TSV table with `SAMPLE_ID_COLUMN` (default
`sample`) and `condition`. IDs must match all count columns exactly, without
missing or extra samples. This table replaces inline sample names, group labels
and batch values; its rows may appear in any order. `GROUP_LEVELS` still defines
display order and must include every condition.

Optional columns include `batch`, `pair_id`, and measured covariates such as
`age`. With `DESIGN_FORMULA <- NULL`, the fitted model includes condition plus
available batch and pair ID. To specify other adjustments, use an additive
formula such as `~ condition + batch + age`. The group contrast remains
numerator minus denominator after adjustment. Interactions, transformations,
confounded designs, models without residual degrees of freedom, duplicate
comparison names and comparisons of a group with itself are rejected.

An integer-coded category such as sex or stage should be represented by labels
in the metadata when it is intended to be categorical. Numeric covariates are
modelled as numeric; the template cannot infer their scientific meaning.

## Output layout

Outputs use the numbered run layout (set `OUTDIR <- "."` in config.R to write
these at the project root; set a path to nest the run under a directory):

```
0-Config/analysis_config_used.R     frozen config snapshot (reproducibility)
0-Config/sample_metadata_used.csv   sample-aligned design data
0-Config/design_matrix.csv          actual model matrix with sample IDs
0-Config/design_formula.txt         actual additive formula
1-DEG/                              per-comparison DEG tables + limma_voom_results.Rdata
2-GSEA/                             GO/KEGG ORA + GSEA result tables,
                                    per-comparison ORA tested genes and mapped backgrounds
3-Visualization/                    voom trend, volcano, heatmap, ORA/GSEA suites,
                                    ThemeEnrichment/ (theme dot-heatmaps, single-term gseaplot2)
Analysis_summary.txt                text summary of the run
sessionInfo.txt                     package versions (reproducibility)
run_manifest.csv                    inputs/config/code signatures + lifecycle
```

## When to use limma-voom vs the General (DESeq2) template

Both answer "which genes differ between groups" from raw counts. Choose the
method in the analysis plan, based on the study design and required workflow;
sample count alone does not determine which method to use. This template exposes
group contrasts with additive metadata covariates, rather than every model
supported by the underlying limma package. General additionally provides the multi-threshold
DEG grid, GSVA, optional TME/TF and the standard HTML-report workflow.

The default is edgeR's `filterByExpr(min.count = MIN_COUNT)` using the fitted
design. `MIN_SAMPLE_FRAC <- 0` imposes no extra total-sample fraction. A nonzero
value additionally requires counts ≥ `MIN_COUNT` in at least
`ceiling(MIN_SAMPLE_FRAC * total_samples)` samples. `MIN_SAMPLE_FRAC` must be in
`[0, 1]`. It is not edgeR's
`min.prop`, which has a different role in large-group filtering; see the
[edgeR reference manual](https://bioconductor.org/packages/release/bioc/manuals/edgeR/man/edgeR.pdf).

The previous `0.5` default could remove genes expressed only in a small group.
The new default preserves design-appropriate expression eligibility. Old configs
that explicitly set `0.5` still apply that additional filter. Changing filtering
changes the tested genes and can change normalization, fitted results and
enrichment, so record the choice before analysis and recompute the affected run.

ORA uses only genes from the current comparison with a finite adjusted P value
and fold-change estimate. `ORA_tested_genes_<comparison>.csv` and
`ORA_background_<comparison>.csv` record eligibility and mapped background IDs;
genes removed before fitting cannot enter the background. Summary tables and
plots use the configured `DEG_PADJ_CUTOFF` and `DEG_LFC_CUTOFF`. These define
post-test candidate selection, not a test that the true effect exceeds the
fold-change cutoff.

The runner rejects existing native output artifacts before writing a new
configuration snapshot. Completed runs also contain `run_inputs.csv` and
`run_runtime.csv`; unknown references make a run ineligible for duplicate
grouping. These files record provenance, not a restorable environment.

## Notes

- `SPECIES` selects the OrgDb (`org.Hs.eg.db` / `org.Mm.eg.db`) and KEGG organism
  code automatically — no hard-coded annotation package.
- `BATCH_VECTOR` (optional) is added as a covariate to the limma design.
- Single-term GSEA figures that are degenerate (too few genes) are skipped with a
  message rather than aborting the run.
- The shared HTML report (`reports/analysis_report.qmd`) is oriented to the
  General layout, so `GENERATE_HTML_REPORT` defaults to `FALSE` here; the wiring
  is present if you add a limma-specific report template.
