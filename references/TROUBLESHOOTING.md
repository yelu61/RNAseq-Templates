# Troubleshooting Guide

This guide lists common issues and how to fix them.

## Installation and Environment

### Q: `Rscript install_dependencies.R` reports missing packages or install failures

1. Make sure you are running the command from the repository root (where `install_dependencies.R` is located).
2. If a Bioconductor package fails, open RStudio Console and run:
   ```r
   if (!require("BiocManager", quietly = TRUE)) install.packages("BiocManager")
   BiocManager::install("包名")
   ```
3. If a CRAN package fails, run:
   ```r
   install.packages("包名")
   ```
4. For `IOBR` specifically, it installs from GitHub; ensure `remotes` or `devtools` is installed first.
5. Installing `IOBR` is not sufficient for a guaranteed offline run. Its
   deconvolution methods may fetch reference bundles on first use. Run the
   requested methods once while online to populate their cache, or set
   `RUN_TME_IOBR <- FALSE` in General (`RUN_IOBR <- FALSE` in the TME template)
   if the agreed analysis scope permits native ESTIMATE/ssGSEA only.

### Q: Notebook reports `could not find function "..."`

- Make sure the notebook's `LIB_DIR` points to the correct `RNAseq_lib/` directory.
- In current General, inspect the first configuration/loading cell and confirm
  that the selected backend contains `general_workflow.R`. A locked old backend
  may lack this API; do not combine a new notebook with unsupported old code.
- For topic notebooks, use their documented library-loading cell; cell numbers vary.

## Input Files

### Q: Error "Input file not found"

- Prefer an absolute `INPUT_FILE`. Relative input paths resolve from the native
  run directory, not the notebook or config directory; `./0-Data/` only works
  when that directory actually exists below the selected run root.
- In RStudio, use the Files pane to verify the file exists and the name is spelled correctly.

### Q: "Count columns contain non-numeric or missing values"

- Your count matrix must contain only integer raw counts in sample columns.
- Do not use TPM, FPKM, normalized values, or empty cells.
- Excel files sometimes convert gene IDs to dates; save as TSV/CSV if possible.

### Q: "SAMPLE_NAMES length must equal count columns"

- The number of sample names in `SAMPLE_NAMES` must exactly match the number of count columns.
- Check that `COUNT_COLS` or auto-detected columns are not including annotation columns such as `gene_biotype`.

## Experimental Design

### Q: "COMPARISONS contains group names not present in GROUP_LEVELS"

- The second and third values in each `COMPARISONS` entry must match names in `GROUP_LEVELS` exactly (case-sensitive).
- Example: if `GROUP_LEVELS = c("Control", "Treatment")`, a comparison should be `c("Treatment_vs_Control", "Treatment", "Control")`.

### Q: Paired design error "Some pair_id groups do not contain all conditions"

- Each `PAIR_ID` must appear once for every condition involved in the comparison.
- Check that `PAIR_ID` is the same length as `SAMPLE_NAMES` and correctly paired.

## DEG and Enrichment

### Q: 0 DEGs at all thresholds

- Verify group assignments are correct.
- Check the numerator and denominator in `COMPARISONS`, the model and sample QC.
- Inspect missing statistics, filtering and model diagnostics. Small groups do
  not by themselves establish the cause of NA values.
- Keep the planned primary threshold. Additional cutoffs may be declared as
  sensitivity/exploratory tiers with a reason; do not tune them solely to create
  positive results. Current General propagates all declared tiers downstream.

### Q: "GO ORA skipped: only X mapped Entrez IDs"

- The input gene list is too small for ORA. This is informational; the pipeline continues with other thresholds/comparisons.
- If your species is not human/mouse, the Entrez mapping database (`org.Hs.eg.db` / `org.Mm.eg.db`) will not work; you need a custom mapping.

### Q: GSEA returns very few or no terms

- Make sure the rank column (`GSEA_RANK_COLUMN`) exists in the result table. The default `"stat"` is the DESeq2 Wald statistic.
- Check that enough genes map to Entrez IDs.

## Visualization

### Q: Some PDF plots are missing

- Inspect `workflow_status.csv`, `workflow_jobs.csv` and `ORA_job_status.csv`
  in a current General run. Distinguish empty/not-applicable/disabled jobs from
  failures and incomplete execution; an absent plot alone does not prove a null result.
- Verify that `3-Visualization/` directory was created and you have write permission.

### Q: Batch PCA not generated

- `BATCH_VECTOR` must be non-NULL and have the same length as `SAMPLE_NAMES` / `ncol(vsd)`.
- Check that the batch-effect diagnostics cell ran after the PCA cell.

### Q: PDF plots fail with "failed to load cairo DLL" / X11 errors

- Inspect device support and the actual error. Tables already written may be
  usable, but a failed requested plotting stage leaves the workflow incomplete.
  Repair the required device dependencies and verify the affected plots before delivery.

### Q: HTML report is skipped

- Check `GENERATE_HTML_REPORT`. A requested General report failure is an error;
  it is not silently treated as a completed run. Rendering prefers Quarto and
  falls back to the bundled rmarkdown twin when available; a compatible renderer
  and its dependencies must actually be installed.
- Continue a failed report stage only with a verified unchanged workflow, or
  use the independent report renderer for completed saved results. An immutable
  finalized run should remain preserved; render revisions in a separate copy/output.

## TCGA / GEO

### Q: Clinical KM / survival plots fail with "object of type 'symbol' is not subsettable"

- This was a bug in `plot_km_by_group_pdf()` under R ≥ 4.x where the survfit formula was captured as a symbol. Update `RNAseq_lib/survival_utils.R` to the latest version — the formula is now inlined into the survfit call.

## TME deconvolution

### Q: ESTIMATE fails with "找不到对象 'common_genes'" (object 'common_genes' not found)

- `requireNamespace("estimate")` does not load the package's lazy-data objects, but `filterCommonGenes()` / `estimateScore()` use them directly. The template now calls `utils::data("common_genes", package = "estimate")` and `utils::data("SI_geneset", package = "estimate")` first. Update the notebook / template if you have an older copy.

### Q: ssGSEA fails with "object 'immune_gene_sets' not found"

- Older TME templates referenced an undefined `immune_gene_sets` variable. It is now a built-in constant in `RNAseq_lib/tme_utils.R` (28 immune signatures, Charoentong et al. 2017). Source `tme_utils.R` before the ssGSEA cell.



### Q: `GENE_ID_MAP_FILE` not found

- In the updated notebook, `GENE_ID_MAP_FILE` defaults to `NULL` and the ID map is derived automatically from `SummarizedExperiment::rowData(se)`.
- Only set it to a file path if you want to use a custom mapping.

### Q: GEO download fails

- Make sure `GEOquery` is installed via `install_dependencies.R`.
- Some GEO series are very large and require a stable network connection; consider downloading manually and using local-file mode.

## Maintenance migration (v0.11.1)

### Q: The runner refuses to reuse my directory

This protects old results, even if a new configuration disables their module.
Create a new `analysis/runs/<run_id>/` and point input paths to immutable source
files or a previous run. Do not copy a previous run's `1-DEG/` into the new run.
For supported downstream changes in a verified current General run, use
`derive_general_workflow()` or the General visualization wrapper. RunReview is
optional for existing/legacy runs; the report renderer handles technical reports.
Do not fabricate saved state to make a legacy run pass the new derivative contract.

### Q: GSEA has a nonempty table but no automatic plots

Check the companion `_quality.csv`. Tables retain all tested terms, including
unavailable statistics; automatic plots require valid IDs/statistics and BH FDR
significance. Zero significant terms is a valid negative result, not a reason to
lower the primary threshold. Unexpected analysis/network failures are different:
check the log and treat a required failed step as incomplete.

### Q: New results differ from v0.11.0

WGCNA hubs, mouse native CIBERSORT, true immune ssGSEA, TPM preparation and GSEA
input-overlap filtering received correctness fixes. limma now applies
`MIN_SAMPLE_FRAC`; set it to zero only when intentionally reproducing the old
edgeR-only filter. Use a new run and record its parent/change note; do not
rename or overwrite old results. See [FREEZE_AUDIT.md](FREEZE_AUDIT.md).
For fixes after that baseline, use [HISTORICAL_RESULT_REVIEW.md](HISTORICAL_RESULT_REVIEW.md)
and match the actual old revision, configuration and execution path.

## Still stuck?

Prepare the following information when asking for help:

1. Which step failed (parameter cell, DESeq2, enrichment, visualization?).
2. The full error message (red text in RStudio).
3. Your parameter configuration (screenshot or copied text).
4. The `sessionInfo.txt` file generated by the notebook.
5. The `Analysis_summary.txt` if it was produced.
