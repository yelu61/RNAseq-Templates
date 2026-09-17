# -*- coding: utf-8 -*-
# ---
# jupyter:
#   jupytext:
#     formats: ipynb,R:percent
#     text_representation:
#       extension: .R
#       format_name: percent
#       format_version: '1.3'
#       jupytext_version: 1.15.2
#   kernelspec:
#     display_name: R
#     language: R
#     name: ir
# ---

# %% [markdown]
# # RNAseq General — existing-run review
#
# This notebook is the read-only companion to the complete analysis notebook.
# It reviews one completed notebook or CLI run, replots selected genes, and optionally
# recalculates user-supplied gene-set scores. It never fits the core statistical
# model and never writes into the source run directory.

# %% [markdown]
# ## 1. Review parameters — edit here

# %%
PROJECT_ROOT <- Sys.getenv("RNASEQ_PROJECT_ROOT", unset = normalizePath(".", mustWork = TRUE))
RUN_DIR <- Sys.getenv("RNASEQ_RUN_DIR",
                      unset = file.path(PROJECT_ROOT, "analysis", "runs", "<run_id>"))
REVIEW_OUTDIR <- Sys.getenv("RNASEQ_REVIEW_OUTDIR",
                            unset = file.path(PROJECT_ROOT, "analysis", "notebook_output", "run_review", "<run_id>"))

PRIMARY_THRESHOLD <- NULL          # NULL = DEFAULT_THRESHOLD from the source run
COMPARISON <- NULL                 # NULL = first source-configured comparison
DESCRIPTIVE_ONLY <- FALSE          # TRUE permits legacy review without new statistical tests
KEY_GENES <- c("Tnf", "Il1b", "Cxcl10", "Mrc1", "Arg1")

RUN_CUSTOM_GSVA <- FALSE
CUSTOM_GENE_SETS <- list(
  Inflammatory_response = c("Il1b", "Il6", "Tnf", "Cxcl1", "Cxcl2", "Ccl2"),
  Anti_inflammatory = c("Il10", "Tgfb1", "Mrc1", "Arg1", "Cd163")
)

# %% [markdown]
# ## 2. Read-only guard and shared plotting library

# %%
run_dir <- normalizePath(path.expand(RUN_DIR), mustWork = TRUE)
review_outdir <- normalizePath(path.expand(REVIEW_OUTDIR), mustWork = FALSE)
if (identical(run_dir, review_outdir) || startsWith(review_outdir, paste0(run_dir, .Platform$file.sep))) {
  stop("REVIEW_OUTDIR must be outside RUN_DIR; the completed run is read-only.")
}
required <- c("1-DEG/vsd_matrix.csv", "1-DEG/colData.csv", "Analysis_summary.txt")
missing <- required[!file.exists(file.path(run_dir, required))]
if (length(missing)) stop("RUN_DIR is incomplete; missing: ", paste(missing, collapse = ", "))
dir.create(review_outdir, recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(review_outdir, "figures"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(review_outdir, "tables"), recursive = TRUE, showWarnings = FALSE)

lib_dir <- Sys.getenv("RNASEQ_LIB_DIR", unset = file.path(PROJECT_ROOT, "RNAseq_lib"))
if (!dir.exists(lib_dir)) stop("Set RNASEQ_LIB_DIR to the RNAseq-Templates/RNAseq_lib directory.")
source(file.path(lib_dir, "plot_utils.R"))
source(file.path(lib_dir, "pathway_utils.R"))
source(file.path(lib_dir, "general_review_utils.R"))

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
})
theme_set(theme_publication())

# %% [markdown]
# ## 3. Load the saved expression matrix and design

# %%
vsd_df <- read.csv(file.path(run_dir, "1-DEG", "vsd_matrix.csv"),
                   check.names = FALSE, stringsAsFactors = FALSE)
gene_col <- colnames(vsd_df)[[1]]
vsd_mat <- as.matrix(vsd_df[, -1, drop = FALSE])
storage.mode(vsd_mat) <- "double"
rownames(vsd_mat) <- vsd_df[[gene_col]]

coldata <- read.csv(file.path(run_dir, "1-DEG", "colData.csv"),
                    check.names = FALSE, stringsAsFactors = FALSE)
review_design <- load_general_review_design(run_dir, coldata, colnames(vsd_mat), DESCRIPTIVE_ONLY)
coldata <- review_design$coldata
review_group <- setNames(as.character(coldata$condition), coldata$sample)
group_levels <- review_design$group_levels
group_colors <- review_design$group_colors
if (is.null(group_colors)) group_colors <- make_group_colors(group_levels)
if (is.null(PRIMARY_THRESHOLD)) PRIMARY_THRESHOLD <- review_design$default_threshold
if (is.null(PRIMARY_THRESHOLD)) stop("Set PRIMARY_THRESHOLD explicitly for a legacy run without a saved default.")

manifest_file <- file.path(run_dir, "run_manifest.csv")
run_manifest <- if (file.exists(manifest_file)) read.csv(manifest_file, stringsAsFactors = FALSE) else NULL
list(run = basename(run_dir), samples = ncol(vsd_mat), genes = nrow(vsd_mat),
     groups = table(coldata$condition), manifest = run_manifest)

# %% [markdown]
# ## 4. Review saved differential-expression results

# %%
deg_files <- list.files(file.path(run_dir, "1-DEG", PRIMARY_THRESHOLD),
                        pattern = "^DEG_results_.*[.]csv$", full.names = TRUE)
if (!length(deg_files)) stop("No DEG result files found for threshold: ", PRIMARY_THRESHOLD)
comparison_names <- sub("[.]csv$", "", sub("^DEG_results_", "", basename(deg_files)))
if (is.null(COMPARISON)) COMPARISON <- if (length(review_design$comparison_names)) {
  review_design$comparison_names[[1]]
} else comparison_names[[1]]
if (!isTRUE(DESCRIPTIVE_ONLY) && !COMPARISON %in% review_design$comparison_names) {
  stop("COMPARISON is absent from the source configuration.")
}
deg_file <- deg_files[match(COMPARISON, comparison_names)]
if (is.na(deg_file)) stop("Unknown COMPARISON. Available: ", paste(comparison_names, collapse = ", "))
marked_file <- file.path(run_dir, "1-DEG", "marked", PRIMARY_THRESHOLD,
                         paste0("DESeq2_marked_", COMPARISON, ".csv"))
if (file.exists(marked_file)) deg_file <- marked_file
# New runs expose full marked tables explicitly; historical tier tables remain readable.
deg <- read.csv(deg_file, stringsAsFactors = FALSE, check.names = FALSE)
deg_counts <- table(factor(deg$significance, levels = c("Up", "Down", "Not_Sig")))
p_column <- review_design$pvalue_column
if (is.null(p_column)) p_column <- "padj"  # Saved-table ordering only; never used to infer a new test.
th <- review_design$threshold_grid
if (!is.null(th) && "p_column" %in% names(th)) {
  override <- th$p_column[th$name == PRIMARY_THRESHOLD]
  if (length(override) == 1L && !is.na(override) && nzchar(override)) p_column <- override
}
lfc_column <- review_design$lfc_column
if (is.null(lfc_column)) lfc_column <- if ("log2FoldChange_raw" %in% names(deg)) "log2FoldChange_raw" else "log2FoldChange"
top_deg <- deg[order(deg[[p_column]], -abs(deg[[lfc_column]])), , drop = FALSE]
head(top_deg, 20)
deg_counts

# %% [markdown]
# ## 5. Selected-gene visualization from the saved VST matrix

# %%
genes_present <- intersect(KEY_GENES, rownames(vsd_mat))
if (length(genes_present)) {
  gene_long <- melt_gene_expression(vsd_mat, genes_present, review_group)
  gene_long$condition <- factor(gene_long$condition, levels = group_levels)
  if (!is.null(review_design$pair_id)) gene_long$pair_id <- review_design$pair_id[gene_long$sample]
  gene_stats <- if (isTRUE(DESCRIPTIVE_ONLY)) data.frame() else pathway_group_comparison(
    vsd_mat[genes_present, , drop = FALSE], group = review_group, group_levels = group_levels,
    comparisons = review_design$comparison_pairs, method = review_design$method,
    p_adjust_method = review_design$p_adjust_method, pair_id = review_design$pair_id,
    sample_metadata = if (!is.null(review_design$score_design)) coldata else NULL,
    design_formula = review_design$score_design)
  if (nrow(gene_stats)) gene_stats$Gene <- gene_stats$Pathway
  write.csv(gene_stats, file.path(review_outdir, "tables", "Selected_genes_statistics.csv"), row.names = FALSE)
  plot_group_boxplot_pdf(
    gene_long, value_col = "value", group_col = "condition", facet_col = "Gene",
    filename = file.path(review_outdir, "figures", "Selected_genes.pdf"),
    group_colors = group_colors, comparisons = review_design$comparison_pairs,
    method = review_design$method, p_adjust_method = review_design$p_adjust_method,
    pair_col = if (is.null(review_design$pair_id)) NULL else "pair_id",
    stat_table = gene_stats,
    title = "Selected genes — source-configured comparisons", ylab = "VST expression"
  )
}
data.frame(requested = KEY_GENES, present = KEY_GENES %in% rownames(vsd_mat))

# %% [markdown]
# ## 6. Inspect existing pathway and TME outputs

# %%
read_if_present <- function(...) {
  path <- file.path(run_dir, ...)
  if (file.exists(path)) read.csv(path, stringsAsFactors = FALSE, check.names = FALSE) else NULL
}
gsva_saved <- read_if_present("2-GSEA", "GSVA_group_comparison.csv")
gsea_go <- read_if_present("2-GSEA", paste0("GSEA_GO_", COMPARISON, ".csv"))
tme_files <- if (dir.exists(file.path(run_dir, "4-TME"))) {
  list.files(file.path(run_dir, "4-TME"), recursive = TRUE)
} else character(0)

if (!is.null(gsva_saved)) head(gsva_saved[order(gsva_saved$p.adj), ], 20)
if (!is.null(gsea_go)) head(gsea_go[order(gsea_go$p.adjust), ], 20)
tme_files

# %% [markdown]
# ## 7. Optional custom GSVA derived from the saved VST matrix
#
# This is a new exploratory derivative. It is written only to REVIEW_OUTDIR and
# must not be confused with the custom gene sets frozen in the source run.

# %%
if (isTRUE(RUN_CUSTOM_GSVA)) {
  custom_scores <- score_gene_sets(vsd_mat, CUSTOM_GENE_SETS, method = "gsva", min_size = 3)
  custom_stats <- if (isTRUE(DESCRIPTIVE_ONLY)) NULL else pathway_group_comparison(
    custom_scores, group = review_group, group_levels = group_levels,
    comparisons = review_design$comparison_pairs,
    method = review_design$method, p_adjust_method = review_design$p_adjust_method,
    pair_id = review_design$pair_id,
    sample_metadata = if (!is.null(review_design$score_design)) coldata else NULL,
    design_formula = review_design$score_design
  )
  write.csv(data.frame(gene_set = rownames(custom_scores), custom_scores, check.names = FALSE),
            file.path(review_outdir, "tables", "custom_GSVA_scores.csv"), row.names = FALSE)
  if (!is.null(custom_stats)) write.csv(custom_stats,
    file.path(review_outdir, "tables", "custom_GSVA_group_comparison.csv"), row.names = FALSE)
  plot_expression_heatmap_pdf(
    custom_scores, file.path(review_outdir, "figures", "custom_GSVA_heatmap.pdf"),
    title = "Review-only custom GSVA", group = as.character(coldata$condition),
    group_levels = group_levels, group_colors = group_colors,
    scale_rows = FALSE, show_row_names = TRUE, show_column_names = TRUE,
    width = 8, height = max(4, 0.6 * nrow(custom_scores) + 2)
  )
  custom_stats
}

# %% [markdown]
# ## 8. Review provenance

# %%
provenance <- data.frame(
  source_run_id = basename(run_dir),
  source_manifest_md5 = if (file.exists(manifest_file)) unname(tools::md5sum(manifest_file)) else NA_character_,
  source_design = review_design$source,
  source_design_md5 = if (!is.na(review_design$source_file)) unname(tools::md5sum(review_design$source_file)) else NA_character_,
  descriptive_only = isTRUE(DESCRIPTIVE_ONLY),
  pairwise_test = if (isTRUE(DESCRIPTIVE_ONLY)) NA_character_ else if (!is.null(review_design$score_design)) "additive linear model" else review_design$method,
  score_design = if (is.null(review_design$score_design)) NA_character_ else paste(deparse(review_design$score_design), collapse = " "),
  p_adjust_method = if (isTRUE(DESCRIPTIVE_ONLY)) NA_character_ else review_design$p_adjust_method,
  paired = !is.null(review_design$pair_id),
  statistical_comparisons = paste(vapply(review_design$comparison_pairs, paste, character(1), collapse = " -> "), collapse = "; "),
  comparison = COMPARISON,
  threshold = PRIMARY_THRESHOLD,
  custom_gsva_ran = isTRUE(RUN_CUSTOM_GSVA),
  reviewed_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
  stringsAsFactors = FALSE
)
write.csv(provenance, file.path(review_outdir, "review_provenance.csv"), row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(review_outdir, "sessionInfo.txt"))
provenance
