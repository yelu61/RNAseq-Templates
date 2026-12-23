# =============================================================================
# RNAseq_General — Analysis Configuration
# =============================================================================
# This is the ONLY file you need to edit for a new project.
# The General notebook and CLI load this file into the same workflow engine.
#
# Usage:
#   Rscript run_analysis.R                  # uses ./config.R
#   Rscript run_analysis.R other_config.R   # uses a different config
#
# Use the notebook to execute and inspect each formal analysis stage; the CLI
# executes those same stages in a batch. Both write a complete native run.
# =============================================================================

options(stringsAsFactors = FALSE)

# ---- 1.1 Species -------------------------------------------------------------
SPECIES        <- "mouse"          # "mouse" or "human"

# ---- 1.2 Data Input ----------------------------------------------------------
HANDOFF_FILE   <- NULL             # optional bulk-rnaseq-handoff/v1 manifest.json, relative to RUN_DIR
# In handoff mode set SPECIES, GROUP_LEVELS and COMPARISONS explicitly.
# The verified bundle supplies counts, features, sample metadata and column mappings.
INPUT_FILE     <- "./0-Data/featureCounts_merged_count.annot.tsv"
INPUT_FORMAT   <- "tsv"            # "tsv" or "excel"
GENE_NAME_COL  <- "gene_name"      # backward-compatible stable feature key
FEATURE_ID_COL <- NULL             # NULL uses GENE_NAME_COL; keep Ensembl IDs stable for modelling
FEATURE_ID_TYPE <- "symbol"       # "symbol", "ensembl", "entrez", or "other"
FEATURE_SYMBOL_COL <- NULL         # optional display/enrichment symbol column, e.g. "gene_symbol"
FEATURE_ENTREZ_COL <- NULL         # optional frozen Entrez column
FEATURE_ANNOTATION_FILE <- NULL    # optional CSV/TSV/XLSX annotation table keyed by FEATURE_ID_COL
BIOTYPE_COL    <- "gene_biotype"   # biotype column (set NULL to skip filtering)
BIOTYPE_FILTER <- "protein_coding" # biotype to keep
COUNT_COLS     <- NULL             # NULL = auto-detect; or e.g. c(2:10)

# Optional authoritative CSV/TSV: sample IDs must match raw count columns exactly.
# Required: sample, condition; optional: batch, pair_id, numeric covariates.
# With a table, SAMPLE_NAMES/GROUPS/BATCH_VECTOR/PAIR_ID below are replaced by it.
SAMPLE_METADATA_FILE <- NULL
SAMPLE_ID_COLUMN <- "sample"

# ---- 1.3 Experimental Design -------------------------------------------------
# Per-sample vectors below are matched to count columns POSITIONALLY: element i
# belongs to the i-th count column. Keep them in the same order as your count
# table columns. Safer alternative: give SAMPLE_NAMES/GROUPS/BATCH_VECTOR/
# PAIR_ID names — named vectors are aligned by sample name, so ordering
# mistakes become explicit errors instead of silent sample/annotation swaps.
SAMPLE_NAMES   <- c("EM_LPS_1", "EM_LPS_2", "EM_LPS_3",
                    "LPS_1", "LPS_2", "LPS_3",
                    "blank_1", "blank_2", "blank_3")
GROUPS         <- c(rep("EM_LPS", 3), rep("LPS", 3), rep("blank", 3))
GROUP_LEVELS   <- c("blank", "LPS", "EM_LPS")   # control level first

# Optional batch vector (same length as SAMPLE_NAMES) for batch diagnostics.
BATCH_VECTOR   <- NULL             # e.g. c("B1","B1","B2","B2", ...)

# Optional paired / repeated-measures design.
# PAIR_ID adds a subject block to the specified design. Other terms are retained.
PAIR_ID        <- NULL             # e.g. c("P1","P1","P2","P2","P3","P3")

# ---- 1.4 Sample QC and optional exclusion ------------------------------------
SAMPLE_EXCLUDE <- character(0)     # e.g. c("bad_sample_1")
MIN_LIBRARY_SIZE <- NULL           # e.g. 1e6; NULL = do not flag by this metric
MIN_DETECTED_GENES <- NULL         # e.g. 8000
MAX_ZERO_FRACTION <- NULL          # e.g. 0.80
MIN_MEDIAN_CORRELATION_Z <- -3     # flag if median sample-correlation z < this

# ---- 1.5 Comparisons ----------------------------------------------------------
# Each entry: c("output_name", "treatment", "control")
COMPARISONS    <- list(
  c("LPS_vs_Blank", "LPS",    "blank"),
  c("EM_vs_Blank",  "EM_LPS", "blank"),
  c("EM_vs_LPS",    "EM_LPS", "LPS")
)

# ---- 1.6 Thresholds -----------------------------------------------------------
DEG_PVALUE_COLUMN <- "padj"                 # "padj" (recommended) or "pvalue"
DEG_LFC_COLUMN    <- "log2FoldChange_raw"   # DEG calls/volcano/heatmap/ORA
GSEA_RANK_COLUMN  <- "stat"                 # preranked GSEA rank metric
DESEQ_ALPHA      <- 0.1                    # fixed independent-filtering alpha; not derived from tiers
ANALYSIS_SEED    <- 123L
THRESHOLD_GRID <- data.frame(
  name     = c("strict", "standard", "loose"),
  p_cutoff = c(0.01, 0.05, 0.10),
  log2fc   = c(1.5, 1.0, 0.5),
  p_column = c("padj", "padj", "padj"),
  stringsAsFactors = FALSE
)
# Optional per-row `p_column` overrides DEG_PVALUE_COLUMN for that tier only.
# Low-DEG projects can append an EXPLORATORY nominal-p tier so ORA still has a
# gene list to work with, e.g. add a row:
#   name = "exploratory", p_cutoff = 0.05, log2fc = 0.5, p_column = "pvalue"
# Nominal-p tiers are hypothesis-generation only: never set one as
# DEFAULT_THRESHOLD, and treat any ORA result from it as exploratory until it
# is confirmed at an adjusted-P tier or by rank-based (GSEA/GSVA) evidence.
DEFAULT_THRESHOLD <- "standard"             # must be one of THRESHOLD_GRID$name

MIN_COUNT      <- 10                        # keep genes with count >= this in enough samples
DESIGN_FORMULA <- ~ condition               # additive metadata columns, e.g. ~ age + batch + condition
# Optional categorical condition * factor. Give every comparison a named
# simple effect (one level) or difference of effects (two levels).
INTERACTION_FACTOR <- NULL          # e.g. "arm"
INTERACTION_CONTRASTS <- list()     # e.g. list(delta=c(Drug=1, Placebo=-1))
RUN_INTERACTION_LRT <- FALSE        # omnibus test removing only the interaction
PAIRWISE_TEST_METHOD <- "t.test"            # GSVA / single-gene plots only
PAIRWISE_P_ADJUST_METHOD <- "BH"            # use "none" only for exploratory checks

# ---- 1.7 GSVA: custom gene sets ----------------------------------------------
# Edit freely. Matching to expression rownames is case-insensitive.
custom_gene_sets <- list(
  M1_markers            = c("Cd86", "Cd80", "Tnf", "Il1b", "Il6", "Nos2", "Cxcl10", "Cxcl9", "Stat1", "Irf5", "Cd68"),
  M2_markers            = c("Mrc1", "Arg1", "Cd163", "Msr1", "Il10", "Tgfb1", "Stat6", "Irf4", "Pparg", "Chil3", "Retnla"),
  Inflammatory_response = c("Il1b", "Il6", "Tnf", "Il12b", "Cxcl1", "Cxcl2", "Ccl2", "Ptgs2", "Nfkb1", "Nfkbia"),
  Anti_inflammatory     = c("Il10", "Tgfb1", "Il4ra", "Stat6", "Socs1", "Socs3")
)

# ---- 1.8 Key genes for single-gene plots --------------------------------------
KEY_GENES <- c("Tnf", "Il1b", "Il6", "Cxcl10", "Nos2", "Ptgs2", "Mrc1", "Arg1", "Cd163", "Il10")

# ---- 1.9 Advanced analysis switches -------------------------------------------
TF_P_CUTOFF           <- 0.05    # TF activity has its own fixed testing threshold
TF_ACTIVITY_DIFF_CUTOFF <- 1.0     # independent of DEG threshold tiers
RUN_TF_ANALYSIS        <- FALSE   # TF activity (requires dorothea + viper)
RUN_ORA               <- TRUE
RUN_GSEA              <- TRUE
RUN_GSVA              <- TRUE
RUN_KEGG              <- TRUE    # FALSE explicitly disables KEGG in ORA and GSEA
# Optional three-group expression-reversal analysis. Set RUN_REVERSAL <- TRUE
# and define one or more normal/disease/intervention triplets. The module reuses
# the configured DESeq2 contrasts and writes its tables below 1-DEG/reversal/.
RUN_REVERSAL           <- FALSE
REVERSAL_ANALYSES      <- list()
# NULL leaves recovery as directional/partial/overshoot. Set a prespecified
# log2FC margin to label estimates close to normal as near_normal_estimate.
REVERSAL_NORMALIZATION_MARGIN <- NULL
# Optional threshold-free directional P-value merging. This requires the
# ActivePathways CRAN package and uses raw DESeq2 p-values from the two
# reversal contrasts. The cutoff is applied only after DPM merging and BH.
RUN_REVERSAL_DPM       <- FALSE
REVERSAL_DPM_PADJ_CUTOFF <- 0.05
GO_REFERENCE          <- NULL    # frozen Entrez TERM2GENE table/list/GSON/RDS; NULL uses local OrgDb
KEGG_REFERENCE        <- NULL    # same formats; NULL uses live KEGG (not duplicate-eligible)
# Optional named registry for GO branches, Hallmark, Reactome, KEGG variants,
# or other frozen Entrez TERM2GENE/GSON collections. NULL preserves the legacy
# GO/KEGG configuration above. Each entry accepts type (GO/KEGG/CUSTOM),
# reference, ontology, run_ora, run_gsea, min_size, max_size, ora_min_genes,
# ora_p_cutoff, ora_q_cutoff, gsea_fdr_cutoff and version.
ENRICHMENT_COLLECTIONS <- NULL
ORA_UNIVERSE_MODE <- "eligible_tested" # genes with finite tier-specific P/FDR and collection mapping
GROUP_COLORS          <- NULL    # optional named colors for all GROUP_LEVELS
RUN_COMPARECLUSTER     <- TRUE    # all tiers; views reuse ORA tables; requires >= 2 comparisons
COMPARECLUSTER_ONTOLOGY <- "BP"   # "BP", "MF", "CC", or "ALL"

# ---- 1.9b Tumor microenvironment (TME) deconvolution --------------------------
# Deconvolution works on TPM (not the VST matrix used elsewhere), so it needs
# per-gene lengths from your annotation. VST/rlog cannot be inverted to TPM and
# is rejected. Mouse human-reference inputs use local babelgene by default.
# Set RUN_TME <- FALSE to skip the whole block.
RUN_TME          <- FALSE
TME_GENE_ID_COLUMN <- NULL        # NULL: prefer gene_id/Geneid, otherwise GENE_NAME_COL; IDs must be unique
TME_GENE_LENGTH_COLUMN <- "Length" # counting-compatible exonic/effective length; required for counts
TME_GENE_LENGTH_UNIT   <- "bp"    # "bp" or "kb" (only when TME_GENE_LENGTH_COLUMN is set)
TME_ALLOW_INTERVAL_LENGTH <- FALSE # opt in only if counts quantify whole intervals
TME_GENE_START_COL     <- "gene_start"  # only used by the explicit interval mode
TME_GENE_END_COL       <- "gene_end"
RUN_TME_ESTIMATE <- TRUE          # native ESTIMATE immune/stromal scores
RUN_TME_IOBR     <- TRUE          # IOBR multi-algorithm deconvolution
# Offline-stable defaults. xcell needs a live biomaRt lookup; opt in only when
# that network dependency is acceptable and its reference retrieval is verified.
TME_IOBR_METHODS <- c("estimate", "cibersort", "epic", "mcpcounter")
TME_IOBR_PERM    <- 1000
RUN_TME_SSGSEA   <- TRUE          # ssGSEA over 28 built-in immune signatures
# Mouse->human ortholog mapping cache (.rds path). The first run queries biomaRt
# online and writes the mapping here; later runs are offline-deterministic.
# NULL = use installed babelgene data offline, consistently with the TME runner.
TME_ORTHOLOG_CACHE <- NULL        # e.g. file.path(PROJECT_ROOT, "data/processed/mouse_human_orthologs.rds")

# ---- 1.10 Excel export --------------------------------------------------------
EXPORT_EXCEL <- TRUE              # write multi-threshold DEG table to 1-DEG/DEG_results.xlsx

# ---- 1.11 HTML report ----------------------------------------------------------
GENERATE_HTML_REPORT <- TRUE      # render RNAseq_report.html (needs quarto CLI or rmarkdown)
REPORT_TITLE <- "RNA-seq Analysis Report"
SCAFFOLD_REPORT_INTERPRETATION <- FALSE  # first run only: create editable per-section report notes

# ---- 1.12 Run lifecycle ------------------------------------------------------
# These fields describe this run; they do not change the statistical analysis.
# Rebuild analysis/runs/RUN_REGISTRY.csv with tools/build_run_registry.R.
RUN_ROLE        <- "candidate"    # candidate/canonical/sensitivity/repro_check/superseded
PARENT_RUN_ID   <- NA_character_  # source run for a sensitivity or replacement run
RUN_CHANGE_NOTE <- ""             # concise reason this run differs from its parent
RUN_RETENTION   <- "full"         # full/slim/metadata_only; never pruned automatically

# =============================================================================
# Derived values & validation (normally no need to edit below this line)
# =============================================================================
if (!all(c("name", "p_cutoff", "log2fc") %in% colnames(THRESHOLD_GRID))) {
  stop("THRESHOLD_GRID must contain name, p_cutoff, and log2fc columns.")
}
if (!DEG_PVALUE_COLUMN %in% c("padj", "pvalue")) stop("DEG_PVALUE_COLUMN must be 'padj' or 'pvalue'.")
if (!is.character(DEG_LFC_COLUMN) || length(DEG_LFC_COLUMN) != 1) stop("DEG_LFC_COLUMN must be a single column name.")
if (any(duplicated(THRESHOLD_GRID$name))) stop("THRESHOLD_GRID$name must be unique.")
if (!DEFAULT_THRESHOLD %in% THRESHOLD_GRID$name) stop("DEFAULT_THRESHOLD must be one of THRESHOLD_GRID$name.")
if ("p_column" %in% colnames(THRESHOLD_GRID)) {
  bad_col <- !is.na(THRESHOLD_GRID$p_column) & !THRESHOLD_GRID$p_column %in% c("padj", "pvalue")
  if (any(bad_col)) stop("THRESHOLD_GRID$p_column must be 'padj' or 'pvalue' (or NA to inherit DEG_PVALUE_COLUMN).")
  default_row_p_col <- THRESHOLD_GRID$p_column[THRESHOLD_GRID$name == DEFAULT_THRESHOLD]
  if (!is.na(default_row_p_col) && default_row_p_col == "pvalue") {
    warning("DEFAULT_THRESHOLD uses nominal pvalue; nominal-p tiers are exploratory and should not headline the analysis.")
  }
}
if (!RUN_ROLE %in% c("candidate", "canonical", "sensitivity", "repro_check", "superseded")) {
  stop("RUN_ROLE must be candidate/canonical/sensitivity/repro_check/superseded.")
}
if (!RUN_RETENTION %in% c("full", "slim", "metadata_only")) {
  stop("RUN_RETENTION must be full/slim/metadata_only.")
}

default_threshold_config <- THRESHOLD_GRID[THRESHOLD_GRID$name == DEFAULT_THRESHOLD, ]
DEG_P_CUTOFF  <- default_threshold_config$p_cutoff
DEG_LFC_CUTOFF <- default_threshold_config$log2fc
DEFAULT_DEG_PVALUE_COLUMN <- if ("p_column" %in% colnames(default_threshold_config) &&
                                 !is.na(default_threshold_config$p_column[[1]]) &&
                                 nzchar(default_threshold_config$p_column[[1]])) {
  default_threshold_config$p_column[[1]]
} else {
  DEG_PVALUE_COLUMN
}
PADJ_THRESH   <- DEG_P_CUTOFF     # backward-compatible aliases used by TF section
LOG2FC_THRESH <- DEG_LFC_CUTOFF

cat("Configuration loaded:", length(SAMPLE_NAMES), "samples,",
    length(COMPARISONS), "comparisons, default threshold =", DEFAULT_THRESHOLD,
    "(", DEFAULT_DEG_PVALUE_COLUMN, ")\n")
