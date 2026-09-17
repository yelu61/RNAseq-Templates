.topic_notebook_cells <- function(topic) {
  repo <- rprojroot::find_root(rprojroot::is_git_root)
  notebook <- jsonlite::fromJSON(file.path(repo, "notebooks", paste0("RNAseq_", topic, "_Template.ipynb")),
    simplifyVector = FALSE)
  lapply(notebook$cells, function(cell) if (cell$cell_type == "code") paste0(unlist(cell$source), collapse = "") else NULL)
}

.topic_notebook_calls <- function(code, function_name) {
  found <- list()
  walk <- function(x) {
    if (missing(x)) return(invisible(NULL))
    if (is.call(x) && is.symbol(x[[1]]) && identical(as.character(x[[1]]), function_name)) {
      found[[length(found) + 1L]] <<- x
    }
    if (is.call(x) || is.expression(x) || is.pairlist(x)) for (part in as.list(x)) walk(part)
  }
  walk(parse(text = code))
  found
}

test_that("all four specialized notebook code cells parse", {
  for (topic in c("TME_Deconvolution", "TimeCourse", "TCGA_GEO", "WGCNA")) {
    for (code in Filter(Negate(is.null), .topic_notebook_cells(topic))) expect_silent(parse(text = code))
  }
})

test_that("TME notebook uses matching feature length and the verified original immune reference", {
  cells <- .topic_notebook_cells("TME_Deconvolution")
  root <- tempfile("tme-notebook-"); dir.create(root)
  withr::local_dir(root)
  on.exit(unlink(root, recursive = TRUE), add = TRUE)
  e <- new.env(parent = environment())
  eval(parse(text = cells[[3]]), e)
  e$OUTDIR <- root
  e$raw_annot <- data.frame(gene_id = c("g1", "g2"), Length = c(1000, 1000),
    gene_start = c(1, 1), gene_end = c(1000, 100000), S1 = c(100, 100), S2 = c(50, 50))
  e$count_col_names <- c("S1", "S2")
  length_call <- .topic_notebook_calls(cells[[7]], "build_tme_tpm")[[1]]
  tpm <- eval(length_call, e)
  expect_equal(as.numeric(tpm[, "S1"]), c(500000, 500000))
  expect_false(e$ALLOW_INTERVAL_LENGTH)
  e$GENE_LENGTH_COLUMN <- "missing_length"
  expect_error(eval(length_call, e), "not found|missing")

  received <- NULL
  e$RUN_SSGSEA <- TRUE
  e$expr_tme <- matrix(1, 1, 1)
  e$run_tme_ssgsea <- function(expr, gene_sets, outdir) {
    received <<- gene_sets
    list(gene_sets = list(), scores = NULL)
  }
  eval(parse(text = cells[[17]]), e)
  expect_equal(length(received), 28)
  expect_equal(sum(lengths(received)), 782)
  expect_equal(received, load_immune_gene_sets())
  provenance <- read.csv(file.path(root, "ssGSEA_reference_provenance.csv"))
  expect_equal(provenance$md5, unname(tools::md5sum(immune_signature_reference_file())))
  expect_equal(provenance$genes, 782)
})

test_that("TME notebook passes one global statistics family to every comparison plot", {
  cells <- .topic_notebook_cells("TME_Deconvolution")
  code <- paste(Filter(Negate(is.null), cells), collapse = "\n")
  for (name in c("plot_tme_boxplot_pdf", "plot_tme_per_celltype_pdf", "plot_estimate_boxplot_pdf", "plot_group_boxplot_pdf")) {
    calls <- .topic_notebook_calls(code, name)
    expect_gt(length(calls), 0)
    for (call in calls) expect_true("stat_table" %in% names(call))
  }
  root <- tempfile("tme-notebook-stats-"); dir.create(root)
  on.exit(unlink(root, recursive = TRUE), add = TRUE)
  e <- new.env(parent = environment())
  e$OUTDIR <- root; e$GROUP_COLUMN <- "condition"
  e$score_comparisons <- combn(c("A", "B", "C"), 2, simplify = FALSE)
  e$score_long <- data.frame(condition = rep(rep(c("A", "B", "C"), each = 3), 2),
    signature = rep(c("X", "Y"), each = 9),
    score = c(1, 2, 4, 4, 5, 6, 8, 10, 12, 3, 2, 4, 4, 3, 6, 2, 4, 6))
  stats <- eval(.topic_notebook_calls(cells[[19]], "build_tme_statistics")[[1]], e)
  expect_equal(nrow(stats), 6)
  expect_equal(stats$p.adj, p.adjust(stats$p, "BH"))
  e$tme_statistics <- list(ssgsea = stats)
  e$group_colors <- c(A = "red", B = "green", C = "blue")
  e$plot_group_boxplot_pdf <- function(...) list(...)
  args <- eval(.topic_notebook_calls(cells[[19]], "plot_group_boxplot_pdf")[[1]], e)
  expect_equal(args$stat_table, stats)
  expect_true(file.exists(file.path(root, "ssGSEA_statistics.csv")))
})

test_that("TimeCourse notebook retains requested subject metadata and selection cutoffs", {
  cells <- .topic_notebook_cells("TimeCourse")
  root <- tempfile("timecourse-notebook-"); dir.create(root)
  withr::local_dir(root)
  on.exit(unlink(root, recursive = TRUE), add = TRUE)
  e <- new.env(parent = environment())
  eval(parse(text = cells[[3]]), e)
  e$OUTDIR <- root; e$RAW_COUNTS_FILE <- file.path(root, "counts.tsv")
  e$COUNT_META_FILE <- file.path(root, "meta.csv")
  e$SUBJECT_COL <- "patient_id"; e$TIME_LEVELS <- c("T0", "T1")
  e$DEG_PADJ_CUTOFF <- 0.01; e$DEG_LFC_CUTOFF <- 1
  counts <- data.frame(gene_name = c("A", "B", "C"), S1 = 20:22, S2 = 21:23,
    S3 = 30:32, S4 = 33:35)
  write.table(counts, e$RAW_COUNTS_FILE, row.names = FALSE, quote = FALSE, sep = "\t")
  metadata <- data.frame(sample = paste0("S", 1:4), time = rep(c("T0", "T1"), each = 2),
    condition = "one_condition")
  write.csv(metadata, e$COUNT_META_FILE, row.names = FALSE)
  expect_error(eval(parse(text = cells[[13]]), e), "patient_id")
  metadata$patient_id <- rep(c("P1", "P2"), 2)
  write.csv(metadata, e$COUNT_META_FILE, row.names = FALSE)
  recorded <- NULL
  e$run_timepoint_vs_baseline_deseq2 <- function(...) {
    recorded <<- list(...)
    result <- list(time_T1_vs_T0 = data.frame(gene_name = c("A", "B", "C"), padj = c(0.001, 0.02, 0.005),
      log2FoldChange_shrunken = c(2, 2, 0.7)))
    attr(result, "model_contract") <- list(samples = recorded$col_data,
      design_formula = "~ patient_id + time", experimental_unit = "patient_id", baseline_time = "T0")
    result
  }
  e$plot_timepoint_deg_summary_pdf <- function(...) invisible(NULL)
  e$plot_volcano_pdf <- function(...) invisible(NULL)
  eval(parse(text = cells[[13]]), e)
  expect_equal(recorded$subject_col, "patient_id")
  expect_equal(recorded$col_data$patient_id, metadata$patient_id)
  expect_null(recorded$condition_col)
  summary <- read.csv(file.path(root, "1-DEG_Timepoint", "Timepoint_DEG_summary.csv"))
  expect_equal(summary$Total, 1)
  expect_equal(summary$p_cutoff, 0.01)
  expect_equal(summary$lfc_cutoff, 1)
  expect_true(file.exists(file.path(root, "1-DEG_Timepoint", "Timepoint_model_contract.rds")))
})

test_that("TCGA notebook routes GDC annotation through sample-column-only symbolization", {
  skip_if_not_installed("SummarizedExperiment")
  cells <- .topic_notebook_cells("TCGA_GEO")
  mat <- matrix(1:6, nrow = 3, dimnames = list(paste0("ENSG", 1:3), c("S1", "S2")))
  e <- new.env(parent = environment())
  e$se <- SummarizedExperiment::SummarizedExperiment(assays = list(unstranded = mat, tpm = mat),
    rowData = S4Vectors::DataFrame(gene_id = rownames(mat), gene_name = c("A", "B", "A"), gene_type = "protein_coding"))
  e$id_map <- eval(.topic_notebook_calls(cells[[7]], "build_id_map_from_se")[[1]], e)
  e$assays_list <- list(unstranded = mat, tpm = mat)
  e$counts_assay <- "unstranded"; e$tpm_assay <- "tpm"
  for (call in .topic_notebook_calls(cells[[7]], "symbolize_and_dedup")) {
    result <- eval(call, e)
    expect_equal(colnames(result), c("S1", "S2"))
    expect_true(all(vapply(result, is.numeric, logical(1))))
    expect_equal(as.numeric(result["A", ]), as.numeric(mat["ENSG3", ]))
  }
})

test_that("TCGA notebook constructs a selected patient-level endpoint once", {
  cells <- .topic_notebook_cells("TCGA_GEO")
  root <- tempfile("tcga-notebook-"); dir.create(root)
  on.exit(unlink(root, recursive = TRUE), add = TRUE)
  e <- new.env(parent = environment())
  e$OUTDIR <- root
  e$clinical <- data.frame(barcode = c("A1", "A2", "B1", "C1"), patient = c("P1", "P1", "P2", "P3"),
    tissue_type = "Tumor", vital_status = c("ALIVE", "ALIVE", "DEAD", "UNKNOWN"),
    days_to_death = c(NA, NA, 100, NA), days_to_last_follow_up = c(100, 110, 90, 50))
  e$SURVIVAL_PATIENT_COL <- "patient"; e$SURVIVAL_SELECTED_SAMPLES <- c("A2", "B1", "C1")
  e$SURVIVAL_ADDITIONAL_FOLLOWUP_COLS <- NULL
  e$GENES_FOR_SURVIVAL <- character(); e$CLINICAL_VARS_FOR_KM <- character()
  eval(parse(text = cells[[17]]), e)
  expect_equal(e$surv_df$barcode, c("A2", "B1"))
  expect_equal(e$surv_df$time, c(110, 100))
  expect_equal(e$surv_df$status, c(0L, 1L))
  excluded <- read.csv(file.path(root, "survival_exclusions.csv"))
  expect_setequal(excluded$reason, c("not_selected_sample", "unknown_vital_status"))
  expect_true(file.exists(file.path(root, "survival_analysis_cohort.csv")))
  code <- paste(Filter(Negate(is.null), cells), collapse = "\n")
  expect_length(.topic_notebook_calls(code, "prepare_tcga_survival"), 1)
  expect_length(.topic_notebook_calls(code, "plot_km_by_median_pdf"), 1)
})

test_that("WGCNA notebook keeps signed-hybrid adjacency distinct from a supported TOM", {
  skip_if_not_installed("WGCNA")
  was_attached <- "package:WGCNA" %in% search()
  suppressPackageStartupMessages(library(WGCNA))
  if (!was_attached) on.exit(detach("package:WGCNA"), add = TRUE)
  cells <- .topic_notebook_cells("WGCNA")
  e <- new.env(parent = environment())
  e$blockwiseModules <- WGCNA::blockwiseModules
  set.seed(28)
  latent <- matrix(rnorm(20 * 2), 20, 2)
  e$datExpr <- cbind(matrix(rep(latent[, 1], 30), 20), matrix(rep(latent[, 2], 30), 20)) + matrix(rnorm(20 * 60, sd = 0.1), 20)
  colnames(e$datExpr) <- paste0("G", 1:60)
  e$soft_power <- 6; e$NETWORK_TYPE <- "signed hybrid"; e$TOM_TYPE <- "signed"
  e$MIN_MODULE_SIZE <- 10; e$MERGE_CUT_HEIGHT <- 0.25
  result <- suppressWarnings(eval(.topic_notebook_calls(cells[[13]], "blockwiseModules")[[1]], e))
  expect_length(result$colors, 60)
  expect_gte(ncol(result$MEs), 1)
})
