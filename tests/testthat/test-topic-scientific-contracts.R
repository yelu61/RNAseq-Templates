test_that("immune signatures retain the original frozen S6 gene assignments", {
  sets <- load_immune_gene_sets()
  expect_length(sets, 28L)
  expect_equal(sum(lengths(sets)), 782L)
  expect_length(unique(unlist(sets, use.names = FALSE)), 782L)
  expect_length(sets[["Activated CD8 T cell"]], 26L)
  expect_length(sets[["Macrophage"]], 33L)
  expect_identical(unname(tools::md5sum(immune_signature_reference_file())),
                   "530bb02814f4d5ba16f944d024072437")
  original <- file.path(repo_root, "references/validation/2026-09-17-scientific-audit/topics/charoentong_mmc3.xlsx")
  expect_identical(unname(tools::md5sum(original)), "8d2a95c9893f3fb96bfa1c39384dbee9")
  expected <- openxlsx::read.xlsx(original, colNames = FALSE)[-c(1,2), , drop = FALSE]
  frozen <- read.delim(immune_signature_reference_file(), check.names = FALSE)
  names(expected) <- names(frozen)
  rownames(expected) <- NULL
  expect_identical(frozen, expected)
  corrupted <- tempfile(fileext = ".tsv")
  writeLines("gene_symbol\tcell_type\timmunity", corrupted)
  expect_error(load_immune_gene_sets(corrupted), "checksum")
})

test_that("RNA length semantics cannot silently fall back to genomic span", {
  annot <- data.frame(gene_id = c("A", "B"), Length = c(1000, 1000),
    gene_start = c(1, 1), gene_end = c(1000, 100000))
  expect_error(extract_gene_lengths(annot), "Genomic start/end")
  expect_error(extract_gene_lengths(annot, length_col = "typo", allow_interval_length = TRUE),
    "no coordinate fallback")
  expect_equal(extract_gene_lengths(annot, length_col = "Length"), c(A = 1, B = 1))
  expect_equal(extract_gene_lengths(annot, allow_interval_length = TRUE), c(A = 1, B = 100))
})

test_that("GDC row annotations never enter expression means", {
  skip_if_not_installed("SummarizedExperiment")
  mat <- matrix(c(10, 20, 50, 80, 30, 40), 3, byrow = TRUE,
    dimnames = list(c("E1", "E2", "E3"), c("S1", "S2")))
  se <- SummarizedExperiment::SummarizedExperiment(assays = list(counts = mat),
    rowData = S4Vectors::DataFrame(gene_id = rownames(mat),
      gene_name = c("A", "A", "B"), gene_type = c("protein_coding", "protein_coding", "lncRNA")))
  out <- symbolize_and_dedup(mat, build_id_map_from_se(se))
  expect_identical(colnames(out), colnames(mat))
  expect_equal(as.numeric(out["A", ]), c(50, 80))
  expect_equal(as.numeric(out["B", ]), c(30, 40))
})

test_that("TCGA OS excludes unknown and inconsistent endpoints with an audit", {
  clinical <- data.frame(barcode = sprintf("TCGA-AA-%04d-01A", 1:7),
    vital_status = c("Alive", "Dead", "Unknown", "Dead", "Alive", "Dead", "Alive"),
    days_to_death = c(NA, 100, NA, NA, 80, 100, NA),
    days_to_last_follow_up = c(120, 90, 100, 100, 100, 120, NA),
    followup_latest = c(150, 90, 100, 100, 100, 120, NA), tissue_type = "Tumor")
  path <- tempfile(fileext = ".csv")
  out <- prepare_tcga_survival(clinical, additional_followup_cols = "followup_latest",
    exclusions_file = path)
  expect_equal(out$time, c(150, 100))
  expect_equal(out$status, c(0L, 1L))
  expect_equal(out$patient_id, c("TCGA-AA-0001", "TCGA-AA-0002"))
  exclusions <- read.csv(path)
  expect_equal(exclusions$reason, c("unknown_vital_status", "missing_or_invalid_death_time",
    "alive_with_death_time", "followup_after_death", "missing_or_invalid_followup_time"))
  expect_equal(nrow(attr(out, "exclusions")), 5L)
})

test_that("TCGA repeated patient samples require an explicit retained sample", {
  clinical <- data.frame(barcode = c("TCGA-AA-0001-01A", "TCGA-AA-0001-01B"),
    vital_status = "Alive", days_to_death = NA_real_, days_to_last_follow_up = 100,
    tissue_type = "Tumor")
  path <- tempfile(fileext = ".csv")
  expect_error(prepare_tcga_survival(clinical, exclusions_file = path), "selected_samples")
  expect_true(all(read.csv(path)$reason == "duplicate_patient_requires_selection"))
  out <- prepare_tcga_survival(clinical, selected_samples = clinical$barcode[1])
  expect_equal(out$barcode, clinical$barcode[1])
  expect_equal(attr(out, "exclusions")$reason, "not_selected_sample")
  clinical$barcode <- c("s1", "s2")
  expect_error(prepare_tcga_survival(clinical), "explicit patient_col")
  clinical$patient <- c("p1", "p2")
  expect_equal(nrow(prepare_tcga_survival(clinical, patient_col = "patient")), 2L)
})

test_that("TimeCourse refuses missing requested design variables before fitting", {
  skip_if_not_installed("DESeq2")
  mat <- matrix(10:17, 2, dimnames = list(c("g1", "g2"), paste0("s", 1:4)))
  meta <- data.frame(time = c("t0", "t1", "t0", "t1"), row.names = colnames(mat))
  expect_error(run_timepoint_vs_baseline_deseq2(mat, meta, subject_col = "patient"),
    "Requested design variables are missing: patient")
  expect_error(run_timepoint_vs_baseline_deseq2(mat, meta, condition_col = "condition"),
    "Requested design variables are missing: condition")
  expect_error(run_timepoint_vs_baseline_deseq2(mat, meta, design_formula = ~ batch + time),
    "Requested design variables are missing: batch")
  meta$patient <- "p1"
  expect_error(run_timepoint_vs_baseline_deseq2(mat, meta, subject_col = "patient"),
    "Duplicate subject/time")
})

test_that("TimeCourse writer preserves its configured decision thresholds and model", {
  res <- list(t1_vs_t0 = data.frame(gene = c("g1", "g2"), padj = c(.02, .001),
    log2FoldChange = c(2, 2)))
  attr(res, "model_contract") <- list(design_formula = "~ patient + time", experimental_unit = "patient",
    baseline_time = "t0", samples = data.frame(sample = c("s1", "s2"), patient = "p1"))
  outdir <- tempfile()
  out <- write_timepoint_deg_results(res, outdir, padj_cutoff = .01, lfc_cutoff = 1)
  expect_equal(out$Total, 1L)
  expect_equal(out$p_cutoff, .01)
  expect_equal(out$lfc_cutoff, 1)
  expect_equal(read.csv(file.path(outdir, "Timepoint_DEG_summary.csv"))$Total, 1L)
  expect_identical(readRDS(file.path(outdir, "Timepoint_model_contract.rds")), attr(res, "model_contract"))
  expect_match(readLines(file.path(outdir, "Timepoint_model_design.txt"))[1], "patient \\+ time")
})

test_that("TME comparisons use one BH family across cells and comparisons", {
  dat <- expand.grid(replicate = 1:5, condition = c("A", "B", "C"),
    cell_type = c("Cell1", "Cell2"), stringsAsFactors = FALSE)
  dat$fraction <- rep(c(.1, .15, .12, .19, .18), 6) +
    match(dat$condition, c("A", "B", "C")) * ifelse(dat$cell_type == "Cell1", .05, .025)
  stats <- build_tme_statistics(dat, "fraction", "condition")
  expect_equal(nrow(stats), 6L)
  manual <- vapply(seq_len(nrow(stats)), function(i) {
    x <- subset(dat, cell_type == stats$cell_type[i])
    t.test(x$fraction[x$condition == stats$group1[i]],
      x$fraction[x$condition == stats$group2[i]])$p.value
  }, numeric(1))
  expect_equal(stats$p, manual)
  expect_equal(stats$p.adj, p.adjust(manual, "BH"))
  expect_true(all(stats$adjustment == "BH"))
  skip_if_not_installed("ggpubr")
  dest <- tempfile(fileext = ".pdf")
  p <- plot_tme_boxplot_pdf(dat, filename = dest, stat_table = stats, width = 8, height = 6)
  expect_equal(attr(p, "stat_table")$p.adj, stats$p.adj)
  expect_true(file.exists(dest))
})

test_that("TimeCourse records the actual paired DESeq2 design and analyzed samples", {
  skip_if_not_installed("DESeq2")
  set.seed(901)
  mat <- matrix(rnbinom(500 * 12, mu = 100, size = 5), 500,
    dimnames = list(paste0("g", 1:500), paste0("S", 1:12)))
  meta <- data.frame(time = rep(c("T0", "T1"), each = 6),
    patient = rep(paste0("p", 1:6), 2), row.names = colnames(mat))
  # Run the real DESeq2 model; no shrinkage package is needed for this contract.
  result <- suppressMessages(run_timepoint_vs_baseline_deseq2(mat, meta,
    baseline_time = "T0", subject_col = "patient", shrink_type = NULL))
  contract <- attr(result, "model_contract")
  expect_identical(contract$design_formula, "~patient + time")
  expect_identical(contract$experimental_unit, "patient")
  expect_identical(contract$samples$sample, colnames(mat))
  expect_equal(names(result), "time_T1_vs_T0")
  expect_equal(nrow(result[[1]]), 500L)
})

test_that("WGCNA signed hybrid networks accept an independently specified TOM type", {
  skip_if_not_installed("WGCNA")
  set.seed(492)
  expr <- matrix(rnorm(20 * 30), 20, 30)
  expect_error(WGCNA::TOMsimilarityFromExpr(expr, networkType = "signed hybrid",
    TOMType = "signed hybrid", verbose = 0), "TOMType")
  tom <- WGCNA::TOMsimilarityFromExpr(expr, networkType = "signed hybrid",
    TOMType = "signed", verbose = 0)
  expect_equal(dim(tom), c(30L, 30L))
  expect_true(all(is.finite(tom)))
})
