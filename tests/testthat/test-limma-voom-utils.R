test_that("make_group_design includes batch in the fitted model", {
  group <- factor(c("A", "A", "B", "B"), levels = c("A", "B"))
  batch <- c("X", "Y", "X", "Y")
  design <- make_group_design(group, batch = batch)
  expect_true(all(c("A", "B") %in% colnames(design)))
  expect_true(any(grepl("batch", colnames(design))))
  expect_equal(qr(design)$rank, ncol(design))
})

test_that("make_group_design rejects confounded group and batch", {
  group <- factor(c("A", "A", "B", "B"), levels = c("A", "B"))
  expect_error(make_group_design(group, batch = c("X", "X", "Y", "Y")), "not full rank")
})

test_that("make_group_design rejects invalid batch vectors", {
  group <- factor(c("A", "A", "B", "B"), levels = c("A", "B"))
  expect_error(make_group_design(group, batch = c("X", "Y")), "length")
  expect_error(make_group_design(group, batch = rep("X", 4)), "at least two levels")
})

test_that("voom sample fraction applies a total-sample raw-count requirement", {
  skip_if_not_installed("edgeR")
  counts <- rbind(
    ubiquitous = rep(100, 6),
    three_samples = c(30, 30, 30, 0, 0, 0),
    four_samples = c(30, 30, 30, 30, 0, 0),
    low_counts = rep(1, 6)
  )
  colnames(counts) <- paste0("S", seq_len(ncol(counts)))
  group <- rep(c("A", "B"), each = 3)
  half <- prepare_dge_for_voom(counts, group, min_sample_frac = 0.5)
  two_thirds <- prepare_dge_for_voom(counts, group, min_sample_frac = 2 / 3)
  all <- prepare_dge_for_voom(counts, group, min_sample_frac = 1)
  expect_setequal(rownames(half), c("ubiquitous", "three_samples", "four_samples"))
  expect_setequal(rownames(two_thirds), c("ubiquitous", "four_samples"))
  expect_identical(rownames(all), "ubiquitous")
  expect_equal(two_thirds$samples$lib.size, unname(colSums(two_thirds$counts)))
})

test_that("zero voom sample fraction preserves edgeR group-aware filtering", {
  skip_if_not_installed("edgeR")
  counts <- rbind(
    ubiquitous = rep(100, 6),
    small_group = c(30, 30, 0, 0, 0, 0),
    low_counts = rep(1, 6)
  )
  colnames(counts) <- paste0("S", seq_len(ncol(counts)))
  group <- c("A", "A", rep("B", 4))
  dge <- edgeR::DGEList(counts, group = group)
  expected <- edgeR::filterByExpr(dge, min.count = 10)
  legacy <- prepare_dge_for_voom(counts, group, min_sample_frac = 0)
  half <- prepare_dge_for_voom(counts, group, min_sample_frac = 0.5)
  expect_identical(rownames(legacy), rownames(counts)[expected])
  expect_true("small_group" %in% rownames(legacy))
  expect_false("small_group" %in% rownames(half))
})

test_that("meeting the raw-count fraction cannot bypass edgeR library-size filtering", {
  skip_if_not_installed("edgeR")
  counts <- rbind(
    ubiquitous = rep(100, 6),
    large_libraries = c(1000000, 1000000, 0, 0, 0, 0),
    raw_fraction_only = c(10, 10, 10, 0, 0, 0)
  )
  colnames(counts) <- paste0("S", seq_len(ncol(counts)))
  group <- rep(c("A", "B"), each = 3)
  expect_equal(sum(counts["raw_fraction_only", ] >= 10), 3L)
  filtered <- prepare_dge_for_voom(counts, group, min_sample_frac = 0.5)
  expect_identical(rownames(filtered), "ubiquitous")
})

test_that("voom filter parameters are validated and empty filtering is explicit", {
  skip_if_not_installed("edgeR")
  counts <- matrix(20, 4, 6)
  group <- rep(c("A", "B"), each = 3)
  for (fraction in list(-0.1, 1.1, NA_real_, Inf, c(0.3, 0.5))) {
    expect_error(prepare_dge_for_voom(counts, group, min_sample_frac = fraction),
                 "min_sample_frac")
  }
  expect_error(prepare_dge_for_voom(counts, group, min_counts_per_sample = -1),
               "min_counts_per_sample")
  expect_error(prepare_dge_for_voom(counts, group, min_counts_per_sample = 100),
               "No genes remain")
})

test_that("run_voom contains plotting inside the requested PDF device", {
  skip_if_not_installed("edgeR")
  skip_if_not_installed("limma")
  counts <- matrix(
    c(50, 55, 52, 100, 110, 105,
      80, 75, 78, 40, 45, 42,
      30, 32, 31, 60, 63, 61,
      90, 88, 92, 95, 96, 94),
    nrow = 4, byrow = TRUE,
    dimnames = list(paste0("g", 1:4), paste0("s", 1:6))
  )
  group <- factor(rep(c("A", "B"), each = 3))
  dge <- edgeR::calcNormFactors(edgeR::DGEList(counts = counts, group = group))
  design <- make_group_design(group)
  outfile <- tempfile(fileext = ".pdf")
  on.exit(unlink(outfile), add = TRUE)
  old_device <- getOption("device")
  on.exit(options(device = old_device), add = TRUE)
  options(device = function(...) stop("unexpected default graphics device"))
  v <- run_voom(dge, design = design, plot_file = outfile)
  expect_true(is.matrix(v$E))
  expect_true(file.exists(outfile) && file.info(outfile)$size > 1500)
})

test_that("run_limma_contrasts stops instead of silently skipping missing terms", {
  skip_if_not_installed("edgeR")
  skip_if_not_installed("limma")
  counts <- matrix(
    c(50, 55, 52, 100, 110, 105,
      80, 75, 78, 40, 45, 42,
      30, 32, 31, 60, 63, 61,
      90, 88, 92, 95, 96, 94),
    nrow = 4, byrow = TRUE,
    dimnames = list(paste0("g", 1:4), paste0("s", 1:6))
  )
  group <- factor(rep(c("A", "B"), each = 3))
  dge <- edgeR::calcNormFactors(edgeR::DGEList(counts = counts, group = group))
  design <- make_group_design(group)
  v <- limma::voom(dge, design = design, plot = FALSE)
  expect_error(
    run_limma_contrasts(v, design, list(c("Bad_vs_A", "Typo", "A"))),
    "not found in design matrix"
  )
})

test_that("run_limma_contrasts handles non-syntactic group names", {
  skip_if_not_installed("edgeR")
  skip_if_not_installed("limma")
  counts <- matrix(
    c(50, 55, 52, 100, 110, 105,
      80, 75, 78, 40, 45, 42,
      30, 32, 31, 60, 63, 61,
      90, 88, 92, 95, 96, 94),
    nrow = 4, byrow = TRUE,
    dimnames = list(paste0("g", 1:4), paste0("s", 1:6))
  )
  group <- factor(rep(c("T-cell", "B cell"), each = 3))
  dge <- edgeR::calcNormFactors(edgeR::DGEList(counts = counts, group = group))
  design <- make_group_design(group)
  v <- limma::voom(dge, design = design, plot = FALSE)
  res <- run_limma_contrasts(v, design, list(c("T_vs_B", "T-cell", "B cell")))
  expect_true("T_vs_B" %in% names(res))
  expect_equal(nrow(res$T_vs_B), 4)
})

test_that("limma rejects self contrasts and duplicate comparison names", {
  skip_if_not_installed("limma")
  set.seed(1)
  x <- matrix(rnorm(80), 10, 8)
  d <- make_group_design(rep(c("A", "B"), each = 4))
  expect_error(run_limma_contrasts(x, d, list(c("same", "A", "A"))), "itself")
  expect_error(run_limma_contrasts(x, d, list(c("x", "A", "B"), c("x", "B", "A"))), "unique")
})

test_that("limma metadata designs preserve additive covariates and reject unsupported estimands", {
  x <- data.frame(condition = factor(rep(c("A", "B"), each = 4)),
    batch = rep(c("X", "Y"), 4), age = c(30, 32, 39, 40, 31, 38, 35, 42),
    row.names = paste0("s", 1:8))
  d <- make_limma_design(x, ~ condition + batch + age)
  expect_identical(rownames(d), rownames(x))
  expect_true(all(c("A", "B", "age", "batchY") %in% colnames(d)))
  expect_equal(qr(d)$rank, ncol(d))
  expect_error(make_limma_design(x, ~ condition * batch), "interactions")
  expect_error(make_limma_design(x, ~ condition + log(age)), "transformations")
  expect_error(make_limma_design(x, ~ batch + age), "condition")
  x$batch <- as.character(x$condition)
  expect_error(make_limma_design(x), "not full rank")
})

test_that("default limma filtering preserves small-group expression and honors the design", {
  skip_if_not_installed("edgeR")
  counts <- rbind(ubiquitous = rep(100, 8), small_group = c(100, 100, rep(0, 6)), low = rep(1, 8))
  group <- c("A", "A", rep("B", 6))
  d <- make_group_design(group)
  out <- prepare_dge_for_voom(counts, group, design = d)
  expected <- edgeR::filterByExpr(edgeR::DGEList(counts, group = group), design = d, min.count = 10)
  expect_identical(rownames(out), rownames(counts)[expected])
  expect_true("small_group" %in% rownames(out))
})

test_that("limma summary writer records and applies requested cutoffs", {
  res <- list(T_vs_C = data.frame(gene_name = c("a", "b", "c"),
    log2FoldChange = c(.7, -.8, 2), padj = c(.04, .02, .001)))
  out <- tempfile(); on.exit(unlink(out, recursive = TRUE))
  s <- write_limma_results(res, out, padj_cutoff = .01, lfc_cutoff = 1)
  expect_equal(s$Total, 1)
  saved <- read.csv(file.path(out, "limma_voom_DEG_summary.csv"))
  expect_equal(saved$Total, 1)
  expect_equal(saved$p_cutoff, .01)
  expect_equal(saved$log2fc_cutoff, 1)
})
