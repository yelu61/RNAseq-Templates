#!/usr/bin/env Rscript
# Statistical calibration benchmark, intentionally separate from pass/fail unit tests.
# Rscript tests/benchmark_science.R --replicates 20 --out-dir /tmp/rnaseq-benchmark
options(stringsAsFactors = FALSE)
args <- commandArgs(trailingOnly = TRUE)
settings <- list(replicates = 10L, genes = 1000L, seed = 20260917L,
                 out_dir = file.path(tempdir(), "rnaseq-science-benchmark"))
if (length(args) %% 2L) stop("Arguments must be --replicates N --genes N --seed N --out-dir PATH.")
if (length(args)) for (i in seq.int(1L, length(args), by = 2L)) {
  key <- gsub("-", "_", sub("^--", "", args[i]))
  if (!key %in% names(settings)) stop("Unknown option: ", args[i])
  settings[[key]] <- if (key == "out_dir") args[i + 1L] else as.integer(args[i + 1L])
}
if (is.na(settings$replicates) || settings$replicates < 2L) stop("At least two replicates are required for Monte Carlo intervals.")
if (is.na(settings$genes) || settings$genes < 500L) stop("Use at least 500 genes.")
if (is.na(settings$seed) || settings$seed < 1L) stop("seed must be a positive integer.")
file_arg <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))[1]
file_arg <- gsub("~\\+~", " ", file_arg)
repo <- dirname(dirname(normalizePath(file_arg, mustWork = TRUE)))
out <- path.expand(settings$out_dir)
if (dir.exists(out) && length(list.files(out, all.files = TRUE, no.. = TRUE))) {
  stop("Output directory must be new or empty: ", out)
}
dir.create(out, recursive = TRUE, showWarnings = FALSE)
out <- normalizePath(out, mustWork = TRUE)
started <- Sys.time()
required <- c("DESeq2", "edgeR", "limma", "dplyr", "ashr")
missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Required packages are not installed: ", paste(missing, collapse = ", "))
source_names <- c("io_utils.R", "deg_utils.R", "design_utils.R", "limma_voom_utils.R")
source_paths <- file.path(repo, "RNAseq_lib", source_names)
source_hashes <- unname(tools::md5sum(source_paths))
# Preserve exactly the helper code loaded by this run even if the workspace changes.
dir.create(file.path(out, "backend_source"))
if (!all(file.copy(source_paths, file.path(out, "backend_source", source_names)))) stop("Cannot snapshot backend sources.")
for (file in file.path(out, "backend_source", source_names)) source(file)
utils::write.csv(data.frame(path = source_paths, snapshot = file.path("backend_source", source_names),
  md5 = source_hashes), file.path(out, "backend_sources.csv"), row.names = FALSE)
file.copy(normalizePath(file_arg), file.path(out, "benchmark_science.R"))
utils::write.csv(data.frame(parameter = names(settings), value = unlist(settings)),
                 file.path(out, "settings.csv"), row.names = FALSE)
utils::write.csv(data.frame(package = required,
  version = vapply(required, function(x) as.character(utils::packageVersion(x)), character(1))),
  file.path(out, "package_versions.csv"), row.names = FALSE)

scenarios <- data.frame(scenario = c("balanced", "unbalanced", "batch_adjusted"),
  control_n = c(6L, 8L, 8L), treatment_n = c(6L, 4L, 8L),
  design = c("~ condition", "~ condition", "~ batch + condition"))
utils::write.csv(scenarios, file.path(out, "scenarios.csv"), row.names = FALSE)
make_simulation <- function(scenario, seed, n_genes) {
  set.seed(seed)
  n <- scenario$control_n + scenario$treatment_n
  sample_data <- data.frame(sample = paste0("s", seq_len(n)),
    condition = factor(c(rep("C", scenario$control_n), rep("T", scenario$treatment_n)), levels = c("C", "T")))
  rownames(sample_data) <- sample_data$sample
  if (scenario$scenario == "batch_adjusted") {
    # Both conditions occur in both batches, with unequal proportions (6:2 vs 2:6).
    sample_data$batch <- factor(c(rep("B1", 6), rep("B2", 2), rep("B1", 2), rep("B2", 6)))
  }
  ids <- paste0("g", seq_len(n_genes))
  beta <- setNames(rep(0, n_genes), ids)
  n_per_direction <- floor(n_genes * .1)
  signal <- sample.int(n_genes, 2L * n_per_direction)
  beta[signal] <- rep(c(1, -1), each = n_per_direction)
  baseline <- exp(rnorm(n_genes, log(100), 1))
  dispersion <- exp(rnorm(n_genes, log(.1), .3))
  library_factor <- exp(rnorm(n, 0, .25))
  log2_mu <- log2(baseline) + outer(beta, as.numeric(sample_data$condition == "T"))
  log2_mu <- sweep(log2_mu, 2, log2(library_factor), "+")
  if ("batch" %in% names(sample_data)) {
    batch_beta <- rep(0, n_genes)
    batch_signal <- sample.int(n_genes, 2L * floor(n_genes * .2))
    batch_beta[batch_signal] <- rep(c(.75, -.75), each = floor(n_genes * .2))
    log2_mu <- log2_mu + outer(batch_beta, as.numeric(sample_data$batch == "B2"))
  }
  counts <- matrix(rnbinom(n_genes * n, mu = as.vector(2^log2_mu), size = rep(1 / dispersion, n)),
    n_genes, n, dimnames = list(ids, sample_data$sample))
  list(counts = counts, metadata = sample_data, beta = beta)
}

measure <- function(result, truth, scenario, replicate, seed, method, elapsed) {
  beta <- unname(truth[result$gene_name])
  if (anyNA(beta) || anyDuplicated(result$gene_name)) stop("Result identifiers do not map uniquely to simulation truth.")
  selected <- is.finite(result$padj) & result$padj < .05 & is.finite(result$log2FoldChange)
  detected <- selected & beta != 0
  wrong <- detected & sign(result$log2FoldChange) != sign(beta)
  n_selected <- sum(selected)
  n_true_selected <- sum(detected)
  data.frame(scenario, replicate, seed, method, elapsed_seconds = elapsed,
    genes_simulated = length(truth), genes_retained = nrow(result),
    genes_testable = sum(is.finite(result$padj)), true_signals = sum(truth != 0),
    discoveries = n_selected, true_discoveries = n_true_selected,
    false_discoveries = sum(selected & beta == 0), wrong_direction = sum(wrong),
    fdp = if (n_selected) sum(selected & beta == 0) / n_selected else 0,
    power = n_true_selected / sum(truth != 0),
    directional_fdp = if (n_selected) (sum(selected & beta == 0) + sum(wrong)) / n_selected else 0,
    direction_accuracy = if (n_true_selected) 1 - sum(wrong) / n_true_selected else NA_real_)
}
rows <- list()
comparison <- list(c("T_vs_C", "T", "C"))
for (s in seq_len(nrow(scenarios))) for (replicate in seq_len(settings$replicates)) {
  scenario <- scenarios[s, , drop = FALSE]
  seed <- settings$seed + 10000L * s + replicate
  dat <- make_simulation(scenario, seed, settings$genes)
  formula <- stats::as.formula(scenario$design)
  cat(sprintf("[%s] %s replicate %d/%d\n", format(Sys.time(), "%H:%M:%S"), scenario$scenario, replicate, settings$replicates))
  t <- proc.time()[["elapsed"]]
  filtered <- filter_low_count_genes(as.data.frame(dat$counts), dat$metadata$condition, min_count = 10)$count_data
  dds <- run_deseq2_model(filtered, dat$metadata, formula)
  result <- extract_deseq2_results(dds, comparison, alpha = .05, shrink_type = NULL)[[1]]
  rows[[length(rows) + 1L]] <- measure(result, dat$beta, scenario$scenario, replicate, seed,
    "DESeq2", proc.time()[["elapsed"]] - t)
  t <- proc.time()[["elapsed"]]
  design <- make_limma_design(dat$metadata, formula)
  dge <- prepare_dge_for_voom(dat$counts, group = dat$metadata$condition, design = design, min_sample_frac = 0)
  v <- run_voom(dge, design)
  result <- run_limma_contrasts(v, design, comparison)[[1]]
  rows[[length(rows) + 1L]] <- measure(result, dat$beta, scenario$scenario, replicate, seed,
    "limma_voom", proc.time()[["elapsed"]] - t)
  utils::write.csv(do.call(rbind, rows), file.path(out, "simulation_replicates.csv"), row.names = FALSE)
}
replicate_results <- do.call(rbind, rows)
summary_rows <- list()
for (scenario in scenarios$scenario) for (method in c("DESeq2", "limma_voom")) {
  group <- replicate_results[replicate_results$scenario == scenario & replicate_results$method == method, ]
  for (metric in c("fdp", "power", "directional_fdp", "direction_accuracy")) {
    values <- group[[metric]][is.finite(group[[metric]])]
    n <- length(values)
    mean_value <- if (n) mean(values) else NA_real_
    se <- if (n > 1) stats::sd(values) / sqrt(n) else NA_real_
    halfwidth <- if (n > 1) stats::qt(.975, n - 1) * se else NA_real_
    summary_rows[[length(summary_rows) + 1L]] <- data.frame(scenario, method, metric,
      replicates = n, mean = mean_value, monte_carlo_se = se,
      ci95_low = max(0, mean_value - halfwidth), ci95_high = min(1, mean_value + halfwidth),
      minimum = if (n) min(values) else NA_real_, maximum = if (n) max(values) else NA_real_,
      interval = "t interval for the replicate mean, bounded to [0,1]")
  }
}
utils::write.csv(do.call(rbind, summary_rows), file.path(out, "simulation_summary.csv"), row.names = FALSE)

# Public data validate numerical agreement, not discovery accuracy: biological
# truth is not provided by this count table, and no true/false genes are assigned.
cat("Pasilla public-data helper/native agreement check\n")
public_start <- proc.time()[["elapsed"]]
extdata <- system.file("extdata", package = "DESeq2")
count_file <- file.path(extdata, "pasilla_gene_counts.tsv.gz")
metadata_file <- file.path(extdata, "pasilla_sample_annotation.csv")
if (!all(file.exists(c(count_file, metadata_file)))) stop("The installed DESeq2 package lacks pasilla extdata.")
counts <- as.matrix(utils::read.delim(gzfile(count_file), row.names = 1, check.names = FALSE))
meta <- utils::read.csv(metadata_file, check.names = FALSE)
meta$sample <- sub("fb$", "", meta$file)
if (anyDuplicated(meta$sample) || !setequal(meta$sample, colnames(counts))) stop("Pasilla sample identifiers do not match.")
rownames(meta) <- meta$sample
meta <- meta[colnames(counts), , drop = FALSE]
meta$condition <- factor(meta$condition, levels = c("untreated", "treated"))
meta$type <- factor(meta$type)
public_formula <- ~ type + condition
helper_counts <- filter_low_count_genes(as.data.frame(counts), meta$condition, 10)$count_data
native_keep <- rowSums(counts >= 10) >= min(table(meta$condition))
native_counts <- counts[native_keep, , drop = FALSE]
stopifnot(identical(rownames(helper_counts), rownames(native_counts)))
set.seed(settings$seed)
helper_dds <- run_deseq2_model(helper_counts, meta, public_formula)
helper_result <- extract_deseq2_results(helper_dds,
  list(c("treated_vs_untreated", "treated", "untreated")), alpha = .05, shrink_type = "ashr")[[1]]
set.seed(settings$seed)
native_dds <- DESeq2::DESeqDataSetFromMatrix(native_counts, meta, public_formula)
native_dds <- DESeq2::DESeq(native_dds)
native_raw <- DESeq2::results(native_dds, contrast = c("condition", "treated", "untreated"), alpha = .05)
native_shrink <- DESeq2::lfcShrink(native_dds, contrast = c("condition", "treated", "untreated"), res = native_raw, type = "ashr")
native_result <- data.frame(gene_name = rownames(native_raw), baseMean = native_raw$baseMean,
  log2FoldChange_raw = native_raw$log2FoldChange, lfcSE_raw = native_raw$lfcSE,
  stat = native_raw$stat, pvalue = native_raw$pvalue, padj = native_raw$padj,
  log2FoldChange_shrunken = native_shrink$log2FoldChange, lfcSE_shrunken = native_shrink$lfcSE)
native_result <- native_result[match(helper_result$gene_name, native_result$gene_name), ]
columns <- setdiff(names(native_result), "gene_name")
checks <- lapply(columns, function(column) {
  a <- helper_result[[column]]; b <- native_result[[column]]
  valid <- is.finite(a) & is.finite(b)
  max_difference <- if (any(valid)) max(abs(a[valid] - b[valid])) else 0
  same_na <- identical(is.na(a), is.na(b))
  same_nonfinite <- identical(a[!is.finite(a)], b[!is.finite(b)])
  data.frame(column, compared_finite_rows = sum(valid), max_absolute_difference = max_difference,
    identical_missingness = same_na, identical_nonfinite = same_nonfinite,
    passed = same_na && same_nonfinite && max_difference < 1e-10)
})
checks <- do.call(rbind, checks)
utils::write.csv(checks, file.path(out, "pasilla_numeric_agreement.csv"), row.names = FALSE)
utils::write.csv(helper_result, file.path(out, "pasilla_helper_results.csv"), row.names = FALSE)
utils::write.csv(native_result, file.path(out, "pasilla_native_results.csv"), row.names = FALSE)
utils::write.csv(meta, file.path(out, "pasilla_metadata_used.csv"), row.names = FALSE)
utils::write.csv(data.frame(path = c(count_file, metadata_file),
  md5 = unname(tools::md5sum(c(count_file, metadata_file))),
  source = "DESeq2 installed package extdata; public numerical reference, not biological truth"),
  file.path(out, "pasilla_sources.csv"), row.names = FALSE)
utils::write.csv(data.frame(dataset = "pasilla", design = "~ type + condition",
  contrast = "treated - untreated", input_genes = nrow(counts), retained_genes = nrow(native_counts),
  samples = ncol(counts), prefilter = "count >=10 in >= smallest condition sample size",
  alpha = .05, shrinkage = "ashr", elapsed_seconds = proc.time()[["elapsed"]] - public_start,
  agreement_passed = all(checks$passed)), file.path(out, "pasilla_run.csv"), row.names = FALSE)
utils::write.csv(data.frame(path = source_paths, loaded_md5 = source_hashes,
  final_workspace_md5 = unname(tools::md5sum(source_paths)),
  workspace_unchanged = source_hashes == unname(tools::md5sum(source_paths))),
  file.path(out, "workspace_source_status.csv"), row.names = FALSE)
elapsed <- as.numeric(difftime(Sys.time(), started, units = "secs"))
utils::write.csv(data.frame(started = as.character(started), completed = as.character(Sys.time()),
  elapsed_seconds = elapsed, simulation_fits = nrow(replicate_results),
  public_numeric_agreement_passed = all(checks$passed)), file.path(out, "benchmark_run.csv"), row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo.txt"))
writeLines(c(
  "# Scientific calibration benchmark",
  "",
  "Simulation truth: independent negative-binomial genes; 20% condition effects, balanced up/down, |log2FC|=1.",
  "Baseline mean is log-normal (median100, logSD1); dispersion median0.1/logSD0.3; library factors logSD0.25.",
  "Batch scenario additionally has 40% batch effects +/-0.75, with condition/batch partly confounded but identifiable.",
  "Calls use padj<0.05 without a post hoc fold-change threshold. Each method uses its documented prefilter/normalization.",
  "Mean FDP estimates FDR for these simulated populations. Power denominator includes all simulated true signals.",
  "Directional FDP includes null discoveries and wrong-sign true discoveries; direction accuracy concerns called true signals only.",
  "Zero-discovery FDP is zero by definition. Undefined direction accuracy is omitted with replicate count reported.",
  "95% Monte Carlo intervals are t intervals for replicate means, clipped to [0,1]; small replication yields imprecise estimates.",
  "Degenerate intervals (e.g. all directions correct) do not prove zero population error. Individual FDP>.05 is not a failed test.",
  "These NB settings do not establish universal calibration: no gene correlation, outliers, hidden covariates, repeated measures or compositional shifts.",
  "Pasilla is only a public numerical-agreement reference, comparing independently fitted helper/native DESeq2 models.",
  "The DESeq2 extdata provide no biological ground truth; numerical agreement is not independent biological validation.",
  "No ORA/GSEA/GSVA/TF/TME, WGCNA or survival calibration is claimed by this benchmark.",
  "backend_source/ preserves the exact helpers used; source hashes, seeds, parameters and session versions accompany the results.",
  paste0("Elapsed wall time: ", round(elapsed, 2), " seconds.")), file.path(out, "README.md"))
if (!all(checks$passed)) stop("Public-data numerical agreement failed; inspect pasilla_numeric_agreement.csv.")
cat(sprintf("Completed %d simulation fits plus independent public-data fits in %.1f seconds. Output: %s\n",
  nrow(replicate_results), elapsed, out))
