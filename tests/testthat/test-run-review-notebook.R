test_that("RunReview text and notebook contain the same ordered R expressions", {
  root <- rprojroot::find_root(rprojroot::is_git_root, path = getwd())
  notebook <- jsonlite::fromJSON(file.path(root, "notebooks", "RNAseq_General_RunReview.ipynb"), simplifyVector = FALSE)
  code <- vapply(Filter(function(cell) identical(cell$cell_type, "code"), notebook$cells),
                 function(cell) paste(unlist(cell$source), collapse = ""), character(1))
  expect_equal(parse(file = file.path(root, "notebooks", "RNAseq_General_RunReview.R"), keep.source = FALSE),
               parse(text = paste(code, collapse = "\n"), keep.source = FALSE))
})

test_that("run-review notebook is read-only with respect to core analysis", {
  root <- if (exists("repo_root", inherits = TRUE)) {
    get("repo_root", inherits = TRUE)
  } else {
    rprojroot::find_root(rprojroot::is_git_root, path = getwd())
  }
  path <- file.path(root, "notebooks", "RNAseq_General_RunReview.R")
  expect_true(file.exists(path))
  lines <- readLines(path, warn = FALSE)
  code <- lines[!grepl("^#", lines)]

  forbidden <- c("DESeqDataSet", "DESeq\\(", "lfcShrink\\(",
                 "enrichGO\\(", "enrichKEGG\\(", "gseGO\\(", "gseKEGG\\(")
  for (pattern in forbidden) expect_false(any(grepl(pattern, code)))
  expect_true(any(grepl("REVIEW_OUTDIR must be outside RUN_DIR", lines, fixed = TRUE)))
  expect_true(any(grepl("review_provenance.csv", lines, fixed = TRUE)))
})

.review_test_root <- if (exists("repo_root", inherits = TRUE)) get("repo_root", inherits = TRUE) else {
  rprojroot::find_root(rprojroot::is_git_root, path = getwd())
}
source(file.path(.review_test_root, "RNAseq_lib", "general_review_utils.R"), local = TRUE)

.review_config <- function() list(
  GROUP_LEVELS = c("control", "treatment", "other"),
  COMPARISONS = list(c("treated_vs_control", "treatment", "control")),
  PAIRWISE_TEST_METHOD = "t.test", PAIRWISE_P_ADJUST_METHOD = "holm",
  DEFAULT_THRESHOLD = "nominal", PAIR_ID = rep(c("p1", "p2", "p3"), 3),
  DESIGN_FORMULA = ~ pair_id + condition)

.write_review_config <- function(root, config = .review_config()) {
  dir.create(file.path(root, "0-Config"), recursive = TRUE, showWarnings = FALSE)
  writeLines(unlist(Map(function(name, value) c(paste0(name, " <- "), capture.output(dput(value))),
                       names(config), config)), file.path(root, "0-Config", "analysis_config_used.R"))
}

.review_coldata <- function() data.frame(sample = paste0("s", 1:9),
  condition = rep(c("control", "treatment", "other"), each = 3),
  pair_id = rep(c("p1", "p2", "p3"), 3))

test_that("RunReview inherits source thresholds, contrasts, methods and aligned complete pairs", {
  root <- tempfile("review-design-")
  on.exit(unlink(root, recursive = TRUE))
  .write_review_config(root)
  coldata <- .review_coldata()
  design <- load_general_review_design(root, coldata[9:1, ], coldata$sample)
  expect_equal(design$source, "analysis_config_used.R")
  expect_identical(design$coldata$sample, coldata$sample)
  expect_equal(design$group_levels, c("control", "treatment", "other"))
  expect_equal(design$comparison_pairs, list(c("control", "treatment")))
  expect_equal(design$default_threshold, "nominal")
  expect_equal(design$method, "t.test")
  expect_equal(design$p_adjust_method, "holm")
  expect_equal(design$pair_id, setNames(coldata$pair_id, coldata$sample))
  scores <- matrix(c(10, 100, 200, 12, 103, 204, 2, 5, 9), nrow = 1,
                   dimnames = list("setA", coldata$sample))
  stats <- pathway_group_comparison(scores, setNames(coldata$condition, coldata$sample),
    group_levels = design$group_levels, comparisons = design$comparison_pairs,
    method = design$method, p_adjust_method = design$p_adjust_method, pair_id = design$pair_id)
  expect_equal(nrow(stats), 1)
  expect_equal(stats$p, t.test(c(10, 100, 200), c(12, 103, 204), paired = TRUE)$p.value)
  expect_equal(stats$Comparison, "treatment_vs_control")
})

test_that("RunReview rejects missing, duplicate and incomplete saved pair metadata", {
  root <- tempfile("review-pairs-")
  on.exit(unlink(root, recursive = TRUE))
  .write_review_config(root)
  coldata <- .review_coldata()
  missing <- coldata
  missing$pair_id <- NULL
  expect_error(load_general_review_design(root, missing, coldata$sample), "requires pair_id")
  missing$pair_id <- coldata$pair_id
  missing$pair_id[1] <- NA
  expect_error(load_general_review_design(root, missing, coldata$sample), "metadata is incomplete")
  missing$pair_id <- coldata$pair_id
  missing$pair_id[1] <- "p2"
  expect_error(load_general_review_design(root, missing, coldata$sample), "duplicate samples")
  missing$pair_id <- coldata$pair_id
  missing$pair_id[1] <- "p4"
  expect_error(load_general_review_design(root, missing, coldata$sample), "Incomplete paired comparison")
  missing <- coldata
  missing$sample[1] <- "unknown"
  expect_error(load_general_review_design(root, missing, coldata$sample), "uniquely match")
})

test_that("RunReview falls back to workflow state but prefers a complete saved config", {
  root <- tempfile("review-state-")
  dir.create(root)
  on.exit(unlink(root, recursive = TRUE))
  saved <- .review_config()
  saved$DEFAULT_THRESHOLD <- "state_threshold"
  saveRDS(list(data = saved), file.path(root, "workflow_state.rds"))
  coldata <- .review_coldata()
  design <- load_general_review_design(root, coldata, coldata$sample)
  expect_equal(design$source, "workflow_state.rds")
  expect_equal(design$default_threshold, "state_threshold")
  .write_review_config(root)
  preferred <- load_general_review_design(root, coldata, coldata$sample)
  expect_equal(preferred$source, "analysis_config_used.R")
  expect_equal(preferred$default_threshold, "nominal")
})

test_that("RunReview legacy mode permits only explicitly descriptive output without source statistics", {
  root <- tempfile("review-legacy-")
  dir.create(root)
  on.exit(unlink(root, recursive = TRUE))
  coldata <- .review_coldata()
  expect_error(load_general_review_design(root, coldata, coldata$sample), "DESCRIPTIVE_ONLY = TRUE")
  design <- load_general_review_design(root, coldata, coldata$sample, descriptive_only = TRUE)
  expect_true(design$descriptive_only)
  expect_identical(design$comparison_pairs, list())
  expect_null(design$method)
  expect_null(design$p_adjust_method)
  expect_equal(design$source, "unavailable")
  # Saved configuration values cannot silently fall back to an unsupported test.
  config <- .review_config()
  config$PAIRWISE_TEST_METHOD <- "anova"
  .write_review_config(root, config)
  expect_error(load_general_review_design(root, coldata, coldata$sample), "Unsupported source")
})

test_that("RunReview notebook routes both new statistical outputs through source design", {
  code <- paste(readLines(file.path(.review_test_root, "notebooks", "RNAseq_General_RunReview.R")), collapse = "\n")
  expect_false(grepl("combn(", code, fixed = TRUE))
  expect_match(code, "load_general_review_design", fixed = TRUE)
  expect_match(code, "pair_col = if (is.null(review_design$pair_id)) NULL else \"pair_id\"", fixed = TRUE)
  expect_match(code, "pair_id = review_design$pair_id", fixed = TRUE)
  expect_match(code, "stat_table = gene_stats", fixed = TRUE)
  expect_match(code, "source_design_md5", fixed = TRUE)
})

test_that("RunReview executes a paired cached review without modifying its source run", {
  skip_if_not_installed("ggpubr")
  root <- tempfile("review-execution-")
  run <- file.path(root, "source")
  output <- file.path(root, "review")
  on.exit(unlink(root, recursive = TRUE))
  .write_review_config(run)
  dir.create(file.path(run, "1-DEG", "nominal"), recursive = TRUE)
  coldata <- .review_coldata()
  write.csv(coldata[9:1, ], file.path(run, "1-DEG", "colData.csv"), row.names = FALSE)
  expression <- data.frame(gene_name = "Tnf")
  expression[coldata$sample] <- as.list(c(10, 100, 200, 12, 103, 204, 2, 5, 9))
  write.csv(expression, file.path(run, "1-DEG", "vsd_matrix.csv"), row.names = FALSE)
  write.csv(data.frame(gene_name = "Tnf", pvalue = 0.01, padj = 0.2,
    log2FoldChange_raw = 2, significance = "Up"),
    file.path(run, "1-DEG", "nominal", "DEG_results_treated_vs_control.csv"), row.names = FALSE)
  writeLines("Saved run", file.path(run, "Analysis_summary.txt"))
  original <- tools::md5sum(list.files(run, recursive = TRUE, full.names = TRUE))
  withr::local_envvar(c(RNASEQ_PROJECT_ROOT = root, RNASEQ_RUN_DIR = run,
    RNASEQ_REVIEW_OUTDIR = output, RNASEQ_LIB_DIR = file.path(.review_test_root, "RNAseq_lib")))
  env <- new.env(parent = globalenv())
  suppressMessages(capture.output(sys.source(
    file.path(.review_test_root, "notebooks", "RNAseq_General_RunReview.R"), envir = env)))
  expect_identical(tools::md5sum(names(original)), original)
  expect_true(file.exists(file.path(output, "figures", "Selected_genes.pdf")))
  expect_gt(file.info(file.path(output, "figures", "Selected_genes.pdf"))$size, 1500)
  provenance <- read.csv(file.path(output, "review_provenance.csv"))
  expect_true(provenance$paired)
  expect_false(provenance$descriptive_only)
  expect_equal(provenance$threshold, "nominal")
  expect_equal(provenance$p_adjust_method, "holm")
  expect_equal(provenance$statistical_comparisons, "control -> treatment")
  saved_stats <- read.csv(file.path(output, "tables", "Selected_genes_statistics.csv"))
  expect_equal(saved_stats$p, t.test(c(10,100,200), c(12,103,204), paired=TRUE)$p.value)
})

test_that("RunReview preserves and applies source covariates to derivative scores", {
  root <- withr::local_tempdir()
  config <- .review_config()
  config$PAIR_ID <- NULL
  config$GROUP_LEVELS <- c("control", "treatment")
  config$DESIGN_FORMULA <- ~age+condition
  .write_review_config(root, config)
  md <- data.frame(sample=paste0("s",1:8), condition=rep(config$GROUP_LEVELS,each=4),
                   age=c(22,30,42,51,25,33,48,60))
  design <- load_general_review_design(root,md[8:1,],md$sample)
  y <- c(2,1,5,8,4,7,8,11)
  scores <- matrix(y,1,dimnames=list("signature",md$sample))
  actual <- pathway_group_comparison(scores,setNames(md$condition,md$sample),
    group_levels=design$group_levels,comparisons=design$comparison_pairs,
    sample_metadata=design$coldata,design_formula=design$score_design)
  fit <- lm(y~age+condition,md)
  expect_equal(actual$delta,unname(coef(fit)["conditiontreatment"]))
  expect_equal(actual$p,coef(summary(fit))["conditiontreatment","Pr(>|t|)"])
  expect_identical(rownames(design$coldata),md$sample)
  expect_error(load_general_review_design(root,md[,c("sample","condition")],md$sample),'lacks source design')
})
