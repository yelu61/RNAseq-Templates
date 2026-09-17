.general_tme_test_root <- rprojroot::find_root(rprojroot::is_git_root)

.general_tme_test_environment <- function(work, results = list(), ssgsea = FALSE) {
  root <- .general_tme_test_root
  api <- new.env(parent = globalenv())
  sys.source(file.path(root, "RNAseq_lib", "general_workflow.R"), api)
  pipeline <- new.env(parent = globalenv())
  sys.source(file.path(root, "templates", "General", "pipeline.R"), pipeline)
  samples <- paste0("S", 1:12)
  metadata <- data.frame(sample = samples, condition = factor(rep(c("C", "T"), each = 6)),
    batch = factor(rep(c("a", "b"), 6)), age = c(24, 31, 44, 52, 32, 60, 25, 34, 47, 61, 41, 66),
    row.names = samples)
  count_data <- matrix(seq_len(36) + 100L, 3, dimnames = list(c("ACTB", "GAPDH", "CD274"), samples))
  raw <- data.frame(gene_id = paste0("g", 1:3), gene_name = rownames(count_data), Length = c(1000, 2000, 1500), count_data)
  write.csv(raw, file.path(work, "counts.csv"), row.names = FALSE)
  e <- list2env(list(RUN_TME = TRUE, INPUT_FILE = file.path(work, "counts.csv"), INPUT_FORMAT = "csv",
    GENE_NAME_COL = "gene_name", COUNT_COLS = samples, SAMPLE_NAMES = setNames(samples, samples), SPECIES = "human",
    TME_GENE_ID_COLUMN = "gene_id", TME_GENE_LENGTH_COLUMN = "Length", TME_GENE_LENGTH_UNIT = "bp",
    TME_GENE_START_COL = "gene_start", TME_GENE_END_COL = "gene_end", TME_ORTHOLOG_CACHE = NULL,
    TME_ALLOW_INTERVAL_LENGTH = FALSE, RUN_TME_ESTIMATE = FALSE, RUN_TME_IOBR = length(results) > 0,
    TME_IOBR_METHODS = names(results), TME_IOBR_PERM = 0, RUN_TME_SSGSEA = ssgsea,
    countData = count_data, colData = metadata, GROUP_LEVELS = c("C", "T"), PAIR_ID = NULL,
    DESIGN_FORMULA = ~batch + age + condition, PAIRWISE_TEST_METHOD = "t.test", PAIRWISE_P_ADJUST_METHOD = "BH",
    comparison_pairs = list(c("C", "T"), c("T", "C")), group_colors = c(C = "#2878b5", T = "#c82423"),
    safe_plot_name = function(x) gsub("[^A-Za-z0-9_.-]+", "_", x),
    jobs = data.frame(module = character(), comparison = character(), threshold = character(),
      artifact = character(), status = character(), reason = character()),
    record_general_job = api$record_general_job, stage_code = pipeline$general_stage_code$tme,
    `%>%` = dplyr::`%>%`, rownames_to_column = tibble::rownames_to_column,
    left_join = dplyr::left_join, pivot_longer = tidyr::pivot_longer), parent = environment())
  e$run_iobr_deconvolution <- function(...) results
  e$plots <- list()
  capture_plot <- function(name, fun) {
    force(name); force(fun)
    function(...) {
      args <- list(...)
      e$plots[[length(e$plots) + 1L]] <- c(list(kind = name), args)
      fun(...)
    }
  }
  e$plot_group_boxplot_pdf <- capture_plot("boxplot", plot_group_boxplot_pdf)
  e$plot_tme_barplot_pdf <- capture_plot("barplot", plot_tme_barplot_pdf)
  e$plot_tme_heatmap_pdf <- capture_plot("heatmap", plot_tme_heatmap_pdf)
  e
}

test_that("General executes statistics and plots for every requested IOBR score method", {
  work <- withr::local_tempdir()
  withr::local_dir(work)
  set.seed(479)
  results <- lapply(c("mcpcounter", "xcell", "cibersort", "epic"), function(method) {
    data <- data.frame(sample = paste0("S", 1:12), A = runif(12), B = runif(12), C = runif(12))
    names(data)[-1] <- paste0(names(data)[-1], "_", method)
    if (method == "cibersort") data$`P-value_CIBERSORT` <- rep(NA_real_, 12)
    data[sample(nrow(data)), ]
  })
  names(results) <- c("mcpcounter", "xcell", "cibersort", "epic")
  results$estimate <- data.frame(sample = paste0("S", 12:1),
    StromalScore_estimate = rnorm(12), ImmuneScore_estimate = rnorm(12), ESTIMATEScore_estimate = rnorm(12))
  e <- .general_tme_test_environment(work, results)
  expect_no_error(eval(e$stage_code, e))
  for (method in names(results)) {
    prefix <- paste0("IOBR_", toupper(method))
    file <- file.path("4-TME", paste0(prefix, "_statistics.csv"))
    expect_true(file.exists(file))
    stats <- read.csv(file)
    expect_equal(stats$p.adj, p.adjust(stats$p, "BH"))
    expect_equal(nrow(stats), 6L)
    expect_true(all(stats$effect_type == "adjusted_score_difference"))
    expect_true(file.exists(file.path("4-TME", paste0(prefix, "_heatmap.pdf"))))
    plots <- Filter(function(x) x$kind == "boxplot" && grepl(prefix, x$filename, fixed = TRUE), e$plots)
    expect_gt(length(plots), 0)
    expect_equal(plots[[1]]$stat_table$p, stats$p)
    expect_equal(plots[[1]]$stat_table$p.adj, stats$p.adj)
    if (method %in% c("mcpcounter", "xcell")) {
      expect_equal(plots[[1]]$ylab, "Score")
      expect_equal(plots[[1]]$value_col, "score")
      expect_match(plots[[1]]$title, "Scores")
      expect_false(file.exists(file.path("4-TME", paste0(prefix, "_barplot.pdf"))))
      for (i in seq_len(nrow(stats))) {
        result <- results[[method]]
        y <- result[[stats$cell_type[i]]][match(rownames(e$colData), result$sample)]
        fitted <- summary(lm(y ~ batch + age + condition, data = e$colData))$coefficients["conditionT", ]
        sign <- if (stats$group2[i] == "T") 1 else -1
        expect_equal(stats$delta[i], sign * unname(fitted[1]), tolerance = 1e-10)
        expect_equal(stats$se[i], unname(fitted[2]), tolerance = 1e-10)
        expect_equal(stats$p[i], unname(fitted[4]), tolerance = 1e-10)
      }
    }
    expect_equal(e$jobs$status[e$jobs$artifact == paste0("IOBR_", method)], "completed")
  }
  bars <- Filter(function(x) x$kind == "barplot", e$plots)
  expect_length(bars, 2L)
  expect_setequal(vapply(bars, function(x) basename(x$filename), character(1)),
    c("IOBR_CIBERSORT_barplot.pdf", "IOBR_EPIC_barplot.pdf"))
  expect_equal(e$jobs$status[e$jobs$artifact == "ESTIMATE"], "disabled")
  expect_equal(e$jobs$status[e$jobs$artifact == "ssGSEA"], "disabled")
})

test_that("General TME records empty and inapplicable method outputs explicitly", {
  work <- withr::local_tempdir()
  withr::local_dir(work)
  results <- list(mcpcounter = data.frame(sample = character(), A = numeric()),
    xcell = data.frame(sample = paste0("S", 1:12), RMSE = NA_real_),
    estimate = data.frame(sample = paste0("S", 1:12), unrelated = seq_len(12)))
  e <- .general_tme_test_environment(work, results)
  eval(e$stage_code, e)
  expect_equal(e$jobs$status[match(c("IOBR_mcpcounter", "IOBR_xcell", "IOBR_estimate"), e$jobs$artifact)],
    c("empty", "not_applicable", "not_applicable"))
  expect_length(e$plots, 0)
  expect_false(any(e$jobs$status == "completed"))
})

test_that("General does not silently complete when ssGSEA has no matching signatures", {
  work <- withr::local_tempdir()
  withr::local_dir(work)
  e <- .general_tme_test_environment(work, ssgsea = TRUE)
  e$run_tme_ssgsea <- function(expr, outdir) run_tme_ssgsea(expr,
    gene_sets = list(absent = c("NOT_GENE_A", "NOT_GENE_B")), outdir = outdir)
  root <- .general_tme_test_root
  api <- new.env(parent = globalenv())
  sys.source(file.path(root, "RNAseq_lib", "general_workflow.R"), api)
  # Exercise the real workflow outcome aggregation without loading external engines
  # or writing checkpoint objects unrelated to this state-transition regression.
  api$.general_load_packages <- api$.general_verify_sources <- api$.general_save_state <- api$.general_snapshot <- function(...) invisible(NULL)
  dir.create("test-lib")
  writeLines(character(), "test-lib/tme_utils.R")
  wf <- list2env(list(data = e, run_dir = work, lib_dir = file.path(work, "test-lib"), derivative = FALSE,
    code = list(tme = e$stage_code), status = data.frame(stage = c("input", "tme"),
      status = c("completed", "pending"), reason = "")))
  api$run_general_stage(wf, "tme")
  expect_equal(wf$status$status[wf$status$stage == "tme"], "not_applicable")
  expect_equal(e$jobs$status[e$jobs$artifact == "ssGSEA"], "not_applicable")
  expect_false(any(e$jobs$status == "completed"))
  expect_true(file.exists("4-TME/ssGSEA_signature_coverage.csv"))
  expect_false(file.exists("4-TME/ssGSEA_group_boxplot.pdf"))
})

test_that("General TME missing engines remain failures and disabled methods are recorded", {
  work <- withr::local_tempdir()
  withr::local_dir(work)
  e <- .general_tme_test_environment(work)
  e$TME_IOBR_METHODS <- c("mcpcounter", "xcell")
  eval(e$stage_code, e)
  expect_equal(e$jobs$status[match(c("IOBR_mcpcounter", "IOBR_xcell"), e$jobs$artifact)], rep("disabled", 2))
  e$RUN_TME_IOBR <- TRUE
  expect_error(eval(e$stage_code, e), "Requested IOBR methods failed")
  expect_equal(tail(e$jobs$status, 2), rep("failed", 2))
  e$run_iobr_deconvolution <- function(...) stop("engine unavailable")
  expect_error(eval(e$stage_code, e), "engine unavailable")
  expect_equal(tail(e$jobs$status, 2), rep("failed", 2))
})

test_that("General TME marks a nonclusterable heatmap without losing scores and tests", {
  work <- withr::local_tempdir()
  withr::local_dir(work)
  set.seed(55)
  results <- list(mcpcounter = data.frame(sample = paste0("S", 1:12), one_cell_type = rnorm(12)))
  e <- .general_tme_test_environment(work, results)
  eval(e$stage_code, e)
  expect_equal(e$jobs$status[e$jobs$artifact == "IOBR_mcpcounter_heatmap"], "not_applicable")
  expect_equal(e$jobs$status[e$jobs$artifact == "IOBR_mcpcounter"], "completed")
  expect_true(file.exists("4-TME/IOBR_MCPCOUNTER_statistics.csv"))
  expect_true(file.exists("4-TME/IOBR_MCPCOUNTER_boxplot.pdf"))
})
