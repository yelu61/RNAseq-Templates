# Tests for expression-reversal analysis helpers.

make_reversal_fixture <- function() {
  ids <- c("g_partial_up", "g_partial_down", "g_not_reversed", "g_weak_disease",
           "g_near_normal", "g_overshoot")
  result <- function(lfc, padj = rep(.001, length(ids))) {
    data.frame(
      feature_id = ids,
      gene_name = ids,
      gene_symbol = toupper(ids),
      log2FoldChange_raw = lfc,
      lfcSE_raw = rep(.2, length(ids)),
      pvalue = padj / 2,
      padj = padj,
      stringsAsFactors = FALSE
    )
  }
  list(
    res_list = list(
      Disease_vs_Normal = result(c(-2, 2, 2, .2, -2, 2)),
      Intervention_vs_Disease = result(c(1.2, -1.2, -.5, .8, 2, -3)),
      Intervention_vs_Normal = result(c(-1, 1, 1.5, .2, 0, -1))
    ),
    comparisons = list(
      c("Disease_vs_Normal", "Disease", "Normal"),
      c("Intervention_vs_Disease", "Intervention", "Disease"),
      c("Intervention_vs_Normal", "Intervention", "Normal")
    ),
    analysis = list(name = "fixture_rescue", normal = "Normal", disease = "Disease",
                    intervention = "Intervention")
  )
}

test_that("reversal tables orient effects and classify recovery", {
  fixture <- make_reversal_fixture()
  out <- build_reversal_table(
    fixture$res_list, fixture$comparisons, fixture$analysis,
    pvalue_thresh = .05, log2fc_thresh = 1, normalization_margin = .1
  )
  tab <- out$table

  expect_equal(tab$reversal_direction[match("g_partial_up", tab$feature_id)], "reversed_up")
  expect_equal(tab$reversal_direction[match("g_partial_down", tab$feature_id)], "reversed_down")
  expect_equal(tab$recovery_class[match("g_partial_up", tab$feature_id)], "partial_recovery")
  expect_equal(tab$recovery_class[match("g_near_normal", tab$feature_id)], "near_normal_estimate")
  expect_equal(tab$recovery_class[match("g_overshoot", tab$feature_id)], "overshoot")
  expect_true(tab$reversal_candidate[match("g_partial_up", tab$feature_id)])
  expect_false(tab$reversal_candidate[match("g_not_reversed", tab$feature_id)])
  expect_false(tab$reversal_candidate[match("g_weak_disease", tab$feature_id)])
  expect_equal(tab$rescue_fraction[match("g_partial_up", tab$feature_id)], .6)
  expect_equal(tab$normalization_log2FoldChange[match("g_near_normal", tab$feature_id)], 0)
  expect_setequal(out$candidates$feature_id, c("g_partial_up", "g_partial_down", "g_near_normal", "g_overshoot"))
})

test_that("reversal analysis resolves a reversed source contrast", {
  fixture <- make_reversal_fixture()
  fixture$comparisons[[1]] <- c("Normal_vs_Disease", "Normal", "Disease")
  fixture$res_list$Normal_vs_Disease <- transform(
    fixture$res_list$Disease_vs_Normal,
    log2FoldChange_raw = -log2FoldChange_raw
  )
  fixture$res_list$Disease_vs_Normal <- NULL
  out <- build_reversal_table(
    fixture$res_list, fixture$comparisons, fixture$analysis,
    pvalue_thresh = .05, log2fc_thresh = 1
  )
  row <- out$table[out$table$feature_id == "g_partial_up", , drop = FALSE]
  expect_equal(row$disease_log2FoldChange, -2)
  expect_equal(row$reversal_direction, "reversed_up")
})

test_that("reversal analysis requires all three oriented contrasts", {
  fixture <- make_reversal_fixture()
  fixture$comparisons <- fixture$comparisons[-3]
  fixture$res_list$Intervention_vs_Normal <- NULL
  expect_error(
    build_reversal_table(fixture$res_list, fixture$comparisons, fixture$analysis,
                         pvalue_thresh = .05, log2fc_thresh = 1),
    "normalization"
  )
})

test_that("reversal configuration rejects duplicate group roles", {
  expect_error(
    validate_reversal_analyses(list(list(name = "bad", normal = "A", disease = "A", intervention = "B")),
                               group_levels = c("A", "B")),
    "distinct"
  )
})

test_that("quadrant plot renders a non-empty PDF", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("ggrepel")
  fixture <- make_reversal_fixture()
  out <- build_reversal_table(
    fixture$res_list, fixture$comparisons, fixture$analysis,
    pvalue_thresh = .05, log2fc_thresh = 1
  )
  file <- file.path(tempdir(), "reversal_quadrant_test.pdf")
  on.exit(unlink(file), add = TRUE)
  expect_invisible(plot_reversal_quadrant_pdf(out$table, file, max_labels = 2))
  expect_true(file.exists(file))
  expect_gt(file.info(file)$size, 1500)
})

test_that("DPM reversal ranking uses directional constraints without an LFC cutoff", {
  fixture <- make_reversal_fixture()
  small_row <- function(lfc) data.frame(
    feature_id = "g_small_effect", gene_name = "g_small_effect",
    gene_symbol = "G_SMALL_EFFECT", log2FoldChange_raw = lfc,
    lfcSE_raw = .2, pvalue = .001, padj = .9, stringsAsFactors = FALSE
  )
  fixture$res_list$Disease_vs_Normal <- rbind(
    fixture$res_list$Disease_vs_Normal, small_row(.02)
  )
  fixture$res_list$Intervention_vs_Disease <- rbind(
    fixture$res_list$Intervention_vs_Disease, small_row(-.03)
  )
  fixture$res_list$Intervention_vs_Normal <- rbind(
    fixture$res_list$Intervention_vs_Normal, small_row(.01)
  )
  dpm_stub <- function(p_values, scores_direction, constraints_vector) {
    expect_equal(unname(constraints_vector), c(1, -1))
    consistent <- scores_direction[, 1] * scores_direction[, 2] < 0
    merged <- rep(.9, nrow(p_values))
    merged[consistent] <- rowMeans(p_values)[consistent]
    stats::setNames(merged, rownames(p_values))
  }
  out <- build_reversal_dpm_table(
    fixture$res_list, fixture$comparisons, fixture$analysis,
    dpm_padj_cutoff = .05, dpm_fn = dpm_stub
  )
  tab <- out$table

  expect_equal(unname(out$constraints_vector), c(1, -1))
  expect_true(all(c("dpm_pvalue", "dpm_padj", "dpm_directional_consistency",
                    "dpm_reversal_candidate", "dpm_reversal_direction") %in% colnames(tab)))
  expect_true(tab$dpm_reversal_candidate[match("g_small_effect", tab$feature_id)])
  expect_true(tab$dpm_reversal_candidate[match("g_partial_up", tab$feature_id)])
  expect_true(tab$dpm_reversal_candidate[match("g_not_reversed", tab$feature_id)])
  expect_false(tab$dpm_reversal_candidate[match("g_weak_disease", tab$feature_id)])
  expect_equal(tab$dpm_reversal_direction[match("g_partial_up", tab$feature_id)], "reversed_up")
})

test_that("DPM reversal outputs and quadrant plot are written", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("ggrepel")
  fixture <- make_reversal_fixture()
  dpm_stub <- function(p_values, scores_direction, constraints_vector) {
    merged <- rowMeans(p_values)
    stats::setNames(merged, rownames(p_values))
  }
  out <- build_reversal_dpm_table(
    fixture$res_list, fixture$comparisons, fixture$analysis,
    dpm_padj_cutoff = .05, dpm_fn = dpm_stub
  )
  root <- file.path(tempdir(), "reversal_dpm_outputs_test")
  unlink(root, recursive = TRUE)
  on.exit(unlink(root, recursive = TRUE), add = TRUE)
  paths <- write_reversal_dpm_outputs(out, root)
  expect_true(all(file.exists(unlist(paths[c("all", "candidates", "summary", "contrasts")]))))
  expect_true(file.exists(paths$root))
  pdf <- file.path(root, "Reversal_DPM_quadrant.pdf")
  expect_invisible(plot_reversal_quadrant_pdf(
    out$table, pdf,
    candidate_column = "dpm_reversal_candidate",
    direction_column = "dpm_reversal_direction",
    candidate_label = "DPM candidates"
  ))
  expect_gt(file.info(pdf)$size, 1500)
})

test_that("DPM requires raw p-values rather than adjusted p-values", {
  fixture <- make_reversal_fixture()
  expect_error(
    build_reversal_dpm_table(
      fixture$res_list, fixture$comparisons, fixture$analysis,
      pvalue_column = "padj",
      dpm_fn = function(p_values, scores_direction, constraints_vector) {
        stats::setNames(rowMeans(p_values), rownames(p_values))
      }
    ),
    "raw DESeq2 pvalue"
  )
})

test_that("DPM reports a clear dependency error when ActivePathways is unavailable", {
  skip_if(requireNamespace("ActivePathways", quietly = TRUE),
          "ActivePathways is installed in this environment")
  fixture <- make_reversal_fixture()
  expect_error(
    build_reversal_dpm_table(
      fixture$res_list, fixture$comparisons, fixture$analysis,
      dpm_padj_cutoff = .05
    ),
    "ActivePathways"
  )
})
