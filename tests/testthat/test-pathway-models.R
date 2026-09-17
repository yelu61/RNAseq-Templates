test_that("paired pathway exact tests preserve subject blocks and label their effect scale", {
  baseline <- seq(100, 600, by = 100)
  change <- 1:6
  sc <- matrix(c(baseline, baseline + change), nrow = 1,
    dimnames = list("PW", paste0("S", 1:12)))
  group <- rep(c("A", "B"), each = 6)
  ids <- rep(paste0("P", 1:6), 2)
  result <- pathway_group_comparison(sc, group, comparisons = list(c("A", "B")),
    pair_id = ids, exact_permutation = TRUE, include_effect_size = TRUE)
  # All six differences are positive: only all-plus/all-minus attain the
  # observed absolute mean among the 2^6 equally likely paired assignments.
  expect_equal(result$p.permutation, 2 / 2^6)
  expect_equal(result$permutation_count, 64)
  expect_equal(result$permutation_scheme, "within_pair_sign_flips")
  expect_equal(result$p, t.test(change)$p.value)
  expect_equal(result$sd_difference, sd(change))
  expect_equal(result$effect_size_definition, "hedges_gz_within_pair_sd")
  expect_equal(result$effect_size_df, 5)
  correction <- gamma(5 / 2) / (sqrt(5 / 2) * gamma(4 / 2))
  expect_equal(result$hedges_g, mean(change) / sd(change) * correction)
  expect_equal(result$n_pairs, 6)
  shuffled <- c(3, 1, 2, 6, 5, 4, 8, 12, 11, 7, 9, 10)
  again <- pathway_group_comparison(sc[, shuffled, drop = FALSE], group[shuffled],
    comparisons = list(c("A", "B")), pair_id = ids[shuffled], exact_permutation = TRUE)
  expect_equal(again$p.permutation, result$p.permutation)
  expect_equal(again$hedges_g, result$hedges_g)
  expect_error(pathway_group_comparison(sc, group, comparisons = list(c("A", "B")),
    pair_id = ids, exact_permutation = TRUE, max_permutations = 63), "exceeds max_permutations")
  expect_error(pathway_group_comparison(sc, group, comparisons = list(c("A", "B")),
    exact_permutation = TRUE, max_permutations = 100), "exceeds max_permutations")
  bad <- ids; bad[12] <- "unpaired"
  expect_error(pathway_group_comparison(sc, group, pair_id = bad), "complete pairs")
  bad[12] <- ids[11]
  expect_error(pathway_group_comparison(sc, group, pair_id = bad), "one non-missing pair ID")
})

test_that("score models recover adjusted contrasts with OLS SE and global BH", {
  meta <- data.frame(condition = factor(rep(c("A", "B", "C"), each = 4), levels = c("A", "B", "C")),
    batch = factor(c(1, 1, 1, 2, 1, 2, 2, 2, 1, 1, 2, 2)),
    age = c(20, 22, 31, 27, 22, 35, 23, 31, 21, 26, 28, 33),
    row.names = paste0("S", 1:12))
  residual <- c(-1, 2, -2, 1, 0, -1, 2, 1, -1, 0, 1, -2) / 10
  sc <- rbind(P1 = 10 * as.numeric(meta$batch) + 2 * (meta$condition == "B") + 0.3 * meta$age + residual,
    P2 = -3 * as.numeric(meta$batch) + (meta$condition == "C") + 0.1 * meta$age + rev(residual))
  colnames(sc) <- rownames(meta)
  cmp <- pathway_group_comparison(sc, meta$condition, levels(meta$condition),
    comparisons = list(c("A", "B"), c("A", "C")),
    sample_metadata = meta[c(12:1), ], design_formula = ~ batch + age + condition)
  expect_equal(nrow(cmp), 4)
  expect_equal(cmp$p.adj, p.adjust(cmp$p, "BH"))
  expect_true(all(cmp$test == "linear_model_t"))
  expect_true(all(cmp$effect_type == "adjusted_score_difference"))
  expect_true(all(cmp$n == 12 & cmp$n1 == 4 & cmp$n2 == 4))
  for (pw in rownames(sc)) {
    metadata <- meta; metadata$score <- as.numeric(sc[pw, ])
    fit <- lm(score ~ batch + age + condition, data = metadata)
    for (condition in c("B", "C")) {
      expected <- summary(fit)$coefficients[paste0("condition", condition), ]
      interval <- confint(fit, paste0("condition", condition))
      row <- cmp[cmp$Pathway == pw & cmp$group2 == condition, ]
      expect_equal(row$delta, unname(expected[1]), tolerance = 1e-10)
      expect_equal(row$se, unname(expected[2]), tolerance = 1e-10)
      expect_equal(row$p, unname(expected[4]), tolerance = 1e-10)
      expect_equal(c(row$conf.low, row$conf.high), as.numeric(interval), tolerance = 1e-10)
      expect_equal(row$df, df.residual(fit))
    }
  }
  expect_true(any(abs(cmp$delta - (cmp$mean2 - cmp$mean1)) > 1))
})

test_that("score models retain paired fixed effects and reject non-estimable designs", {
  meta <- data.frame(condition = factor(rep(c("A", "B"), each = 6), levels = c("A", "B")),
    batch = factor(c(0, 1, 0, 1, 0, 1, 1, 0, 0, 1, 0, 1)),
    pair_id = factor(rep(paste0("P", 1:6), 2)), row.names = paste0("S", 1:12))
  score <- rep(seq(100, 600, by = 100), 2) + 2 * (meta$condition == "B") +
    3 * as.numeric(meta$batch) + c(0, 1, -1, 0, 1, -1, 1, 0, 1, -1, 0, 1) / 10
  sc <- matrix(score, nrow = 1, dimnames = list("PW", rownames(meta)))
  run <- function(metadata = meta, formula = ~ batch + condition, ...) {
    pathway_group_comparison(sc, meta$condition, comparisons = list(c("A", "B")),
      pair_id = meta$pair_id, sample_metadata = metadata, design_formula = formula, ...)
  }
  result <- run()
  fit <- lm(score ~ pair_id + batch + condition, data = meta)
  expected <- summary(fit)$coefficients["conditionB", ]
  expect_equal(result$delta, unname(expected[1]), tolerance = 1e-10)
  expect_equal(result$se, unname(expected[2]), tolerance = 1e-10)
  expect_equal(result$p, unname(expected[4]), tolerance = 1e-10)
  expect_match(result$design_formula, "pair_id")
  expect_error(run(formula = ~ batch * condition), "additive")
  expect_error(run(formula = ~ condition + I(as.numeric(batch))), "untransformed")
  expect_error(run(exact_permutation = TRUE), "cannot be combined")
  expect_error(run(method = "wilcox.test"), "ordinary linear-model t")
  bad <- meta; bad$batch <- bad$condition
  expect_error(run(bad), "rank deficient")
  bad <- meta; bad$batch <- factor(rep(c(0, 1, 0, 1, 0, 1), 2))
  expect_error(run(bad), "rank deficient")
  bad <- meta; bad$condition[1] <- "B"
  expect_error(run(bad), "must agree")
  bad <- meta; rownames(bad)[1] <- "unknown"
  expect_error(run(bad), "exactly match")
  bad <- meta; bad$batch[1] <- NA
  expect_error(run(bad), "missing or non-finite")
  bad <- meta; bad$pair_id <- rev(bad$pair_id)
  expect_error(run(bad), "does not agree")
  expect_error(pathway_group_comparison(sc, meta$condition, sample_metadata = meta), "both")
})
