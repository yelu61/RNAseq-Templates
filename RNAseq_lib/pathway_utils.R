# Pathway / gene-set scoring and visualization helpers for bulk RNA-seq templates.
# GSVA-based scoring, group comparison and summary plots for custom gene sets.
# For color conventions and figure sizing see references/VISUALIZATION_STYLE_GUIDE.md.
#
# Color/theme single source of truth: group colors come from make_group_colors(),
# up/down and heatmap diverging colors from RNAseq_PALETTE, all ggplot helpers use
# theme_publication() and save via save_pdf_plot(). Do not hardcode hex values here.

# Align a per-sample vector to a matrix. Named vectors are reordered by sample
# ID; unnamed vectors retain positional semantics for backward compatibility.
.align_sample_vector <- function(x, sample_names, arg = "group") {
  if (is.null(sample_names) || anyNA(sample_names) || any(sample_names == "") ||
      anyDuplicated(sample_names)) {
    stop("Matrix sample names must be present, non-empty, and unique.")
  }
  if (length(x) != length(sample_names)) {
    stop(sprintf("`%s` must have length %d (one value per matrix column).",
                 arg, length(sample_names)))
  }
  if (!is.null(names(x))) {
    x_names <- names(x)
    if (anyNA(x_names) || any(x_names == "") || anyDuplicated(x_names)) {
      stop(sprintf("Named `%s` must have non-empty, unique sample names.", arg))
    }
    missing_samples <- setdiff(sample_names, x_names)
    extra_samples <- setdiff(x_names, sample_names)
    if (length(missing_samples) > 0 || length(extra_samples) > 0) {
      stop(sprintf(
        "Named `%s` does not match matrix samples (missing: %s; extra: %s).",
        arg,
        if (length(missing_samples)) paste(missing_samples, collapse = ", ") else "none",
        if (length(extra_samples)) paste(extra_samples, collapse = ", ") else "none"
      ))
    }
    x <- x[sample_names]
  }
  if (anyNA(x)) stop(sprintf("`%s` contains missing values.", arg))
  x
}

.validate_feature_matrix <- function(mat, label = "expr") {
  mat <- as.matrix(mat)
  if (!is.numeric(mat) || nrow(mat) == 0 || ncol(mat) == 0) {
    stop(sprintf("`%s` must be a non-empty numeric feature-by-sample matrix.", label))
  }
  if (is.null(rownames(mat)) || anyNA(rownames(mat)) || any(rownames(mat) == "") ||
      anyDuplicated(rownames(mat))) {
    stop(sprintf("`%s` feature names must be present, non-empty, and unique.", label))
  }
  if (is.null(colnames(mat)) || anyNA(colnames(mat)) || any(colnames(mat) == "") ||
      anyDuplicated(colnames(mat))) {
    stop(sprintf("`%s` sample names must be present, non-empty, and unique.", label))
  }
  if (any(!is.finite(mat))) stop(sprintf("`%s` contains non-finite values.", label))
  mat
}

# Score custom gene sets per sample with the GSVA package. `expr` is a numeric
# matrix (features x samples, feature names as rownames); `gene_sets` is a named
# list mapping set name -> feature vector. Returns a gene_set x sample matrix.
score_gene_sets <- function(expr, gene_sets,
                            method = c("gsva", "ssgsea", "zscore", "plage"),
                            kcdf = "Gaussian", min_size = 5, verbose = FALSE) {
  if (!requireNamespace("GSVA", quietly = TRUE)) {
    stop("Package 'GSVA' is required for gene-set scoring.")
  }
  method <- match.arg(method)
  expr <- .validate_feature_matrix(expr, "expr")
  if (!is.list(gene_sets) || length(gene_sets) == 0 || is.null(names(gene_sets)) ||
      anyNA(names(gene_sets)) || any(names(gene_sets) == "") || anyDuplicated(names(gene_sets))) {
    stop("`gene_sets` must be a non-empty named list with unique set names.")
  }
  if (length(min_size) != 1 || !is.finite(min_size) || min_size < 1 || min_size != as.integer(min_size)) {
    stop("`min_size` must be one positive integer.")
  }
  gene_sets <- lapply(gene_sets, function(x) unique(as.character(stats::na.omit(x))))
  overlap_n <- vapply(gene_sets, function(x) sum(x %in% rownames(expr)), integer(1))
  audit <- data.frame(
    gene_set = names(gene_sets),
    input_size = vapply(gene_sets, length, integer(1)),
    overlap_size = overlap_n,
    overlap_fraction = overlap_n / pmax(vapply(gene_sets, length, integer(1)), 1L),
    retained = overlap_n >= min_size,
    stringsAsFactors = FALSE
  )
  gene_sets <- gene_sets[audit$retained]
  if (length(gene_sets) == 0) {
    stop(sprintf("No gene set has at least %d features overlapping `expr`.", min_size))
  }
  param <- switch(method,
    gsva   = GSVA::gsvaParam(expr, gene_sets, kcdf = kcdf, minSize = min_size),
    ssgsea = GSVA::ssgseaParam(expr, gene_sets, minSize = min_size),
    zscore = GSVA::zscoreParam(expr, gene_sets, minSize = min_size),
    plage  = GSVA::plageParam(expr, gene_sets, minSize = min_size)
  )
  scores <- GSVA::gsva(param, verbose = verbose)
  attr(scores, "gene_set_audit") <- audit
  scores
}

# Resolve complete pairs before either a parametric or permutation comparison.
.pathway_pair_indices <- function(group, pair_id, group1, group2) {
  a <- which(group == group1); b <- which(group == group2)
  ids1 <- as.character(pair_id[a]); ids2 <- as.character(pair_id[b])
  if (anyNA(pair_id) || any(!nzchar(trimws(as.character(pair_id)))) ||
      anyDuplicated(ids1) || anyDuplicated(ids2)) {
    stop("Paired pathway comparisons require one non-missing pair ID per condition.")
  }
  if (!setequal(ids1, ids2) || length(ids1) < 2L) {
    stop("Paired pathway comparisons require at least two complete pairs: ", group1, " vs ", group2)
  }
  list(a = a, b = b[match(ids1, ids2)])
}

# Ordinary fixed-effect score models. The input is a score, so the coefficient
# is an adjusted score difference, not a log fold-change. No empirical-Bayes
# moderation is applied: SE, residual df and two-sided t P match ordinary lm().
.pathway_model_comparison <- function(score_mat, group, comparisons, sample_metadata,
                                      design_formula, pair_id, p_adjust_method) {
  if (!requireNamespace("limma", quietly = TRUE)) stop("Package 'limma' is required for score-level models.")
  if (!is.data.frame(sample_metadata)) stop("`sample_metadata` must be a data frame with sample IDs as row names.")
  sample_ids <- rownames(sample_metadata)
  if (is.null(sample_ids) || anyNA(sample_ids) || any(!nzchar(sample_ids)) ||
      anyDuplicated(sample_ids) || !setequal(sample_ids, colnames(score_mat))) {
    stop("`sample_metadata` row names must exactly match the score matrix sample IDs.")
  }
  metadata <- sample_metadata[colnames(score_mat), , drop = FALSE]
  if (!"condition" %in% names(metadata) ||
      anyNA(metadata$condition) || !identical(as.character(metadata$condition), as.character(group))) {
    stop("`sample_metadata$condition` must agree with the sample-aligned `group` vector.")
  }
  metadata$condition <- factor(as.character(group), levels = levels(group))
  if (!inherits(design_formula, "formula") || length(design_formula) != 2L) {
    stop("`design_formula` must be a one-sided additive formula containing condition.")
  }
  if (!is.null(pair_id)) {
    if ("pair_id" %in% names(metadata) &&
        !identical(as.character(metadata$pair_id), as.character(pair_id))) {
      stop("`sample_metadata$pair_id` does not agree with the aligned `pair_id` vector.")
    }
    metadata$pair_id <- factor(as.character(pair_id))
    design_formula <- stats::update(design_formula, ~ pair_id + .)
  } else if ("pair_id" %in% all.vars(design_formula) && "pair_id" %in% names(metadata)) {
    metadata$pair_id <- factor(metadata$pair_id)
    pair_id <- as.character(metadata$pair_id)
  }
  model_terms <- stats::terms(design_formula)
  variables <- all.vars(design_formula)
  labels <- attr(model_terms, "term.labels")
  if (!"condition" %in% labels || any(attr(model_terms, "order") != 1L) ||
      !setequal(labels, variables)) {
    stop("Score-level models support additive, untransformed covariates only; interactions and transforms are not supported.")
  }
  missing <- setdiff(variables, names(metadata))
  if (length(missing)) stop("Score-level model metadata is missing: ", paste(missing, collapse = ", "))
  if (anyNA(metadata[, variables, drop = FALSE]) || any(vapply(metadata[, variables, drop = FALSE],
      function(x) is.numeric(x) && any(!is.finite(x)), logical(1)))) {
    stop("Score-level model covariates must not contain missing or non-finite values.")
  }
  if (is.null(comparisons)) comparisons <- utils::combn(levels(group), 2L, simplify = FALSE)
  if (!length(comparisons)) stop("At least one score-level comparison is required.")
  for (pair in comparisons) {
    if (length(pair) != 2L || anyNA(pair) || pair[1] == pair[2] ||
        !all(pair %in% as.character(group))) stop("Score-level comparisons must name two observed, distinct conditions.")
    if (!is.null(pair_id)) .pathway_pair_indices(group, pair_id, pair[1], pair[2])
  }
  # Keep declared condition coding, while discarding unused covariate levels
  # after sample exclusion. Every other design column must remain estimable.
  for (nm in setdiff(variables, "condition")) {
    if (is.factor(metadata[[nm]])) metadata[[nm]] <- droplevels(metadata[[nm]])
  }
  design <- stats::model.matrix(design_formula, data = metadata)
  if (qr(design)$rank < ncol(design)) stop("Score-level design is rank deficient; condition and covariates are not separately estimable.")
  residual_df <- nrow(design) - ncol(design)
  if (residual_df < 1L) stop("Score-level design has no residual degrees of freedom.")
  fit <- limma::lmFit(score_mat, design)
  coefficient_covariance <- solve(crossprod(design))
  formula_label <- paste(deparse(design_formula, width.cutoff = 500L), collapse = " ")
  rows <- lapply(comparisons, function(pair) {
    # Additive contrast: hold the same observed covariates in both rows.
    counterfactual <- metadata[c(1L, 1L), , drop = FALSE]
    counterfactual$condition <- factor(c(pair[2], pair[1]), levels = levels(group))
    contrast_design <- stats::model.matrix(design_formula, data = counterfactual,
      contrasts.arg = attr(design, "contrasts"))
    contrast <- contrast_design[1L, colnames(design)] - contrast_design[2L, colnames(design)]
    effect <- drop(fit$coefficients %*% contrast)
    se <- fit$sigma * sqrt(drop(t(contrast) %*% coefficient_covariance %*% contrast))
    statistic <- effect / se
    p <- 2 * stats::pt(abs(statistic), df = residual_df, lower.tail = FALSE)
    critical <- stats::qt(0.975, df = residual_df)
    data.frame(Pathway = rownames(score_mat), Comparison = paste0(pair[2], "_vs_", pair[1]),
      group1 = pair[1], group2 = pair[2],
      mean1 = rowMeans(score_mat[, group == pair[1], drop = FALSE]),
      mean2 = rowMeans(score_mat[, group == pair[2], drop = FALSE]), delta = effect,
      p = p, p.adj = NA_real_, direction = ifelse(effect > 0, "UP", ifelse(effect < 0, "DOWN", "NO_CHANGE")),
      design_formula = formula_label, test = "linear_model_t", effect_type = "adjusted_score_difference",
      se = se, conf.low = effect - critical * se, conf.high = effect + critical * se,
      df = residual_df, n = ncol(score_mat), n1 = sum(group == pair[1]), n2 = sum(group == pair[2]),
      stringsAsFactors = FALSE, row.names = NULL)
  })
  out <- dplyr::bind_rows(rows)
  out$p.adj <- stats::p.adjust(out$p, method = p_adjust_method)
  out
}

# Compare gene-set scores between groups for every set. `score_mat` is a
# gene_set x sample matrix; `group` is a per-sample grouping vector aligned to
# colnames(score_mat). `comparisons` is a list of c(control, treatment) pairs, so
# delta = mean(treatment) - mean(control) and Comparison = "treatment_vs_control".
# Per-comparison statistics reuse pairwise_effect_table(); the p-value adjustment
# is applied once across ALL set x comparison tests (global), matching the
# convention of a single BH correction over the whole pathway panel.
# With sample_metadata (sample IDs as row names) and design_formula, use an
# ordinary additive fixed-effect model instead. Then mean1/mean2 remain observed
# group means, while delta is covariate-adjusted; SE/95% CI and residual df are
# reported explicitly. Pairwise tests remain the default for compatibility.
# Exact permutations preserve pair blocks when pair_id is present, and stop
# before allocating more than max_permutations assignments. Optional paired
# standardized effects use the SD of within-pair differences (Hedges gz).
pathway_group_comparison <- function(score_mat, group, group_levels = NULL,
                                     comparisons = NULL, method = "t.test",
                                     p_adjust_method = "BH",
                                     exact_permutation = FALSE,
                                     include_effect_size = FALSE,
                                     pair_id = NULL,
                                     sample_metadata = NULL, design_formula = NULL,
                                     max_permutations = 100000L) {
  score_mat <- .validate_feature_matrix(score_mat, "score_mat")
  group <- .align_sample_vector(group, colnames(score_mat), "group")
  if (!is.null(pair_id)) {
    pair_id <- .align_sample_vector(pair_id, colnames(score_mat), "pair_id")
  }
  if (!is.null(group_levels) && (anyNA(group_levels) || anyDuplicated(group_levels))) {
    stop("`group_levels` must contain unique, non-missing values.")
  }
  group <- factor(group, levels = group_levels %||% unique(group))
  if (anyNA(group)) stop("`group` contains values absent from `group_levels`.")
  if (xor(is.null(sample_metadata), is.null(design_formula))) {
    stop("Supply both `sample_metadata` and `design_formula` to use a score-level model.")
  }
  if (!is.null(design_formula)) {
    if (isTRUE(exact_permutation) || isTRUE(include_effect_size)) {
      stop("Score-level models report adjusted score effects; raw-score exact permutations and standardized effects cannot be combined with covariate adjustment.")
    }
    if (!identical(method, "t.test")) stop("Score-level models use an ordinary linear-model t test, not a rank test.")
    return(.pathway_model_comparison(score_mat, group, comparisons, sample_metadata,
      design_formula, pair_id, p_adjust_method))
  }
  if (isTRUE(exact_permutation) && (length(max_permutations) != 1L ||
      !is.finite(max_permutations) || max_permutations < 1 || max_permutations != floor(max_permutations))) {
    stop("`max_permutations` must be one positive integer.")
  }
  if (!is.null(pair_id)) {
    pair_comparisons <- comparisons %||% utils::combn(levels(group), 2L, simplify = FALSE)
    for (pair in pair_comparisons) .pathway_pair_indices(group, pair_id, pair[1], pair[2])
  }
  long <- do.call(rbind, lapply(rownames(score_mat), function(pw) {
    df <- data.frame(Pathway = pw, sample = colnames(score_mat),
                     score = as.numeric(score_mat[pw, ]),
                     condition = group, stringsAsFactors = FALSE)
    if (!is.null(pair_id)) df$pair <- as.character(pair_id)
    df
  }))
  rows <- list()
  for (pw in unique(long$Pathway)) {
    sub <- long[long$Pathway == pw, , drop = FALSE]
    tab <- pairwise_effect_table(sub, value_col = "score", group_col = "condition",
                                 comparisons = comparisons, method = method,
                                 p_adjust_method = "none",
                                 pair_col = if (is.null(pair_id)) NULL else "pair")
    if (nrow(tab) == 0) next
    tab$Pathway <- pw
    rows[[length(rows) + 1]] <- tab
  }
  if (length(rows) == 0) return(data.frame())
  out <- dplyr::bind_rows(rows)
  out$p.adj <- stats::p.adjust(out$p, method = p_adjust_method)
  out$Comparison <- paste0(out$group2, "_vs_", out$group1)
  out$direction <- ifelse(out$delta > 0, "UP",
                          ifelse(out$delta < 0, "DOWN", "NO_CHANGE"))
  keep <- c("Pathway", "Comparison", "group1", "group2", "mean1", "mean2",
            "delta", "p", "p.adj", "direction")

  if (isTRUE(exact_permutation) || isTRUE(include_effect_size)) {
    robust_rows <- lapply(seq_len(nrow(out)), function(i) {
      pw <- out$Pathway[[i]]
      g1 <- out$group1[[i]]
      g2 <- out$group2[[i]]
      if (is.null(pair_id)) {
        x1 <- as.numeric(score_mat[pw, group == g1])
        x2 <- as.numeric(score_mat[pw, group == g2])
      } else {
        pairs <- .pathway_pair_indices(group, pair_id, g1, g2)
        x1 <- as.numeric(score_mat[pw, pairs$a]); x2 <- as.numeric(score_mat[pw, pairs$b])
      }
      n1 <- length(x1); n2 <- length(x2)
      sd1 <- if (n1 > 1) stats::sd(x1) else NA_real_
      sd2 <- if (n2 > 1) stats::sd(x2) else NA_real_
      pooled_num <- (n1 - 1) * sd1^2 + (n2 - 1) * sd2^2
      pooled_den <- n1 + n2 - 2
      pooled_sd <- if (pooled_den > 0 && is.finite(pooled_num) && pooled_num > 0) {
        sqrt(pooled_num / pooled_den)
      } else {
        NA_real_
      }
      sd_difference <- if (!is.null(pair_id)) stats::sd(x2 - x1) else NA_real_
      effect_sd <- if (is.null(pair_id)) pooled_sd else sd_difference
      effect_df <- if (is.null(pair_id)) n1 + n2 - 2L else n1 - 1L
      cohen_d <- if (is.finite(effect_sd) && effect_sd > 0) (mean(x2) - mean(x1)) / effect_sd else NA_real_
      correction <- if (effect_df > 1L) exp(lgamma(effect_df / 2) -
        log(effect_df / 2) / 2 - lgamma((effect_df - 1) / 2)) else NA_real_
      hedges_g <- cohen_d * correction

      perm_p <- NA_real_
      n_perm <- NA_integer_
      if (isTRUE(exact_permutation)) {
        log_count <- if (is.null(pair_id)) lchoose(n1 + n2, n2) else n1 * log(2)
        if (log_count > log(max_permutations) + sqrt(.Machine$double.eps)) {
          stop("Exact permutation space exceeds max_permutations = ", max_permutations,
               "; reduce the sample set or use a prespecified alternative inference method.")
        }
        if (is.null(pair_id)) {
          values <- c(x1, x2)
          # Enumerate the smaller group to bound memory as well as row count.
          assignments <- utils::combn(seq_along(values), min(n1, n2))
          selected_sum <- colSums(matrix(values[assignments], nrow = min(n1, n2)))
          perm_delta <- if (n2 <= n1) selected_sum / n2 - (sum(values) - selected_sum) / n1 else
            (sum(values) - selected_sum) / n2 - selected_sum / n1
          n_perm <- ncol(assignments)
        } else {
          signs <- as.matrix(expand.grid(rep(list(c(-1, 1)), n1)))
          perm_delta <- drop(signs %*% (x2 - x1)) / n1
          n_perm <- nrow(signs)
        }
        observed <- mean(x2) - mean(x1)
        tolerance <- sqrt(.Machine$double.eps)
        perm_p <- mean(abs(perm_delta) + tolerance >= abs(observed))
      }
      data.frame(n1 = n1, n2 = n2, sd1 = sd1, sd2 = sd2,
                 hedges_g = hedges_g, effect_size_df = effect_df,
                 effect_size_definition = if (is.null(pair_id)) "hedges_g_pooled_sd" else "hedges_gz_within_pair_sd",
                 sd_difference = sd_difference,
                 n_pairs = if (is.null(pair_id)) NA_integer_ else n1,
                 p.permutation = perm_p, permutation_count = n_perm,
                 permutation_scheme = if (is.null(pair_id)) "independent_group_labels" else "within_pair_sign_flips")
    })
    robust <- dplyr::bind_rows(robust_rows)
    out <- cbind(out, robust)
    if (isTRUE(exact_permutation)) {
      out$p.permutation.adj <- stats::p.adjust(out$p.permutation, method = p_adjust_method)
    }
    keep <- c(keep, "n1", "n2", "sd1", "sd2", "hedges_g", "effect_size_df",
              "effect_size_definition", "sd_difference", "n_pairs")
    if (isTRUE(exact_permutation)) {
      keep <- c(keep, "p.permutation", "p.permutation.adj", "permutation_count", "permutation_scheme")
    }
  }
  out[, keep]
}

# Read and validate a versioned gene-set registry. The registry is intentionally
# richer than a two-column gene list so project reports can preserve biological
# question, source, direction and version metadata alongside the scored genes.
read_gene_set_registry <- function(path,
                                   set_col = "gene_set",
                                   gene_col = "gene",
                                   required_metadata = c("theme", "version", "source_type", "source_id")) {
  if (!file.exists(path)) stop("Gene-set registry not found: ", path)
  registry <- utils::read.delim(path, stringsAsFactors = FALSE, check.names = FALSE)
  required <- unique(c(set_col, gene_col, required_metadata))
  missing_cols <- setdiff(required, colnames(registry))
  if (length(missing_cols) > 0) {
    stop("Gene-set registry is missing columns: ", paste(missing_cols, collapse = ", "))
  }
  registry[[set_col]] <- trimws(as.character(registry[[set_col]]))
  registry[[gene_col]] <- trimws(as.character(registry[[gene_col]]))
  registry <- registry[!is.na(registry[[set_col]]) & nzchar(registry[[set_col]]) &
                         !is.na(registry[[gene_col]]) & nzchar(registry[[gene_col]]), , drop = FALSE]
  registry <- registry[!duplicated(registry[, c(set_col, gene_col), drop = FALSE]), , drop = FALSE]
  if (nrow(registry) == 0) stop("Gene-set registry contains no valid set-gene rows.")
  for (column in required_metadata) {
    if (anyNA(registry[[column]]) || any(!nzchar(trimws(as.character(registry[[column]]))))) {
      stop("Gene-set registry metadata column contains missing/blank values: ", column)
    }
  }
  gene_sets <- split(registry[[gene_col]], registry[[set_col]])
  attr(gene_sets, "registry") <- registry
  gene_sets
}

# Summarize registry content and expression overlap without scoring. This is a
# content/provenance audit, not evidence that a gene set is biologically valid.
audit_gene_set_registry <- function(gene_sets, expression_features = NULL, min_size = 5) {
  if (!is.list(gene_sets) || is.null(names(gene_sets)) || anyDuplicated(names(gene_sets))) {
    stop("`gene_sets` must be a uniquely named list.")
  }
  registry <- attr(gene_sets, "registry")
  rows <- lapply(names(gene_sets), function(set_name) {
    genes <- unique(as.character(gene_sets[[set_name]]))
    overlap <- if (is.null(expression_features)) NA_integer_ else sum(genes %in% expression_features)
    metadata <- if (!is.null(registry)) registry[registry$gene_set == set_name, , drop = FALSE] else NULL
    data.frame(
      gene_set = set_name,
      theme = if (!is.null(metadata) && "theme" %in% names(metadata)) metadata$theme[[1]] else NA_character_,
      version = if (!is.null(metadata) && "version" %in% names(metadata)) metadata$version[[1]] else NA_character_,
      source_type = if (!is.null(metadata) && "source_type" %in% names(metadata)) metadata$source_type[[1]] else NA_character_,
      source_id = if (!is.null(metadata) && "source_id" %in% names(metadata)) metadata$source_id[[1]] else NA_character_,
      input_size = length(genes),
      overlap_size = overlap,
      overlap_fraction = if (is.na(overlap)) NA_real_ else overlap / max(length(genes), 1L),
      retained = if (is.na(overlap)) length(genes) >= min_size else overlap >= min_size,
      stringsAsFactors = FALSE
    )
  })
  dplyr::bind_rows(rows)
}

# Visualize every module x contrast result in one compact audit matrix. Tile
# color encodes the estimated score difference; text keeps the parametric and
# exact-permutation multiplicity results visible without implying that either
# is a separate independent analysis.
plot_pathway_sensitivity_matrix_pdf <- function(
    comp_df, filename,
    pathway_col = "Pathway", comparison_col = "Comparison",
    delta_col = "delta", param_padj_col = "p.adj",
    permutation_padj_col = "p.permutation.adj",
    pathway_levels = NULL,
    title = "Gene-set score sensitivity across comparisons",
    subtitle = "Tile = delta score; labels = parametric BH / exact-permutation BH",
    width = 9.5, height = 8.5) {
  required <- c(pathway_col, comparison_col, delta_col,
                param_padj_col, permutation_padj_col)
  missing_cols <- setdiff(required, colnames(comp_df))
  if (length(missing_cols)) {
    stop("Missing pathway sensitivity columns: ", paste(missing_cols, collapse = ", "))
  }
  df <- comp_df[is.finite(comp_df[[delta_col]]), , drop = FALSE]
  if (!nrow(df)) return(invisible(NULL))
  key <- paste(df[[pathway_col]], df[[comparison_col]], sep = "\r")
  if (anyDuplicated(key)) stop("`comp_df` contains duplicate pathway-by-comparison rows.")

  fmt_p <- function(x) {
    ifelse(is.na(x), "NA",
           ifelse(x < 0.001, formatC(x, format = "e", digits = 1),
                  formatC(x, format = "f", digits = 3)))
  }
  df$AuditLabel <- paste0(
    "BH ", fmt_p(df[[param_padj_col]]), "\nperm ",
    fmt_p(df[[permutation_padj_col]])
  )
  if (is.null(pathway_levels)) pathway_levels <- unique(df[[pathway_col]])
  df[[pathway_col]] <- factor(df[[pathway_col]], levels = rev(pathway_levels))
  df[[comparison_col]] <- factor(df[[comparison_col]], levels = unique(df[[comparison_col]]))
  cap <- max(abs(df[[delta_col]]), na.rm = TRUE)
  if (!is.finite(cap) || cap == 0) cap <- 1

  p <- ggplot2::ggplot(
    df, ggplot2::aes(x = .data[[comparison_col]], y = .data[[pathway_col]],
                     fill = .data[[delta_col]])
  ) +
    ggplot2::geom_tile(color = "white", linewidth = 0.7) +
    ggplot2::geom_text(ggplot2::aes(label = .data$AuditLabel),
                       size = 2.75, lineheight = 0.9, color = "#202124") +
    ggplot2::scale_fill_gradient2(
      low = RNAseq_PALETTE$down_regulated,
      mid = "#F7F7F7",
      high = RNAseq_PALETTE$up_regulated,
      midpoint = 0, limits = c(-cap, cap), name = "Delta score"
    ) +
    ggplot2::labs(x = NULL, y = NULL, title = title, subtitle = subtitle) +
    theme_publication(base_size = 8) +
    ggplot2::theme(
      panel.grid = ggplot2::element_blank(),
      axis.text.x = ggplot2::element_text(size = 7, face = "bold"),
      axis.text.y = ggplot2::element_text(size = 6.5, color = "#202124"),
      plot.subtitle = ggplot2::element_text(size = 7, color = "#5F6368"),
      legend.position = "right"
    )
  save_pdf_plot(p, filename, width = width, height = height)
  invisible(p)
}

# Registry QC separates provenance/coverage from biological inference. Bar
# length is the fraction of registry genes found in the expression matrix;
# direct labels preserve the input and overlap denominators.
plot_gene_set_registry_qc_pdf <- function(
    audit_df, filename,
    set_col = "gene_set", source_col = "source_type",
    input_col = "input_size", overlap_col = "overlap_size",
    fraction_col = "overlap_fraction",
    title = "Custom gene-set registry coverage",
    subtitle = "Bar = expressed-gene overlap fraction; label = overlap / registry size",
    source_colors = NULL, width = 9, height = 7.5) {
  required <- c(set_col, source_col, input_col, overlap_col)
  missing_cols <- setdiff(required, colnames(audit_df))
  if (length(missing_cols)) {
    stop("Missing registry QC columns: ", paste(missing_cols, collapse = ", "))
  }
  df <- audit_df
  if (!fraction_col %in% colnames(df)) {
    df[[fraction_col]] <- df[[overlap_col]] / pmax(df[[input_col]], 1)
  }
  df <- df[is.finite(df[[fraction_col]]), , drop = FALSE]
  if (!nrow(df)) return(invisible(NULL))
  df$CoverageLabel <- paste0(df[[overlap_col]], " / ", df[[input_col]])
  ord <- order(df[[fraction_col]], df[[overlap_col]], decreasing = FALSE)
  df[[set_col]] <- factor(df[[set_col]], levels = df[[set_col]][ord])
  sources <- unique(as.character(df[[source_col]]))
  if (is.null(source_colors)) {
    palette <- rep(RNAseq_PALETTE$group_three, length.out = length(sources))
    source_colors <- stats::setNames(palette, sources)
  }

  p <- ggplot2::ggplot(
    df, ggplot2::aes(x = .data[[fraction_col]], y = .data[[set_col]],
                     fill = .data[[source_col]])
  ) +
    ggplot2::geom_col(width = 0.72, color = "#333333", linewidth = 0.25) +
    ggplot2::geom_text(
      ggplot2::aes(label = .data$CoverageLabel),
      hjust = 1.08, size = 3.0, color = "white", fontface = "bold"
    ) +
    ggplot2::scale_x_continuous(
      limits = c(0, 1), breaks = seq(0, 1, 0.25),
      labels = scales::label_percent(accuracy = 1),
      expand = ggplot2::expansion(mult = c(0, 0.01))
    ) +
    ggplot2::scale_fill_manual(values = source_colors, name = "Source") +
    ggplot2::labs(x = "Expressed-gene overlap", y = NULL,
                  title = title, subtitle = subtitle) +
    theme_publication(base_size = 8) +
    ggplot2::theme(
      panel.grid.major.y = ggplot2::element_blank(),
      axis.text.y = ggplot2::element_text(size = 6.8, color = "#202124"),
      plot.subtitle = ggplot2::element_text(size = 7, color = "#5F6368"),
      legend.position = "top"
    )
  save_pdf_plot(p, filename, width = width, height = height)
  invisible(p)
}

# Bidirectional bar chart summarising delta scores across pathways and
# comparisons in a single figure. One panel per comparison; bars are filled by
# direction and annotated with significance stars. `comp_df` is the output of
# pathway_group_comparison() (or any table with pathway/comparison/delta/p.adj).
plot_pathway_delta_summary_pdf <- function(comp_df, filename,
                                           pathway_col = "Pathway",
                                           comparison_col = "Comparison",
                                           delta_col = "delta", padj_col = "p.adj",
                                           title = "Pathway activity change across comparisons",
                                           up_color = RNAseq_PALETTE$up_regulated,
                                           down_color = RNAseq_PALETTE$down_regulated,
                                           neutral_color = RNAseq_PALETTE$not_significant,
                                           show_ns = FALSE,
                                           width = 7.2, height = 4.5) {
  df <- comp_df
  if (nrow(df) == 0) return(invisible(NULL))
  required <- c(pathway_col, comparison_col, delta_col, padj_col)
  missing_cols <- setdiff(required, colnames(df))
  if (length(missing_cols) > 0) {
    stop("Missing pathway summary columns: ", paste(missing_cols, collapse = ", "))
  }
  df <- df[is.finite(df[[delta_col]]), , drop = FALSE]
  if (nrow(df) == 0) return(invisible(NULL))
  df$direction <- ifelse(df[[delta_col]] > 0, "UP",
                         ifelse(df[[delta_col]] < 0, "DOWN", "NO_CHANGE"))
  df$sig <- format_p_stars(df[[padj_col]])
  if (!isTRUE(show_ns)) df$sig[df$sig == "ns"] <- ""
  df[[pathway_col]] <- factor(df[[pathway_col]], levels = unique(df[[pathway_col]]))
  df[[comparison_col]] <- factor(df[[comparison_col]], levels = unique(df[[comparison_col]]))
  p <- ggplot2::ggplot(df, ggplot2::aes(x = .data[[delta_col]], y = .data[[pathway_col]],
                                        fill = .data$direction)) +
    ggplot2::geom_col(width = 0.7, color = "black", linewidth = 0.3) +
    ggplot2::geom_text(ggplot2::aes(label = .data$sig,
                                    hjust = ifelse(.data[[delta_col]] > 0, -0.2, 1.2)), size = 2.6) +
    ggplot2::geom_vline(xintercept = 0, color = "black", linewidth = 0.6) +
    ggplot2::facet_wrap(
      ~ .data[[comparison_col]], nrow = 1,
      labeller = ggplot2::labeller(.default = function(x) gsub("_", " ", x, fixed = TRUE))
    ) +
    ggplot2::scale_fill_manual(values = c(UP = up_color, DOWN = down_color,
                                         NO_CHANGE = neutral_color), drop = FALSE) +
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = c(0.18, 0.18))) +
    ggplot2::scale_y_discrete(labels = function(x) gsub("_", " ", x, fixed = TRUE)) +
    ggplot2::coord_cartesian(clip = "off") +
    theme_publication(base_size = 8) +
    ggplot2::labs(x = "Delta score (treatment - control)", y = NULL,
                  title = title, fill = "Direction") +
    ggplot2::theme(legend.position = "top",
                   plot.margin = ggplot2::margin(8, 18, 8, 12))
  save_pdf_plot(p, filename, width = width, height = height)
  invisible(p)
}

# Heatmap of log2 fold-changes for a set of key genes across comparisons.
# `fc_long` is a long data frame with one row per gene x comparison. `row_group`
# optionally supplies a per-gene grouping (e.g. pathway) used to order, annotate
# and split rows. Unlike plot_expression_heatmap_pdf this does NOT row z-score
# (log2FC values are already comparable) and annotates rows instead of columns.
plot_keygenes_log2fc_heatmap_pdf <- function(fc_long, filename,
                                             gene_col = "Gene",
                                             comparison_col = "Comparison",
                                             lfc_col = "log2FC",
                                             row_group = NULL, row_group_levels = NULL,
                                             lfc_cap = 2, cluster_rows = FALSE,
                                             cluster_cols = FALSE,
                                             title = "Key genes log2 fold-change",
                                             width = 5.8, height = NULL,
                                             row_font_size = 7.5, column_font_size = 9,
                                             na_color = "#E5E5E5") {
  if (nrow(fc_long) == 0) return(invisible(NULL))
  required <- c(gene_col, comparison_col, lfc_col)
  missing_cols <- setdiff(required, colnames(fc_long))
  if (length(missing_cols) > 0) {
    stop("Missing heatmap columns: ", paste(missing_cols, collapse = ", "))
  }
  key <- paste(fc_long[[gene_col]], fc_long[[comparison_col]], sep = "\r")
  if (anyDuplicated(key)) {
    stop("`fc_long` contains duplicate gene-by-comparison rows; summarize or resolve them first.")
  }
  wide <- tidyr::pivot_wider(fc_long, id_cols = dplyr::all_of(gene_col),
                             names_from = dplyr::all_of(comparison_col),
                             values_from = dplyr::all_of(lfc_col))
  m <- as.matrix(as.data.frame(wide[, -1, drop = FALSE]))
  rownames(m) <- wide[[gene_col]]

  # Order and optionally split rows by the supplied per-gene grouping.
  left_annotation <- NULL
  row_split <- NULL
  if (!is.null(row_group)) {
    if (length(row_group) != nrow(fc_long)) {
      stop("`row_group` must have one value per row of `fc_long`.")
    }
    group_map <- unique(data.frame(
      gene = as.character(fc_long[[gene_col]]),
      group = as.character(row_group),
      stringsAsFactors = FALSE
    ))
    if (anyDuplicated(group_map$gene)) {
      stop("Each gene must map to exactly one `row_group`.")
    }
    grp <- stats::setNames(group_map$group, group_map$gene)[rownames(m)]
    if (anyNA(grp)) stop("`row_group` is missing for one or more plotted genes.")
    grp <- factor(grp, levels = row_group_levels %||% unique(grp))
    ord <- order(grp)
    m <- m[ord, , drop = FALSE]
    grp <- grp[ord]
    row_split <- grp
    pal <- grDevices::colorRampPalette(RColorBrewer::brewer.pal(8, "Set2"))(length(levels(grp)))
    left_annotation <- ComplexHeatmap::rowAnnotation(
      Group = grp,
      col = list(Group = stats::setNames(pal, levels(grp))),
      show_annotation_name = FALSE,
      simple_anno_size = grid::unit(3, "mm")
    )
  }

  if (is.null(height)) height <- max(3.5, 0.24 * nrow(m) + 1.5)
  col_fun <- circlize::colorRamp2(
    c(-lfc_cap, 0, lfc_cap),
    c(RNAseq_PALETTE$heatmap_down, RNAseq_PALETTE$heatmap_mid, RNAseq_PALETTE$heatmap_up)
  )
  ht <- ComplexHeatmap::Heatmap(
    m, name = "log2FC", col = col_fun, na_col = na_color,
    left_annotation = left_annotation, row_split = row_split,
    cluster_rows = cluster_rows, cluster_columns = cluster_cols,
    show_row_names = TRUE, show_column_names = TRUE,
    show_row_dend = FALSE, show_column_dend = FALSE,
    row_names_gp = grid::gpar(fontsize = row_font_size),
    column_names_gp = grid::gpar(fontsize = column_font_size),
    row_title_side = "left", row_title_rot = 0,
    row_title_gp = grid::gpar(fontsize = 8, fontface = "bold"),
    row_gap = grid::unit(2.5, "mm"),
    column_title = title
  )
  save_pdf_device(filename, width = width, height = height, draw = function() {
    ComplexHeatmap::draw(ht, heatmap_legend_side = "right", annotation_legend_side = "right")
  })
  invisible(ht)
}

# Melt selected genes of an expression matrix to long format for grouped plots.
# Returns sample / Gene / value / condition. `group` aligns to colnames(expr).
melt_gene_expression <- function(expr, genes, group) {
  expr <- .validate_feature_matrix(expr, "expr")
  group <- .align_sample_vector(group, colnames(expr), "group")
  genes <- intersect(genes, rownames(expr))
  if (length(genes) == 0) return(data.frame())
  do.call(rbind, lapply(genes, function(g) {
    data.frame(Gene = g, sample = colnames(expr),
               value = as.numeric(expr[g, ]),
               condition = as.character(group), stringsAsFactors = FALSE)
  }))
}

# Per-gene grouped expression plots for a set of key genes. With facet = TRUE a
# single faceted PDF is produced via plot_group_boxplot_pdf(); with facet = FALSE
# one file per gene is written using `filename` as a prefix, and `plot` selects
# the boxplot or violin+box style. Colors always come from `group_colors`.
plot_gene_expression_pdf <- function(expr, genes, group, group_levels, group_colors,
                                     filename, plot = c("boxplot", "violin"),
                                     facet = TRUE, comparisons = NULL,
                                     method = "t.test", p_adjust_method = "BH",
                                     title = NULL, ylab = "Expression",
                                     width = NULL, height = 6,
                                     label_style = c("stars", "full")) {
  plot <- match.arg(plot)
  label_style <- match.arg(label_style)
  long <- melt_gene_expression(expr, genes, group)
  if (nrow(long) == 0) return(invisible(NULL))
  long$condition <- factor(long$condition, levels = group_levels)
  if (isTRUE(facet)) {
    n_genes <- length(unique(long$Gene))
    if (is.null(width)) width <- max(7, ceiling(n_genes / 2) * 2.4)
    p <- plot_group_boxplot_pdf(long, value_col = "value", group_col = "condition",
                                filename = filename, facet_col = "Gene",
                                comparisons = comparisons, method = method,
                                p_adjust_method = p_adjust_method, title = title,
                                ylab = ylab, group_colors = group_colors,
                                width = width, height = height,
                                label_style = label_style)
    return(invisible(p))
  }
  base <- sub("\\.pdf$", "", filename)
  for (g in unique(long$Gene)) {
    sub <- long[long$Gene == g, , drop = FALSE]
    fn <- paste0(base, "_", g, ".pdf")
    if (plot == "violin") {
      plot_group_violin_boxplot_pdf(sub, value_col = "value", group_col = "condition",
                                    filename = fn, comparisons = comparisons,
                                    method = method, p_adjust_method = p_adjust_method,
                                    title = g, ylab = ylab, group_colors = group_colors,
                                    width = width %||% 5.8, height = height,
                                    label_style = label_style)
    } else {
      plot_group_boxplot_pdf(sub, value_col = "value", group_col = "condition",
                             filename = fn, comparisons = comparisons,
                             method = method, p_adjust_method = p_adjust_method,
                             title = g, ylab = ylab, group_colors = group_colors,
                             width = width %||% 5, height = height,
                             label_style = label_style)
    }
  }
  invisible(NULL)
}

# Leave-one-sample-out (LOMO/LOSO) sensitivity analysis for GSVA/ssGSEA score matrices.
leave_one_sample_out_gsva <- function(score_mat, group, comparisons, pair_id = NULL) {
  score_mat <- .validate_feature_matrix(score_mat, "score_mat")
  group <- as.character(.align_sample_vector(group, colnames(score_mat), "group"))
  if (!is.null(pair_id)) {
    pair_id <- as.character(.align_sample_vector(pair_id, colnames(score_mat), "pair_id"))
  }
  hedges_g <- function(x1, x2) {
    n1 <- length(x1); n2 <- length(x2)
    if (n1 < 2L || n2 < 2L) return(NA_real_)
    s_pool <- sqrt(((n1 - 1) * stats::var(x1) + (n2 - 1) * stats::var(x2)) / (n1 + n2 - 2))
    if (!is.finite(s_pool) || s_pool == 0) return(NA_real_)
    j <- 1 - 3 / (4 * (n1 + n2) - 9)
    ((mean(x1) - mean(x2)) / s_pool) * j
  }

  rows <- list()
  for (comp in comparisons) {
    if (length(comp) != 2L) stop("Each comparison must be c(group1, group2).")
    g1 <- as.character(comp[1L]); g2 <- as.character(comp[2L])
    comp_lbl <- paste0(g1, "_vs_", g2)
    idx_all <- which(group %in% c(g1, g2))
    for (gs in rownames(score_mat)) {
      vals <- as.numeric(score_mat[gs, ])
      x1_full <- vals[group == g1]; x2_full <- vals[group == g2]
      full_diff <- mean(x1_full) - mean(x2_full)
      full_g <- hedges_g(x1_full, x2_full)
      for (drop_i in idx_all) {
        if (!is.null(pair_id)) {
          keep_mask <- pair_id != pair_id[drop_i]
        } else {
          keep_mask <- seq_along(group) != drop_i
        }
        x1 <- vals[keep_mask & group == g1]
        x2 <- vals[keep_mask & group == g2]
        if (!length(x1) || !length(x2)) next
        lomo_diff <- mean(x1) - mean(x2)
        lomo_g <- hedges_g(x1, x2)
        rows[[length(rows) + 1L]] <- data.frame(
          gene_set = gs,
          comparison = comp_lbl,
          dropped_sample = colnames(score_mat)[drop_i],
          dropped_group = group[drop_i],
          full_diff = full_diff,
          lomo_diff = lomo_diff,
          full_hedges_g = full_g,
          lomo_hedges_g = lomo_g,
          sign_preserved = is.finite(full_diff) && is.finite(lomo_diff) && sign(full_diff) == sign(lomo_diff),
          stringsAsFactors = FALSE
        )
      }
    }
  }
  if (!length(rows)) {
    return(data.frame(
      gene_set = character(), comparison = character(), dropped_sample = character(),
      dropped_group = character(), full_diff = numeric(), lomo_diff = numeric(),
      full_hedges_g = numeric(), lomo_hedges_g = numeric(), sign_preserved = logical(),
      stringsAsFactors = FALSE
    ))
  }
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}

# Plot full vs leave-one-sample-out GSVA score-difference range per gene set and contrast.
plot_lomo_sensitivity_pdf <- function(lomo_df,
                                      filename,
                                      title = "Leave-one-sample-out GSVA sensitivity",
                                      width = 140,
                                      height = 100) {
  req <- c("gene_set", "comparison", "full_diff", "lomo_diff", "sign_preserved")
  miss <- setdiff(req, names(lomo_df))
  if (length(miss)) stop("Missing required columns in lomo_df: ", paste(miss, collapse = ", "))
  if (!nrow(lomo_df)) stop("lomo_df is empty.")

  agg <- do.call(rbind, lapply(split(lomo_df, list(lomo_df$comparison, lomo_df$gene_set), drop = TRUE), function(z) {
    data.frame(
      gene_set = z$gene_set[1L],
      comparison = z$comparison[1L],
      full_diff = z$full_diff[1L],
      lomo_min = min(z$lomo_diff, na.rm = TRUE),
      lomo_max = max(z$lomo_diff, na.rm = TRUE),
      all_sign_preserved = all(z$sign_preserved, na.rm = TRUE),
      stringsAsFactors = FALSE
    )
  }))
  rownames(agg) <- NULL

  p <- ggplot2::ggplot(agg, ggplot2::aes(y = gene_set)) +
    ggplot2::geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.3, color = "#999999") +
    ggplot2::geom_segment(
      ggplot2::aes(x = lomo_min, xend = lomo_max, yend = gene_set),
      linewidth = 0.8, color = "#B8C2CC"
    ) +
    ggplot2::geom_point(
      data = lomo_df, ggplot2::aes(x = lomo_diff),
      size = 1.1, alpha = 0.6, color = "#637B8C"
    ) +
    ggplot2::geom_point(
      ggplot2::aes(x = full_diff, color = all_sign_preserved),
      size = 2.4
    ) +
    ggplot2::scale_color_manual(
      values = c("TRUE" = RNAseq_PALETTE$up, "FALSE" = RNAseq_PALETTE$down),
      name = "Sign preserved"
    ) +
    ggplot2::facet_grid(comparison ~ ., scales = "free_y", space = "free_y") +
    ggplot2::labs(x = "Mean GSVA score difference (LOMO range)", y = NULL, title = title) +
    theme_publication()

  save_pdf_plot(p, filename, width = width / 25.4, height = height / 25.4)
  invisible(p)
}
