# Differential expression helpers for bulk RNA-seq templates.

validate_threshold_grid <- function(threshold_grid, default_threshold = NULL) {
  if ("padj" %in% colnames(threshold_grid) && !"p_cutoff" %in% colnames(threshold_grid)) {
    threshold_grid$p_cutoff <- threshold_grid$padj
  }
  required_cols <- c("name", "p_cutoff", "log2fc")
  missing_cols <- setdiff(required_cols, colnames(threshold_grid))
  if (length(missing_cols) > 0) {
    stop("THRESHOLD_GRID is missing columns: ", paste(missing_cols, collapse = ", "))
  }
  if (any(duplicated(threshold_grid$name))) {
    stop("THRESHOLD_GRID$name must be unique.")
  }
  if (!is.null(default_threshold) && !default_threshold %in% threshold_grid$name) {
    stop("DEFAULT_THRESHOLD must be one of THRESHOLD_GRID$name.")
  }
  if ("p_column" %in% colnames(threshold_grid)) {
    bad <- !is.na(threshold_grid$p_column) & !threshold_grid$p_column %in% c("padj", "pvalue")
    if (any(bad)) {
      stop("THRESHOLD_GRID$p_column must be 'padj' or 'pvalue' (or NA to inherit the run-wide default).")
    }
  }
  threshold_grid
}

# Resolve the p-value column for one threshold-grid row: a per-row `p_column`
# ("padj" or "pvalue") overrides the run-wide default; an absent/NA entry
# falls back to `default_column`. This lets one grid mix inferential padj
# tiers with an exploratory nominal-p tier for low-DEG projects (e.g. keeping
# ORA alive when adjusted-P tiers yield too few genes). Nominal-p tiers are
# exploratory by definition and must stay out of headline claims.
threshold_p_column <- function(th, default_column = "padj") {
  if (is.null(default_column)) default_column <- "padj"
  if ("p_column" %in% colnames(th) && !is.na(th$p_column[[1]]) && nzchar(th$p_column[[1]])) {
    return(th$p_column[[1]])
  }
  default_column
}

run_deseq2_model <- function(count_data, col_data, design_formula) {
  dds <- DESeq2::DESeqDataSetFromMatrix(
    countData = count_data,
    colData = col_data,
    design = design_formula
  )
  dds <- DESeq2::DESeq(dds)
  dds
}

annotate_result_features <- function(result, feature_annotation = NULL) {
  result <- as.data.frame(result, stringsAsFactors = FALSE)
  if (!"gene_name" %in% names(result)) stop("DE result requires gene_name stable feature IDs.")
  result$feature_id <- as.character(result$gene_name)
  if (is.null(feature_annotation)) {
    result$gene_symbol <- result$gene_name
    result$entrez_id <- NA_character_
    result$annotation_status <- "feature_id_as_label"
    return(result)
  }
  if (anyDuplicated(feature_annotation$feature_id)) stop("feature_annotation feature_id must be unique.")
  index <- match(result$feature_id, feature_annotation$feature_id)
  result$gene_symbol <- feature_annotation$gene_symbol[index]
  result$entrez_id <- feature_annotation$entrez_id[index]
  result$annotation_status <- feature_annotation$annotation_status[index]
  result$annotation_status[is.na(result$annotation_status)] <- "unmapped"
  result
}

result_feature_column <- function(res_df, purpose = c("display", "enrichment")) {
  purpose <- match.arg(purpose)
  if ("gene_symbol" %in% names(res_df) && any(!is.na(res_df$gene_symbol) & nzchar(res_df$gene_symbol))) {
    return("gene_symbol")
  }
  if (purpose == "enrichment" && "feature_id" %in% names(res_df)) return("feature_id")
  "gene_name"
}

extract_deseq2_results <- function(dds, comparisons, condition_col = "condition", alpha = 0.05,
                                   shrink_type = "ashr", feature_annotation = NULL, contrast_vectors = NULL) {
  validate_comparisons(comparisons)
  res_list <- list()
  if (length(comparisons) == 0) {
    stop("COMPARISONS is empty.\n",
         "Please define at least one comparison, e.g. COMPARISONS <- list(c('Treatment_vs_Control', 'Treatment', 'Control'))")
  }
  for (comp in comparisons) {
    if (length(comp) != 3) {
      stop("Each COMPARISONS entry must have exactly 3 elements: c('comparison_name', 'treatment_group', 'control_group').")
    }
    comp_name <- comp[1]
    treat <- comp[2]
    ctrl <- comp[3]
    message("Processing DESeq2 contrast: ", comp_name, " (", treat, " vs ", ctrl, ")")

    contrast <- c(condition_col, treat, ctrl)
    if (!is.null(contrast_vectors)) {
      contrast <- contrast_vectors[[comp_name]]
      if (!is.numeric(contrast) || any(!is.finite(contrast)) ||
          !identical(names(contrast), colnames(DESeq2::design(dds))) ||
          length(contrast) != length(DESeq2::resultsNames(dds))) {
        stop("Contrast does not match the fitted model matrix: ", comp_name)
      }
      contrast <- unname(contrast)
    }
    raw_res <- DESeq2::results(dds, contrast = contrast, alpha = alpha)
    raw_df <- as.data.frame(raw_res)
    if (all(is.na(raw_res$pvalue))) {
      warning("DESeq2 returned all NA p-values for comparison: ", comp_name,
              "\nCommon causes: too few samples, all counts zero, or groups swapped.")
    }

    out <- data.frame(
      baseMean = raw_df$baseMean,
      log2FoldChange_raw = raw_df$log2FoldChange,
      lfcSE_raw = raw_df$lfcSE,
      stat = raw_df$stat,
      pvalue = raw_df$pvalue,
      padj = raw_df$padj,
      stringsAsFactors = FALSE
    )

    if (!is.null(shrink_type)) {
      shrink_res <- DESeq2::lfcShrink(dds, contrast = contrast, res = raw_res, type = shrink_type)
      shrink_df <- as.data.frame(shrink_res)
      out$log2FoldChange_shrunken <- shrink_df$log2FoldChange
      out$lfcSE_shrunken <- shrink_df$lfcSE
    } else {
      out$log2FoldChange_shrunken <- out$log2FoldChange_raw
      out$lfcSE_shrunken <- out$lfcSE_raw
    }

    out$log2FoldChange <- out$log2FoldChange_shrunken
    out$lfcSE <- out$lfcSE_shrunken
    out$gene_name <- rownames(raw_df)
    out <- annotate_result_features(out, feature_annotation)
    res_list[[comp_name]] <- out
  }
  res_list
}

validate_pvalue_column <- function(res_df, pvalue_column = "padj") {
  if (!pvalue_column %in% colnames(res_df)) {
    stop("P-value column not found in DESeq2 result: ", pvalue_column)
  }
  if (!pvalue_column %in% c("padj", "pvalue")) {
    warning("Using non-standard p-value column: ", pvalue_column)
  }
  invisible(TRUE)
}

validate_lfc_column <- function(res_df, lfc_column = "log2FoldChange") {
  if (!lfc_column %in% colnames(res_df)) {
    stop("Log2 fold-change column not found in DESeq2 result: ", lfc_column)
  }
  invisible(TRUE)
}

validate_numeric_column <- function(res_df, column, label = "numeric column") {
  if (!column %in% colnames(res_df)) {
    stop(label, " not found in DESeq2 result: ", column)
  }
  if (!is.numeric(res_df[[column]])) {
    stop(label, " must be numeric: ", column)
  }
  invisible(TRUE)
}

mark_deg_by_threshold <- function(res_df, pvalue_thresh, log2fc_thresh, pvalue_column = "padj", lfc_column = "log2FoldChange") {
  validate_pvalue_column(res_df, pvalue_column)
  validate_lfc_column(res_df, lfc_column)
  out <- res_df
  pvals <- out[[pvalue_column]]
  lfcs <- out[[lfc_column]]
  out$significance <- as.character(ifelse(
    !is.na(pvals) & !is.na(lfcs) & pvals < pvalue_thresh & abs(lfcs) > log2fc_thresh,
    ifelse(lfcs > 0, "Up", "Down"),
    "Not_Sig"
  ))
  out
}

build_deg_threshold_sets <- function(res_list, threshold_grid, pvalue_column = "padj", lfc_column = "log2FoldChange") {
  deg_by_threshold <- list()
  for (i in seq_len(nrow(threshold_grid))) {
    th <- threshold_grid[i, ]
    deg_by_threshold[[th$name]] <- lapply(
      res_list,
      mark_deg_by_threshold,
      pvalue_thresh = th$p_cutoff,
      log2fc_thresh = th$log2fc,
      pvalue_column = threshold_p_column(th, pvalue_column),
      lfc_column = lfc_column
    )
  }
  deg_by_threshold
}

summarize_deg_thresholds <- function(deg_by_threshold, threshold_grid = NULL, pvalue_column = NULL, lfc_column = NULL) {
  do.call(rbind, lapply(names(deg_by_threshold), function(th_name) {
    th <- NULL
    if (!is.null(threshold_grid)) {
      th <- threshold_grid[threshold_grid$name == th_name, , drop = FALSE]
      if (nrow(th) == 0) th <- NULL
    }
    do.call(rbind, lapply(names(deg_by_threshold[[th_name]]), function(comp_name) {
      res <- deg_by_threshold[[th_name]][[comp_name]]
      row <- data.frame(
        Threshold = th_name,
        Comparison = comp_name,
        UP = sum(res$significance == "Up", na.rm = TRUE),
        DOWN = sum(res$significance == "Down", na.rm = TRUE),
        Total = sum(res$significance != "Not_Sig", na.rm = TRUE),
        stringsAsFactors = FALSE
      )
      if (!is.null(th)) {
        th_p_col <- threshold_p_column(th, pvalue_column)
        row$pvalue_column <- th_p_col
        row$p_cutoff <- th$p_cutoff
        row$lfc_column <- lfc_column
        row$log2fc_cutoff <- th$log2fc
        row$definition <- paste0(th_p_col, " < ", th$p_cutoff, " & abs(", lfc_column, ") > ", th$log2fc)
      }
      row
    }))
  }))
}

get_threshold_result <- function(deg_by_threshold, threshold_name) {
  if (!threshold_name %in% names(deg_by_threshold)) {
    stop("Threshold not found: ", threshold_name)
  }
  deg_by_threshold[[threshold_name]]
}

write_all_gene_deg_results <- function(res_list, outdir = "1-DEG") {
  all_gene_dir <- file.path(outdir, "all_genes")
  dir.create(all_gene_dir, showWarnings = FALSE, recursive = TRUE)
  for (comp_name in names(res_list)) {
    res <- res_list[[comp_name]]
    preferred_cols <- c(
      "feature_id", "gene_symbol", "entrez_id", "annotation_status", "gene_name", "baseMean",
      "log2FoldChange_raw", "lfcSE_raw",
      "log2FoldChange_shrunken", "lfcSE_shrunken",
      "log2FoldChange", "lfcSE",
      "stat", "pvalue", "padj"
    )
    ordered_cols <- c(intersect(preferred_cols, colnames(res)), setdiff(colnames(res), preferred_cols))
    utils::write.csv(
      res[, ordered_cols, drop = FALSE],
      file.path(all_gene_dir, paste0("DESeq2_all_genes_", comp_name, ".csv")),
      row.names = FALSE
    )
  }
  invisible(all_gene_dir)
}

write_deg_threshold_outputs <- function(deg_by_threshold, outdir = "1-DEG", threshold_grid = NULL, pvalue_column = NULL, lfc_column = NULL) {
  dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
  for (th_name in names(deg_by_threshold)) {
    th_dir <- file.path(outdir, th_name)
    marked_dir <- file.path(outdir, "marked", th_name)
    dir.create(th_dir, showWarnings = FALSE, recursive = TRUE)
    dir.create(marked_dir, showWarnings = FALSE, recursive = TRUE)
    for (comp_name in names(deg_by_threshold[[th_name]])) {
      marked <- deg_by_threshold[[th_name]][[comp_name]]
      # Keep the full marked table available for audit and historical replotting;
      # a file named DEG_results contains only the genes selected by this tier.
      utils::write.csv(
        marked,
        file.path(marked_dir, paste0("DESeq2_marked_", comp_name, ".csv")),
        row.names = FALSE
      )
      utils::write.csv(
        marked[marked$significance %in% c("Up", "Down"), , drop = FALSE],
        file.path(th_dir, paste0("DEG_results_", comp_name, ".csv")),
        row.names = FALSE
      )
    }
  }
  summary_df <- summarize_deg_thresholds(deg_by_threshold, threshold_grid, pvalue_column, lfc_column)
  utils::write.csv(summary_df, file.path(outdir, "DEG_threshold_summary.csv"), row.names = FALSE)
  summary_df
}

summarize_lfc_strategies <- function(res_list, threshold_grid, pvalue_column = "padj",
                                     lfc_columns = c("log2FoldChange_raw", "log2FoldChange_shrunken")) {
  rows <- list()
  for (comp_name in names(res_list)) {
    res <- res_list[[comp_name]]
    validate_pvalue_column(res, pvalue_column)
    for (lfc_column in intersect(lfc_columns, colnames(res))) {
      validate_lfc_column(res, lfc_column)
      for (i in seq_len(nrow(threshold_grid))) {
        th <- threshold_grid[i, ]
        th_p_col <- threshold_p_column(th, pvalue_column)
        marked <- mark_deg_by_threshold(
          res,
          pvalue_thresh = th$p_cutoff,
          log2fc_thresh = th$log2fc,
          pvalue_column = th_p_col,
          lfc_column = lfc_column
        )
        rows[[length(rows) + 1]] <- data.frame(
          Threshold = th$name,
          Comparison = comp_name,
          pvalue_column = th_p_col,
          p_cutoff = th$p_cutoff,
          lfc_column = lfc_column,
          lfc_strategy = sub("^log2FoldChange_", "", lfc_column),
          log2fc_cutoff = th$log2fc,
          UP = sum(marked$significance == "Up", na.rm = TRUE),
          DOWN = sum(marked$significance == "Down", na.rm = TRUE),
          Total = sum(marked$significance != "Not_Sig", na.rm = TRUE),
          stringsAsFactors = FALSE
        )
      }
    }
  }
  dplyr::bind_rows(rows)
}

write_lfc_strategy_summary <- function(res_list, threshold_grid, outdir = "1-DEG",
                                       pvalue_column = "padj",
                                       lfc_columns = c("log2FoldChange_raw", "log2FoldChange_shrunken")) {
  dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
  summary_df <- summarize_lfc_strategies(res_list, threshold_grid, pvalue_column, lfc_columns)
  utils::write.csv(summary_df, file.path(outdir, "DEG_lfc_strategy_summary.csv"), row.names = FALSE)
  summary_df
}

summarize_deg_diagnostics <- function(res_list, threshold_grid, pvalue_columns = c("pvalue", "padj"), lfc_columns = c("log2FoldChange_raw", "log2FoldChange_shrunken")) {
  rows <- list()
  for (comp_name in names(res_list)) {
    res <- res_list[[comp_name]]
    row <- data.frame(
      Comparison = comp_name,
      tested_genes = nrow(res),
      stringsAsFactors = FALSE
    )

    for (pcol in intersect(pvalue_columns, colnames(res))) {
      pvals <- res[[pcol]]
      row[[paste0(pcol, "_non_na")]] <- sum(!is.na(pvals))
      row[[paste0(pcol, "_lt_0.05")]] <- sum(!is.na(pvals) & pvals < 0.05)
    }

    for (lfc_col in intersect(lfc_columns, colnames(res))) {
      lfcs <- res[[lfc_col]]
      lfc_label <- sub("^log2FoldChange_", "", lfc_col)
      for (cutoff in c(0.5, 1, 1.5, 2)) {
        cutoff_label <- gsub("\\.", "_", as.character(cutoff))
        row[[paste0("abs_", lfc_label, "_lfc_gt_", cutoff_label)]] <- sum(!is.na(lfcs) & abs(lfcs) > cutoff)
      }
    }

    for (i in seq_len(nrow(threshold_grid))) {
      th <- threshold_grid[i, ]
      for (pcol in intersect(pvalue_columns, colnames(res))) {
        pvals <- res[[pcol]]
        for (lfc_col in intersect(lfc_columns, colnames(res))) {
          lfcs <- res[[lfc_col]]
          lfc_label <- sub("^log2FoldChange_", "", lfc_col)
          prefix <- paste(th$name, pcol, lfc_label, sep = "_")
          sig <- !is.na(pvals) & !is.na(lfcs) & pvals < th$p_cutoff & abs(lfcs) > th$log2fc
          row[[paste0(prefix, "_total")]] <- sum(sig)
          row[[paste0(prefix, "_up")]] <- sum(sig & lfcs > 0)
          row[[paste0(prefix, "_down")]] <- sum(sig & lfcs < 0)
        }
      }
    }

    rows[[length(rows) + 1]] <- row
  }
  dplyr::bind_rows(rows)
}

write_deg_diagnostic_summary <- function(res_list, threshold_grid, outdir = "1-DEG", pvalue_columns = c("pvalue", "padj"), lfc_columns = c("log2FoldChange_raw", "log2FoldChange_shrunken")) {
  dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
  summary_df <- summarize_deg_diagnostics(res_list, threshold_grid, pvalue_columns, lfc_columns)
  utils::write.csv(summary_df, file.path(outdir, "DEG_diagnostic_summary.csv"), row.names = FALSE)
  summary_df
}

genes_for_enrichment <- function(res_df, pvalue_thresh, log2fc_thresh, pvalue_column = "padj", lfc_column = "log2FoldChange") {
  validate_pvalue_column(res_df, pvalue_column)
  validate_lfc_column(res_df, lfc_column)
  feature_column <- result_feature_column(res_df, "enrichment")
  sig <- res_df |>
    dplyr::filter(!is.na(.data[[pvalue_column]]), !is.na(.data[[lfc_column]]), .data[[pvalue_column]] < pvalue_thresh, abs(.data[[lfc_column]]) > log2fc_thresh) |>
    dplyr::pull(.data[[feature_column]])
  up <- res_df |>
    dplyr::filter(!is.na(.data[[pvalue_column]]), !is.na(.data[[lfc_column]]), .data[[pvalue_column]] < pvalue_thresh, .data[[lfc_column]] > log2fc_thresh) |>
    dplyr::pull(.data[[feature_column]])
  down <- res_df |>
    dplyr::filter(!is.na(.data[[pvalue_column]]), !is.na(.data[[lfc_column]]), .data[[pvalue_column]] < pvalue_thresh, .data[[lfc_column]] < -log2fc_thresh) |>
    dplyr::pull(.data[[feature_column]])
  clean <- function(x) unique(x[!is.na(x) & nzchar(x)])
  list(sig = clean(sig), up = clean(up), down = clean(down))
}

ranked_gene_list <- function(res_df, rank_column = "stat") {
  validate_numeric_column(res_df, rank_column, label = "GSEA rank column")
  feature_column <- result_feature_column(res_df, "enrichment")
  gene_list <- res_df[[rank_column]]
  names(gene_list) <- res_df[[feature_column]]
  gene_list <- gene_list[!is.na(gene_list) & !is.na(names(gene_list)) & nzchar(names(gene_list))]
  if (anyDuplicated(names(gene_list))) {
    order_index <- order(-abs(gene_list), seq_along(gene_list))
    gene_list <- gene_list[order_index][!duplicated(names(gene_list)[order_index])]
  }
  sort(gene_list, decreasing = TRUE)
}

# Validate one or more three-condition expression-reversal definitions. The
# roles are explicit because a generic DEG overlap cannot distinguish a rescue
# comparison from an unrelated shared response.
validate_reversal_analyses <- function(reversal_analyses, group_levels = NULL) {
  if (is.null(reversal_analyses)) reversal_analyses <- list()
  if (!is.list(reversal_analyses)) stop("REVERSAL_ANALYSES must be a list of named analysis definitions.")
  if (!length(reversal_analyses)) return(data.frame(
    name = character(), normal = character(), disease = character(), intervention = character(),
    stringsAsFactors = FALSE
  ))
  rows <- lapply(seq_along(reversal_analyses), function(i) {
    analysis <- reversal_analyses[[i]]
    required <- c("name", "normal", "disease", "intervention")
    if (!is.list(analysis) || !all(required %in% names(analysis))) {
      stop("Each REVERSAL_ANALYSES entry requires name, normal, disease and intervention.")
    }
    values <- vapply(required, function(field) as.character(analysis[[field]])[[1]], character(1))
    if (anyNA(values) || any(!nzchar(trimws(values)))) {
      stop("REVERSAL_ANALYSES role values must be non-empty strings.")
    }
    if (anyDuplicated(values[2:4])) {
      stop("REVERSAL_ANALYSES normal, disease and intervention groups must be distinct.")
    }
    if (!grepl("^[A-Za-z0-9][A-Za-z0-9_.-]*$", values[[1]])) {
      stop("REVERSAL_ANALYSES names must be path-safe.")
    }
    if (!is.null(group_levels) && any(!values[2:4] %in% group_levels)) {
      stop("REVERSAL_ANALYSES contains groups absent from GROUP_LEVELS: ",
           paste(setdiff(values[2:4], group_levels), collapse = ", "))
    }
    stats::setNames(as.data.frame(as.list(values), stringsAsFactors = FALSE), required)
  })
  out <- do.call(rbind, rows)
  if (anyDuplicated(out$name)) stop("REVERSAL_ANALYSES names must be unique.")
  rownames(out) <- NULL
  out
}

# Find a configured contrast in the requested orientation. A reverse source
# contrast is accepted and its effect is multiplied by -1 during integration.
resolve_reversal_contrast <- function(comparisons, numerator, denominator, role) {
  validate_comparisons(comparisons)
  exact <- which(vapply(comparisons, function(x) identical(as.character(x[[2]]), numerator) &&
                          identical(as.character(x[[3]]), denominator), logical(1)))
  reverse <- which(vapply(comparisons, function(x) identical(as.character(x[[2]]), denominator) &&
                            identical(as.character(x[[3]]), numerator), logical(1)))
  if (length(exact) > 1L || length(reverse) > 1L) {
    stop("Multiple source contrasts match the ", role, " reversal contrast.")
  }
  if (length(exact)) {
    return(list(name = as.character(comparisons[[exact[[1]]]][[1]]), orientation = 1,
                numerator = numerator, denominator = denominator, role = role))
  }
  if (length(reverse)) {
    return(list(name = as.character(comparisons[[reverse[[1]]]][[1]]), orientation = -1,
                numerator = numerator, denominator = denominator, role = role))
  }
  stop("REVERSAL_ANALYSES is missing the ", role, " contrast: ", numerator, " vs ", denominator)
}

.reversal_feature_column <- function(result) {
  candidates <- intersect(c("feature_id", "gene_name"), colnames(result))
  if (!length(candidates)) stop("Reversal result tables require feature_id or gene_name.")
  candidates[[1]]
}

.reversal_effect_table <- function(result, contrast, pvalue_column, lfc_column) {
  result <- as.data.frame(result, stringsAsFactors = FALSE)
  validate_pvalue_column(result, pvalue_column)
  validate_lfc_column(result, lfc_column)
  feature_col <- .reversal_feature_column(result)
  ids <- as.character(result[[feature_col]])
  if (anyNA(ids) || any(!nzchar(ids)) || anyDuplicated(ids)) {
    stop("Each reversal contrast must contain unique, non-empty feature IDs.")
  }
  se_column <- if (paste0("lfcSE_", sub("^log2FoldChange_", "", lfc_column)) %in% colnames(result)) {
    paste0("lfcSE_", sub("^log2FoldChange_", "", lfc_column))
  } else if ("lfcSE" %in% colnames(result)) "lfcSE" else NULL
  out <- data.frame(
    feature_id = ids,
    effect = as.numeric(result[[lfc_column]]),
    se = if (is.null(se_column)) NA_real_ else as.numeric(result[[se_column]]),
    pvalue = as.numeric(result[[pvalue_column]]),
    padj = if ("padj" %in% colnames(result)) as.numeric(result$padj) else NA_real_,
    stringsAsFactors = FALSE
  )
  out$effect <- out$effect * contrast$orientation
  out$se <- abs(out$se)
  names(out)[2:5] <- paste0(contrast$role, c("_log2FoldChange", "_lfcSE", "_pvalue", "_padj"))
  out
}

# Combine three pairwise contrasts into one auditable expression-reversal table.
# D is Disease vs Normal, I is Intervention vs Disease and R is Intervention vs
# Normal. A candidate requires an effect-size/P-value pass for D and I plus an
# opposing direction. The D/I intersection is a candidate screen, while R and
# rescue_fraction describe how close the intervention is to normal.
build_reversal_table <- function(res_list, comparisons, analysis, pvalue_thresh,
                                 log2fc_thresh, pvalue_column = "padj",
                                 lfc_column = "log2FoldChange_raw",
                                 normalization_margin = NULL) {
  if (!is.numeric(pvalue_thresh) || length(pvalue_thresh) != 1L || !is.finite(pvalue_thresh) ||
      pvalue_thresh <= 0 || pvalue_thresh > 1) stop("pvalue_thresh must be one finite value in (0, 1].")
  if (!is.numeric(log2fc_thresh) || length(log2fc_thresh) != 1L || !is.finite(log2fc_thresh) ||
      log2fc_thresh < 0) stop("log2fc_thresh must be one finite non-negative value.")
  if (!is.null(normalization_margin) &&
      (!is.numeric(normalization_margin) || length(normalization_margin) != 1L ||
       !is.finite(normalization_margin) || normalization_margin < 0)) {
    stop("normalization_margin must be NULL or one finite non-negative value.")
  }
  validated <- validate_reversal_analyses(list(analysis))
  analysis <- as.list(validated[1, , drop = FALSE])
  analysis <- lapply(analysis, function(x) as.character(x[[1]]))
  contrasts <- list(
    disease = resolve_reversal_contrast(comparisons, analysis$disease, analysis$normal, "disease"),
    intervention = resolve_reversal_contrast(comparisons, analysis$intervention, analysis$disease, "intervention"),
    normalization = resolve_reversal_contrast(comparisons, analysis$intervention, analysis$normal, "normalization")
  )
  missing_results <- vapply(contrasts, function(x) is.null(res_list[[x$name]]), logical(1))
  if (any(missing_results)) {
    stop("Reversal result tables are missing: ", paste(vapply(contrasts[missing_results], `[[`, character(1), "name"), collapse = ", "))
  }
  effects <- lapply(contrasts, function(x) .reversal_effect_table(res_list[[x$name]], x, pvalue_column, lfc_column))
  all_ids <- unique(unlist(lapply(effects, `[[`, "feature_id"), use.names = FALSE))
  table <- data.frame(feature_id = all_ids, stringsAsFactors = FALSE)
  for (effect in effects) {
    table <- merge(table, effect, by = "feature_id", all.x = TRUE, sort = FALSE)
  }
  table <- table[match(all_ids, table$feature_id), , drop = FALSE]

  annotation_columns <- c("gene_name", "gene_symbol", "entrez_id", "annotation_status")
  for (column in annotation_columns) {
    values <- rep(NA_character_, length(all_ids))
    for (result in res_list[vapply(contrasts, function(x) x$name, character(1))]) {
      if (!column %in% colnames(result)) next
      ids <- as.character(result[[.reversal_feature_column(result)]])
      candidate <- as.character(result[[column]])
      take <- match(all_ids, ids)
      replace <- is.na(values) | !nzchar(values)
      values[replace] <- candidate[take[replace]]
    }
    if (any(!is.na(values))) table[[column]] <- values
  }

  disease <- table$disease_log2FoldChange
  intervention <- table$intervention_log2FoldChange
  normalization <- table$normalization_log2FoldChange
  disease_pass <- is.finite(disease) & is.finite(table$disease_pvalue) &
    table$disease_pvalue < pvalue_thresh & abs(disease) > log2fc_thresh
  intervention_pass <- is.finite(intervention) & is.finite(table$intervention_pvalue) &
    table$intervention_pvalue < pvalue_thresh & abs(intervention) > log2fc_thresh
  opposite <- is.finite(disease) & is.finite(intervention) & disease * intervention < 0
  candidate <- disease_pass & intervention_pass & opposite
  fraction <- rep(NA_real_, length(disease))
  fraction[opposite & is.finite(disease) & disease != 0] <-
    -intervention[opposite & is.finite(disease) & disease != 0] /
    disease[opposite & is.finite(disease) & disease != 0]
  near_normal <- rep(FALSE, length(disease))
  if (!is.null(normalization_margin)) {
    near_normal <- is.finite(normalization) & abs(normalization) <= normalization_margin
  }
  reversal_direction <- rep("not_reversed", length(disease))
  reversal_direction[candidate & disease < 0] <- "reversed_up"
  reversal_direction[candidate & disease > 0] <- "reversed_down"
  recovery_class <- rep("not_reversed", length(disease))
  recovery_class[candidate & near_normal] <- "near_normal_estimate"
  recovery_class[candidate & !near_normal & fraction > 1] <- "overshoot"
  recovery_class[candidate & !near_normal & fraction > 0 & fraction <= 1] <- "partial_recovery"
  recovery_class[candidate & !near_normal & !is.finite(fraction)] <- "uncertain"

  table$disease_pass <- disease_pass
  table$intervention_pass <- intervention_pass
  table$opposite_direction <- opposite
  table$reversal_candidate <- candidate
  table$reversal_direction <- reversal_direction
  table$rescue_fraction <- fraction
  table$normalization_near_normal <- near_normal
  table$recovery_class <- recovery_class
  table$reversal_class <- ifelse(candidate, paste(reversal_direction, recovery_class, sep = "_"), "not_reversed")
  table$pvalue_column <- pvalue_column
  table$pvalue_thresh <- pvalue_thresh
  table$log2fc_column <- lfc_column
  table$log2fc_thresh <- log2fc_thresh
  table$normalization_margin <- if (is.null(normalization_margin)) NA_real_ else normalization_margin
  candidates <- table[table$reversal_candidate, , drop = FALSE]
  list(table = table, candidates = candidates, analysis = analysis, contrasts = contrasts,
       pvalue_column = pvalue_column, pvalue_thresh = pvalue_thresh,
       log2fc_column = lfc_column, log2fc_thresh = log2fc_thresh,
       normalization_margin = normalization_margin)
}

write_reversal_outputs <- function(reversal_result, outdir, threshold, analysis_name = NULL) {
  if (!is.list(reversal_result) || !is.data.frame(reversal_result$table)) {
    stop("reversal_result must be the output of build_reversal_table().")
  }
  if (is.null(analysis_name)) analysis_name <- reversal_result$analysis$name
  analysis_name <- gsub("[^A-Za-z0-9_.-]+", "_", as.character(analysis_name))
  if (!nzchar(analysis_name)) stop("Reversal analysis name cannot be empty.")
  root <- file.path(outdir, "reversal", analysis_name, as.character(threshold))
  dir.create(root, recursive = TRUE, showWarnings = FALSE)
  candidates <- reversal_result$candidates
  direction <- c("reversed_up", "reversed_down")
  set_sizes <- data.frame(
    reversal_direction = direction,
    genes = vapply(direction, function(x) sum(candidates$reversal_direction == x, na.rm = TRUE), integer(1)),
    stringsAsFactors = FALSE
  )
  all_file <- file.path(root, "reversal_all_genes.csv")
  candidate_file <- file.path(root, "reversal_candidates.csv")
  set_file <- file.path(root, "reversal_set_sizes.csv")
  contrast_file <- file.path(root, "reversal_contrasts.csv")
  utils::write.csv(reversal_result$table, all_file, row.names = FALSE, na = "")
  utils::write.csv(candidates, candidate_file, row.names = FALSE, na = "")
  utils::write.csv(set_sizes, set_file, row.names = FALSE)
  contrast_table <- do.call(rbind, lapply(reversal_result$contrasts, function(x) {
    data.frame(role = x$role, source_comparison = x$name, numerator = x$numerator,
               denominator = x$denominator, orientation = x$orientation,
               stringsAsFactors = FALSE)
  }))
  utils::write.csv(contrast_table, contrast_file, row.names = FALSE)
  list(root = root, all = all_file, candidates = candidate_file, set_sizes = set_file,
       contrasts = contrast_file, set_sizes_table = set_sizes)
}

# Merge the two oriented reversal contrasts with ActivePathways DPM. The
# optional dpm_fn is intentionally injectable for deterministic unit tests. A
# production call uses ActivePathways::merge_p_values(method = "DPM").
.merge_reversal_dpm_pvalues <- function(pvalue_matrix, direction_matrix,
                                       constraints_vector, dpm_fn = NULL) {
  if (is.null(dpm_fn)) {
    if (!requireNamespace("ActivePathways", quietly = TRUE)) {
      stop("RUN_REVERSAL_DPM requires the ActivePathways R package. Install it with install.packages('ActivePathways').")
    }
    dpm_fn <- function(p_values, scores_direction, constraints_vector) {
      ActivePathways::merge_p_values(
        p_values, method = "DPM", scores_direction = scores_direction,
        constraints_vector = constraints_vector
      )
    }
  }
  merged <- dpm_fn(pvalue_matrix, direction_matrix, constraints_vector)
  if (is.list(merged)) merged <- unlist(merged, use.names = TRUE)
  if (!is.numeric(merged) || length(merged) != nrow(pvalue_matrix)) {
    stop("The DPM engine must return one numeric p-value for every feature.")
  }
  if (is.null(names(merged))) names(merged) <- rownames(pvalue_matrix)
  if (any(!is.finite(merged)) || any(merged < 0 | merged > 1)) {
    stop("The DPM engine returned invalid p-values.")
  }
  merged <- pmax(pmin(as.numeric(merged), 1), .Machine$double.xmin)
  stats::setNames(merged, rownames(pvalue_matrix))
}

# Build a threshold-free directional reversal ranking. DPM receives raw
# per-feature p-values and log2FC directions from Disease-vs-Normal and
# Intervention-vs-Disease. The constraints (1, -1) encode the expected
# opposite-direction relationship. The Intervention-vs-Normal contrast is
# retained for recovery interpretation and is not included in DPM merging.
build_reversal_dpm_table <- function(res_list, comparisons, analysis,
                                     pvalue_column = "pvalue",
                                     lfc_column = "log2FoldChange_raw",
                                     dpm_padj_cutoff = 0.05,
                                     normalization_margin = NULL,
                                     dpm_fn = NULL) {
  if (!identical(pvalue_column, "pvalue")) {
    stop("DPM reversal analysis requires the raw DESeq2 pvalue column, not adjusted P values.")
  }
  if (!is.numeric(dpm_padj_cutoff) || length(dpm_padj_cutoff) != 1L ||
      !is.finite(dpm_padj_cutoff) || dpm_padj_cutoff <= 0 || dpm_padj_cutoff > 1) {
    stop("dpm_padj_cutoff must be one finite value in (0, 1].")
  }
  if (!is.null(normalization_margin) &&
      (!is.numeric(normalization_margin) || length(normalization_margin) != 1L ||
       !is.finite(normalization_margin) || normalization_margin < 0)) {
    stop("normalization_margin must be NULL or one finite non-negative value.")
  }
  validated <- validate_reversal_analyses(list(analysis))
  analysis <- as.list(validated[1, , drop = FALSE])
  analysis <- lapply(analysis, function(x) as.character(x[[1]]))
  contrasts <- list(
    disease = resolve_reversal_contrast(comparisons, analysis$disease, analysis$normal, "disease"),
    intervention = resolve_reversal_contrast(comparisons, analysis$intervention, analysis$disease, "intervention"),
    normalization = resolve_reversal_contrast(comparisons, analysis$intervention, analysis$normal, "normalization")
  )
  missing_results <- vapply(contrasts, function(x) is.null(res_list[[x$name]]), logical(1))
  if (any(missing_results)) {
    stop("Reversal result tables are missing: ", paste(vapply(contrasts[missing_results], `[[`, character(1), "name"), collapse = ", "))
  }
  effects <- lapply(contrasts, function(x) .reversal_effect_table(res_list[[x$name]], x, pvalue_column, lfc_column))
  all_ids <- unique(unlist(lapply(effects, `[[`, "feature_id"), use.names = FALSE))
  table <- data.frame(feature_id = all_ids, stringsAsFactors = FALSE)
  for (effect in effects) {
    table <- merge(table, effect, by = "feature_id", all.x = TRUE, sort = FALSE)
  }
  table <- table[match(all_ids, table$feature_id), , drop = FALSE]

  annotation_columns <- c("gene_name", "gene_symbol", "entrez_id", "annotation_status")
  for (column in annotation_columns) {
    values <- rep(NA_character_, length(all_ids))
    for (result in res_list[vapply(contrasts, function(x) x$name, character(1))]) {
      if (!column %in% colnames(result)) next
      ids <- as.character(result[[.reversal_feature_column(result)]])
      candidate <- as.character(result[[column]])
      take <- match(all_ids, ids)
      replace <- is.na(values) | !nzchar(values)
      values[replace] <- candidate[take[replace]]
    }
    if (any(!is.na(values))) table[[column]] <- values
  }

  pvalue_matrix <- cbind(
    disease = table$disease_pvalue,
    intervention = table$intervention_pvalue
  )
  direction_matrix <- cbind(
    disease = table$disease_log2FoldChange,
    intervention = table$intervention_log2FoldChange
  )
  rownames(pvalue_matrix) <- all_ids
  rownames(direction_matrix) <- all_ids
  input_replaced <- !is.finite(pvalue_matrix) | pvalue_matrix < 0 | pvalue_matrix > 1
  pvalue_matrix[input_replaced] <- 1
  # ActivePathways versions before the current CRAN release can produce Inf
  # from log(0), so keep zero P values at a finite floor for reproducibility.
  pvalue_matrix[pvalue_matrix == 0] <- 1e-300
  direction_matrix[!is.finite(direction_matrix)] <- 0
  constraints_vector <- c(disease = 1, intervention = -1)
  dpm_pvalue <- .merge_reversal_dpm_pvalues(
    pvalue_matrix, direction_matrix, constraints_vector, dpm_fn = dpm_fn
  )
  dpm_pvalue <- dpm_pvalue[all_ids]
  dpm_padj <- stats::p.adjust(dpm_pvalue, method = "BH")

  disease <- table$disease_log2FoldChange
  intervention <- table$intervention_log2FoldChange
  normalization <- table$normalization_log2FoldChange
  directional_consistency <- is.finite(disease) & is.finite(intervention) & disease * intervention < 0
  dpm_direction <- rep("not_reversed", length(disease))
  dpm_direction[directional_consistency & disease < 0] <- "reversed_up"
  dpm_direction[directional_consistency & disease > 0] <- "reversed_down"
  dpm_candidate <- directional_consistency & is.finite(dpm_padj) & dpm_padj <= dpm_padj_cutoff
  fraction <- rep(NA_real_, length(disease))
  fraction[directional_consistency & is.finite(disease) & disease != 0] <-
    -intervention[directional_consistency & is.finite(disease) & disease != 0] /
    disease[directional_consistency & is.finite(disease) & disease != 0]
  near_normal <- rep(FALSE, length(disease))
  if (!is.null(normalization_margin)) {
    near_normal <- is.finite(normalization) & abs(normalization) <= normalization_margin
  }
  recovery_class <- rep("not_reversed", length(disease))
  recovery_class[dpm_candidate & near_normal] <- "near_normal_estimate"
  recovery_class[dpm_candidate & !near_normal & fraction > 1] <- "overshoot"
  recovery_class[dpm_candidate & !near_normal & fraction > 0 & fraction <= 1] <- "partial_recovery"
  recovery_class[dpm_candidate & !near_normal & !is.finite(fraction)] <- "uncertain"

  table$dpm_input_pvalue_replaced <- apply(input_replaced, 1, any)
  table$dpm_pvalue <- as.numeric(dpm_pvalue)
  table$dpm_padj <- as.numeric(dpm_padj)
  table$dpm_rank <- rank(table$dpm_pvalue, ties.method = "min")
  table$dpm_directional_consistency <- directional_consistency
  table$dpm_reversal_candidate <- dpm_candidate
  table$dpm_reversal_direction <- dpm_direction
  table$dpm_rescue_fraction <- fraction
  table$dpm_normalization_near_normal <- near_normal
  table$dpm_recovery_class <- recovery_class
  table$dpm_padj_cutoff <- dpm_padj_cutoff
  table$dpm_pvalue_column <- pvalue_column
  table$dpm_lfc_column <- lfc_column
  table$dpm_constraints <- paste(constraints_vector, collapse = ",")
  table$dpm_normalization_margin <- if (is.null(normalization_margin)) NA_real_ else normalization_margin
  table <- table[order(table$dpm_padj, table$dpm_pvalue, table$feature_id, na.last = TRUE), , drop = FALSE]
  candidates <- table[table$dpm_reversal_candidate, , drop = FALSE]
  package_version <- if (is.null(dpm_fn) && requireNamespace("ActivePathways", quietly = TRUE)) {
    as.character(utils::packageVersion("ActivePathways"))
  } else NA_character_
  list(
    table = table, candidates = candidates, analysis = analysis, contrasts = contrasts,
    constraints_vector = constraints_vector, pvalue_column = pvalue_column,
    lfc_column = lfc_column, dpm_padj_cutoff = dpm_padj_cutoff,
    normalization_margin = normalization_margin,
    engine = if (is.null(dpm_fn)) "ActivePathways::merge_p_values(DPM)" else "custom",
    package_version = package_version,
    input_pvalues_replaced = sum(apply(input_replaced, 1, any))
  )
}

write_reversal_dpm_outputs <- function(dpm_result, outdir, analysis_name = NULL) {
  if (!is.list(dpm_result) || !is.data.frame(dpm_result$table)) {
    stop("dpm_result must be the output of build_reversal_dpm_table().")
  }
  if (is.null(analysis_name)) analysis_name <- dpm_result$analysis$name
  analysis_name <- gsub("[^A-Za-z0-9_.-]+", "_", as.character(analysis_name))
  if (!nzchar(analysis_name)) stop("DPM reversal analysis name cannot be empty.")
  root <- file.path(outdir, "reversal_dpm", analysis_name)
  dir.create(root, recursive = TRUE, showWarnings = FALSE)
  candidates <- dpm_result$candidates
  direction <- c("reversed_up", "reversed_down")
  set_sizes <- data.frame(
    reversal_direction = direction,
    genes = vapply(direction, function(x) sum(candidates$dpm_reversal_direction == x, na.rm = TRUE), integer(1)),
    stringsAsFactors = FALSE
  )
  summary_table <- data.frame(
    analysis = analysis_name,
    engine = dpm_result$engine,
    ActivePathways_version = dpm_result$package_version,
    pvalue_column = dpm_result$pvalue_column,
    lfc_column = dpm_result$lfc_column,
    constraints_vector = paste(dpm_result$constraints_vector, collapse = ","),
    dpm_padj_cutoff = dpm_result$dpm_padj_cutoff,
    normalization_margin = if (is.null(dpm_result$normalization_margin)) NA_real_ else dpm_result$normalization_margin,
    total_genes = nrow(dpm_result$table),
    directional_consistent_genes = sum(dpm_result$table$dpm_directional_consistency, na.rm = TRUE),
    dpm_candidates = nrow(candidates),
    input_pvalue_rows_replaced = dpm_result$input_pvalues_replaced,
    stringsAsFactors = FALSE
  )
  all_file <- file.path(root, "reversal_dpm_all_genes.csv")
  candidate_file <- file.path(root, "reversal_dpm_candidates.csv")
  summary_file <- file.path(root, "reversal_dpm_summary.csv")
  set_file <- file.path(root, "reversal_dpm_set_sizes.csv")
  contrast_file <- file.path(root, "reversal_dpm_contrasts.csv")
  utils::write.csv(dpm_result$table, all_file, row.names = FALSE, na = "")
  utils::write.csv(candidates, candidate_file, row.names = FALSE, na = "")
  utils::write.csv(summary_table, summary_file, row.names = FALSE, na = "")
  utils::write.csv(set_sizes, set_file, row.names = FALSE)
  contrast_table <- do.call(rbind, lapply(dpm_result$contrasts, function(x) {
    data.frame(role = x$role, source_comparison = x$name, numerator = x$numerator,
               denominator = x$denominator, orientation = x$orientation,
               used_for_dpm = x$role %in% c("disease", "intervention"),
               constraint = if (x$role == "disease") 1 else if (x$role == "intervention") -1 else NA_real_,
               stringsAsFactors = FALSE)
  }))
  utils::write.csv(contrast_table, contrast_file, row.names = FALSE)
  list(root = root, all = all_file, candidates = candidate_file, summary = summary_file,
       set_sizes = set_file, contrasts = contrast_file, summary_table = summary_table,
       set_sizes_table = set_sizes)
}

# DEG overlap visualization helpers.

# Build a list of gene sets from DEG result tables.
# res_list: named list of DEG data frames
# direction: "sig" (both), "up", or "down"
build_deg_gene_sets <- function(res_list, pvalue_thresh, log2fc_thresh,
                                pvalue_column = "padj", lfc_column = "log2FoldChange",
                                direction = "sig") {
  sets <- list()
  for (comp_name in names(res_list)) {
    genes <- genes_for_enrichment(
      res_list[[comp_name]], pvalue_thresh, log2fc_thresh,
      pvalue_column = pvalue_column, lfc_column = lfc_column
    )
    selected <- genes[[direction]]
    sets[[comp_name]] <- selected
  }
  sets
}

# Build UpSet input data frame from a named list of gene sets.
prepare_upset_df <- function(gene_sets) {
  all_genes <- unique(unlist(gene_sets))
  if (length(all_genes) == 0) return(NULL)
  df <- as.data.frame(matrix(0, nrow = length(all_genes), ncol = length(gene_sets)))
  rownames(df) <- all_genes
  colnames(df) <- names(gene_sets)
  for (set_name in names(gene_sets)) {
    df[gene_sets[[set_name]], set_name] <- 1
  }
  df
}

# Plot UpSet diagram of DEG sets.
plot_deg_upset_pdf <- function(gene_sets, filename, title = "DEG Set Overlaps",
                               nintersects = 40, width = 12, height = 7) {
  if (!requireNamespace("UpSetR", quietly = TRUE)) {
    stop("Package 'UpSetR' is required for UpSet plots.")
  }
  upset_df <- prepare_upset_df(gene_sets)
  if (is.null(upset_df) || nrow(upset_df) == 0) return(invisible(NULL))
  save_pdf_device(filename, width = width, height = height, draw = function() {
    # UpSetR returns a grid object that is only auto-printed at the top level;
    # inside this closure it must be printed explicitly or the device stays blank
    # (and .promote_validated_figure refuses the empty PDF) in non-interactive runs.
    print(UpSetR::upset(
      upset_df,
      nsets = ncol(upset_df),
      nintersects = nintersects,
      order.by = c("freq", "degree"),
      decreasing = c(TRUE, TRUE),
      main.bar.color = "#4E79A7",
      sets.bar.color = "#F28E2B",
      sets.x.label = "Set size",
      mainbar.y.label = "Intersection size",
      text.scale = c(1.05, 1.05, 0.85, 0.85, 1.05, 1.05)
    ))
  })
  invisible(filename)
}

# Compute pairwise Jaccard overlap matrix for a list of gene sets.
jaccard_overlap_matrix <- function(gene_sets) {
  set_names <- names(gene_sets)
  n <- length(set_names)
  mat <- matrix(NA_real_, nrow = n, ncol = n, dimnames = list(set_names, set_names))
  for (i in seq_len(n)) {
    for (j in seq_len(n)) {
      a <- gene_sets[[i]]
      b <- gene_sets[[j]]
      union_len <- length(union(a, b))
      mat[i, j] <- if (union_len == 0) 0 else length(intersect(a, b)) / union_len
    }
  }
  mat
}

# Plot overlap heatmap of DEG sets.
plot_deg_overlap_heatmap_pdf <- function(gene_sets, filename,
                                         title = "Pairwise DEG Set Overlap (Jaccard)",
                                         width = 8, height = 7) {
  mat <- jaccard_overlap_matrix(gene_sets)
  if (nrow(mat) == 0) return(invisible(NULL))
  save_pdf_device(filename, width = width, height = height, draw = function() {
    target_device <- grDevices::dev.cur()
    ph <- pheatmap::pheatmap(
      mat,
      color = grDevices::colorRampPalette(rev(RColorBrewer::brewer.pal(9, "Blues")))(100),
      breaks = seq(0, 1, length.out = 101),
      display_numbers = TRUE,
      number_format = "%.2f",
      main = title,
      cluster_rows = nrow(mat) > 1,
      cluster_cols = ncol(mat) > 1,
      fontsize = 8,
      fontsize_number = 7,
      border_color = NA,
      silent = TRUE
    )
    # pheatmap closes its temporary PDF by selecting the next device, which can
    # be the notebook display instead of this helper's destination.
    grDevices::dev.set(target_device)
    grid::grid.newpage()
    grid::grid.draw(ph$gtable)
  })
  invisible(mat)
}

# Extract genes shared by all sets or specific intersections.
extract_intersection_genes <- function(gene_sets, set_names = NULL, mode = c("all", "any")) {
  mode <- match.arg(mode)
  if (is.null(set_names)) set_names <- names(gene_sets)
  selected <- gene_sets[set_names]
  if (length(selected) == 0) return(character(0))
  if (mode == "all") {
    Reduce(intersect, selected)
  } else {
    unique(unlist(selected))
  }
}
