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

extract_deseq2_results <- function(dds, comparisons, condition_col = "condition", alpha = 0.05, shrink_type = "ashr") {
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

    raw_res <- DESeq2::results(dds, contrast = c(condition_col, treat, ctrl), alpha = alpha)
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
      shrink_res <- DESeq2::lfcShrink(dds, contrast = c(condition_col, treat, ctrl), res = raw_res, type = shrink_type)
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
      "gene_name", "baseMean",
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
  sig <- res_df |>
    dplyr::filter(!is.na(.data[[pvalue_column]]), !is.na(.data[[lfc_column]]), .data[[pvalue_column]] < pvalue_thresh, abs(.data[[lfc_column]]) > log2fc_thresh) |>
    dplyr::pull(gene_name)
  up <- res_df |>
    dplyr::filter(!is.na(.data[[pvalue_column]]), !is.na(.data[[lfc_column]]), .data[[pvalue_column]] < pvalue_thresh, .data[[lfc_column]] > log2fc_thresh) |>
    dplyr::pull(gene_name)
  down <- res_df |>
    dplyr::filter(!is.na(.data[[pvalue_column]]), !is.na(.data[[lfc_column]]), .data[[pvalue_column]] < pvalue_thresh, .data[[lfc_column]] < -log2fc_thresh) |>
    dplyr::pull(gene_name)
  list(sig = sig, up = up, down = down)
}

ranked_gene_list <- function(res_df, rank_column = "stat") {
  validate_numeric_column(res_df, rank_column, label = "GSEA rank column")
  gene_list <- res_df[[rank_column]]
  names(gene_list) <- res_df$gene_name
  gene_list <- gene_list[!is.na(gene_list)]
  sort(gene_list, decreasing = TRUE)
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
    if (length(selected) > 0) {
      sets[[comp_name]] <- selected
    }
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
