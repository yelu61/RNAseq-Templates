# Input/output helpers for bulk RNA-seq templates.

read_count_table <- function(input_file, input_format = c("tsv", "csv", "excel")) {
  input_format <- match.arg(input_format)
  if (!file.exists(input_file)) {
    stop("Input file not found: ", input_file,
         "\nPlease check:\n",
         "  1. The file path in INPUT_FILE is correct\n",
         "  2. The file exists in the expected folder (e.g., ./0-Data/)\n",
         "  3. The filename is spelled correctly, including extension")
  }
  if (input_format == "excel") {
    if (!requireNamespace("openxlsx", quietly = TRUE)) {
      stop("Package 'openxlsx' is required for Excel input.\n",
           "Run: install.packages('openxlsx')")
    }
    openxlsx::read.xlsx(input_file)
  } else if (input_format == "csv") {
    readr::read_csv(input_file, show_col_types = FALSE)
  } else {
    readr::read_tsv(input_file, show_col_types = FALSE)
  }
}

summarize_raw_input <- function(rawcount, gene_name_col, biotype_col = NULL, biotype_filter = NULL) {
  gene_values <- rawcount[[gene_name_col]]
  data.frame(
    step = c("raw_rows", "missing_gene_symbol", "duplicated_gene_symbol", "target_biotype_rows"),
    value = c(
      nrow(rawcount),
      sum(is.na(gene_values) | gene_values == ""),
      sum(duplicated(gene_values[!is.na(gene_values) & gene_values != ""])),
      if (!is.null(biotype_col) && biotype_col %in% colnames(rawcount) && !is.null(biotype_filter)) {
        sum(rawcount[[biotype_col]] == biotype_filter, na.rm = TRUE)
      } else {
        NA_integer_
      }
    )
  )
}

detect_count_columns <- function(rawcount, gene_name_col, count_cols = NULL, annotation_cols = NULL) {
  if (is.null(annotation_cols)) {
    annotation_cols <- c(
      "Gene", "gene_id", "gene_name", "gene_chr", "gene_start", "gene_end",
      "gene_strand", "gene_biotype", "gene_description", "external_gene_name",
      "hgnc_symbol", "chromosome_name", "start_position", "end_position",
      "length", "gene_length", "gene_type",
      "Geneid", "Chr", "Start", "End", "Strand", "Length"
    )
  }

  if (is.null(count_cols)) {
    count_col_names <- setdiff(colnames(rawcount), annotation_cols)
    count_col_names <- setdiff(count_col_names, gene_name_col)
  } else if (is.numeric(count_cols)) {
    count_col_names <- colnames(rawcount)[count_cols]
  } else {
    count_col_names <- count_cols
  }

  missing_cols <- setdiff(c(gene_name_col, count_col_names), colnames(rawcount))
  if (length(missing_cols) > 0) {
    stop("Missing required columns: ", paste(missing_cols, collapse = ", "))
  }
  count_col_names
}

# Align a per-sample config vector to the sample order, by name when possible.
#
# Per-sample config vectors (GROUPS, BATCH_VECTOR, PAIR_ID, ...) are aligned to
# the count columns positionally by contract. When such a vector carries names,
# we can do better than trust: reorder it to match the samples exactly, which
# turns an otherwise silent sample/annotation swap into either a correct
# alignment or an explicit error. Unnamed vectors keep the positional contract
# (callers still length-check them).
align_to_sample_order <- function(value, sample_names, arg_name = "value") {
  value_names <- names(value)
  if (is.null(value_names)) {
    return(value)
  }
  if (anyNA(value_names) || any(value_names == "") || anyDuplicated(value_names)) {
    stop(arg_name, " has empty or duplicated names; named alignment requires unique non-empty names.")
  }
  missing_for_samples <- setdiff(sample_names, value_names)
  unknown_names <- setdiff(value_names, sample_names)
  if (length(missing_for_samples) > 0 || length(unknown_names) > 0) {
    stop(arg_name, " is named but its names do not match the sample names.\n",
         if (length(missing_for_samples) > 0)
           paste0("No value for sample(s): ", paste(missing_for_samples, collapse = ", "), "\n"),
         if (length(unknown_names) > 0)
           paste0("Name(s) not among samples: ", paste(unknown_names, collapse = ", "), "\n"),
         "Fix the names of ", arg_name, ", or drop them to fall back to positional order.")
  }
  aligned <- value[sample_names]
  names(aligned) <- NULL
  aligned
}

validate_comparisons <- function(comparisons, group_levels = NULL) {
  if (!is.list(comparisons) || !length(comparisons)) stop("COMPARISONS must be a non-empty list.")
  for (comp in comparisons) {
    if (!is.character(comp) || length(comp) != 3L || anyNA(comp) || any(!nzchar(comp))) {
      stop("Each COMPARISONS entry must contain a name, numerator and denominator.")
    }
    if (identical(comp[[2]], comp[[3]])) stop("COMPARISONS cannot compare a group with itself: ", comp[[1]])
  }
  comparison_names <- vapply(comparisons, `[[`, character(1), 1L)
  if (anyDuplicated(comparison_names)) stop("COMPARISONS names must be unique.")
  if (!is.null(group_levels)) {
    missing <- setdiff(unique(unlist(lapply(comparisons, function(x) x[2:3]))), group_levels)
    if (length(missing)) stop("COMPARISONS contains group names not present in GROUP_LEVELS: ", paste(missing, collapse = ", "))
  }
  invisible(TRUE)
}

validate_sample_design <- function(sample_names, groups, group_levels, comparisons, count_col_names) {
  if (anyNA(sample_names) || any(!nzchar(sample_names)) || anyDuplicated(sample_names)) {
    stop("SAMPLE_NAMES must be unique and non-empty.")
  }
  if (anyNA(count_col_names) || any(!nzchar(count_col_names)) || anyDuplicated(count_col_names)) {
    stop("Count column names must be unique and non-empty.")
  }
  if (length(sample_names) != length(count_col_names)) {
    stop("SAMPLE_NAMES length (", length(sample_names), ") must equal count columns (", length(count_col_names), ").",
         "\nPlease check that SAMPLE_NAMES has one name for every sample column in your count table.")
  }
  # When SAMPLE_NAMES reuse the count column names (a common convention), any
  # order discrepancy between the two is almost certainly a config mistake that
  # would silently swap sample annotations, so fail loudly instead of aligning
  # positionally.
  shared_in_samples <- sample_names[sample_names %in% count_col_names]
  shared_in_cols <- count_col_names[count_col_names %in% sample_names]
  if (length(shared_in_samples) > 0 && !identical(unname(shared_in_samples), unname(shared_in_cols))) {
    stop("SAMPLE_NAMES and the count columns share names but in a different order.",
         "\nShared names in SAMPLE_NAMES order: ", paste(shared_in_samples, collapse = ", "),
         "\nShared names in count column order: ", paste(shared_in_cols, collapse = ", "),
         "\nThis would silently swap sample annotations. Reorder SAMPLE_NAMES/GROUPS to match the count columns.")
  }
  if (length(groups) != length(sample_names)) {
    stop("GROUPS length (", length(groups), ") must equal SAMPLE_NAMES length (", length(sample_names), ").",
         "\nPlease check that every sample has a group assignment.")
  }
  if (!all(groups %in% group_levels)) {
    stop("GROUPS contains values not present in GROUP_LEVELS: ", paste(setdiff(unique(groups), group_levels), collapse = ", "),
         "\nPlease check that every value in GROUPS also appears in GROUP_LEVELS.")
  }
  validate_comparisons(comparisons, group_levels)
  invisible(TRUE)
}

calculate_sample_qc <- function(count_data, col_data = NULL, group_col = "condition") {
  qc <- data.frame(
    sample = colnames(count_data),
    library_size = colSums(count_data),
    detected_genes = colSums(count_data > 0),
    zero_fraction = colMeans(count_data == 0),
    stringsAsFactors = FALSE
  )

  if (!is.null(col_data) && group_col %in% colnames(col_data)) {
    qc$group <- as.character(col_data[qc$sample, group_col])
  }

  log_counts <- log2(as.matrix(count_data) + 1)
  sample_cor <- stats::cor(log_counts, method = "spearman", use = "pairwise.complete.obs")
  diag(sample_cor) <- NA
  qc$median_sample_correlation <- apply(sample_cor, 2, stats::median, na.rm = TRUE)
  qc$library_size_z <- as.numeric(scale(log10(qc$library_size + 1)))
  qc$detected_genes_z <- as.numeric(scale(qc$detected_genes))
  qc$median_correlation_z <- as.numeric(scale(qc$median_sample_correlation))

  attr(qc, "sample_cor") <- sample_cor
  qc
}

flag_sample_qc <- function(sample_qc,
                           min_library_size = NULL,
                           min_detected_genes = NULL,
                           max_zero_fraction = NULL,
                           min_median_correlation_z = -3) {
  qc <- sample_qc
  qc$qc_flag <- FALSE
  reasons <- vector("list", nrow(qc))

  add_reason <- function(mask, reason) {
    qc$qc_flag[mask] <<- TRUE
    reasons[mask] <<- Map(c, reasons[mask], reason)
  }

  if (!is.null(min_library_size)) {
    add_reason(qc$library_size < min_library_size, paste0("library_size<", min_library_size))
  }
  if (!is.null(min_detected_genes)) {
    add_reason(qc$detected_genes < min_detected_genes, paste0("detected_genes<", min_detected_genes))
  }
  if (!is.null(max_zero_fraction)) {
    add_reason(qc$zero_fraction > max_zero_fraction, paste0("zero_fraction>", max_zero_fraction))
  }
  if (!is.null(min_median_correlation_z)) {
    add_reason(qc$median_correlation_z < min_median_correlation_z, paste0("median_correlation_z<", min_median_correlation_z))
  }

  qc$qc_reason <- vapply(reasons, function(x) {
    x <- unique(unlist(x))
    if (length(x) == 0) "" else paste(x, collapse = ";")
  }, character(1))
  qc
}

apply_sample_exclusion <- function(count_data, col_data, sample_exclude = character(0)) {
  sample_exclude <- intersect(sample_exclude, colnames(count_data))
  keep_samples <- setdiff(colnames(count_data), sample_exclude)
  if (length(keep_samples) < 2) {
    stop("Fewer than 2 samples remain after applying SAMPLE_EXCLUDE.")
  }
  count_data <- count_data[, keep_samples, drop = FALSE]
  col_data <- col_data[keep_samples, , drop = FALSE]
  list(count_data = count_data, col_data = col_data, excluded_samples = sample_exclude)
}

build_count_matrix <- function(rawcount, gene_name_col, count_col_names, sample_names, duplicate_report_file = NULL) {
  rawcount <- as.data.frame(rawcount, check.names = FALSE)
  if (!gene_name_col %in% colnames(rawcount)) {
    stop("Gene name column not found: ", gene_name_col)
  }
  rawcount[[gene_name_col]] <- as.character(rawcount[[gene_name_col]])

  count_data <- rawcount[, c(gene_name_col, count_col_names), drop = FALSE]
  count_data[, count_col_names] <- lapply(count_data[, count_col_names, drop = FALSE], function(x) as.numeric(as.character(x)))

  if (anyNA(count_data[, count_col_names])) {
    stop("Count columns contain non-numeric or missing values after conversion.",
         "\nPlease check that all count columns contain numeric values only.")
  }
  if (any(count_data[, count_col_names] < 0)) {
    stop("Count matrix contains negative values.\n",
         "RNA-seq counts must be >= 0.")
  }
  if (any(count_data[, count_col_names] %% 1 != 0)) {
    stop("DESeq2 requires raw integer counts; non-integer values detected.",
         "\nPlease make sure your input is raw count data, not TPM/FPKM/normalized values.")
  }

  count_data[, count_col_names] <- lapply(count_data[, count_col_names, drop = FALSE], as.integer)
  count_data <- count_data[!is.na(count_data[[gene_name_col]]) & count_data[[gene_name_col]] != "", ]

  expression_cols <- setdiff(names(count_data), gene_name_col)
  count_data$mean_count_for_dedup <- rowMeans(count_data[, expression_cols, drop = FALSE])
  # Use the same row selection for the matrix and its audit trail, including ties.
  index <- order(-count_data$mean_count_for_dedup, seq_len(nrow(count_data)))
  retained_index <- index[!duplicated(count_data[[gene_name_col]][index])]
  duplicated_symbols <- count_data[[gene_name_col]][duplicated(count_data[[gene_name_col]]) | duplicated(count_data[[gene_name_col]], fromLast = TRUE)]
  if (length(duplicated_symbols) > 0 && !is.null(duplicate_report_file)) {
    duplicate_report <- count_data[count_data[[gene_name_col]] %in% duplicated_symbols, c(gene_name_col, "mean_count_for_dedup", expression_cols), drop = FALSE]
    duplicate_report$kept <- which(count_data[[gene_name_col]] %in% duplicated_symbols) %in% retained_index
    dir.create(dirname(duplicate_report_file), showWarnings = FALSE, recursive = TRUE)
    utils::write.csv(duplicate_report, duplicate_report_file, row.names = FALSE)
  }

  count_data <- count_data[retained_index, ]
  rownames(count_data) <- count_data[[gene_name_col]]
  count_data[[gene_name_col]] <- NULL
  count_data$mean_count_for_dedup <- NULL
  # Rename columns to clean sample names. When sample_names is a named vector
  # whose names are the raw count column names, map by name instead of by
  # position so the raw-column -> sample-name mapping is explicit and immune
  # to ordering mistakes.
  sn_names <- names(sample_names)
  if (!is.null(sn_names)) {
    if (anyNA(sn_names) || any(sn_names == "") || anyDuplicated(sn_names)) {
      stop("names(SAMPLE_NAMES) must be unique and non-empty when provided.")
    }
    if (!setequal(sn_names, count_col_names)) {
      stop("names(SAMPLE_NAMES) must match the count column names.",
           "\nCount columns: ", paste(count_col_names, collapse = ", "),
           "\nnames(SAMPLE_NAMES): ", paste(sn_names, collapse = ", "))
    }
    sample_names <- unname(sample_names[count_col_names])
  }
  colnames(count_data) <- sample_names
  as.data.frame(count_data, check.names = FALSE)
}

preview_count_matrix <- function(count_data, gene_name_col = "gene_name", n = 6) {
  preview <- as.data.frame(utils::head(count_data, n), check.names = FALSE)
  preview[[gene_name_col]] <- rownames(preview)
  preview <- preview[, c(gene_name_col, setdiff(colnames(preview), gene_name_col)), drop = FALSE]
  rownames(preview) <- NULL
  preview
}

make_col_data <- function(count_data, sample_names, groups, group_levels) {
  groups <- align_to_sample_order(groups, colnames(count_data), "GROUPS")
  group <- factor(groups, levels = group_levels)
  data.frame(
    row.names = colnames(count_data),
    sample = colnames(count_data),
    condition = group
  )
}

filter_low_count_genes <- function(count_data, groups, min_count = 10) {
  group <- factor(groups)
  min_replicates <- min(table(group))
  keep <- rowSums(count_data >= min_count) >= min_replicates
  list(count_data = count_data[keep, , drop = FALSE], keep = keep, min_replicates = min_replicates)
}

calculate_filter_retention <- function(raw_count_data, filtered_count_data) {
  common_samples <- intersect(colnames(raw_count_data), colnames(filtered_count_data))
  raw_library <- colSums(raw_count_data[, common_samples, drop = FALSE])
  filtered_library <- colSums(filtered_count_data[, common_samples, drop = FALSE])
  data.frame(
    sample = common_samples,
    raw_library_size = raw_library,
    filtered_library_size = filtered_library,
    retained_count_fraction = filtered_library / raw_library,
    stringsAsFactors = FALSE
  )
}

write_preprocessing_summary <- function(summary_file, rows) {
  summary_df <- do.call(rbind, rows)
  dir.create(dirname(summary_file), showWarnings = FALSE, recursive = TRUE)
  utils::write.csv(summary_df, summary_file, row.names = FALSE)
  summary_df
}

# Export multi-threshold DEG results to an Excel workbook.
# Each threshold sheet contains selected Up/Down genes from all comparisons.
# An additional "Summary" sheet reports DEG counts per threshold/comparison.
write_deg_excel <- function(deg_by_threshold, outdir = "1-DEG", filename = "DEG_results.xlsx") {
  if (!requireNamespace("openxlsx", quietly = TRUE)) {
    stop("Package 'openxlsx' is required for Excel export.\nRun: install.packages('openxlsx')")
  }
  dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
  out_path <- file.path(outdir, filename)

  wb <- openxlsx::createWorkbook()

  # Summary sheet
  summary_rows <- list()
  for (th_name in names(deg_by_threshold)) {
    for (comp_name in names(deg_by_threshold[[th_name]])) {
      res <- deg_by_threshold[[th_name]][[comp_name]]
      up <- sum(res$significance == "Up", na.rm = TRUE)
      down <- sum(res$significance == "Down", na.rm = TRUE)
      summary_rows[[length(summary_rows) + 1]] <- data.frame(
        Threshold = th_name,
        Comparison = comp_name,
        UP = up,
        DOWN = down,
        Total = up + down,
        stringsAsFactors = FALSE
      )
    }
  }
  openxlsx::addWorksheet(wb, "Summary")
  openxlsx::writeData(wb, "Summary", do.call(rbind, summary_rows))

  # One sheet per threshold
  for (th_name in names(deg_by_threshold)) {
    sheet_name <- substr(th_name, 1, 31)
    openxlsx::addWorksheet(wb, sheet_name)
    rows <- list()
    for (comp_name in names(deg_by_threshold[[th_name]])) {
      res <- deg_by_threshold[[th_name]][[comp_name]]
      res <- res[res$significance %in% c("Up", "Down"), , drop = FALSE]
      res$Comparison <- rep(comp_name, nrow(res))
      rows[[length(rows) + 1L]] <- res
    }
    # Binding once preserves headers when every comparison has zero DEGs and
    # avoids deriving the next row from an empty worksheet.
    openxlsx::writeData(wb, sheet_name, dplyr::bind_rows(rows))
  }

  openxlsx::saveWorkbook(wb, out_path, overwrite = TRUE)
  invisible(out_path)
}

# Export all-gene DESeq2 results for all comparisons to an Excel workbook.
write_all_genes_excel <- function(res_list, outdir = "1-DEG", filename = "DESeq2_all_genes.xlsx") {
  if (!requireNamespace("openxlsx", quietly = TRUE)) {
    stop("Package 'openxlsx' is required for Excel export.")
  }
  dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
  out_path <- file.path(outdir, filename)

  wb <- openxlsx::createWorkbook()
  for (comp_name in names(res_list)) {
    sheet_name <- substr(comp_name, 1, 31)
    openxlsx::addWorksheet(wb, sheet_name)
    openxlsx::writeData(wb, sheet_name, res_list[[comp_name]])
  }
  openxlsx::saveWorkbook(wb, out_path, overwrite = TRUE)
  invisible(out_path)
}
