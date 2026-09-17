# TCGA / public data mining helpers for bulk RNA-seq templates.

# Build a TCGAbiolinks GDC query for a given project.
build_tcga_query <- function(project = "TCGA-STAD",
                               data.category = "Transcriptome Profiling",
                               data.type = "Gene Expression Quantification",
                               workflow.type = "STAR - Counts") {
  if (!requireNamespace("TCGAbiolinks", quietly = TRUE)) {
    stop("Package 'TCGAbiolinks' is required for TCGA data download.")
  }
  TCGAbiolinks::GDCquery(
    project = project,
    data.category = data.category,
    data.type = data.type,
    workflow.type = workflow.type
  )
}

# Extract assay matrices from a GDC prepared SummarizedExperiment object.
extract_tcga_assays <- function(se, assay_names = NULL) {
  if (!requireNamespace("SummarizedExperiment", quietly = TRUE)) {
    stop("Package 'SummarizedExperiment' is required.")
  }
  if (is.null(assay_names)) {
    assay_names <- SummarizedExperiment::assayNames(se)
  }
  assays <- lapply(assay_names, function(n) SummarizedExperiment::assay(se, i = n))
  names(assays) <- assay_names
  assays
}

# Convert ENSEMBL/gene_id matrix to gene-symbol matrix, de-duplicate by highest average expression.
symbolize_and_dedup <- function(mat, id_map,
                                  id_col = "gene_id", symbol_col = "gene_name",
                                  biotype_col = NULL, biotype_filter = NULL) {
  df <- as.data.frame(mat, check.names = FALSE)
  expr_cols <- colnames(df)
  df[[id_col]] <- rownames(df)
  if (anyDuplicated(id_map[[id_col]])) stop("id_map must have one annotation row per feature ID.")
  if (length(intersect(expr_cols, colnames(id_map)))) stop("Annotation columns collide with expression sample names.")
  df <- dplyr::inner_join(df, id_map, by = id_col)

  if (!is.null(biotype_col) && biotype_col %in% colnames(df) && !is.null(biotype_filter)) {
    df <- df[df[[biotype_col]] == biotype_filter, , drop = FALSE]
  }

  df$mean_expr <- rowMeans(df[, expr_cols, drop = FALSE])
  df <- df[order(df$mean_expr, decreasing = TRUE), ]
  df <- df[!duplicated(df[[symbol_col]]), ]
  rownames(df) <- df[[symbol_col]]
  df[, c(symbol_col, expr_cols), drop = FALSE] |>
    dplyr::select(-dplyr::all_of(symbol_col))
}

# Build an id→symbol map from a SummarizedExperiment object's rowData.
build_id_map_from_se <- function(se, id_col = "gene_id", symbol_col = "gene_name", type_col = "gene_type") {
  if (!requireNamespace("SummarizedExperiment", quietly = TRUE)) {
    stop("Package 'SummarizedExperiment' is required.")
  }
  rd <- SummarizedExperiment::rowData(se)
  out_cols <- intersect(c(id_col, symbol_col, type_col), colnames(rd))
  if (length(out_cols) == 0) {
    stop("rowData does not contain expected columns: ", paste(c(id_col, symbol_col, type_col), collapse = ", "),
         "\nAvailable: ", paste(colnames(rd), collapse = ", "))
  }
  df <- as.data.frame(rd[, out_cols, drop = FALSE], stringsAsFactors = FALSE)
  if (symbol_col %in% colnames(df) && id_col %in% colnames(df)) {
    df <- df[!is.na(df[[id_col]]) & df[[id_col]] != "" &
                 !is.na(df[[symbol_col]]) & df[[symbol_col]] != "", , drop = FALSE]
  }
  df
}

# Extract and clean TCGA clinical metadata from a SummarizedExperiment object.
extract_tcga_clinical <- function(se) {
  if (!requireNamespace("SummarizedExperiment", quietly = TRUE)) {
    stop("Package 'SummarizedExperiment' is required.")
  }
  cd <- SummarizedExperiment::colData(se)
  clinical <- as.data.frame(cd, stringsAsFactors = FALSE)
  # Coerce list columns to character to avoid downstream issues
  for (col in colnames(clinical)) {
    if (is.list(clinical[[col]])) {
      clinical[[col]] <- vapply(clinical[[col]], function(x) paste(unlist(x), collapse = ";"), character(1))
    }
  }
  clinical
}

# Infer Tumor/Normal grouping from TCGA barcode (sample type code in positions 14-15).
infer_tcga_tumor_normal <- function(barcodes, tumor_label = "Tumor", normal_label = "Normal") {
  code <- as.numeric(substr(barcodes, 14, 15))
  ifelse(code < 10, tumor_label, normal_label)
}

# Prepare patient-level overall survival with an explicit endpoint audit.
prepare_tcga_survival <- function(clinical,
                                    barcode_col = "barcode",
                                    vital_col = "vital_status",
                                    death_days_col = "days_to_death",
                                    followup_days_col = "days_to_last_follow_up",
                                    tissue_col = "tissue_type", tumor_only = TRUE,
                                    patient_col = NULL, selected_samples = NULL,
                                    additional_followup_cols = NULL,
                                    exclusions_file = NULL) {
  required <- unique(c(barcode_col, vital_col, death_days_col, followup_days_col,
                       patient_col, additional_followup_cols))
  missing_cols <- setdiff(required, colnames(clinical))
  if (length(missing_cols)) stop("Missing survival columns: ", paste(missing_cols, collapse = ", "))
  out <- as.data.frame(clinical, stringsAsFactors = FALSE)
  barcode <- as.character(out[[barcode_col]])
  if (anyNA(barcode) || any(!nzchar(barcode)) || anyDuplicated(barcode)) {
    stop("Survival sample barcodes must be non-empty and unique.")
  }
  if (is.null(patient_col)) {
    if (any(!grepl("^TCGA-[[:alnum:]]{2}-[[:alnum:]]{4}-", barcode))) {
      stop("Non-TCGA sample identifiers require an explicit patient_col for patient-level survival.")
    }
    patient <- substr(barcode, 1, 12)
  } else patient <- trimws(as.character(out[[patient_col]]))
  if (anyNA(patient) || any(!nzchar(patient))) stop("Survival patient IDs cannot be missing or empty.")
  if (!is.null(selected_samples)) {
    if (anyNA(selected_samples) || anyDuplicated(selected_samples) ||
        length(setdiff(selected_samples, barcode))) stop("selected_samples must name unique available survival samples.")
  }
  num <- function(x) suppressWarnings(as.numeric(as.character(x)))
  death <- num(out[[death_days_col]])
  followup_values <- lapply(c(followup_days_col, additional_followup_cols), function(col) num(out[[col]]))
  followup <- do.call(pmax, c(followup_values, list(na.rm = TRUE)))
  vital <- toupper(trimws(as.character(out[[vital_col]])))
  reason <- rep(NA_character_, nrow(out))
  mark <- function(condition, label) {
    idx <- which(condition & is.na(reason))
    reason[idx] <<- label
  }
  if (!is.null(selected_samples)) mark(!barcode %in% selected_samples, "not_selected_sample")
  if (tumor_only) {
    if (is.null(tissue_col) || !tissue_col %in% names(out)) stop("tumor_only survival requires a tissue column.")
    tissue <- toupper(trimws(as.character(out[[tissue_col]])))
    mark(is.na(tissue) | tissue != "TUMOR", "not_tumor")
  }
  mark(is.na(vital) | !vital %in% c("ALIVE", "DEAD"), "unknown_vital_status")
  mark(vital == "DEAD" & (!is.finite(death) | death <= 0), "missing_or_invalid_death_time")
  mark(vital == "ALIVE" & (!is.finite(followup) | followup <= 0), "missing_or_invalid_followup_time")
  mark(vital == "ALIVE" & is.finite(death), "alive_with_death_time")
  mark(vital == "DEAD" & is.finite(death) & is.finite(followup) & followup > death,
       "followup_after_death")
  out$patient_id <- patient
  out$time <- ifelse(vital == "DEAD", death, followup)
  out$status <- ifelse(vital == "DEAD", 1L, ifelse(vital == "ALIVE", 0L, NA_integer_))
  retained <- which(is.na(reason))
  duplicate_patient <- duplicated(patient[retained]) | duplicated(patient[retained], fromLast = TRUE)
  if (any(duplicate_patient)) reason[retained[duplicate_patient]] <- "duplicate_patient_requires_selection"
  excluded <- data.frame(barcode = barcode[!is.na(reason)], patient_id = patient[!is.na(reason)],
    reason = reason[!is.na(reason)], vital_status = vital[!is.na(reason)],
    death_time = death[!is.na(reason)], followup_time = followup[!is.na(reason)], stringsAsFactors = FALSE)
  if (!is.null(exclusions_file)) {
    dir.create(dirname(exclusions_file), recursive = TRUE, showWarnings = FALSE)
    utils::write.csv(excluded, exclusions_file, row.names = FALSE)
  }
  if (any(duplicate_patient)) {
    stop("Multiple eligible samples for a survival patient. Supply selected_samples using a documented primary-sample rule; no automatic deduplication is performed.")
  }
  out <- out[is.na(reason), , drop = FALSE]
  attr(out, "exclusions") <- excluded
  attr(out, "endpoint") <- "overall_survival_days; alive=last_followup; dead=death_time; one_sample_per_patient"
  out
}

# Plot Kaplan-Meier curves for clinical variables.
run_clinical_km <- function(surv_df, clinical_df, var_cols,
                            outdir = ".", time_unit = "month",
                            method = "t.test", show_ns = FALSE) {
  if (!requireNamespace("survival", quietly = TRUE) || !requireNamespace("survminer", quietly = TRUE)) {
    stop("Packages 'survival' and 'survminer' are required for KM plots.")
  }
  dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
  results <- data.frame(variable = character(), type = character(), n = integer(), stringsAsFactors = FALSE)

  for (var in var_cols) {
    if (!var %in% colnames(clinical_df)) {
      warning("Clinical variable not found: ", var)
      next
    }
    if (!"barcode" %in% colnames(clinical_df)) {
      stop("clinical_df must contain a 'barcode' column to match surv_df.")
    }

    tmp <- clinical_df[, c("barcode", var), drop = FALSE]
    tmp <- tmp[!is.na(tmp[[var]]) & tmp[[var]] != "", , drop = FALSE]
    merged <- if (var %in% colnames(surv_df)) surv_df else merge(surv_df, tmp, by = "barcode", all.x = FALSE)
    merged <- merged[!is.na(merged[[var]]) & merged[[var]] != "", , drop = FALSE]
    if (nrow(merged) < 5) {
      warning("Too few samples with non-missing ", var, " for KM plot.")
      next
    }

    if (is.numeric(merged[[var]]) && dplyr::n_distinct(merged[[var]]) > 2) {
      merged[[var]] <- stratify_by_quantile(merged[[var]], n_groups = 2, labels = c("Low", "High"))
      type <- "continuous_split"
    } else {
      merged[[var]] <- factor(merged[[var]])
      type <- "categorical"
    }

    plot_km_by_group_pdf(
      merged,
      group_col = var,
      filename = file.path(outdir, paste0("KM_clinical_", var, ".pdf")),
      title = paste("KM survival by", var),
      time_unit = time_unit
    )

    results <- rbind(results, data.frame(variable = var, type = type, n = nrow(merged), stringsAsFactors = FALSE))
  }

  utils::write.csv(results, file.path(outdir, "clinical_KM_summary.csv"), row.names = FALSE)
  invisible(results)
}

# Plot Kaplan-Meier curve for a continuous variable split by median.
plot_km_by_median_pdf <- function(surv_df, value_col, filename,
                                   title = NULL, ylab = "Survival probability",
                                   xlab = "Time in months", time_unit = "month",
                                   xlim = NULL, ylim = c(0, 1), palette = c("#3c81ba", "#bb3835")) {
  if (!requireNamespace("survival", quietly = TRUE) || !requireNamespace("survminer", quietly = TRUE)) {
    stop("Packages 'survival' and 'survminer' are required for KM plots.")
  }
  if (!all(c("time", "status") %in% colnames(surv_df))) {
    stop("surv_df must contain 'time' and 'status' columns.")
  }
  if (!value_col %in% colnames(surv_df)) {
    stop("Value column not found: ", value_col)
  }

  plot_data <- surv_df[!is.na(surv_df[[value_col]]), ]
  if (nrow(plot_data) == 0) return(invisible(NULL))
  plot_data$Group <- ifelse(plot_data[[value_col]] > median(plot_data[[value_col]], na.rm = TRUE),
                            "High", "Low")

  if (time_unit == "month") {
    plot_data$time <- plot_data$time / 30.4375
  } else if (time_unit == "year") {
    plot_data$time <- plot_data$time / 365.25
  }

  fit <- survival::survfit(survival::Surv(time, status) ~ Group, data = plot_data)
  n_high <- sum(plot_data$Group == "High")
  n_low <- sum(plot_data$Group == "Low")

  p <- survminer::ggsurvplot(
    fit,
    data = plot_data,
    title = title %||% paste(value_col, "survival"),
    xlab = xlab,
    ylab = ylab,
    legend.title = value_col,
    legend.labs = c(paste0("High (N=", n_high, ")"), paste0("Low (N=", n_low, ")")),
    palette = palette,
    pval = TRUE,
    pval.size = 3,
    risk.table = TRUE,
    risk.table.height = 0.25,
    risk.table.y.text = FALSE,
    surv.scale = "percent",
    ggtheme = theme_publication(base_size = 8),
    xlim = xlim,
    ylim = ylim
  )

  save_pdf_device(filename, width = 7.2, height = 7.2, draw = function() print(p, newpage = FALSE))
  invisible(p)
}

# Plot expression of a single gene by group (tumor/normal or user-defined).
plot_tcga_gene_boxplot_pdf <- function(expr_df, gene, group_vec, filename,
                                       title = NULL, ylab = "log2(TPM+1)",
                                       method = "t.test", show_ns = FALSE,
                                       width = 6, height = 6) {
  if (!gene %in% rownames(expr_df)) {
    warning("Gene not found in expression matrix: ", gene)
    return(invisible(NULL))
  }
  plot_data <- data.frame(
    sample = colnames(expr_df),
    expression = as.numeric(expr_df[gene, ]),
    group = factor(group_vec)
  )
  comparisons <- utils::combn(levels(plot_data$group), 2, simplify = FALSE)

  p <- ggplot2::ggplot(plot_data, ggplot2::aes(x = group, y = expression, fill = group)) +
    ggplot2::geom_boxplot(outlier.shape = NA, alpha = 0.85, width = 0.55) +
    ggplot2::geom_jitter(width = 0.12, size = 2, shape = 21, color = "#222222", stroke = 0.25, fill = "white", alpha = 0.9) +
    ggplot2::labs(x = NULL, y = ylab, title = title %||% gene) +
    theme_publication(base_size = 8) +
    ggplot2::theme(legend.position = "none")
  if (length(comparisons) > 0) {
    p <- p + ggpubr::stat_compare_means(
      comparisons = comparisons,
      method = method,
      hide.ns = !show_ns,
      tip.length = 0.015,
      bracket.size = 0.4
    )
  }
  save_pdf_plot(p, filename, width = width, height = height)
  invisible(p)
}
