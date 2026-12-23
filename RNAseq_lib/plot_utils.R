# Plotting helpers for bulk RNA-seq templates. All helpers save editable PDFs.
# For color conventions and figure sizing see references/VISUALIZATION_STYLE_GUIDE.md.

# Return TRUE only when a PNG device can actually be opened. capabilities("cairo")
# can report TRUE even when the cairo/X11 shared libraries are broken (common on
# headless or partially-configured systems), so probe by opening a real device.
.has_working_cairo <- local({
  cache <- NULL
  function() {
    if (!is.null(cache)) return(cache)
    cache <<- isTRUE(tryCatch({
      if (!capabilities("cairo")) stop("no cairo")
      tmp <- tempfile(fileext = ".png")
      grDevices::png(tmp, type = "cairo")
      grDevices::dev.off()
      unlink(tmp)
      TRUE
    }, error = function(e) FALSE, warning = function(w) {
      # A warning while opening the device (e.g. "failed to load cairo DLL")
      # means cairo is not actually usable.
      FALSE
    }))
    cache
  }
})

# Only close explicitly owned device IDs. Existing devices belong to the user
# or notebook kernel; closing every open device interrupts their display state.
.close_leaked_devices <- function(device_ids = integer()) {
  for (device_id in intersect(device_ids, as.integer(grDevices::dev.list()))) {
    try(grDevices::dev.off(which = device_id), silent = TRUE)
  }
  invisible(NULL)
}

# Standard palette constants used across templates.
RNAseq_PALETTE <- list(
  up_regulated    = "#d6604d",
  down_regulated  = "#4393c3",
  not_significant = "#999999",
  group_two       = c("#6F6F6F", "#E07B54"),
  group_three     = c("#6F6F6F", "#E07B54", "#6D65A3"),
  heatmap_up      = "#b2182b",
  heatmap_down    = "#2166ac",
  heatmap_mid     = "#f7f7f7",
  gsea_activated  = "#C8473E",
  gsea_suppressed = "#3778A8"
)

# Journal-scale defaults are defined at final physical size rather than at a
# slide or notebook-preview size. 89 mm and 183 mm are conservative single- and
# double-column widths used by many Nature-family journals; target-journal
# instructions remain authoritative at submission.
RNAseq_FIGURE_SPEC <- list(
  single_column_width_mm = 89,
  double_column_width_mm = 183,
  max_height_mm = 247,
  base_text_pt = 8,
  small_text_pt = 6.5,
  panel_label_pt = 9,
  raster_dpi = 600,
  font_candidates = c("Arial", "Helvetica", "Liberation Sans", "DejaVu Sans")
)

mm_to_in <- function(x) as.numeric(x) / 25.4

publication_dimensions <- function(column = c("double", "single"), height_mm = 120) {
  column <- match.arg(column)
  width_mm <- if (column == "single") {
    RNAseq_FIGURE_SPEC$single_column_width_mm
  } else {
    RNAseq_FIGURE_SPEC$double_column_width_mm
  }
  if (!is.numeric(height_mm) || length(height_mm) != 1 ||
      !is.finite(height_mm) || height_mm <= 0 ||
      height_mm > RNAseq_FIGURE_SPEC$max_height_mm) {
    stop("`height_mm` must be a positive value no larger than ",
         RNAseq_FIGURE_SPEC$max_height_mm, " mm.")
  }
  c(width = mm_to_in(width_mm), height = mm_to_in(height_mm))
}

resolve_publication_font <- function(preferred = NULL) {
  requested <- unique(c(preferred, getOption("RNAseq.figure_family", NULL)))
  requested <- requested[!is.na(requested) & nzchar(requested)]
  # Generic sans maps to Helvetica-compatible faces across PDF, Cairo, SVG and
  # ragg devices. Auto-selecting an installed GUI font (for example Arial) is
  # unsafe because base PDF/PostScript devices may not have it registered.
  if (!length(requested)) return("sans")
  if (requireNamespace("systemfonts", quietly = TRUE)) {
    installed <- unique(systemfonts::system_fonts()$family)
    hit <- requested[tolower(requested) %in% tolower(installed)]
    if (length(hit)) return(installed[match(tolower(hit[[1]]), tolower(installed))])
  }
  # The generic family is portable on minimal Linux/CI systems and resolves to
  # an installed Helvetica-compatible sans face through the graphics device.
  "sans"
}

theme_publication <- function(base_size = RNAseq_FIGURE_SPEC$base_text_pt,
                              base_family = NULL) {
  base_family <- resolve_publication_font(base_family)
  ggplot2::theme_classic(base_size = base_size, base_family = base_family) +
    ggplot2::theme(
      panel.grid.major = ggplot2::element_blank(),
      panel.grid.minor = ggplot2::element_blank(),
      panel.border = ggplot2::element_blank(),
      axis.line = ggplot2::element_line(color = "black", linewidth = 0.35),
      axis.ticks = ggplot2::element_line(color = "black", linewidth = 0.35),
      axis.ticks.length = grid::unit(1.5, "mm"),
      axis.text = ggplot2::element_text(color = "black", size = base_size - 0.5),
      axis.title = ggplot2::element_text(color = "black", size = base_size),
      plot.title = ggplot2::element_text(
        color = "black", size = base_size + 1, face = "bold", hjust = 0,
        margin = ggplot2::margin(b = 4)
      ),
      plot.subtitle = ggplot2::element_text(
        color = "#4D4D4D", size = base_size - 0.5, hjust = 0,
        lineheight = 1.05, margin = ggplot2::margin(b = 5)
      ),
      plot.caption = ggplot2::element_text(
        color = "#595959", size = max(base_size - 1.5, 5), hjust = 0
      ),
      legend.background = ggplot2::element_rect(fill = NA, color = NA),
      legend.key = ggplot2::element_rect(fill = NA, color = NA),
      legend.text = ggplot2::element_text(size = max(base_size - 1, 5.5)),
      legend.title = ggplot2::element_text(size = max(base_size - 0.5, 6), face = "bold"),
      legend.box.margin = ggplot2::margin(0, 0, 0, 0),
      strip.background = ggplot2::element_rect(fill = "#F2F2F2", color = NA),
      strip.text = ggplot2::element_text(face = "bold", size = base_size - 0.5),
      plot.margin = ggplot2::margin(6, 8, 6, 6)
    )
}

make_group_colors <- function(group_levels) {
  n <- length(group_levels)
  if (n == 2) {
    colors <- c("#6F6F6F", "#E07B54")
  } else if (n == 3) {
    colors <- c("#6F6F6F", "#E07B54", "#6D65A3")
  } else if (n <= 9) {
    colors <- RColorBrewer::brewer.pal(n, "Set1")
  } else {
    colors <- grDevices::colorRampPalette(RColorBrewer::brewer.pal(9, "Set1"))(n)
  }
  stats::setNames(colors, group_levels)
}

.validate_figure_dimensions <- function(width, height) {
  if (!is.numeric(width) || length(width) != 1 || !is.finite(width) || width <= 0 ||
      !is.numeric(height) || length(height) != 1 || !is.finite(height) || height <= 0) {
    stop("Figure width and height must be finite positive values in inches.")
  }
  if (height > mm_to_in(RNAseq_FIGURE_SPEC$max_height_mm)) {
    warning(sprintf(
      "Figure height %.2f in exceeds the conservative journal-page height %.2f in; treat it as an analysis/supplementary archive figure.",
      height, mm_to_in(RNAseq_FIGURE_SPEC$max_height_mm)
    ))
  }
  invisible(TRUE)
}

.promote_validated_figure <- function(tmp, filename, min_bytes = 1500) {
  size <- file.info(tmp)$size
  if (!file.exists(tmp) || is.na(size) || size < min_bytes) {
    stop("Refusing to save an empty or incomplete figure: ", filename, call. = FALSE)
  }
  if (!file.rename(tmp, filename) && !file.copy(tmp, filename, overwrite = TRUE)) {
    stop("Could not promote validated figure to: ", filename, call. = FALSE)
  }
  invisible(filename)
}

.publication_pdf_device <- function(filename, width, height, bg = "white",
                                    family = resolve_publication_font(), ...) {
  if (.has_working_cairo()) {
    grDevices::cairo_pdf(filename, width = width, height = height,
                         family = family, bg = bg, ...)
  } else {
    # Base pdf() only accepts registered PostScript families. A font can be
    # present in systemfonts yet still be invalid for this device, so use its
    # portable built-in sans alias when Cairo embedding is unavailable.
    if (!family %in% names(grDevices::pdfFonts())) family <- "sans"
    grDevices::pdf(filename, width = width, height = height,
                   family = family, bg = bg, useDingbats = FALSE, ...)
  }
}

save_pdf_plot <- function(plot, filename, width = 7.2, height = 5.2,
                          base_family = NULL, bg = "white") {
  if (is.null(plot)) {
    message("Skipping PDF: plot object is NULL for ", filename)
    return(invisible(NULL))
  }
  .validate_figure_dimensions(width, height)
  dir.create(dirname(filename), showWarnings = FALSE, recursive = TRUE)
  # The device-native sans alias is Helvetica-compatible and is the most
  # portable PDF default; callers can request an installed family explicitly.
  family <- if (is.null(base_family)) "sans" else resolve_publication_font(base_family)
  if (!.has_working_cairo()) family <- "sans"
  plot <- tryCatch(
    plot + ggplot2::theme(text = ggplot2::element_text(family = family)),
    error = function(e) plot
  )
  # Write to a sibling temporary file first. If a plotting method errors while
  # the device is open (a common failure mode for enrichplot/patchwork objects),
  # no zero-content PDF is promoted to the canonical output path.
  tmp <- tempfile(
    pattern = paste0(".", basename(filename), "."),
    tmpdir = dirname(filename), fileext = ".pdf"
  )
  on.exit(unlink(tmp), add = TRUE)
  bg_value <- bg
  device <- function(filename, width, height, bg = bg_value, ...) {
    .publication_pdf_device(filename, width, height, bg = bg, family = family, ...)
  }
  ggplot2::ggsave(
    tmp, plot = plot, width = width, height = height, units = "in",
    device = device, bg = bg, limitsize = FALSE
  )
  .promote_validated_figure(tmp, filename)
  invisible(filename)
}

# Export a selected manuscript-facing ggplot as an editable PDF/SVG pair and,
# when requested, a 600-dpi TIFF or review PNG. The routine is intentionally opt-in so a
# routine analysis does not multiply every diagnostic figure into three files.
save_plot_bundle <- function(plot, filename_stem,
                             width_mm = RNAseq_FIGURE_SPEC$double_column_width_mm,
                             height_mm = 120,
                             formats = c("pdf", "svg"),
                             dpi = RNAseq_FIGURE_SPEC$raster_dpi,
                             base_family = NULL,
                             bg = "white") {
  formats <- unique(tolower(formats))
  unsupported <- setdiff(formats, c("pdf", "svg", "tiff", "png"))
  if (length(unsupported)) stop("Unsupported figure format(s): ", paste(unsupported, collapse = ", "))
  width <- mm_to_in(width_mm)
  height <- mm_to_in(height_mm)
  .validate_figure_dimensions(width, height)
  # Keep the same portable PDF font in vector and raster companions unless a
  # project explicitly requests another installed family.
  family <- if (is.null(base_family)) "sans" else resolve_publication_font(base_family)
  if (!.has_working_cairo()) family <- "sans"
  plot <- tryCatch(
    plot + ggplot2::theme(text = ggplot2::element_text(family = family)),
    error = function(e) plot
  )
  outputs <- character(0)

  if ("pdf" %in% formats) {
    outputs <- c(outputs, save_pdf_plot(
      plot, paste0(filename_stem, ".pdf"), width = width, height = height,
      base_family = family, bg = bg
    ))
  }
  if ("svg" %in% formats) {
    if (!requireNamespace("svglite", quietly = TRUE)) {
      stop("Package 'svglite' is required for editable SVG export.")
    }
    path <- paste0(filename_stem, ".svg")
    dir.create(dirname(path), showWarnings = FALSE, recursive = TRUE)
    ggplot2::ggsave(
      path, plot = plot, width = width, height = height, units = "in",
      device = svglite::svglite, bg = bg, limitsize = FALSE
    )
    outputs <- c(outputs, path)
  }
  if ("tiff" %in% formats) {
    if (!requireNamespace("ragg", quietly = TRUE)) {
      stop("Package 'ragg' is required for TIFF export.")
    }
    path <- paste0(filename_stem, ".tiff")
    ggplot2::ggsave(
      path, plot = plot, width = width, height = height, units = "in",
      device = ragg::agg_tiff, dpi = dpi, bg = bg, limitsize = FALSE,
      compression = "lzw"
    )
    outputs <- c(outputs, path)
  }
  if ("png" %in% formats) {
    if (!requireNamespace("ragg", quietly = TRUE)) {
      stop("Package 'ragg' is required for PNG export.")
    }
    path <- paste0(filename_stem, ".png")
    ggplot2::ggsave(
      path, plot = plot, width = width, height = height, units = "in",
      device = ragg::agg_png, dpi = min(dpi, 300), bg = bg, limitsize = FALSE
    )
    outputs <- c(outputs, path)
  }
  invisible(outputs)
}

# Safe device wrapper for ComplexHeatmap, pheatmap, Mfuzz and survival objects
# that are drawn with grid/base graphics rather than saved as a ggplot object.
save_pdf_device <- function(filename, width = 7.2, height = 5.2, draw,
                            base_family = NULL, bg = "white") {
  if (!is.function(draw)) stop("`draw` must be a zero-argument function.")
  .validate_figure_dimensions(width, height)
  dir.create(dirname(filename), showWarnings = FALSE, recursive = TRUE)
  # Grid/base plotting packages often create text grobs before the destination
  # device is opened. The native sans alias avoids pheatmap/ComplexHeatmap
  # font-type failures on mixed macOS/headless setups.
  family <- if (is.null(base_family)) "sans" else resolve_publication_font(base_family)
  previous_device <- as.integer(grDevices::dev.cur())
  owned_device <- integer()
  tmp <- tempfile(
    pattern = paste0(".", basename(filename), "."),
    tmpdir = dirname(filename), fileext = ".pdf"
  )
  on.exit({
    .close_leaked_devices(owned_device)
    if (previous_device %in% as.integer(grDevices::dev.list())) {
      grDevices::dev.set(previous_device)
    }
    unlink(tmp)
  }, add = TRUE)
  .publication_pdf_device(tmp, width = width, height = height, bg = bg, family = family)
  owned_device <- as.integer(grDevices::dev.cur())
  draw()
  grDevices::dev.off(which = owned_device)
  owned_device <- integer()
  .promote_validated_figure(tmp, filename)
  invisible(filename)
}

wrap_term_labels <- function(x, width = 45, max_lines = 2) {
  vapply(x, function(s) {
    s <- trimws(gsub("[[:space:]]+", " ", as.character(s)))
    lines <- strwrap(s, width = width)
    if (length(lines) > max_lines) {
      lines <- lines[seq_len(max_lines)]
      lines[max_lines] <- paste0(sub("[[:punct:][:space:]]+$", "", lines[max_lines]), "…")
    }
    paste(lines, collapse = "\n")
  }, character(1))
}

# Build readable, row-preserving enrichment labels. Distinct term IDs can share
# a Description (and KEGG can return missing descriptions), so label
# disambiguation must never delete biological terms from a figure data set.
make_enrich_display_labels <- function(df) {
  n <- nrow(df)
  if (n == 0) return(character(0))
  desc <- if ("Description" %in% colnames(df)) as.character(df$Description) else rep(NA_character_, n)
  ids <- if ("ID" %in% colnames(df)) as.character(df$ID) else rep(NA_character_, n)
  desc <- trimws(desc)
  ids <- trimws(ids)
  missing_desc <- is.na(desc) | !nzchar(desc)
  desc[missing_desc] <- ids[missing_desc]
  desc[is.na(desc) | !nzchar(desc)] <- "Unlabelled term"

  repeated <- duplicated(desc) | duplicated(desc, fromLast = TRUE)
  with_id <- repeated & !is.na(ids) & nzchar(ids)
  desc[with_id] <- paste0(desc[with_id], " [", ids[with_id], "]")
  make.unique(desc, sep = " · ")
}

parse_ratio_numeric <- function(x) {
  vapply(strsplit(as.character(x), "/"), function(z) {
    if (length(z) != 2) return(NA_real_)
    numerator <- suppressWarnings(as.numeric(z[1]))
    denominator <- suppressWarnings(as.numeric(z[2]))
    if (!is.finite(numerator) || !is.finite(denominator) || denominator == 0) return(NA_real_)
    numerator / denominator
  }, numeric(1))
}

zscore_rows <- function(mat, cap = 2) {
  mat <- as.matrix(mat)
  z <- t(scale(t(mat)))
  z[is.na(z)] <- 0
  if (!is.null(cap)) {
    z[z > cap] <- cap
    z[z < -cap] <- -cap
  }
  z
}

plot_pca_pdf <- function(vsd, group_levels, group_colors, filename, intgroup = "condition") {
  pca_data <- DESeq2::plotPCA(vsd, intgroup = intgroup, returnData = TRUE)
  pca_data[[intgroup]] <- factor(pca_data[[intgroup]], levels = group_levels)
  percent_var <- round(100 * attr(pca_data, "percentVar"))

  p <- ggplot2::ggplot(pca_data, ggplot2::aes(x = PC1, y = PC2, color = .data[[intgroup]], fill = .data[[intgroup]])) +
    ggplot2::geom_point(size = 2.6, alpha = 0.9, stroke = 0.25) +
    ggplot2::xlab(paste0("PC1: ", percent_var[1], "% variance")) +
    ggplot2::ylab(paste0("PC2: ", percent_var[2], "% variance")) +
    ggplot2::ggtitle("PCA of Gene Expression Profiles") +
    ggplot2::scale_color_manual(values = group_colors) +
    ggplot2::scale_fill_manual(values = group_colors) +
    theme_publication(base_size = 8) +
    ggplot2::theme(legend.position = "right", aspect.ratio = 1)

  if (all(table(pca_data[[intgroup]]) >= 3)) {
    p <- p + ggplot2::stat_ellipse(
      type = "norm", level = 0.95, geom = "polygon",
      alpha = 0.10, linewidth = 0.35, show.legend = FALSE
    )
  }
  save_pdf_plot(p, filename, width = 7.2, height = 5.4)
  invisible(p)
}

plot_sample_distance_pdf <- function(vsd, filename) {
  sample_dists <- stats::dist(t(SummarizedExperiment::assay(vsd)))
  sample_dist_matrix <- as.matrix(sample_dists)
  rownames(sample_dist_matrix) <- colnames(vsd)
  colnames(sample_dist_matrix) <- colnames(vsd)
  colors <- grDevices::colorRampPalette(rev(RColorBrewer::brewer.pal(9, "Blues")))(255)
  previous_device <- as.integer(grDevices::dev.cur())
  p <- pheatmap::pheatmap(
    sample_dist_matrix,
    clustering_distance_rows = sample_dists,
    clustering_distance_cols = sample_dists,
    col = colors,
    main = "Sample-to-Sample Distance Heatmap",
    display_numbers = TRUE,
    number_format = "%.1f",
    fontsize = 7,
    fontsize_number = 6.5,
    border_color = NA,
    silent = TRUE
  )
  if (previous_device %in% as.integer(grDevices::dev.list())) grDevices::dev.set(previous_device)
  save_pdf_device(filename, width = 7.2, height = 5.4, draw = function() {
    grid::grid.newpage()
    grid::grid.draw(p$gtable)
  })
  invisible(p)
}

plot_sample_qc_pdf <- function(sample_qc, filename, group_colors = NULL) {
  qc_long <- tidyr::pivot_longer(
    sample_qc,
    cols = c("library_size", "detected_genes", "zero_fraction", "median_sample_correlation"),
    names_to = "metric",
    values_to = "value"
  )
  qc_long$sample <- factor(qc_long$sample, levels = sample_qc$sample)

  p <- ggplot2::ggplot(qc_long, ggplot2::aes(x = sample, y = value, fill = group)) +
    ggplot2::geom_col(width = 0.75) +
    ggplot2::facet_wrap(~ metric, scales = "free_y", ncol = 1) +
    ggplot2::labs(x = NULL, y = NULL, title = "Sample-level QC Metrics") +
    theme_publication(base_size = 7.5) +
    ggplot2::theme(
      axis.text.x = ggplot2::element_text(angle = 45, hjust = 1),
      legend.position = "top"
    )
  if (!is.null(group_colors) && "group" %in% colnames(sample_qc)) {
    p <- p + ggplot2::scale_fill_manual(values = group_colors, na.value = "#999999")
  }
  save_pdf_plot(p, filename, width = min(12, max(7.2, 0.45 * nrow(sample_qc))), height = 8)
  invisible(p)
}

plot_sample_correlation_pdf <- function(sample_qc, filename) {
  sample_cor <- attr(sample_qc, "sample_cor")
  if (is.null(sample_cor)) return(invisible(NULL))
  diag(sample_cor) <- 1
  previous_device <- as.integer(grDevices::dev.cur())
  p <- pheatmap::pheatmap(
    sample_cor,
    color = grDevices::colorRampPalette(rev(RColorBrewer::brewer.pal(9, "RdBu")))(255),
    main = "Sample Spearman Correlation",
    fontsize = 7,
    border_color = NA,
    silent = TRUE
  )
  if (previous_device %in% as.integer(grDevices::dev.list())) grDevices::dev.set(previous_device)
  save_pdf_device(filename, width = 7.2, height = 5.4, draw = function() {
    grid::grid.newpage()
    grid::grid.draw(p$gtable)
  })
  invisible(sample_cor)
}

plot_count_distribution_pdf <- function(count_data, filename, max_points_per_sample = NULL) {
  count_df <- as.data.frame(count_data, check.names = FALSE)
  count_df$gene <- rownames(count_df)
  count_long <- tidyr::pivot_longer(count_df, cols = -gene, names_to = "sample", values_to = "count")
  count_long$log10_count <- log10(count_long$count + 1)
  if (!is.null(max_points_per_sample)) {
    warning("`max_points_per_sample` is deprecated: boxplot summaries now use all genes.")
  }
  p <- ggplot2::ggplot(count_long, ggplot2::aes(x = sample, y = log10_count)) +
    ggplot2::geom_boxplot(outlier.shape = NA, width = 0.65, fill = "#B7D7E8", color = "black") +
    ggplot2::labs(x = NULL, y = "log10(count + 1)", title = "Raw Count Distribution by Sample") +
    theme_publication(base_size = 7.5) +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))
  save_pdf_plot(p, filename, width = min(12, max(7.2, 0.45 * ncol(count_data))), height = 4.8)
  invisible(p)
}

plot_filter_retention_pdf <- function(retention_df, filename) {
  p <- ggplot2::ggplot(retention_df, ggplot2::aes(x = sample, y = retained_count_fraction)) +
    ggplot2::geom_col(fill = "#7AA6C2", width = 0.75) +
    ggplot2::scale_y_continuous(labels = scales::percent_format(accuracy = 1), limits = c(0, 1)) +
    ggplot2::labs(x = NULL, y = "Retained count fraction", title = "Library Size Retained After Gene Filtering") +
    theme_publication(base_size = 7.5) +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))
  save_pdf_plot(p, filename, width = min(12, max(7.2, 0.45 * nrow(retention_df))), height = 4.8)
  invisible(p)
}

plot_deg_summary_pdf <- function(deg_summary, filename, threshold_col = "Threshold") {
  has_threshold <- threshold_col %in% colnames(deg_summary)
  deg_long <- tidyr::pivot_longer(deg_summary, cols = c("UP", "DOWN"), names_to = "Change", values_to = "Number")
  p <- ggplot2::ggplot(deg_long, ggplot2::aes(x = Comparison, y = Number, fill = Change)) +
    ggplot2::geom_col(position = "dodge", width = 0.7) +
    ggplot2::geom_text(
      ggplot2::aes(label = Number),
      position = ggplot2::position_dodge(width = 0.7),
      vjust = -0.35, size = 2.6, fontface = "bold"
    ) +
    ggplot2::scale_fill_manual(values = c("UP" = "#d6604d", "DOWN" = "#4393c3")) +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0, 0.14))) +
    ggplot2::labs(x = NULL, y = "Number of DEGs", title = "DEG Statistics") +
    theme_publication(base_size = 7.5) +
    ggplot2::theme(legend.position = "top", axis.text.x = ggplot2::element_text(angle = 25, hjust = 1))
  if (has_threshold) {
    p <- p + ggplot2::facet_wrap(~ .data[[threshold_col]], scales = "free_x")
  }
  save_pdf_plot(
    p, filename,
    width = min(12, max(7.2, ifelse(has_threshold, 2.45 * length(unique(deg_summary[[threshold_col]])), 6))),
    height = 4.8
  )
  invisible(p)
}

plot_lfc_strategy_summary_pdf <- function(lfc_strategy_summary, filename) {
  if (is.null(lfc_strategy_summary) || nrow(lfc_strategy_summary) == 0) return(invisible(NULL))
  strategy_levels <- unique(lfc_strategy_summary$lfc_strategy)
  lfc_strategy_summary$lfc_strategy <- factor(lfc_strategy_summary$lfc_strategy, levels = strategy_levels)
  p <- ggplot2::ggplot(
    lfc_strategy_summary,
    ggplot2::aes(x = Comparison, y = Total, fill = lfc_strategy)
  ) +
    ggplot2::geom_col(position = ggplot2::position_dodge(width = 0.75), width = 0.68) +
    ggplot2::geom_text(
      ggplot2::aes(label = Total),
      position = ggplot2::position_dodge(width = 0.75),
      vjust = -0.35,
      size = 2.6,
      fontface = "bold"
    ) +
    ggplot2::facet_wrap(~ Threshold, scales = "free_x") +
    ggplot2::scale_fill_manual(values = c("raw" = "#7AA6C2", "shrunken" = "#D9896A"), drop = FALSE) +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0, 0.14))) +
    ggplot2::labs(x = NULL, y = "Number of DEGs", fill = "LFC strategy", title = "Raw vs Shrunken LFC DEG Counts") +
    theme_publication(base_size = 7.5) +
    ggplot2::theme(legend.position = "top", axis.text.x = ggplot2::element_text(angle = 25, hjust = 1))
  save_pdf_plot(
    p, filename,
    width = min(12, max(7.2, 2.45 * length(unique(lfc_strategy_summary$Threshold)))),
    height = 4.8
  )
  invisible(p)
}

plot_volcano_pdf <- function(res_df, comp_name, pvalue_thresh, log2fc_thresh, filename, pvalue_column = "padj", lfc_column = "log2FoldChange") {
  validate_pvalue_column(res_df, pvalue_column)
  validate_lfc_column(res_df, lfc_column)
  res <- res_df[!is.na(res_df[[pvalue_column]]) & !is.na(res_df[[lfc_column]]), ]
  label_column <- if ("gene_symbol" %in% names(res) && any(!is.na(res$gene_symbol) & nzchar(res$gene_symbol))) "gene_symbol" else "gene_name"
  labels <- as.character(res[[label_column]])
  labels[is.na(labels) | !nzchar(labels)] <- ""
  top_genes <- res |>
    dplyr::filter(.data[[pvalue_column]] < pvalue_thresh, abs(.data[[lfc_column]]) > log2fc_thresh) |>
    dplyr::arrange(.data[[pvalue_column]]) |>
    utils::head(15) |>
    dplyr::pull(.data[[label_column]])
  top_genes <- top_genes[!is.na(top_genes) & nzchar(top_genes)]

  keyvals <- rep("darkgrey", nrow(res))
  names(keyvals) <- rep("Not-significant", nrow(res))
  keyvals[res[[lfc_column]] > log2fc_thresh & res[[pvalue_column]] < pvalue_thresh] <- "#d6604d"
  names(keyvals)[res[[lfc_column]] > log2fc_thresh & res[[pvalue_column]] < pvalue_thresh] <- "Up-regulated"
  keyvals[res[[lfc_column]] < -log2fc_thresh & res[[pvalue_column]] < pvalue_thresh] <- "#4393c3"
  names(keyvals)[res[[lfc_column]] < -log2fc_thresh & res[[pvalue_column]] < pvalue_thresh] <- "Down-regulated"
  max_fc <- max(abs(res[[lfc_column]]), na.rm = TRUE)

  p <- EnhancedVolcano::EnhancedVolcano(
    res,
    lab = labels,
    x = lfc_column,
    y = pvalue_column,
    selectLab = top_genes,
    max.overlaps = 30,
    drawConnectors = TRUE,
    widthConnectors = 0.4,
    boxedLabels = FALSE,
    xlim = c(-max_fc * 1.1, max_fc * 1.1),
    title = gsub("_", " ", comp_name, fixed = TRUE),
    subtitle = NULL,
    caption = NULL,
    pCutoff = pvalue_thresh,
    FCcutoff = log2fc_thresh,
    xlab = bquote(~Log[2]~"fold change"),
    ylab = bquote(~-Log[10]~.(pvalue_column)),
    pointSize = 1.25,
    labSize = 3,
    titleLabSize = 9,
    subtitleLabSize = 7,
    captionLabSize = 6,
    legendLabSize = 7,
    legendIconSize = 3,
    colCustom = keyvals,
    colAlpha = 4/5,
    legendPosition = "bottom"
  )
  p <- p + theme_publication(base_size = 8) +
    ggplot2::labs(color = NULL) +
    ggplot2::guides(color = ggplot2::guide_legend(title = NULL)) +
    ggplot2::theme(
      legend.position = "bottom",
      legend.title = ggplot2::element_blank(),
      plot.subtitle = ggplot2::element_blank(),
      plot.caption = ggplot2::element_blank(),
      plot.margin = ggplot2::margin(8, 10, 8, 8)
    )
  save_pdf_plot(p, filename, width = 7.2, height = 6.2)
  invisible(p)
}

plot_expression_heatmap_pdf <- function(mat, filename, title = NULL, group = NULL, group_levels = NULL,
                                        group_colors = NULL, scale_rows = TRUE, z_cap = 2,
                                        show_row_names = TRUE, show_column_names = FALSE,
                                        row_font_size = 7, column_font_size = 8,
                                        cluster_rows = TRUE, cluster_columns = TRUE,
                                        column_split = TRUE, width = mm_to_in(183), height = mm_to_in(247),
                                        heatmap_name = "Z-score") {
  mat <- as.matrix(mat)
  if (nrow(mat) == 0 || ncol(mat) == 0) return(invisible(NULL))
  plot_mat <- if (scale_rows) zscore_rows(mat, cap = z_cap) else mat
  col_breaks <- if (scale_rows) c(-z_cap, 0, z_cap) else stats::quantile(plot_mat, c(0.02, 0.5, 0.98), na.rm = TRUE)
  if (length(unique(col_breaks)) < 3) {
    center <- stats::median(plot_mat, na.rm = TRUE)
    span <- max(abs(plot_mat - center), na.rm = TRUE)
    if (!is.finite(span) || span == 0) span <- 1
    col_breaks <- c(center - span, center, center + span)
  }
  col_fun <- circlize::colorRamp2(col_breaks, c("#2166ac", "white", "#b2182b"))

  top_annotation <- NULL
  split_vec <- NULL
  if (!is.null(group)) {
    group <- factor(group, levels = group_levels %||% unique(group))
    top_annotation <- ComplexHeatmap::HeatmapAnnotation(
      Group = group,
      col = if (!is.null(group_colors)) list(Group = group_colors) else NULL,
      annotation_name_side = "left"
    )
    if (isTRUE(column_split)) split_vec <- group
  }

  ht <- ComplexHeatmap::Heatmap(
    plot_mat,
    name = heatmap_name,
    col = col_fun,
    top_annotation = top_annotation,
    cluster_rows = cluster_rows,
    cluster_columns = cluster_columns,
    column_split = split_vec,
    cluster_column_slices = FALSE,
    show_row_names = show_row_names,
    show_column_names = show_column_names,
    show_row_dend = FALSE,
    show_column_dend = FALSE,
    row_names_gp = grid::gpar(fontsize = row_font_size, fontfamily = "sans"),
    column_names_gp = grid::gpar(fontsize = column_font_size, fontfamily = "sans"),
    column_title = title,
    # Rasterization goes through ImageMagick, which needs a working graphics
    # device. Disable it when no usable cairo device exists (e.g. minimal or
    # headless systems) so the heatmap still renders instead of erroring.
    use_raster = nrow(plot_mat) > 500 && .has_working_cairo(),
    show_heatmap_legend = TRUE,
        heatmap_legend_param = list(
          title = heatmap_name,
          title_gp = grid::gpar(col = "black", cex = 0.75),
          title_position = "leftcenter-rot"
        )
  )
  save_pdf_device(filename, width = width, height = height, draw = function() {
    ComplexHeatmap::draw(ht, heatmap_legend_side = "right", annotation_legend_side = "right")
  })
  invisible(ht)
}

# Plot the two effect axes used by expression-reversal analysis. The x-axis is
# Disease vs Normal and the y-axis is Intervention vs Disease, so candidates
# with opposing effects occupy the two reversal quadrants.
plot_reversal_quadrant_pdf <- function(reversal_table, filename,
                                       title = "Expression reversal across contrasts",
                                       label_column = NULL, max_labels = 12,
                                       width = 7.2, height = 6.5,
                                       candidate_column = "reversal_candidate",
                                       direction_column = "reversal_direction",
                                       candidate_label = "directional reversal candidates") {
  required <- c("disease_log2FoldChange", "intervention_log2FoldChange",
                candidate_column, direction_column)
  missing <- setdiff(required, colnames(reversal_table))
  if (length(missing)) stop("Reversal quadrant table is missing: ", paste(missing, collapse = ", "))
  df <- as.data.frame(reversal_table, stringsAsFactors = FALSE)
  df <- df[is.finite(df$disease_log2FoldChange) & is.finite(df$intervention_log2FoldChange), , drop = FALSE]
  if (!nrow(df)) return(invisible(NULL))
  df$point_class <- "other"
  df$point_class[df[[candidate_column]] & df[[direction_column]] == "reversed_up"] <- "reversed_up"
  df$point_class[df[[candidate_column]] & df[[direction_column]] == "reversed_down"] <- "reversed_down"
  df$point_class <- factor(df$point_class, levels = c("other", "reversed_up", "reversed_down"))
  if (is.null(label_column) || !label_column %in% colnames(df)) {
    label_column <- if ("gene_symbol" %in% colnames(df) &&
                        any(!is.na(df$gene_symbol) & nzchar(df$gene_symbol))) "gene_symbol" else "feature_id"
  }
  label_df <- df[df[[candidate_column]] & !is.na(df[[label_column]]) & nzchar(df[[label_column]]), , drop = FALSE]
  if (nrow(label_df) && all(c("disease_padj", "intervention_padj") %in% colnames(label_df))) {
    label_df$.label_score <- pmax(label_df$disease_padj, label_df$intervention_padj, na.rm = TRUE)
    label_df <- label_df[order(label_df$.label_score, -abs(label_df$disease_log2FoldChange),
                               -abs(label_df$intervention_log2FoldChange)), , drop = FALSE]
  }
  label_df <- utils::head(label_df, max(0L, as.integer(max_labels)))
  p <- ggplot2::ggplot(df, ggplot2::aes(x = .data$disease_log2FoldChange,
                                        y = .data$intervention_log2FoldChange,
                                        color = .data$point_class)) +
    ggplot2::geom_hline(yintercept = 0, color = "#777777", linewidth = 0.35) +
    ggplot2::geom_vline(xintercept = 0, color = "#777777", linewidth = 0.35) +
    ggplot2::geom_point(size = 1.25, alpha = 0.62, na.rm = TRUE) +
    ggplot2::scale_color_manual(values = c(other = "#BDBDBD", reversed_up = "#D6604D",
                                           reversed_down = "#4393C3"), drop = FALSE) +
    ggplot2::labs(
      title = title,
      subtitle = paste0(sum(df[[candidate_column]], na.rm = TRUE), " ", candidate_label),
      x = "Disease vs Normal (log2FC)", y = "Intervention vs Disease (log2FC)",
      color = NULL
    ) +
    theme_publication(base_size = 9) +
    ggplot2::theme(legend.position = "top", plot.margin = ggplot2::margin(8, 18, 8, 8))
  if (nrow(label_df)) {
    p <- p + ggrepel::geom_text_repel(
      data = label_df,
      ggplot2::aes(label = .data[[label_column]]),
      size = 2.7, max.overlaps = Inf, box.padding = 0.35,
      point.padding = 0.15, min.segment.length = 0, show.legend = FALSE
    )
  }
  save_pdf_plot(p, filename, width = width, height = height)
  invisible(p)
}

# WGCNA uses base graphics, so keep its diagnostic figures under the same
# transactional device, typography, colour, and final-size contract as ggplot
# and ComplexHeatmap outputs.
plot_wgcna_sample_tree_pdf <- function(sample_tree, filename,
                                       width = mm_to_in(183), height = 4.5) {
  save_pdf_device(filename, width = width, height = height, draw = function() {
    old_par <- graphics::par(
      family = "sans", bty = "l", las = 1,
      mar = c(4.2, 4.2, 2.2, 0.8), mgp = c(2.4, 0.7, 0),
      cex.axis = 0.78, cex.lab = 0.88, cex.main = 0.95
    )
    on.exit(graphics::par(old_par), add = TRUE)
    graphics::plot(sample_tree, main = "Sample clustering", sub = "", xlab = "",
                   hang = -0.05)
  })
  invisible(filename)
}

plot_wgcna_soft_threshold_pdf <- function(sft, selected_power = NULL, filename,
                                          width = mm_to_in(183), height = 3.7) {
  fit <- sft$fitIndices
  if (is.null(fit) || nrow(fit) == 0) return(invisible(NULL))
  signal <- RNAseq_PALETTE$gsea_suppressed
  threshold <- RNAseq_PALETTE$gsea_activated
  save_pdf_device(filename, width = width, height = height, draw = function() {
    old_par <- graphics::par(
      family = "sans", mfrow = c(1, 2), bty = "l", las = 1,
      mar = c(4.2, 4.0, 2.2, 0.8), mgp = c(2.35, 0.7, 0),
      cex.axis = 0.72, cex.lab = 0.82, cex.main = 0.9
    )
    on.exit(graphics::par(old_par), add = TRUE)
    signed_fit <- -sign(fit[, 3]) * fit[, 2]
    graphics::plot(fit[, 1], signed_fit, xlab = "Soft-threshold power",
                   ylab = "Signed scale-free fit (R²)", type = "n",
                   main = "Scale-free topology")
    graphics::text(fit[, 1], signed_fit, labels = fit[, 1], col = signal, cex = 0.72)
    graphics::abline(h = 0.8, col = threshold, lty = 2, lwd = 0.8)
    if (!is.null(selected_power) && is.finite(selected_power)) {
      graphics::abline(v = selected_power, col = "#555555", lty = 3, lwd = 0.7)
    }
    graphics::plot(fit[, 1], fit[, 5], xlab = "Soft-threshold power",
                   ylab = "Mean connectivity", type = "n",
                   main = "Network connectivity")
    graphics::text(fit[, 1], fit[, 5], labels = fit[, 1], col = signal, cex = 0.72)
    if (!is.null(selected_power) && is.finite(selected_power)) {
      graphics::abline(v = selected_power, col = "#555555", lty = 3, lwd = 0.7)
    }
  })
  invisible(filename)
}

plot_wgcna_module_dendrogram_pdf <- function(net, module_colors, filename,
                                              width = mm_to_in(183), height = 4.5) {
  save_pdf_device(filename, width = width, height = height, draw = function() {
    old_par <- graphics::par(
      family = "sans", mar = c(3.2, 4.1, 2.2, 0.8), mgp = c(2.3, 0.7, 0),
      cex.axis = 0.72, cex.lab = 0.82, cex.main = 0.9
    )
    on.exit(graphics::par(old_par), add = TRUE)
    WGCNA::plotDendroAndColors(
      net$dendrograms[[1]], module_colors[net$blockGenes[[1]]], "Module colors",
      dendroLabels = FALSE, hang = 0.03, addGuide = TRUE,
      main = "Gene dendrogram and detected modules"
    )
  })
  invisible(filename)
}

plot_wgcna_module_trait_heatmap_pdf <- function(module_trait_cor, module_trait_p,
                                                 filename, title = "Module–trait relationships") {
  if (is.null(module_trait_cor) || length(module_trait_cor) == 0) return(invisible(NULL))
  text_matrix <- paste(signif(module_trait_cor, 2), "\n(", signif(module_trait_p, 1), ")", sep = "")
  width <- min(mm_to_in(183), max(mm_to_in(89), 1.9 + 0.55 * ncol(module_trait_cor)))
  height <- min(mm_to_in(247), max(4.2, 1.8 + 0.30 * nrow(module_trait_cor)))
  text_cex <- max(0.48, min(0.72, 7 / max(nrow(module_trait_cor), ncol(module_trait_cor))))
  longest_x_label <- max(nchar(colnames(module_trait_cor)), 0)
  bottom_margin <- if (longest_x_label > 12) 8.8 else 5.8
  save_pdf_device(filename, width = width, height = height, draw = function() {
    old_par <- graphics::par(
      family = "sans", mar = c(bottom_margin, 6.0, 2.3, 2.0),
      cex.axis = 0.72, cex.lab = 0.82, cex.main = 0.9
    )
    on.exit(graphics::par(old_par), add = TRUE)
    WGCNA::labeledHeatmap(
      Matrix = module_trait_cor,
      xLabels = colnames(module_trait_cor),
      yLabels = rownames(module_trait_cor),
      ySymbols = rownames(module_trait_cor),
      colorLabels = FALSE,
      colors = WGCNA::blueWhiteRed(50),
      textMatrix = text_matrix,
      setStdMargins = FALSE,
      cex.text = text_cex,
      zlim = c(-1, 1),
      main = title
    )
  })
  invisible(filename)
}

`%||%` <- function(x, y) if (is.null(x)) y else x

format_p_for_label <- function(p) {
  ifelse(is.na(p), "NA", ifelse(p < 0.001, formatC(p, format = "e", digits = 2), sprintf("%.3f", p)))
}

# Compact significance stars for an adjusted p-value vector (ns/*/**/***). Used
# by the group plot helpers when `label_style = "stars"` is requested, which is
# easier to read than the full "p.adj=...\nDelta=..." label on small or
# many-comparison facets.
format_p_stars <- function(p) {
  ifelse(is.na(p), "ns",
    ifelse(p < 0.001, "***", ifelse(p < 0.01, "**",
      ifelse(p < 0.05, "*", "ns"))))
}

pairwise_effect_table <- function(data, value_col, group_col, comparisons = NULL,
                                  facet_col = NULL, method = "t.test", p_adjust_method = "BH",
                                  pair_col = NULL) {
  df <- data[!is.na(data[[value_col]]) & !is.na(data[[group_col]]), , drop = FALSE]
  if (is.null(comparisons)) {
    comparisons <- utils::combn(levels(factor(df[[group_col]])), 2, simplify = FALSE)
  }
  facets <- if (is.null(facet_col)) NA_character_ else unique(as.character(df[[facet_col]]))
  rows <- list()
  for (facet in facets) {
    sub_df <- if (is.null(facet_col)) df else df[as.character(df[[facet_col]]) == facet, , drop = FALSE]
    value_range <- range(sub_df[[value_col]], na.rm = TRUE)
    value_span <- diff(value_range)
    if (!is.finite(value_span) || value_span == 0) value_span <- max(abs(value_range), na.rm = TRUE) * 0.1 + 1
    for (i in seq_along(comparisons)) {
      pair <- comparisons[[i]]
      if (!is.null(pair_col)) {
        # Paired mode: keep only complete pairs and test within-pair
        # differences. A pair id duplicated within a group keeps its first
        # occurrence; pairing structure should be validated upstream.
        sub1 <- sub_df[sub_df[[group_col]] == pair[1], , drop = FALSE]
        sub2 <- sub_df[sub_df[[group_col]] == pair[2], , drop = FALSE]
        common_pairs <- intersect(as.character(sub1[[pair_col]]), as.character(sub2[[pair_col]]))
        x1 <- sub1[match(common_pairs, as.character(sub1[[pair_col]])), value_col, drop = TRUE]
        x2 <- sub2[match(common_pairs, as.character(sub2[[pair_col]])), value_col, drop = TRUE]
      } else {
        x1 <- sub_df[sub_df[[group_col]] == pair[1], value_col, drop = TRUE]
        x2 <- sub_df[sub_df[[group_col]] == pair[2], value_col, drop = TRUE]
      }
      if (length(stats::na.omit(x1)) < 2 || length(stats::na.omit(x2)) < 2) next
      p_val <- tryCatch({
        if (method == "wilcox.test") {
          stats::wilcox.test(x1, x2, paired = !is.null(pair_col))$p.value
        } else {
          stats::t.test(x1, x2, paired = !is.null(pair_col))$p.value
        }
      }, error = function(e) NA_real_)
      rows[[length(rows) + 1]] <- data.frame(
        group1 = pair[1],
        group2 = pair[2],
        p = p_val,
        mean1 = mean(x1, na.rm = TRUE),
        mean2 = mean(x2, na.rm = TRUE),
        delta = mean(x2, na.rm = TRUE) - mean(x1, na.rm = TRUE),
        y.position = max(value_range, na.rm = TRUE) + value_span * (0.12 + 0.12 * (i - 1)),
        stringsAsFactors = FALSE
      )
      if (!is.null(facet_col)) rows[[length(rows)]][[facet_col]] <- facet
    }
  }
  if (length(rows) == 0) return(data.frame())
  out <- dplyr::bind_rows(rows)
  if (!is.null(facet_col) && facet_col %in% colnames(out)) {
    out <- out |>
      dplyr::group_by(.data[[facet_col]]) |>
      dplyr::mutate(p.adj = stats::p.adjust(p, method = p_adjust_method)) |>
      dplyr::ungroup()
  } else {
    out$p.adj <- stats::p.adjust(out$p, method = p_adjust_method)
  }
  out$label <- paste0("p.adj=", format_p_for_label(out$p.adj), "\nDelta=", sprintf("%.2f", out$delta))
  out
}

# Validate a caller-supplied pairwise table and add plot positions when absent.
# This lets figures reuse the exact multiplicity correction reported in a result
# table (for example, one global BH pass across a pathway panel) instead of
# silently recomputing a different per-facet correction.
.prepare_plot_stat_table <- function(stat_table, data, value_col, facet_col = NULL,
                                     label_style = c("full", "stars")) {
  label_style <- match.arg(label_style)
  stat_tbl <- as.data.frame(stat_table)
  if (nrow(stat_tbl) == 0) return(stat_tbl)
  required <- c("group1", "group2")
  if (!is.null(facet_col)) required <- c(required, facet_col)
  missing_cols <- setdiff(required, colnames(stat_tbl))
  if (length(missing_cols) > 0) {
    stop("`stat_table` is missing columns: ", paste(missing_cols, collapse = ", "))
  }
  p_col <- if ("p.adj" %in% colnames(stat_tbl)) "p.adj" else if ("padj" %in% colnames(stat_tbl)) "padj" else NULL
  if (is.null(p_col) && !"label" %in% colnames(stat_tbl)) {
    stop("`stat_table` must contain `p.adj`, `padj`, or a preformatted `label` column.")
  }
  if (!is.null(p_col)) {
    if (label_style == "stars") {
      stat_tbl$label <- format_p_stars(stat_tbl[[p_col]])
    } else if (!"label" %in% colnames(stat_tbl)) {
      delta_text <- if ("delta" %in% colnames(stat_tbl)) {
        prefix <- if ("effect_type" %in% names(stat_tbl)) {
          ifelse(grepl("adjusted", stat_tbl$effect_type, ignore.case = TRUE), "Adjusted delta", "Delta")
        } else "Delta"
        paste0("\n", prefix, " (", stat_tbl$group2, "-", stat_tbl$group1, ")=", sprintf("%.2f", stat_tbl$delta))
      } else ""
      stat_tbl$label <- paste0("p.adj=", format_p_for_label(stat_tbl[[p_col]]), delta_text)
    }
  }
  if (!"y.position" %in% colnames(stat_tbl)) {
    stat_tbl$y.position <- NA_real_
    facets <- if (is.null(facet_col)) NA_character_ else unique(as.character(stat_tbl[[facet_col]]))
    for (facet in facets) {
      stat_idx <- if (is.null(facet_col)) seq_len(nrow(stat_tbl)) else which(as.character(stat_tbl[[facet_col]]) == facet)
      plot_values <- if (is.null(facet_col)) data[[value_col]] else data[[value_col]][as.character(data[[facet_col]]) == facet]
      plot_values <- plot_values[is.finite(plot_values)]
      if (length(plot_values) == 0) next
      value_range <- range(plot_values)
      value_span <- diff(value_range)
      if (!is.finite(value_span) || value_span == 0) value_span <- max(abs(value_range)) * 0.1 + 1
      # Multi-line effect labels need more space than one-line P annotations.
      step <- if (any(grepl("\n", stat_tbl$label[stat_idx], fixed = TRUE))) 0.28 else 0.16
      stat_tbl$y.position[stat_idx] <- max(value_range) + value_span * step * seq_along(stat_idx)
    }
  }
  stat_tbl
}

plot_group_boxplot_pdf <- function(data, value_col, group_col, filename, facet_col = NULL,
                                   comparisons = NULL, method = "t.test", p_adjust_method = "BH",
                                   title = NULL, ylab = NULL, group_colors = NULL,
                                   show_ns = TRUE, width = 7, height = 6,
                                   label_style = c("full", "stars"),
                                   stat_table = NULL, pair_col = NULL) {
  label_style <- match.arg(label_style)
  plot_data <- data
  plot_data[[group_col]] <- factor(plot_data[[group_col]], levels = levels(factor(plot_data[[group_col]])))
  stat_tbl <- if (is.null(stat_table)) {
    pairwise_effect_table(
      plot_data, value_col = value_col, group_col = group_col,
      comparisons = comparisons, facet_col = facet_col,
      method = method, p_adjust_method = p_adjust_method,
      pair_col = pair_col
    )
  } else {
    .prepare_plot_stat_table(stat_table, plot_data, value_col, facet_col, label_style)
  }
  if (is.null(stat_table) && label_style == "stars" && nrow(stat_tbl) > 0) {
    stat_tbl$label <- format_p_stars(stat_tbl$p.adj)
  }

  p <- ggplot2::ggplot(plot_data, ggplot2::aes(x = .data[[group_col]], y = .data[[value_col]], fill = .data[[group_col]])) +
    ggplot2::geom_boxplot(outlier.shape = NA, width = 0.6, alpha = 0.88, linewidth = 0.45) +
    ggplot2::geom_jitter(width = 0.12, size = 1.7, color = "black", shape = 21, fill = "white", alpha = 0.9) +
    ggplot2::labs(title = title, x = NULL, y = ylab %||% value_col) +
    theme_publication(base_size = 8) +
    ggplot2::theme(legend.position = "none", strip.text = ggplot2::element_text(face = "bold"))
  if (!is.null(group_colors)) p <- p + ggplot2::scale_fill_manual(values = group_colors)
  if (!is.null(facet_col)) p <- p + ggplot2::facet_wrap(stats::as.formula(paste("~", facet_col)), scales = "free_y")
  plot_stat_tbl <- stat_tbl
  if (!show_ns && nrow(plot_stat_tbl) > 0) {
    p_col <- if ("p.adj" %in% names(plot_stat_tbl)) "p.adj" else if ("padj" %in% names(plot_stat_tbl)) "padj" else NULL
    if (!is.null(p_col)) plot_stat_tbl <- plot_stat_tbl[plot_stat_tbl[[p_col]] < 0.05, , drop = FALSE]
  }
  if (nrow(plot_stat_tbl) > 0) {
    p <- p + ggpubr::stat_pvalue_manual(
      plot_stat_tbl,
      label = "label",
      hide.ns = !show_ns,
      tip.length = 0.01,
      bracket.size = 0.35,
      size = 2.5
    ) +
      ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0.05, 0.28)))
  }
  save_pdf_plot(p, filename, width = width, height = height)
  invisible(p)
}

plot_group_violin_boxplot_pdf <- function(data, value_col, group_col, filename,
                                          comparisons = NULL, method = "t.test",
                                          p_adjust_method = "BH", title = NULL,
                                          ylab = NULL, group_colors = NULL,
                                          show_ns = FALSE, width = 5.8, height = 6,
                                          label_style = c("full", "stars"),
                                          stat_table = NULL, pair_col = NULL) {
  label_style <- match.arg(label_style)
  plot_data <- data[!is.na(data[[value_col]]) & !is.na(data[[group_col]]), , drop = FALSE]
  plot_data[[group_col]] <- factor(plot_data[[group_col]], levels = levels(factor(data[[group_col]])))
  stat_tbl <- if (is.null(stat_table)) {
    pairwise_effect_table(
      plot_data, value_col = value_col, group_col = group_col,
      comparisons = comparisons, method = method, p_adjust_method = p_adjust_method,
      pair_col = pair_col
    )
  } else {
    .prepare_plot_stat_table(stat_table, plot_data, value_col, NULL, label_style)
  }
  if (is.null(stat_table) && label_style == "stars" && nrow(stat_tbl) > 0) {
    stat_tbl$label <- format_p_stars(stat_tbl$p.adj)
  }

  p <- ggplot2::ggplot(plot_data, ggplot2::aes(x = .data[[group_col]], y = .data[[value_col]], fill = .data[[group_col]])) +
    ggplot2::geom_violin(trim = FALSE, width = 0.88, alpha = 0.34, color = NA) +
    ggplot2::geom_boxplot(width = 0.22, outlier.shape = NA, fill = "white", alpha = 0.82, linewidth = 0.42, color = "#2F2F2F") +
    ggplot2::stat_summary(fun = stats::median, geom = "point", shape = 95, size = 7, color = "#2F2F2F") +
    ggplot2::geom_jitter(width = 0.08, size = 1.7, shape = 21, color = "#222222", stroke = 0.25, alpha = 0.9) +
    ggplot2::labs(title = title, x = NULL, y = ylab %||% value_col) +
    theme_publication(base_size = 8) +
    ggplot2::theme(
      legend.position = "none",
      plot.title = ggplot2::element_text(hjust = 0, face = "bold", size = 9),
      panel.grid.major.y = ggplot2::element_line(color = "#E7E7E7", linewidth = 0.25),
      axis.text.x = ggplot2::element_text(angle = 25, hjust = 1, vjust = 1)
    )
  if (!is.null(group_colors)) p <- p + ggplot2::scale_fill_manual(values = group_colors)
  plot_stat_tbl <- stat_tbl
  if (!show_ns && nrow(plot_stat_tbl) > 0) {
    p_col <- if ("p.adj" %in% names(plot_stat_tbl)) "p.adj" else if ("padj" %in% names(plot_stat_tbl)) "padj" else NULL
    if (!is.null(p_col)) plot_stat_tbl <- plot_stat_tbl[plot_stat_tbl[[p_col]] < 0.05, , drop = FALSE]
  }
  if (nrow(plot_stat_tbl) > 0) {
    p <- p + ggpubr::stat_pvalue_manual(
      plot_stat_tbl,
      label = "label",
      hide.ns = !show_ns,
      tip.length = 0.01,
      bracket.size = 0.35,
      size = 2.5
    ) +
      ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0.07, 0.30)))
  } else {
    p <- p + ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0.07, 0.12)))
  }
  save_pdf_plot(p, filename, width = width, height = height)
  invisible(p)
}

sem_upper <- function(x) mean(x, na.rm = TRUE) + stats::sd(x, na.rm = TRUE) / sqrt(sum(!is.na(x)))
sem_lower <- function(x) mean(x, na.rm = TRUE) - stats::sd(x, na.rm = TRUE) / sqrt(sum(!is.na(x)))

plot_group_bar_sem_pdf <- function(data, value_col, group_col, filename,
                                   comparisons = NULL, method = "t.test",
                                   p_adjust_method = "BH",
                                   title = NULL, ylab = NULL, group_colors = NULL,
                                   show_ns = FALSE, width = 5.5, height = 6,
                                   y_from_zero = TRUE, pair_col = NULL, stat_table = NULL) {
  plot_data <- data[!is.na(data[[value_col]]) & !is.na(data[[group_col]]), , drop = FALSE]
  plot_data[[group_col]] <- factor(plot_data[[group_col]], levels = levels(factor(data[[group_col]])))
  if (is.null(comparisons)) {
    comparisons <- utils::combn(levels(plot_data[[group_col]]), 2, simplify = FALSE)
  }

  if (!is.null(stat_table)) {
    stat_tbl <- .prepare_plot_stat_table(stat_table, plot_data, value_col)
    stat_tbl$p.adj.format <- paste0("p.adj=", format_p_for_label(stat_tbl$p.adj))
  } else if (!is.null(pair_col)) {
    # ggpubr::compare_means cannot do paired tests; use the paired-aware table
    # so paired designs are not silently degraded to unpaired ones.
    stat_tbl <- pairwise_effect_table(
      plot_data, value_col = value_col, group_col = group_col,
      comparisons = comparisons, method = method,
      p_adjust_method = p_adjust_method, pair_col = pair_col
    )
    if (nrow(stat_tbl) > 0) stat_tbl$p.adj.format <- format_p_for_label(stat_tbl$p.adj)
  } else {
    stat_tbl <- tryCatch(
      ggpubr::compare_means(
        stats::as.formula(paste(value_col, "~", group_col)),
        data = plot_data,
        method = method,
        comparisons = comparisons,
        p.adjust.method = p_adjust_method
      ),
      error = function(e) data.frame()
    )
    if (nrow(stat_tbl) > 0) {
      if (!"p.adj" %in% colnames(stat_tbl)) {
        stat_tbl$p.adj <- stats::p.adjust(stat_tbl$p, method = p_adjust_method)
      }
      stat_tbl$p.adj.format <- format_p_for_label(stat_tbl$p.adj)
      ymax <- max(plot_data[[value_col]], na.rm = TRUE)
      ymin <- min(plot_data[[value_col]], na.rm = TRUE)
      span <- ymax - ymin
      if (!is.finite(span) || span == 0) span <- max(abs(plot_data[[value_col]]), na.rm = TRUE) * 0.1 + 1
      stat_tbl$y.position <- ymax + span * (0.10 + (seq_len(nrow(stat_tbl)) - 1) * 0.12)
    }
  }

  p <- ggplot2::ggplot(plot_data, ggplot2::aes(x = .data[[group_col]], y = .data[[value_col]], fill = .data[[group_col]])) +
    ggplot2::stat_summary(geom = "bar", fun = mean, width = 0.6, color = "white", alpha = 0.95) +
    ggplot2::stat_summary(geom = "errorbar", fun.min = sem_lower, fun.max = sem_upper, width = 0.2, linewidth = 0.45, color = "black") +
    ggplot2::geom_jitter(width = 0.12, size = 1.7, color = "black", alpha = 0.85, shape = 21, fill = "white") +
    ggplot2::labs(title = title, x = NULL, y = ylab %||% value_col) +
    theme_publication(base_size = 8) +
    ggplot2::theme(
      legend.position = "none",
      axis.text = ggplot2::element_text(color = "black"),
      plot.title = ggplot2::element_text(hjust = 0, size = 9, face = "bold")
    )
  if (!is.null(group_colors)) p <- p + ggplot2::scale_fill_manual(values = group_colors)
  if (nrow(stat_tbl) > 0) {
    p <- p + ggpubr::stat_pvalue_manual(
      stat_tbl,
      label = "p.adj.format",
      y.position = "y.position",
      hide.ns = !show_ns,
      tip.length = 0.01,
      bracket.size = 0.38
    )
  }
  if (isTRUE(y_from_zero)) {
    p <- p + ggplot2::scale_y_continuous(limits = c(0, NA), expand = ggplot2::expansion(mult = c(0, 0.15)))
  } else {
    p <- p + ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0.05, 0.18)))
  }
  save_pdf_plot(p, filename, width = width, height = height)
  invisible(p)
}

prepare_enrich_df <- function(enrich_result, show_category = 15) {
  if (is.null(enrich_result)) return(data.frame())
  df <- as.data.frame(enrich_result)
  if (nrow(df) == 0) return(df)
  if ("NES" %in% names(df)) df <- significant_gsea_terms(df)
  if (!nrow(df)) return(df)
  df <- df[order(df$p.adjust, df$pvalue), , drop = FALSE]
  df <- utils::head(df, show_category)
  df$Description_label <- make_enrich_display_labels(df)
  wrapped <- make.unique(wrap_term_labels(df$Description_label), sep = " · ")
  df$Description_wrapped <- factor(wrapped, levels = rev(wrapped))
  if (!"Count" %in% colnames(df) && "setSize" %in% colnames(df)) df$Count <- df$setSize
  if (!"Count" %in% colnames(df)) df$Count <- 1L
  if ("GeneRatio" %in% colnames(df)) {
    df$GeneRatioNumeric <- parse_ratio_numeric(df$GeneRatio)
  } else {
    df$GeneRatioNumeric <- df$Count / max(df$Count, na.rm = TRUE)
  }
  if (!"FoldEnrichment" %in% colnames(df)) {
    if (all(c("GeneRatio", "BgRatio") %in% colnames(df))) {
      bg_ratio <- parse_ratio_numeric(df$BgRatio)
      df$FoldEnrichment <- df$GeneRatioNumeric / bg_ratio
    } else {
      df$FoldEnrichment <- df$GeneRatioNumeric
    }
  }
  df$log10_padj <- -log10(pmax(df$p.adjust, .Machine$double.xmin))
  df$log10_pvalue <- -log10(pmax(df$pvalue, .Machine$double.xmin))
  df
}

plot_enrich_dotplot <- function(enrich_result, filename, title, show_category = 15,
                                width = 7.2, height = 6.2,
                                x_metric = c("fold_enrichment", "gene_ratio", "nes")) {
  x_metric <- match.arg(x_metric)
  df <- prepare_enrich_df(enrich_result, show_category)
  if (nrow(df) == 0) {
    message("Skipping enrichment dotplot: no significant terms for ", title)
    return(invisible(NULL))
  }
  if (x_metric == "nes" && !"NES" %in% colnames(df)) {
    stop("`x_metric = 'nes'` requires an NES column.")
  }
  x_col <- switch(x_metric,
                  fold_enrichment = "FoldEnrichment",
                  gene_ratio = "GeneRatioNumeric",
                  nes = "NES")
  x_label <- switch(x_metric,
                    fold_enrichment = "Fold enrichment vs expressed background",
                    gene_ratio = "Gene ratio",
                    nes = "Normalized enrichment score (NES)")
  # Select terms by adjusted P value, then sort the displayed rows by the
  # quantity readers compare on the x axis. This preserves inferential priority
  # without leaving an apparently random y-axis order.
  df <- df[order(df[[x_col]], decreasing = TRUE), , drop = FALSE]
  labels <- make.unique(wrap_term_labels(df$Description_label, width = 42, max_lines = 2), sep = " · ")
  df$Term <- factor(labels, levels = rev(labels))
  p <- ggplot2::ggplot(
    df,
    ggplot2::aes(x = .data[[x_col]], y = Term, size = Count, color = log10_padj)
  ) +
    ggplot2::geom_point(alpha = 0.9) +
    ggplot2::scale_color_viridis_c(option = "magma", direction = -1, name = "-log10(FDR)") +
    ggplot2::scale_size_continuous(name = "Gene count", range = c(2, 5.5)) +
    ggplot2::labs(x = x_label, y = NULL, title = title) +
    theme_publication(base_size = 8) +
    ggplot2::theme(
      axis.text.y = ggplot2::element_text(size = 7, lineheight = 0.92),
      panel.grid.major.y = ggplot2::element_line(color = "#ECECEC", linewidth = 0.3),
      legend.position = "right"
    )
  save_pdf_plot(p, filename, width = width, height = height)
  invisible(p)
}

plot_enrich_barplot_pdf <- function(enrich_result, filename, title, show_category = 20, width = 7.2, height = 5.8,
                                    ontology = NULL, fill_by = c("pvalue", "padj")) {
  fill_by <- match.arg(fill_by)
  df <- prepare_enrich_df(enrich_result, show_category)
  if (!is.null(ontology) && "ONTOLOGY" %in% colnames(df)) df <- df[df$ONTOLOGY == ontology, , drop = FALSE]
  if (nrow(df) == 0) {
    message("Skipping barplot: no significant enrichment terms for ", title)
    return(invisible(NULL))
  }
  df <- df[order(df$FoldEnrichment, decreasing = TRUE), , drop = FALSE]
  df <- utils::head(df, show_category)
  labels <- make.unique(wrap_term_labels(df$Description_label, width = 42, max_lines = 2), sep = " · ")
  df$Term <- factor(labels, levels = rev(labels))
  fill_col <- if (fill_by == "pvalue") "log10_pvalue" else "log10_padj"
  fill_name <- if (fill_by == "pvalue") "-log10(P)" else "-log10(adj. P)"

  # Put wrapped term labels directly on the bars to keep multi-panel figures
  # compact and make the label-mark correspondence immediate. Use plain dark
  # text without a backing box or count annotation so the mark stays uncluttered.
  df$LabelX <- max(df$FoldEnrichment, na.rm = TRUE) * 0.015
  p <- ggplot2::ggplot(df, ggplot2::aes(x = FoldEnrichment, y = Term, fill = .data[[fill_col]])) +
    ggplot2::geom_col(width = 0.78, alpha = 0.78, color = "white", linewidth = 0.25) +
    ggplot2::geom_text(
      ggplot2::aes(x = LabelX, label = Term),
      hjust = 0, size = 2.55, color = "#222222", lineheight = 0.92,
      show.legend = FALSE
    ) +
    ggplot2::scale_fill_distiller(palette = "RdPu", direction = 1, name = fill_name) +
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = c(0, 0.04))) +
    ggplot2::labs(x = "Fold Enrichment", y = NULL, title = title) +
    theme_publication(base_size = 8) +
    ggplot2::theme(
      axis.text.y = ggplot2::element_blank(),
      axis.ticks.y = ggplot2::element_blank(),
      axis.title = ggplot2::element_text(size = 8),
      axis.text.x = ggplot2::element_text(size = 7.5, color = "black"),
      plot.title = ggplot2::element_text(size = 9, hjust = 0, face = "bold"),
      legend.title = ggplot2::element_text(size = 7.5, face = "bold"),
      legend.text = ggplot2::element_text(size = 7)
    )
  save_pdf_plot(p, filename, width = width, height = height)
  invisible(p)
}

plot_enrich_bidirectional_barplot_pdf <- function(up_result, down_result, filename, title,
                                                  show_category = 15, width = 7.2, height = 7.2,
                                                  ontology = NULL, fill_by = c("pvalue", "padj")) {
  fill_by <- match.arg(fill_by)
  up_df <- prepare_enrich_df(up_result, show_category)
  down_df <- prepare_enrich_df(down_result, show_category)
  if (!is.null(ontology) && "ONTOLOGY" %in% colnames(up_df)) up_df <- up_df[up_df$ONTOLOGY == ontology, , drop = FALSE]
  if (!is.null(ontology) && "ONTOLOGY" %in% colnames(down_df)) down_df <- down_df[down_df$ONTOLOGY == ontology, , drop = FALSE]
  if (nrow(up_df) > 0 && "FoldEnrichment" %in% colnames(up_df)) {
    up_df <- utils::head(up_df[order(up_df$FoldEnrichment, decreasing = TRUE), , drop = FALSE], show_category)
  }
  if (nrow(down_df) > 0 && "FoldEnrichment" %in% colnames(down_df)) {
    down_df <- utils::head(down_df[order(down_df$FoldEnrichment, decreasing = TRUE), , drop = FALSE], show_category)
  }
  if (nrow(up_df) > 0) up_df$Direction <- "UP"
  if (nrow(down_df) > 0) down_df$Direction <- "DOWN"
  # Saved CSVs can infer unused columns such as geneID with different types
  # when one direction is empty/sparse. Bind only the fields used by this plot
  # so a presentation-only refresh does not depend on irrelevant CSV typing.
  plot_cols <- c("Description", "Description_label", "FoldEnrichment",
                 "log10_pvalue", "log10_padj", "Direction")
  if (nrow(up_df) > 0) up_df <- up_df[, plot_cols, drop = FALSE]
  if (nrow(down_df) > 0) down_df <- down_df[, plot_cols, drop = FALSE]
  df <- dplyr::bind_rows(up_df, down_df)
  if (nrow(df) == 0) {
    message("Skipping bidirectional barplot: no significant enrichment terms for ", title)
    return(invisible(NULL))
  }
  df$SignedFoldEnrichment <- ifelse(df$Direction == "UP", df$FoldEnrichment, -df$FoldEnrichment)
  df <- df[order(df$Direction, abs(df$FoldEnrichment), decreasing = TRUE), , drop = FALSE]
  both_sides <- any(df$SignedFoldEnrichment < 0) && any(df$SignedFoldEnrichment > 0)
  labels <- make.unique(wrap_term_labels(df$Description_label,
    width = if (both_sides) 40 else 64, max_lines = 2), sep = " · ")
  df$Term <- factor(labels, levels = labels[order(df$SignedFoldEnrichment)])
  fill_col <- if (fill_by == "pvalue") "log10_pvalue" else "log10_padj"
  fill_name <- if (fill_by == "pvalue") "-log10(P)" else "-log10(adj. P)"

  max_fold <- max(abs(df$SignedFoldEnrichment))
  # Single-sided labels sit on the bars; diverging labels sit across zero
  # from their bars. Bar lengths remain unchanged in either layout.
  df$LabelX <- sign(df$SignedFoldEnrichment) * pmin(abs(df$SignedFoldEnrichment) * 0.15, max_fold * 0.015)
  if (both_sides) df$LabelX <- -df$LabelX
  df$LabelHjust <- ifelse(df$LabelX >= 0, 0, 1)
  x_limits <- max_fold * c(if (any(df$SignedFoldEnrichment < 0)) -1.08 else 0,
                          if (any(df$SignedFoldEnrichment > 0)) 1.08 else 0)

  p <- ggplot2::ggplot(df, ggplot2::aes(x = SignedFoldEnrichment, y = Term, fill = .data[[fill_col]])) +
    ggplot2::geom_vline(xintercept = 0, linewidth = 0.35, color = "#333333") +
    ggplot2::geom_col(width = 0.78, alpha = 0.45, color = "white", linewidth = 0.25) +
    ggplot2::geom_text(
      ggplot2::aes(x = LabelX, label = Term, hjust = LabelHjust),
      size = 2.55, color = "#222222", lineheight = 0.92, show.legend = FALSE
    ) +
    ggplot2::scale_fill_distiller(palette = "PuOr", direction = -1, name = fill_name) +
    ggplot2::scale_x_continuous(
      limits = x_limits, labels = function(x) abs(x),
      expand = ggplot2::expansion(mult = c(0, 0))
    ) +
    ggplot2::labs(x = "Fold Enrichment", y = NULL, title = title) +
    theme_publication(base_size = 8) +
    ggplot2::theme(
      axis.text.y = ggplot2::element_blank(),
      axis.ticks.y = ggplot2::element_blank(),
      axis.title = ggplot2::element_text(size = 8),
      axis.text.x = ggplot2::element_text(size = 7.5, color = "black"),
      plot.title = ggplot2::element_text(size = 9, hjust = 0, face = "bold"),
      legend.position = "right",
      legend.title = ggplot2::element_text(size = 7.5, face = "bold"),
      legend.text = ggplot2::element_text(size = 7)
    )
  save_pdf_plot(p, filename, width = width, height = height)
  invisible(p)
}

plot_enrich_network_pdf <- function(enrich_result, prefix, show_category = 8) {
  if (is.null(enrich_result) || nrow(as.data.frame(enrich_result)) == 0) {
    message("Skipping network plot: no significant enrichment terms for ", prefix)
    return(invisible(NULL))
  }
  try({
    p_cnet <- enrichplot::cnetplot(enrich_result, showCategory = show_category, circular = FALSE, colorEdge = TRUE) +
      ggplot2::ggtitle("Gene-term network") +
      theme_publication(base_size = 9)
    save_pdf_plot(p_cnet, paste0(prefix, "_cnetplot.pdf"), width = 10, height = 8)
  }, silent = TRUE)
  try({
    sim_obj <- enrichplot::pairwise_termsim(enrich_result)
    p_emap <- enrichplot::emapplot(sim_obj, showCategory = show_category) +
      ggplot2::ggtitle("Term similarity network") +
      theme_publication(base_size = 9)
    save_pdf_plot(p_emap, paste0(prefix, "_emapplot.pdf"), width = 9, height = 8)
  }, silent = TRUE)
  invisible(TRUE)
}

plot_enrich_suite_pdf <- function(enrich_result, prefix, title_prefix, show_category = 15) {
  if (is.null(enrich_result) || nrow(as.data.frame(enrich_result)) == 0) {
    message("Skipping enrichment plot suite: no significant terms for ", title_prefix)
    return(invisible(NULL))
  }
  plot_enrich_dotplot(enrich_result, paste0(prefix, "_dotplot.pdf"), paste(title_prefix, "Dotplot"), show_category = show_category)
  plot_enrich_barplot_pdf(enrich_result, paste0(prefix, "_barplot.pdf"), paste(title_prefix, "Top terms"), show_category = show_category)
  plot_enrich_network_pdf(enrich_result, prefix, show_category = min(8, show_category))
  invisible(TRUE)
}

plot_comparecluster_dotplot_pdf <- function(compare_result, filename, title, show_category = 10,
                                            include_all = TRUE, width = 7.2, height = 7.2) {
  if (is.null(compare_result) || nrow(as.data.frame(compare_result)) == 0) {
    message("Skipping compareCluster dotplot: no significant terms for ", title)
    return(invisible(NULL))
  }
  p <- enrichplot::dotplot(compare_result, showCategory = show_category, includeAll = include_all, title = title) +
    ggplot2::scale_y_discrete(labels = function(x) wrap_term_labels(x, width = 48)) +
    theme_publication(base_size = 8) +
    ggplot2::theme(axis.text.y = ggplot2::element_text(size = 6.8))
  save_pdf_plot(p, filename, width = width, height = height)
  invisible(p)
}

plot_gsea_nes_barplot_pdf <- function(gsea_result, filename, title, show_category = 20, width = 7.2, height = 6.2) {
  audit <- audit_gsea_table(gsea_result)
  df <- significant_gsea_terms(audit$table)
  if (nrow(df) == 0) {
    message("Skipping GSEA NES barplot: no valid terms pass the BH FDR cutoff for ", title)
    return(invisible(NULL))
  }
  df <- df[order(df$p.adjust, -abs(df$NES)), , drop = FALSE]
  df <- utils::head(df, show_category)
  # Preserve every term while filling missing labels and disambiguating shared
  # descriptions with IDs.
  df$Description_label <- make_enrich_display_labels(df)
  df$Direction <- ifelse(df$NES >= 0, "Positive NES", "Negative NES")
  both_sides <- any(df$NES < 0) && any(df$NES > 0)
  wrapped_terms <- make.unique(wrap_term_labels(df$Description_label,
    width = if (both_sides) 40 else 64, max_lines = 2), sep = " · ")
  df$Description_wrapped <- factor(wrapped_terms, levels = wrapped_terms[order(df$NES)])
  max_nes <- max(abs(df$NES), na.rm = TRUE)
  df$LabelX <- sign(df$NES) * pmin(abs(df$NES) * 0.15, max_nes * 0.015)
  if (both_sides) df$LabelX <- -df$LabelX
  df$LabelHjust <- ifelse(df$LabelX >= 0, 0, 1)
  # Keep FDR in a separate outer column so it cannot collide with terms on
  # short bars. A symmetric two-sided scale reserves equal label space.
  df$FDRX <- ifelse(df$NES >= 0, 1, -1) * max_nes * 1.18
  x_limits <- max_nes * c(if (any(df$NES < 0)) -1.55 else 0,
                         if (any(df$NES >= 0)) 1.55 else 0)
  df$FDRLabel <- ifelse(df$p.adjust < 0.001,
                        paste0("FDR=", formatC(df$p.adjust, format = "e", digits = 1)),
                        paste0("FDR=", formatC(df$p.adjust, format = "f", digits = 3)))

  p <- ggplot2::ggplot(df, ggplot2::aes(x = NES, y = Description_wrapped, fill = Direction)) +
    ggplot2::geom_vline(xintercept = 0, linewidth = 0.35, color = "#2F2F2F") +
    ggplot2::geom_col(width = 0.76, alpha = 0.45, color = "white", linewidth = 0.25) +
    ggplot2::geom_text(
      ggplot2::aes(x = LabelX, label = Description_wrapped, hjust = LabelHjust),
      size = 2.55, color = "#222222", lineheight = 0.92, show.legend = FALSE
    ) +
    ggplot2::geom_text(
      ggplot2::aes(x = FDRX, label = FDRLabel, hjust = ifelse(NES >= 0, 0, 1)),
      size = 2.55, color = "#222222", show.legend = FALSE
    ) +
    ggplot2::scale_fill_manual(values = c("Positive NES" = "#C8473E", "Negative NES" = "#3778A8")) +
    ggplot2::scale_x_continuous(limits = x_limits, expand = ggplot2::expansion(mult = c(0, 0))) +
    ggplot2::labs(x = "Normalized enrichment score (NES)", y = NULL, title = title,
      subtitle = sprintf("%d valid / %d table rows; %d pass BH FDR <= %g",
        audit$summary$valid_terms, audit$summary$table_rows,
        audit$summary$significant_terms, audit$summary$fdr_cutoff)) +
    theme_publication(base_size = 8) +
    ggplot2::theme(
      axis.text.y = ggplot2::element_blank(),
      axis.ticks.y = ggplot2::element_blank(),
      axis.title = ggplot2::element_text(size = 8),
      axis.text.x = ggplot2::element_text(size = 7.5, color = "black"),
      plot.title = ggplot2::element_text(size = 9, hjust = 0, face = "bold"),
      legend.position = "bottom",
      legend.title = ggplot2::element_text(size = 7.5, face = "bold"),
      legend.text = ggplot2::element_text(size = 7)
    )
  save_pdf_plot(p, filename, width = width, height = height)
  invisible(p)
}

plot_gsea_suite_pdf <- function(gsea_result, prefix, title_prefix, show_category = 15) {
  audit <- audit_gsea_table(gsea_result)
  significant <- significant_gsea_terms(audit$table)
  if (!nrow(significant)) {
    message("Skipping GSEA plot suite: ", audit$summary$valid_terms,
            " valid terms; 0 pass BH FDR <= ", audit$summary$fdr_cutoff, " for ", title_prefix)
    return(invisible(NULL))
  }
  overview_label <- sprintf("%d valid; %d pass BH FDR <= %g",
    audit$summary$valid_terms, audit$summary$significant_terms, audit$summary$fdr_cutoff)
  # enrichplot reads the result slot directly; exclude unusable/non-significant
  # rows before calling its dotplot/ridgeplot methods.
  original_result <- gsea_result
  if (inherits(gsea_result, "gseaResult")) gsea_result@result <- significant else gsea_result <- significant
  plot_enrich_dotplot(gsea_result, paste0(prefix, "_dotplot.pdf"), paste(title_prefix, "Dotplot", overview_label, sep = "\n"),
                      show_category = show_category, x_metric = "nes")
  plot_gsea_nes_barplot_pdf(original_result, paste0(prefix, "_NES_barplot.pdf"), paste(title_prefix, "NES"), show_category = show_category)
  try({
    p_ridge <- enrichplot::ridgeplot(gsea_result, showCategory = show_category) +
      ggplot2::labs(title = paste(title_prefix, "Ridgeplot"), subtitle = overview_label) +
      ggplot2::scale_y_discrete(labels = function(x) wrap_term_labels(x, width = 46)) +
      theme_publication(base_size = 8) +
      ggplot2::theme(
        axis.title = ggplot2::element_text(size = 8),
        axis.text = ggplot2::element_text(color = "black"),
        plot.title = ggplot2::element_text(size = 9, hjust = 0, face = "bold"),
        legend.position = "right"
      )
    save_pdf_plot(p_ridge, paste0(prefix, "_ridgeplot.pdf"), width = 7.2, height = 7.2)
  }, silent = TRUE)
  message(
    "GSEA overview saved for ", title_prefix,
    "; create one running curve per explicitly selected term with ",
    "plot_gsea_term_figures_from_df()."
  )
  invisible(TRUE)
}

# Publication-quality single-term GSEA running-enrichment figure.
# Refines enrichplot::gseaplot2 output with NES-aware colors, clean title/subtitle,
# and panel-level styling suitable for manuscripts.
plot_gsea_term_figure_pdf <- function(gsea_result, gene_set_id,
                                       filename = NULL,
                                       title = NULL,
                                       subtitle = NULL,
                                       contrast_label = NULL,
                                       width = 7.2, height = 5.6,
                                       panel_heights = c(1.5, 0.25, 0.4),
                                       pvalue_table = FALSE,
                                       base_family = NULL) {
  if (is.null(gsea_result) || nrow(as.data.frame(gsea_result)) == 0) {
    message("Skipping single-term GSEA figure: no returned terms")
    return(invisible(NULL))
  }
  gsea_df <- audit_gsea_table(gsea_result)$table
  if (is.character(gene_set_id)) {
    term_stats <- gsea_df[!is.na(gsea_df$ID) & gsea_df$ID == gene_set_id, , drop = FALSE]
  } else if (is.numeric(gene_set_id)) {
    term_stats <- gsea_df[gene_set_id, , drop = FALSE]
  } else {
    stop("gene_set_id must be a term ID string or row index.")
  }
  if (nrow(term_stats) == 0) {
    warning("gene_set_id not found in gsea_result: ", gene_set_id)
    return(invisible(NULL))
  }

  if (term_stats$result_status[[1]] == "unusable") {
    message("Skipping single-term GSEA figure: ", term_stats$result_issue[[1]])
    return(invisible(NULL))
  }
  nes <- term_stats$NES[[1]]
  pval <- term_stats$pvalue[[1]]
  padj <- term_stats$p.adjust[[1]]
  term_desc <- make_enrich_display_labels(term_stats)[[1]]


  fmt_p <- function(x) {
    x <- as.numeric(x)
    ifelse(is.na(x), "NA", ifelse(x < 0.001, sprintf("%.2e", x), sprintf("%.4f", x)))
  }
  stats_text <- sprintf("NES = %.3f | p = %s | BH FDR = %s | %s at FDR <= %g",
    nes, fmt_p(pval), fmt_p(padj),
    if (term_stats$significant[[1]]) "significant" else "not significant",
    term_stats$fdr_cutoff[[1]])

  colors_pos <- list(es = "#b2182b", heatmap_low = "#f4a582", heatmap_high = "#ca0020")
  colors_neg <- list(es = "#2166ac", heatmap_low = "#92c5de", heatmap_high = "#0571b0")
  heatmap_mid <- "#f7f7f7"
  cols <- if (nes >= 0) colors_pos else colors_neg

  title_text <- if (!is.null(title)) title else stringr::str_wrap(term_desc, width = 80)
  if (is.null(subtitle)) {
    subtitle_parts <- stats_text
    if (!is.null(contrast_label)) subtitle_parts <- paste0(contrast_label, "\n", subtitle_parts)
    subtitle_text <- subtitle_parts
  } else {
    subtitle_text <- paste(subtitle, stats_text, sep = "\n")
  }

  p <- enrichplot::gseaplot2(gsea_result, geneSetID = gene_set_id, pvalue_table = pvalue_table, color = cols$es, title = "")

  base_family <- resolve_publication_font(base_family)
  p <- lapply(p, function(x) {
    x + ggplot2::theme(
      text = ggplot2::element_text(family = base_family),
      axis.text = ggplot2::element_text(size = 7, color = "grey20", family = base_family),
      axis.title = ggplot2::element_text(size = 8, color = "grey20", family = base_family),
      axis.ticks = ggplot2::element_line(color = "grey40"),
      panel.grid.major = ggplot2::element_line(color = "grey92", linewidth = 0.3),
      panel.grid.minor = ggplot2::element_blank()
    )
  })

  panel1_yrange <- range(ggplot2::ggplot_build(p[[1]])$data[[1]]$y, na.rm = TRUE)
  panel1_pad <- diff(panel1_yrange) * 0.05
  p[[1]] <- p[[1]] +
    ggplot2::scale_y_continuous(
      limits = c(panel1_yrange[1] - panel1_pad, panel1_yrange[2] + panel1_pad),
      breaks = pretty(c(panel1_yrange[1] - panel1_pad, panel1_yrange[2] + panel1_pad), n = 5),
      expand = c(0, 0)
    ) +
    ggplot2::labs(y = "Running enrichment score") +
    ggplot2::theme(plot.margin = ggplot2::margin(20, 20, 6, 12))

  p[[2]] <- p[[2]] +
    ggplot2::scale_fill_gradient2(low = cols$heatmap_low, mid = heatmap_mid, high = cols$heatmap_high, midpoint = 0) +
    ggplot2::theme(
      axis.text.y = ggplot2::element_blank(),
      axis.title.y = ggplot2::element_blank(),
      axis.ticks.y = ggplot2::element_blank(),
      panel.grid.major = ggplot2::element_blank(),
      panel.grid.minor = ggplot2::element_blank()
    )

  p[[3]] <- p[[3]] +
    ggplot2::scale_y_continuous(breaks = c(-10, -5, 0, 5, 10)) +
    ggplot2::coord_cartesian(ylim = c(-10, 10)) +
    ggplot2::labs(y = "Ranking metric", x = "Rank in ordered gene list") +
    ggplot2::theme(
      axis.text.y = ggplot2::element_text(size = 7),
      axis.title.y = ggplot2::element_text(size = 8),
      plot.margin = ggplot2::margin(6, 20, 12, 12)
    )

  p[[1]] <- p[[1]] +
    ggplot2::labs(title = title_text, subtitle = subtitle_text) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(size = 9, face = "bold", hjust = 0, color = "black", margin = ggplot2::margin(b = 4)),
      plot.subtitle = ggplot2::element_text(size = 7, hjust = 0, color = "grey45", margin = ggplot2::margin(b = 6), lineheight = 1.15)
    )

  attr(p, "params") <- list(ncol = 1, heights = panel_heights)
  class(p) <- c("gglist", "list")

  if (!is.null(filename)) {
    # `p` is a multi-panel gglist (re-classed gseaplot2 output). ggsave() has no
    # grid.draw method for it and errors, so render through the PDF device with an
    # explicit print(), which is also safe in non-interactive runs.
    save_pdf_device(filename, width = width, height = height, base_family = base_family,
                    draw = function() print(p))
  }
  invisible(p)
}

# Plot publication-grade single-term GSEA figures for selected terms.
# term_df must contain columns: ID (or Description), and optionally a grouping column.
plot_gsea_term_figures_from_df <- function(gsea_result, term_df,
                                           outdir,
                                           contrast_label = NULL,
                                           id_col = "ID",
                                           width = 7.2, height = 5.6,
                                           prefix = "gseaplot2") {
  if (nrow(term_df) == 0) return(invisible(NULL))
  if (!id_col %in% colnames(term_df) && !"Description" %in% colnames(term_df)) {
    stop("term_df must contain 'ID' or 'Description' column")
  }
  if (!id_col %in% colnames(term_df)) id_col <- "Description"
  gsea_df <- significant_gsea_terms(gsea_result)

  for (i in seq_len(nrow(term_df))) {
    term_id <- term_df[[id_col]][[i]]
    if (id_col == "Description") {
      term_id <- gsea_df$ID[match(term_id, gsea_df$Description)]
    }
    if (is.na(term_id) || !term_id %in% gsea_df$ID) next
    term_desc <- make_enrich_display_labels(gsea_df)[match(term_id, gsea_df$ID)]
    safe_name <- gsub("[^a-zA-Z0-9_-]", "_", tolower(term_desc))
    filename <- file.path(outdir, paste0(prefix, "_", safe_name, ".pdf"))
    # A single degenerate term (e.g. too few genes on a small dataset) yields an
    # incomplete gseaplot2 that save_pdf_plot() refuses; skip it rather than
    # aborting the remaining terms and the whole run.
    tryCatch(
      plot_gsea_term_figure_pdf(
        gsea_result, term_id,
        filename = filename,
        contrast_label = contrast_label,
        width = width, height = height
      ),
      error = function(e) message("Skipping GSEA term figure for '", term_desc,
                                  "': ", conditionMessage(e))
    )
  }
  invisible(TRUE)
}

# Publication-quality enrichment theme dot-heatmap.
# Inspired by theme-based GO ORA dot-heatmaps used in manuscript figures.

# Default theme dictionary for common cancer / immunology GO-BP themes.
default_enrichment_themes <- function() {
  data.frame(
    figure_group = c(
      rep("Immune & Inflammation", 8),
      rep("Cellular Processes", 6),
      rep("Metabolism & Bioenergetics", 3),
      rep("Development & Tissue", 3),
      rep("Genome Regulation", 3)
    ),
    theme = c(
      "Interferon Response", "Antigen Presentation", "Cytotoxicity / Killing",
      "T/NK Activation", "Cytokine / Chemokine", "Inflammation",
      "Leukocyte Migration / Adhesion", "TNF-NFkappaB Signaling",
      "Apoptosis", "Cell Cycle / Proliferation", "DNA Damage Response",
      "Barrier / Junction", "Focal Adhesion / ECM", "Synapse / Neural",
      "Glycolysis", "OXPHOS", "Lipid Metabolism",
      "Angiogenesis", "Wnt Signaling", "EMT / Migration",
      "Chromatin / Epigenetic", "Transcription / RNA processing", "Ribosome / Translation"
    ),
    keywords = c(
      "interferon|response to interferon-alpha|response to interferon-gamma|interferon-mediated signaling",
      "antigen processing and presentation|mhc class|mhc protein complex|peptide antigen assembly",
      "natural killer cell mediated|cell killing|leukocyte mediated cytotoxicity|cytotoxicity",
      "t cell activation|leukocyte activation|lymphocyte activation|adaptive immune response|natural killer cell activation",
      "cytokine|cytokine-mediated signaling|chemokine|interleukin production",
      "inflammatory response|regulation of inflammatory response|acute inflammatory response",
      "leukocyte cell-cell adhesion|leukocyte migration|regulation of leukocyte migration|monocyte migration|granulocyte migration",
      "tumor necrosis factor|nf-kappab|canonical nf-kappab|i-kappab kinase",
      "apoptotic|intrinsic apoptotic|execution phase of apoptosis|regulation of apoptotic",
      "cell cycle|mitotic|proliferation|dna replication|chromosome segregation",
      "dna damage|dna repair|double-strand break|cellular response to dna damage",
      "tight junction|adherens junction|cell-cell junction|cell junction organization",
      "focal adhesion|extracellular matrix|ecm|cell adhesion",
      "synapse|synaptic|neurotransmitter|axon|dendrite",
      "glycolytic|glycolysis|glucose metabolic|hexose metabolic",
      "oxidative phosphorylation|atp synthesis|aerobic respiration|electron transport chain|respiratory electron transport",
      "lipid metabolic|fatty acid|cholesterol|lipid biosynthetic",
      "angiogenesis|vasculature development|blood vessel development",
      "wnt signaling|canonical wnt|beta-catenin",
      "epithelial to mesenchymal|mesenchymal|cell migration|motility",
      "chromatin organization|heterochromatin|histone|epigenetic|nucleosome",
      "transcription|rna processing|rna splicing|gene expression",
      "cytoplasmic translation|mitochondrial translation|ribosome|translation"
    ),
    stringsAsFactors = FALSE
  )
}

# Shorten GO/KEGG term labels for publication figures.
clean_term_label <- function(x) {
  x <-
    stringr::str_replace_all(x, stringr::regex("positive regulation of", ignore_case = TRUE), "+reg") |>
    stringr::str_replace_all(stringr::regex("negative regulation of", ignore_case = TRUE), "-reg") |>
    stringr::str_replace_all(stringr::regex("regulation of", ignore_case = TRUE), "reg") |>
    stringr::str_replace_all(stringr::regex("antigen processing and presentation", ignore_case = TRUE), "Ag processing & presentation") |>
    stringr::str_replace_all(stringr::regex("natural killer cell mediated", ignore_case = TRUE), "NK-mediated") |>
    stringr::str_replace_all(stringr::regex("leukocyte mediated cytotoxicity", ignore_case = TRUE), "leukocyte cytotoxicity") |>
    stringr::str_replace_all(stringr::regex("cytokine-mediated signaling pathway", ignore_case = TRUE), "cytokine-mediated signaling") |>
    stringr::str_replace_all(stringr::regex("tumor necrosis factor", ignore_case = TRUE), "TNF") |>
    stringr::str_replace_all(stringr::regex("canonical nf-kappab signal transduction", ignore_case = TRUE), "canonical NF-kappaB signaling") |>
    stringr::str_replace_all(stringr::regex("oxidative phosphorylation", ignore_case = TRUE), "OXPHOS") |>
    stringr::str_replace_all(stringr::regex("cytoplasmic translation", ignore_case = TRUE), "cyto translation") |>
    stringr::str_replace_all(stringr::regex("mitochondrial translation", ignore_case = TRUE), "mito translation") |>
    stringr::str_replace_all(stringr::regex("extracellular matrix", ignore_case = TRUE), "ECM") |>
    stringr::str_replace_all(stringr::regex("response to", ignore_case = TRUE), "resp. to") |>
    stringr::str_squish()
  x
}

# Match enrichment terms to a theme dictionary using case-insensitive regex.
match_enrichment_themes <- function(df, theme_defs, description_col = "Description") {
  if (nrow(df) == 0) return(df)
  if (!description_col %in% colnames(df)) {
    stop("Description column not found: ", description_col)
  }
  desc_lower <- tolower(as.character(df[[description_col]]))
  hits <- list()
  for (i in seq_len(nrow(theme_defs))) {
    pattern <- theme_defs$keywords[[i]]
    idx <- which(stringr::str_detect(desc_lower, stringr::regex(pattern, ignore_case = TRUE)))
    if (length(idx) == 0) next
    hit_df <- df[idx, , drop = FALSE]
    hit_df$figure_group <- theme_defs$figure_group[[i]]
    hit_df$theme <- theme_defs$theme[[i]]
    hits[[length(hits) + 1]] <- hit_df
  }
  if (length(hits) == 0) return(df[0, , drop = FALSE])
  dplyr::bind_rows(hits)
}

# Prepare a data frame for theme dot-heatmap: pick top terms per theme by p.adjust and Count.
prepare_theme_dotplot_df <- function(theme_hits,
                                      comparison_col = "comparison",
                                      top_n = 6,
                                      p_value_col = "p.adjust",
                                      count_col = "Count") {
  if (nrow(theme_hits) == 0) return(theme_hits)
  required <- c("figure_group", "theme", "Description", comparison_col, p_value_col, count_col)
  missing <- setdiff(required, colnames(theme_hits))
  if (length(missing) > 0) {
    stop("theme_hits is missing columns: ", paste(missing, collapse = ", "))
  }
  theme_hits$neg_log10_padj <- -log10(pmax(as.numeric(theme_hits[[p_value_col]]), .Machine$double.xmin))

  top_terms <- theme_hits |>
    dplyr::group_by(.data$figure_group, .data$theme, .data$Description) |>
    dplyr::summarise(
      best_padj = min(as.numeric(.data[[p_value_col]]), na.rm = TRUE),
      max_count = max(as.numeric(.data[[count_col]]), na.rm = TRUE),
      .groups = "drop"
    ) |>
    dplyr::arrange(.data$figure_group, .data$theme, .data$best_padj, dplyr::desc(.data$max_count)) |>
    dplyr::group_by(.data$figure_group, .data$theme) |>
    dplyr::slice_head(n = top_n) |>
    dplyr::ungroup()

  plot_df <- theme_hits |>
    dplyr::semi_join(top_terms, by = c("figure_group", "theme", "Description")) |>
    dplyr::left_join(
      top_terms |> dplyr::select("figure_group", "theme", "Description", "best_padj"),
      by = c("figure_group", "theme", "Description")
    )

  plot_df$figure_group <- factor(plot_df$figure_group, levels = unique(plot_df$figure_group))
  plot_df$theme <- factor(plot_df$theme, levels = unique(plot_df$theme))
  if (is.character(plot_df[[comparison_col]])) {
    plot_df[[comparison_col]] <- factor(plot_df[[comparison_col]], levels = unique(plot_df[[comparison_col]]))
  }
  plot_df$label <- clean_term_label(plot_df$Description)
  plot_df$label <- forcats::fct_reorder(plot_df$label, plot_df$best_padj, .desc = TRUE)
  plot_df
}

# Draw a publication-quality theme dot-heatmap and save as PDF.
# Layout: nested y strips (figure_group outer, theme inner) on the left, wrapped
# term labels on the right. Long "group: theme" strip titles and the 12-inch
# height cap used to truncate strips and squeeze labels beyond readability.
plot_theme_dotheatmap_pdf <- function(plot_df,
                                       filename,
                                       title = "Enrichment Theme Dot-heatmap",
                                       subtitle = NULL,
                                       comparison_col = "comparison",
                                       count_col = "Count",
                                       width = 10,
                                       height = NULL,
                                       max_width = 16,
                                       max_height = 22,
                                       fill_name = expression(-log[10]("adj. P")),
                                       size_name = "Gene count") {
  if (nrow(plot_df) == 0) {
    message("Skipping theme dot-heatmap: no plot data for ", title)
    return(invisible(NULL))
  }
  use_group_in_strip <- dplyr::n_distinct(plot_df$figure_group) > 1
  # Wrap long term labels (keeps the significance-based factor order).
  plot_df$label <- forcats::fct_relabel(plot_df$label, ~ stringr::str_wrap(.x, width = 38))

  row_vars <- if (use_group_in_strip) {
    ggplot2::vars(figure_group, theme)
  } else {
    ggplot2::vars(theme)
  }
  facet_labeller <- if (use_group_in_strip) {
    ggplot2::labeller(
      figure_group = ggplot2::label_wrap_gen(14),
      theme = ggplot2::label_wrap_gen(20)
    )
  } else {
    ggplot2::labeller(theme = ggplot2::label_wrap_gen(20))
  }

  p <- ggplot2::ggplot(plot_df, ggplot2::aes(x = .data[[comparison_col]], y = .data$label)) +
    ggplot2::geom_point(
      ggplot2::aes(size = .data[[count_col]], fill = .data$neg_log10_padj),
      shape = 21, color = "grey20", stroke = 0.25, alpha = 0.92
    ) +
    ggplot2::scale_x_discrete(drop = FALSE) +
    ggplot2::scale_y_discrete(position = "right") +
    ggplot2::scale_fill_gradientn(
      colors = c("#E8EDF1", "#94C5B2", "#3E8E7E", "#B74949"),
      name = fill_name
    ) +
    ggplot2::scale_size_continuous(range = c(1.6, 5.8), name = size_name) +
    ggplot2::facet_grid(
      rows = row_vars, scales = "free_y", space = "free_y",
      switch = "y", labeller = facet_labeller
    ) +
    ggplot2::labs(title = title, subtitle = subtitle, x = NULL, y = NULL) +
    theme_publication(base_size = 8) +
    ggplot2::theme(
      legend.position = "right",
      panel.grid.major.x = ggplot2::element_line(color = "grey90", linewidth = 0.3),
      panel.grid.major.y = ggplot2::element_blank(),
      panel.grid.minor = ggplot2::element_blank(),
      strip.placement = "outside",
      strip.background.y = ggplot2::element_rect(fill = "#464C55", color = NA),
      strip.text.y.left = ggplot2::element_text(angle = 0, face = "bold", color = "white", size = 7),
      axis.text.x = ggplot2::element_text(angle = 35, hjust = 1, vjust = 1, size = 7.5),
      axis.text.y = ggplot2::element_text(size = 7, hjust = 0),
      axis.ticks.y = ggplot2::element_blank(),
      plot.title = ggplot2::element_text(face = "bold", size = 9),
      plot.subtitle = ggplot2::element_text(size = 7, color = "grey35"),
      plot.margin = ggplot2::margin(8, 12, 8, 12)
    )

  if (is.null(height)) {
    label_lines <- nchar(gsub("[^\n]", "", levels(plot_df$label))) + 1L
    label_cost <- ifelse(label_lines == 1L, 0.17, 0.08 + 0.10 * label_lines)
    n_strips <- dplyr::n_distinct(plot_df$theme) +
      if (use_group_in_strip) dplyr::n_distinct(plot_df$figure_group) else 0L
    height <- max(5.2, sum(label_cost) + 0.2 * n_strips + 1.5)
  }
  if (!is.numeric(width) || length(width) != 1 || !is.finite(width) || width <= 0 ||
      !is.numeric(height) || length(height) != 1 || !is.finite(height) || height <= 0) {
    stop("Theme dot-heatmap dimensions must be finite positive numbers.")
  }
  if (width > max_width || height > max_height) {
    warning(sprintf(
      "Theme dot-heatmap dimensions capped from %.1f x %.1f to %.1f x %.1f inches; reduce `top_n` for a less dense figure.",
      width, height, min(width, max_width), min(height, max_height)
    ))
    width <- min(width, max_width)
    height <- min(height, max_height)
  }
  save_pdf_plot(p, filename, width = width, height = height)
  invisible(p)
}

# Wrapper: build a theme dot-heatmap directly from enrichment result objects or data frames.
plot_theme_dotheatmap_from_results <- function(result_map,
                                              filename,
                                              title = "Enrichment Theme Dot-heatmap",
                                              subtitle = NULL,
                                              theme_defs = default_enrichment_themes(),
                                              ontology_filter = "BP",
                                              top_n = 6,
                                              comparison_col = "comparison",
                                              width = 10,
                                              height = NULL) {
  result_map <- lapply(result_map, function(obj) {
    if ("NES" %in% names(as.data.frame(obj))) significant_gsea_terms(obj) else obj
  })
  df <- build_multi_comparison_enrich_df(
    result_map,
    comparison_col = comparison_col,
    ontology_filter = ontology_filter
  )
  if (nrow(df) == 0) {
    warning("No enrichment terms to plot.")
    return(invisible(NULL))
  }
  themed <- match_enrichment_themes(df, theme_defs)
  if (nrow(themed) == 0) {
    warning("No terms matched the theme dictionary.")
    return(invisible(NULL))
  }
  plot_df <- prepare_theme_dotplot_df(themed, comparison_col = comparison_col, top_n = top_n)
  # Keep the x axis in the caller's comparison order: significance-sorted hits
  # would otherwise set the factor order by first appearance.
  map_levels <- intersect(names(result_map), unique(as.character(plot_df[[comparison_col]])))
  if (length(map_levels) > 1 && setequal(map_levels, unique(as.character(plot_df[[comparison_col]])))) {
    plot_df[[comparison_col]] <- factor(as.character(plot_df[[comparison_col]]), levels = map_levels)
  }
  plot_theme_dotheatmap_pdf(
    plot_df, filename, title = title, subtitle = subtitle,
    comparison_col = comparison_col, width = width, height = height
  )
}

# Filter candidate gene symbols for clean volcano/quadrant/polar auto-labeling.
# Excludes unmapped rows (when status_col is supplied), Gm*/Rik clones, numeric IDs,
# and zero-expression readthrough artifacts (when expr_col is supplied).
filter_display_gene_labels <- function(df,
                                       symbol_col = "gene_symbol",
                                       status_col = "annotation_status",
                                       expr_col = NULL) {
  if (!is.data.frame(df) || !symbol_col %in% names(df)) {
    stop("df must be a data.frame containing ", symbol_col, ".")
  }
  sym <- as.character(df[[symbol_col]])
  keep <- !is.na(sym) & nzchar(trimws(sym)) &
    !grepl("^Gm[0-9]+", sym) &
    !grepl("Rik$", sym) &
    !grepl("^[0-9]+$", sym)
  if (!is.null(status_col) && status_col %in% names(df)) {
    keep <- keep & tolower(as.character(df[[status_col]])) == "mapped"
  }
  if (!is.null(expr_col) && expr_col %in% names(df)) {
    ex <- suppressWarnings(as.numeric(df[[expr_col]]))
    keep <- keep & is.finite(ex) & ex > 0
  }
  keep
}

# Bulk DEG 3x3 nine-quadrant plot comparing two contrasts on log2FC and adjusted P.
plot_deg_nine_quadrant <- function(df,
                                   x_col,
                                   y_col,
                                   padj_x_col,
                                   padj_y_col,
                                   symbol_col = "gene_symbol",
                                   status_col = "annotation_status",
                                   lfc_cutoff = 1,
                                   padj_cutoff = 0.05,
                                   top_n_label = 12L,
                                   x_lab = "Contrast A log2FC",
                                   y_lab = "Contrast B log2FC",
                                   title = NULL,
                                   filename = NULL,
                                   width = 135,
                                   height = 115) {
  req <- c(x_col, y_col, padj_x_col, padj_y_col)
  miss <- setdiff(req, names(df))
  if (length(miss)) stop("Missing required columns: ", paste(miss, collapse = ", "))

  d <- df
  d$.x <- as.numeric(d[[x_col]])
  d$.y <- as.numeric(d[[y_col]])
  d$.px <- as.numeric(d[[padj_x_col]])
  d$.py <- as.numeric(d[[padj_y_col]])
  d <- d[is.finite(d$.x) & is.finite(d$.y), , drop = FALSE]
  if (!nrow(d)) stop("No finite DEG log2FC pairs to plot.")

  cls_x <- ifelse(is.finite(d$.px) & d$.px < padj_cutoff & d$.x >= lfc_cutoff, "Up",
           ifelse(is.finite(d$.px) & d$.px < padj_cutoff & d$.x <= -lfc_cutoff, "Down", "NS"))
  cls_y <- ifelse(is.finite(d$.py) & d$.py < padj_cutoff & d$.y >= lfc_cutoff, "Up",
           ifelse(is.finite(d$.py) & d$.py < padj_cutoff & d$.y <= -lfc_cutoff, "Down", "NS"))
  d$.q9 <- paste(cls_x, cls_y, sep = "_")
  d$.highlight <- ifelse(d$.q9 == "NS_NS", "NS",
                  ifelse(d$.q9 %in% c("Up_Up", "Down_Down"), "Concordant",
                  ifelse(d$.q9 %in% c("Up_Down", "Down_Up"), "Opposite", "Single-contrast")))

  pal <- c(
    "Concordant" = RNAseq_PALETTE$up,
    "Opposite" = RNAseq_PALETTE$down,
    "Single-contrast" = "#D98A2B",
    "NS" = "#C9D2D9"
  )
  p <- ggplot2::ggplot(d, ggplot2::aes(x = .x, y = .y)) +
    ggplot2::geom_hline(yintercept = c(-lfc_cutoff, lfc_cutoff), linetype = "dashed", linewidth = 0.28, color = "#999999") +
    ggplot2::geom_vline(xintercept = c(-lfc_cutoff, lfc_cutoff), linetype = "dashed", linewidth = 0.28, color = "#999999") +
    ggplot2::geom_point(ggplot2::aes(color = .highlight, alpha = ifelse(.highlight == "NS", 0.35, 0.85)), size = 0.9) +
    ggplot2::scale_color_manual(values = pal, name = "Class") +
    ggplot2::scale_alpha_identity() +
    ggplot2::labs(x = x_lab, y = y_lab, title = title) +
    theme_publication()

  if (symbol_col %in% names(d) && top_n_label > 0L) {
    eligible <- which(filter_display_gene_labels(d, symbol_col = symbol_col, status_col = status_col) & d$.highlight != "NS")
    if (length(eligible)) {
      mag <- sqrt(d$.x[eligible]^2 + d$.y[eligible]^2)
      pick <- eligible[order(-mag)][seq_len(min(length(eligible), as.integer(top_n_label)))]
      lab_d <- d[pick, , drop = FALSE]
      lab_d$.sym <- as.character(lab_d[[symbol_col]])
      if (requireNamespace("ggrepel", quietly = TRUE)) {
        p <- p + ggrepel::geom_text_repel(
          data = lab_d, ggplot2::aes(label = .sym),
          size = 2.1, max.overlaps = 30, segment.size = 0.22, seed = 42
        )
      }
    }
  }
  if (!is.null(filename)) {
    save_pdf_plot(p, filename, width = width / 25.4, height = height / 25.4)
  }
  p
}

# Three-way DEG polar projection onto 2D axes (0, 120, 240 degrees).
plot_deg_3way_polar <- function(df,
                                lfc_a_col,
                                lfc_b_col,
                                lfc_c_col,
                                symbol_col = "gene_symbol",
                                status_col = "annotation_status",
                                top_n_label = 12L,
                                arm_labels = c("Arm A", "Arm B", "Arm C"),
                                title = NULL,
                                filename = NULL,
                                width = 125,
                                height = 115) {
  req <- c(lfc_a_col, lfc_b_col, lfc_c_col)
  miss <- setdiff(req, names(df))
  if (length(miss)) stop("Missing required columns: ", paste(miss, collapse = ", "))

  a <- as.numeric(df[[lfc_a_col]])
  b <- as.numeric(df[[lfc_b_col]])
  c_val <- as.numeric(df[[lfc_c_col]])
  ok <- is.finite(a) & is.finite(b) & is.finite(c_val)
  d <- df[ok, , drop = FALSE]
  a <- a[ok]; b <- b[ok]; c_val <- c_val[ok]
  if (!length(a)) stop("No finite 3-way log2FC values to plot.")

  # Positive component projects along each arm's ray (0, 120, 240 deg).
  ang <- c(0, 2 * pi / 3, 4 * pi / 3)
  d$.px <- a * cos(ang[1]) + b * cos(ang[2]) + c_val * cos(ang[3])
  d$.py <- a * sin(ang[1]) + b * sin(ang[2]) + c_val * sin(ang[3])
  d$.mag <- sqrt(d$.px^2 + d$.py^2)
  dom <- max.col(cbind(pmax(a, 0), pmax(b, 0), pmax(c_val, 0)), ties.method = "first")
  d$.arm <- factor(arm_labels[dom], levels = arm_labels)
  lim <- max(d$.mag, na.rm = TRUE) * 1.15
  if (!is.finite(lim) || lim == 0) lim <- 1

  rays <- data.frame(
    xend = lim * 0.92 * cos(ang),
    yend = lim * 0.92 * sin(ang),
    lab = arm_labels,
    lx = lim * 1.02 * cos(ang),
    ly = lim * 1.02 * sin(ang),
    stringsAsFactors = FALSE
  )

  p <- ggplot2::ggplot(d, ggplot2::aes(x = .px, y = .py)) +
    ggplot2::geom_segment(
      data = rays, ggplot2::aes(x = 0, y = 0, xend = xend, yend = yend),
      inherit.aes = FALSE, linetype = "dashed", linewidth = 0.28, color = "#999999"
    ) +
    ggplot2::geom_point(ggplot2::aes(color = .arm), size = 0.9, alpha = 0.7) +
    ggplot2::geom_text(
      data = rays, ggplot2::aes(x = lx, y = ly, label = lab),
      inherit.aes = FALSE, size = 2.4, fontface = "bold"
    ) +
    ggplot2::coord_fixed(ratio = 1, xlim = c(-lim * 1.1, lim * 1.1), ylim = c(-lim * 1.1, lim * 1.1)) +
    ggplot2::labs(x = "Polar projection X", y = "Polar projection Y", title = title, color = "Dominant arm") +
    theme_publication()

  if (symbol_col %in% names(d) && top_n_label > 0L) {
    eligible <- which(filter_display_gene_labels(d, symbol_col = symbol_col, status_col = status_col))
    if (length(eligible)) {
      pick <- eligible[order(-d$.mag[eligible])][seq_len(min(length(eligible), as.integer(top_n_label)))]
      lab_d <- d[pick, , drop = FALSE]
      lab_d$.sym <- as.character(lab_d[[symbol_col]])
      if (requireNamespace("ggrepel", quietly = TRUE)) {
        p <- p + ggrepel::geom_text_repel(
          data = lab_d, ggplot2::aes(label = .sym),
          size = 2.1, max.overlaps = 30, segment.size = 0.22, seed = 42
        )
      }
    }
  }
  if (!is.null(filename)) {
    save_pdf_plot(p, filename, width = width / 25.4, height = height / 25.4)
  }
  p
}
