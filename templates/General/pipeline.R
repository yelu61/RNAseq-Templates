# Shared General stage expressions. Evaluated in one workflow environment.
# Both the notebook and CLI execute these exact stages.

general_stage_code <- list(
  input = quote({
    rawcount <- if (is.null(HANDOFF_FILE)) read_count_table(INPUT_FILE, INPUT_FORMAT) else
      read_handoff_counts(INPUT_FILE, FEATURE_ANNOTATION_FILE, COUNT_COLS)
    preprocess_summary_rows <- list()
    preprocess_summary_rows[["raw_input"]] <- summarize_raw_input(rawcount, FEATURE_ID_COL, BIOTYPE_COL, BIOTYPE_FILTER)

    if (!is.null(BIOTYPE_COL) && BIOTYPE_COL %in% colnames(rawcount)) {
      rawcount <- rawcount[rawcount[[BIOTYPE_COL]] == BIOTYPE_FILTER, ]
    }
    preprocess_summary_rows[["after_biotype_filter"]] <- data.frame(step = "after_biotype_filter_rows", value = nrow(rawcount))

    feature_annotation <- read_feature_annotation(rawcount, if (is.null(HANDOFF_FILE)) FEATURE_ANNOTATION_FILE else NULL,
      FEATURE_ID_COL, FEATURE_SYMBOL_COL, FEATURE_ENTREZ_COL, FEATURE_ID_TYPE)
    count_col_names <- detect_count_columns(rawcount, FEATURE_ID_COL, COUNT_COLS,
      annotation_cols = c(FEATURE_SYMBOL_COL, FEATURE_ENTREZ_COL, BIOTYPE_COL))
    if (!is.null(SAMPLE_METADATA_FILE)) {
      read_sample_metadata(SAMPLE_METADATA_FILE, count_col_names, SAMPLE_ID_COLUMN,
                           required_columns = "condition")
      SAMPLE_NAMES <- setNames(count_col_names, count_col_names)
    }
    validate_sample_design(SAMPLE_NAMES, GROUPS, GROUP_LEVELS, COMPARISONS, count_col_names)

    countData <- build_count_matrix(rawcount, FEATURE_ID_COL, count_col_names, SAMPLE_NAMES,
                                    duplicate_report_file = "./1-DEG/Duplicated_feature_ids.csv")
    feature_annotation <- align_feature_annotation(feature_annotation, rownames(countData))
    validate_count_matrix(countData)
    countData_before_gene_filter <- countData
    plot_count_distribution_pdf(countData_before_gene_filter, "./3-Visualization/Raw_count_distribution_boxplot.pdf")
    preprocess_summary_rows[["after_feature_id_dedup"]] <- data.frame(step = "after_feature_id_dedup_rows", value = nrow(countData))

    # One sample table feeds the model and every downstream score/figure.
    if (!is.null(SAMPLE_METADATA_FILE)) {
      colData <- read_sample_metadata(SAMPLE_METADATA_FILE, colnames(countData), SAMPLE_ID_COLUMN,
                                     required_columns = "condition")
      colData$sample <- rownames(colData)
      for (field in setdiff(names(colData), c("sample", SAMPLE_ID_COLUMN))) {
        if (is.character(colData[[field]])) colData[[field]] <- factor(colData[[field]])
      }
      colData$condition <- factor(colData$condition, levels = GROUP_LEVELS)
    } else {
      colData <- make_col_data(countData, SAMPLE_NAMES, GROUPS, GROUP_LEVELS)
      if (!is.null(PAIR_ID)) colData$pair_id <- factor(align_to_sample_order(PAIR_ID, colnames(countData), "PAIR_ID"))
      colData <- add_batch_col(colData, BATCH_VECTOR)
    }
    if ("pair_id" %in% names(colData)) {
      DESIGN_FORMULA <- update(DESIGN_FORMULA, ~ pair_id + .)
      cat("Paired design enabled:", deparse(DESIGN_FORMULA), "\n")
    }
    group <- colData$condition
    if (!is.null(BATCH_VECTOR)) validate_batch_design(BATCH_VECTOR, DESIGN_FORMULA, SAMPLE_NAMES)

    sample_qc <- calculate_sample_qc(countData, colData, group_col = "condition")
    sample_qc <- flag_sample_qc(sample_qc,
                                min_library_size = MIN_LIBRARY_SIZE,
                                min_detected_genes = MIN_DETECTED_GENES,
                                max_zero_fraction = MAX_ZERO_FRACTION,
                                min_median_correlation_z = MIN_MEDIAN_CORRELATION_Z)
    write.csv(sample_qc, "./3-Visualization/Sample_QC_metrics.csv", row.names = FALSE)
    plot_sample_qc_pdf(sample_qc, "./3-Visualization/Sample_QC_metrics.pdf", group_colors)
    plot_sample_correlation_pdf(sample_qc, "./3-Visualization/Sample_correlation_heatmap_raw_counts.pdf")

    if (any(sample_qc$qc_flag)) {
      cat("QC-flagged samples (review before excluding):\n")
      print(sample_qc[sample_qc$qc_flag, c("sample", "qc_reason")])
    }

    if (length(SAMPLE_EXCLUDE) > 0) {
      exclusion_res <- apply_sample_exclusion(countData, colData, SAMPLE_EXCLUDE)
      countData <- exclusion_res$count_data
      colData <- exclusion_res$col_data
      group <- colData$condition
      cat("Excluded samples:", paste(exclusion_res$excluded_samples, collapse = ", "), "\n")
    }

    if (!is.null(PAIR_ID)) {
      ids <- as.character(colData$pair_id)
      conditions <- as.character(colData$condition)
      if (anyNA(ids) || any(!nzchar(ids)) || anyDuplicated(data.frame(ids, conditions))) {
        stop("Pair metadata requires one sample per pair and condition after exclusion.")
      }
      for (pair in comparison_pairs) {
        a <- ids[conditions == pair[1]]; b <- ids[conditions == pair[2]]
        if (!setequal(a, b) || length(a) < 2) stop("Incomplete paired comparison after exclusion: ", paste(pair, collapse = " vs "))
      }
    }
    interaction_plan <- NULL
    filter_group <- group
    if (!is.null(INTERACTION_FACTOR)) {
      interaction_plan <- interaction_design(colData, DESIGN_FORMULA, COMPARISONS,
                                             INTERACTION_FACTOR, INTERACTION_CONTRASTS)
      filter_group <- interaction(group, colData[[INTERACTION_FACTOR]], drop = TRUE)
    }
    write_design_contract(colData, DESIGN_FORMULA, COMPARISONS, plan = interaction_plan)
    filter_res <- filter_low_count_genes(countData, filter_group, MIN_COUNT)
    countData <- filter_res$count_data
    feature_annotation <- align_feature_annotation(feature_annotation, rownames(countData))
    min_replicates <- filter_res$min_replicates

    retention_df <- calculate_filter_retention(countData_before_gene_filter, countData)
    write.csv(retention_df, "./3-Visualization/Filter_retention_by_sample.csv", row.names = FALSE)
    plot_filter_retention_pdf(retention_df, "./3-Visualization/Filter_retention_by_sample.pdf")

    preprocess_summary_rows[["after_sample_exclusion"]] <- data.frame(step = "samples_after_optional_exclusion", value = ncol(countData))
    preprocess_summary_rows[["after_low_count_filter"]] <- data.frame(step = "genes_after_low_count_filter", value = nrow(countData))
    preprocessing_summary <- write_preprocessing_summary("./1-DEG/Preprocessing_summary.csv", preprocess_summary_rows)

    cat("After QC/exclusion/filtering:", nrow(countData), "genes x", ncol(countData), "samples\n")
  }),
  qc = quote({
    model_design <- if (is.null(interaction_plan)) DESIGN_FORMULA else interaction_plan$full
    dds <- DESeqDataSetFromMatrix(countData = countData, colData = colData, design = model_design)
    vsd <- vst(dds, blind = TRUE)
    vsd_feature_mat <- assay(vsd)
    vsd_mat <- collapse_expression_to_symbols(vsd_feature_mat, feature_annotation)

    plot_pca_pdf(vsd, GROUP_LEVELS, group_colors, "./3-Visualization/PCA_plot.pdf")

    if ("batch" %in% colnames(colData)) {
      batch_used <- as.character(colData[colnames(vsd), "batch"])
      plot_pca_by_batch_pdf(vsd, batch_used, "./3-Visualization/PCA_by_batch.pdf")
      pve_df <- summarize_pve_by_batch(vsd, batch_used, condition_vec = as.character(colData$condition))
      write.csv(pve_df, "./3-Visualization/Batch_PVE_summary.csv", row.names = FALSE)
      plot_batch_pve_pdf(pve_df, "./3-Visualization/Batch_PVE_barplot.pdf")
      cat("Batch-effect diagnostics saved.\n")
    }

    plot_sample_distance_pdf(vsd, "./3-Visualization/Sample_distance_heatmap.pdf")

    display_key <- if (any(feature_annotation$annotation_status == "mapped")) "gene_symbol" else "feature_id"
    display_table <- data.frame(display_label = rownames(vsd_mat), vsd_mat, check.names = FALSE)
    names(display_table)[1] <- display_key
    write.csv(display_table, "./1-DEG/vsd_matrix.csv", row.names = FALSE)
    write.csv(data.frame(feature_id = rownames(vsd_feature_mat), vsd_feature_mat, check.names = FALSE),
      "./1-DEG/vsd_feature_matrix.csv", row.names = FALSE)
    write.csv(feature_annotation, "./1-DEG/feature_annotation.csv", row.names = FALSE, na = "")
    write.csv(as.data.frame(colData), "./1-DEG/colData.csv", row.names = FALSE)
    save(rawcount, countData_before_gene_filter, countData, group, colData, sample_qc,
         retention_df, preprocessing_summary, feature_annotation, dds, vsd, vsd_feature_mat, vsd_mat,
         file = "./1-DEG/step0-input.Rdata")
  }),
  model = quote({
    cat("Running DESeq2...\n")
    dds <- DESeq(dds)

    res_list <- extract_deseq2_results(dds = dds, comparisons = COMPARISONS, condition_col = "condition",
                                       alpha = DESEQ_ALPHA, shrink_type = "ashr",
                                       feature_annotation = feature_annotation,
                                       contrast_vectors = interaction_plan$contrasts)
    all_gene_deg_dir <- write_all_gene_deg_results(res_list, outdir = "./1-DEG")
    if (RUN_INTERACTION_LRT) {
      lrt <- interaction_lrt(dds, interaction_plan, DESEQ_ALPHA)
      write.csv(lrt, "./1-DEG/interaction_LRT.csv", row.names = FALSE)
    }
  }),
  thresholds = quote({
    deg_by_threshold <- build_deg_threshold_sets(res_list, THRESHOLD_GRID,
                                                 pvalue_column = DEG_PVALUE_COLUMN, lfc_column = DEG_LFC_COLUMN)
    default_res_list <- get_threshold_result(deg_by_threshold, DEFAULT_THRESHOLD)
    deg_summary <- write_deg_threshold_outputs(deg_by_threshold, outdir = "./1-DEG",
                                               threshold_grid = THRESHOLD_GRID,
                                               pvalue_column = DEG_PVALUE_COLUMN, lfc_column = DEG_LFC_COLUMN)
    lfc_strategy_summary <- write_lfc_strategy_summary(res_list, THRESHOLD_GRID, outdir = "./1-DEG",
                                                       pvalue_column = DEG_PVALUE_COLUMN)
    deg_diagnostic_summary <- write_deg_diagnostic_summary(res_list, THRESHOLD_GRID, outdir = "./1-DEG")

    if (isTRUE(EXPORT_EXCEL)) {
      write_deg_excel(deg_by_threshold, outdir = "./1-DEG", filename = "DEG_results.xlsx")
      cat("Excel export saved: ./1-DEG/DEG_results.xlsx\n")
    }
    save(res_list, deg_by_threshold, deg_summary, lfc_strategy_summary, deg_diagnostic_summary,
         all_gene_deg_dir, feature_annotation, dds, vsd, vsd_feature_mat, vsd_mat,
         colData, GROUP_LEVELS, COMPARISONS, SPECIES,
         file = "./1-DEG/DEG_results.Rdata")
    print(deg_summary)
  }),
  deg_plots = quote({
    plot_deg_summary_pdf(deg_summary, "./3-Visualization/DEG_threshold_summary_barplot.pdf")
    if (exists("lfc_strategy_summary") && nrow(lfc_strategy_summary) > 0) {
      plot_lfc_strategy_summary_pdf(lfc_strategy_summary, "./3-Visualization/DEG_raw_vs_shrunken_summary_barplot.pdf")
    }

    top_genes_mad <- head(order(rowMads(vsd_mat), decreasing = TRUE), 1000)
    plot_expression_heatmap_pdf(vsd_mat[top_genes_mad, , drop = FALSE],
      filename = "./3-Visualization/Heatmap_top1000_variable_genes.pdf",
      title = "Top 1000 Variable Genes", group = as.character(colData$condition),
      group_levels = GROUP_LEVELS, group_colors = group_colors,
      show_row_names = FALSE, show_column_names = FALSE, cluster_columns = TRUE,
      width = mm_to_in(183), height = mm_to_in(247))
    for (tier in THRESHOLD_GRID$name) {
      th <- THRESHOLD_GRID[THRESHOLD_GRID$name == tier, , drop = FALSE]
      p_col <- threshold_p_column(th, DEG_PVALUE_COLUMN)
      tier_dir <- file.path("3-Visualization", tier)
      dir.create(tier_dir, recursive = TRUE, showWarnings = FALSE)
      for (comp_name in names(res_list)) {
        label <- paste(comp_name, tier, if (p_col == "pvalue") "(exploratory nominal P)" else "")
        plot_volcano_pdf(res_list[[comp_name]], comp_name = label,
          pvalue_thresh = th$p_cutoff, log2fc_thresh = th$log2fc,
          pvalue_column = p_col, lfc_column = DEG_LFC_COLUMN,
          filename = file.path(tier_dir, paste0("Volcano_", comp_name, ".pdf")))
        record_general_job("deg_plots", comp_name, tier, "volcano")
        marked <- deg_by_threshold[[tier]][[comp_name]]
        selected <- marked[marked$significance %in% c("Up", "Down"), , drop = FALSE]
        selected <- selected[order(selected[[p_col]]), , drop = FALSE]
        feature_column <- result_feature_column(selected, "display")
        genes <- intersect(head(selected[[feature_column]], 30), rownames(vsd_mat))
        if (length(genes)) {
          plot_expression_heatmap_pdf(vsd_mat[genes, , drop = FALSE],
            filename = file.path(tier_dir, paste0("Heatmap_topDEGs_", comp_name, ".pdf")),
            title = paste("Top DEGs:", label), group = as.character(colData$condition),
            group_levels = GROUP_LEVELS, group_colors = group_colors,
            show_row_names = TRUE, show_column_names = TRUE, row_font_size = 7,
            column_font_size = 8, cluster_columns = FALSE, cluster_rows = length(genes) > 1,
            width = 10, height = max(5, 0.22 * length(genes) + 3))
        }
        record_general_job("deg_plots", comp_name, tier, "topDEG_heatmap",
          if (length(genes)) "completed" else "empty", if (!length(genes)) "No selected genes" else "")
      }
    }
  }),
  ora = quote({
    org_code <- ifelse(SPECIES == "human", "hsa", "mmu")
    if (!is.null(ENRICHMENT_COLLECTIONS)) {
      fixed_universe <- unique(map_symbols_to_entrez(rownames(vsd_mat), org_db)$ENTREZID)
      ora_threshold <- run_threshold_ora_collections(
        res_list = res_list, threshold_grid = THRESHOLD_GRID,
        collections = ENRICHMENT_COLLECTIONS, org_db = org_db, organism = org_code,
        pvalue_column = DEG_PVALUE_COLUMN, lfc_column = DEG_LFC_COLUMN,
        outdir = "./2-GSEA", plotdir = "./3-Visualization",
        universe_mode = ORA_UNIVERSE_MODE, fixed_universe = fixed_universe)
      if (any(ora_threshold$status$status == "failed")) {
        stop("ORA failed; inspect 2-GSEA/ORA_collection_status.csv. A failed job is not an empty result.")
      }
      saveRDS(ora_threshold, "./2-GSEA/ora_results.rds")
      ora_summary <- ora_threshold$summary
      for (i in seq_len(nrow(ora_threshold$status))) {
        job <- ora_threshold$status[i, , drop = FALSE]
        record_general_job("ora", comparison = job$comparison, threshold = job$threshold,
          collection = job$collection, direction = job$direction, artifact = "enrichment",
          status = job$status, reason = job$reason)
      }
      plot_rows <- ora_summary[ora_summary$status %in% c("completed", "empty"), , drop = FALSE]
      if (nrow(plot_rows)) {
        plot_rows$direction <- factor(plot_rows$direction, levels = c("up", "down", "all"))
        p_ora_collection <- ggplot(plot_rows, aes(x = comparison, y = terms, fill = direction)) +
          geom_col(position = "dodge", width = 0.7) +
          facet_grid(collection ~ threshold, scales = "free_x") +
          scale_fill_manual(values = c(up = "#d6604d", down = "#4393c3", all = "#8073ac")) +
          labs(x = NULL, y = "Significant ORA terms", title = "ORA Across Thresholds and Collections",
            caption = paste("Universe:", ORA_UNIVERSE_MODE, "| BH adjustment within each collection/comparison")) +
          theme_publication(base_size = 8) +
          theme(axis.text.x = element_text(angle = 35, hjust = 1), legend.position = "top")
        save_pdf_plot(p_ora_collection, "./3-Visualization/ORA_collection_summary_barplot.pdf",
          width = max(10, 2.2 * length(COMPARISONS)), height = max(5, 2.2 * length(unique(plot_rows$collection))))
      }
    } else {
    background_entrez <- map_symbols_to_entrez(rownames(vsd_mat), org_db)
    background_universe <- unique(background_entrez$ENTREZID)

    ora_threshold <- run_threshold_ora(res_list = res_list, threshold_grid = THRESHOLD_GRID,
                                       org_db = org_db, universe = background_universe, organism = org_code,
                                       pvalue_column = DEG_PVALUE_COLUMN, lfc_column = DEG_LFC_COLUMN,
                                       outdir = "./2-GSEA", plotdir = "./3-Visualization",
                                       go_reference = GO_REFERENCE, kegg_reference = KEGG_REFERENCE,
                                       run_kegg = RUN_KEGG)
    if (any(ora_threshold$status$status == "failed")) {
      stop("ORA failed; inspect 2-GSEA/ORA_job_status.csv. A failed job is not an empty result.")
    }
    saveRDS(ora_threshold, "./2-GSEA/ora_results.rds")
    ora_summary <- ora_threshold$summary
    write.csv(ora_summary, "./2-GSEA/ORA_threshold_summary.csv", row.names = FALSE)

    # Every configured tier receives theme maps and multi-comparison views.
    # Reuse the per-comparison ORA results: the comparison view must not query
    # a second reference or silently change each comparison's testing family.
    for (tier in THRESHOLD_GRID$name) {
      tier_dir <- file.path("3-Visualization", tier, "ORA")
      dir.create(tier_dir, recursive = TRUE, showWarnings = FALSE)
      for (db in c("go", "kegg")) {
        objects <- lapply(ora_threshold$results[[tier]], function(x) x[[db]])
        objects <- Filter(function(x) !is.null(x) && nrow(as.data.frame(x)) > 0, objects)
        filename <- file.path(tier_dir, paste0("Theme_dotheatmap_", toupper(db), "_ORA.pdf"))
        if (length(objects)) {
          plot_theme_dotheatmap_from_results(objects, filename,
            title = paste(toupper(db), "ORA themes", tier),
            subtitle = paste(tier, "|", threshold_p_column(THRESHOLD_GRID[THRESHOLD_GRID$name == tier, ], DEG_PVALUE_COLUMN)),
            theme_defs = default_enrichment_themes(),
            ontology_filter = if (db == "go") "BP" else NULL, top_n = 3)
        }
        record_general_job("ora", threshold = tier, artifact = paste(db, "theme_map"),
          status = if (db == "kegg" && !RUN_KEGG) "disabled" else if (file.exists(filename)) "completed" else "empty",
          reason = if (!file.exists(filename)) "No selected terms matching the theme definitions" else "")
        for (direction in c("all", "up", "down")) {
          key <- paste0(db, if (direction == "all") "" else paste0("_", direction))
          objects <- lapply(ora_threshold$results[[tier]], function(x) x[[key]])
          tables <- lapply(objects, function(x) {
            if (is.null(x)) return(NULL)
            tab <- as.data.frame(x)
            if (db == "go" && COMPARECLUSTER_ONTOLOGY != "ALL" && "ONTOLOGY" %in% names(tab)) {
              tab <- tab[tab$ONTOLOGY == COMPARECLUSTER_ONTOLOGY, , drop = FALSE]
            }
            tab
          })
          nonempty <- tables[vapply(tables, function(x) !is.null(x) && nrow(x) > 0, logical(1))]
          status <- if (!RUN_COMPARECLUSTER || (db == "kegg" && !RUN_KEGG)) "disabled" else
            if (length(COMPARISONS) < 2) "not_applicable" else if (length(nonempty) < 2) "empty" else "completed"
          if (status == "completed") {
            combined <- do.call(rbind, lapply(names(nonempty), function(name) {
              x <- nonempty[[name]]; x$Cluster <- name; x
            }))
            combined$Cluster <- factor(combined$Cluster, levels = names(res_list))
            view <- methods::new("compareClusterResult", compareClusterResult = combined,
              geneClusters = setNames(rep(list(character()), length(nonempty)), names(nonempty)),
              fun = paste0("enrich", toupper(db)))
            prefix <- file.path(tier_dir, paste0("compareCluster_", toupper(db), "_", direction))
            write.csv(combined, paste0(prefix, ".csv"), row.names = FALSE)
            save_pdf_plot(enrichplot::dotplot(view, showCategory = 15) +
              ggplot2::labs(title = paste(toupper(db), "ORA", tier, direction),
                subtitle = "Saved per-comparison ORA; BH adjustment within each comparison"),
              paste0(prefix, ".pdf"), width = 10, height = 8)
          }
          record_general_job("ora", threshold = tier, artifact = paste(db, "compareCluster", direction), status = status,
            reason = if (status == "empty") "Fewer than two comparisons have selected terms" else "")
        }
      }
    }

    # ORA summary plots
    if (exists("ora_summary") && nrow(ora_summary) > 0) {
      ora_long <- ora_summary %>%
        pivot_longer(cols = c("GO_terms", "KEGG_terms"), names_to = "Database", values_to = "Terms") %>%
        filter(!is.na(Terms))
      p_ora_summary <- ggplot(ora_long, aes(x = Comparison, y = Terms, fill = Database)) +
        geom_col(position = "dodge", width = 0.7) +
        facet_wrap(~ Threshold, scales = "free_x") +
        labs(x = NULL, y = "Significant ORA terms", title = "ORA Term Counts Across DEG Thresholds",
          caption = "Disabled/not-applicable jobs omitted; see ORA_job_status.csv") +
        theme_publication(base_size = 8) +
        theme(axis.text.x = element_text(angle = 35, hjust = 1), legend.position = "top")
      if (nrow(ora_long)) save_pdf_plot(p_ora_summary, "./3-Visualization/ORA_threshold_summary_barplot.pdf", width = 10, height = 5)

      directional_cols <- intersect(c("GO_up_terms", "GO_down_terms", "KEGG_up_terms", "KEGG_down_terms"), colnames(ora_summary))
      if (length(directional_cols) > 0) {
        ora_direction_long <- ora_summary %>%
          pivot_longer(cols = all_of(directional_cols), names_to = "Category", values_to = "Terms") %>%
          filter(!is.na(Terms)) %>%
          separate(Category, into = c("Database", "Direction", "metric"), sep = "_", remove = FALSE)
        p_ora_direction <- ggplot(ora_direction_long, aes(x = Comparison, y = Terms, fill = Direction)) +
          geom_col(position = "dodge", width = 0.7) +
          facet_grid(Database ~ Threshold, scales = "free_x") +
          scale_fill_manual(values = c("up" = "#d6604d", "down" = "#4393c3")) +
          labs(x = NULL, y = "Directional ORA terms", title = "UP/DOWN ORA Term Counts") +
          theme_publication(base_size = 8) +
          theme(axis.text.x = element_text(angle = 35, hjust = 1), legend.position = "top")
        if (nrow(ora_direction_long)) save_pdf_plot(p_ora_direction, "./3-Visualization/ORA_directional_summary_barplot.pdf", width = 11, height = 7)
      }
    }
    }
  }),
  gsea = quote({
    # Rank-based analysis is independent of the DEG threshold grid.
    org_code <- ifelse(SPECIES == "human", "hsa", "mmu")
    if (!is.null(ENRICHMENT_COLLECTIONS)) {
      gsea_collection <- run_gsea_collections(res_list = res_list,
        collections = ENRICHMENT_COLLECTIONS, org_db = org_db, organism = org_code,
        rank_column = GSEA_RANK_COLUMN, outdir = "./2-GSEA",
        plotdir = "./3-Visualization/GSEA/overview", seed = ANALYSIS_SEED)
      if (any(gsea_collection$status$status == "failed")) {
        stop("GSEA failed; inspect 2-GSEA/GSEA_collection_status.csv. A failed job is not an empty result.")
      }
      gsea_results <- gsea_collection$results
      saveRDS(gsea_results, "./2-GSEA/gsea_results.rds")
      for (i in seq_len(nrow(gsea_collection$status))) {
        job <- gsea_collection$status[i, , drop = FALSE]
        record_general_job("gsea", comparison = job$comparison,
          collection = job$collection, artifact = "ranked_enrichment",
          status = job$status, reason = job$reason)
      }
      plot_rows <- gsea_collection$status[gsea_collection$status$status %in% c("completed", "empty"), , drop = FALSE]
      if (nrow(plot_rows)) {
        p_gsea_collection <- ggplot(plot_rows, aes(x = comparison, y = terms, fill = collection)) +
          geom_col(position = "dodge", width = 0.7) +
          labs(x = NULL, y = "Returned GSEA terms", title = "GSEA Across Collections") +
          theme_publication(base_size = 8) +
          theme(axis.text.x = element_text(angle = 35, hjust = 1), legend.position = "top")
        save_pdf_plot(p_gsea_collection, "./3-Visualization/GSEA/GSEA_collection_summary_barplot.pdf",
          width = max(9, 2.2 * length(COMPARISONS)), height = 5)
      }
    } else {
    ranked_lists <- lapply(res_list, ranked_gene_list, rank_column = GSEA_RANK_COLUMN)
    gsea_results <- list()
    gsea_root <- "./3-Visualization/GSEA"
    gsea_overview_outdir <- file.path(gsea_root, "overview")
    dir.create(gsea_overview_outdir, showWarnings = FALSE, recursive = TRUE)
    for (comp_name in names(ranked_lists)) {
      entrezList <- make_entrez_ranked_list(ranked_lists[[comp_name]], org_db)
      if (length(entrezList) >= 10) {
        ggo <- run_go_gsea(entrezList, org_db = org_db, ont = "ALL", min_size = 10, max_size = 500, p_cutoff = 0.05, reference = GO_REFERENCE)
        if (!is.null(ggo)) {
          write_gsea_tables(ggo, paste0("./2-GSEA/GSEA_GO_", comp_name, ".csv"))
          plot_gsea_suite_pdf(ggo, file.path(gsea_overview_outdir, paste0("GSEA_GO_", comp_name)), paste("GSEA GO -", comp_name))
        }
        gkegg <- if (isTRUE(RUN_KEGG)) run_kegg_gsea(entrezList, organism = org_code, min_size = 10, max_size = 500, p_cutoff = 0.05, reference = KEGG_REFERENCE) else NULL
        if (!is.null(gkegg)) {
          write_gsea_tables(gkegg, paste0("./2-GSEA/GSEA_KEGG_", comp_name, ".csv"))
          plot_gsea_suite_pdf(gkegg, file.path(gsea_overview_outdir, paste0("GSEA_KEGG_", comp_name)), paste("GSEA KEGG -", comp_name))
        }
        gsea_results[[comp_name]] <- list(go = ggo, kegg = gkegg)
        for (db in c("go", "kegg")) {
          obj <- gsea_results[[comp_name]][[db]]
          record_general_job("gsea", comp_name, artifact = db,
            status = if (db == "kegg" && !RUN_KEGG) "disabled" else if (is.null(obj) || !nrow(as.data.frame(obj))) "empty" else "completed")
        }
      } else {
        record_general_job("gsea", comp_name, status = "not_applicable", reason = "Fewer than 10 mapped ranked genes")
      }
    }
    # Cache the gseaResult objects so downstream/custom figures (e.g. single-term
    # gseaplot2 in visualize_results.R) can be regenerated without re-running GSEA.
    saveRDS(gsea_results, "./2-GSEA/gsea_results.rds")

    # ---- Theme dot-heatmaps ----
    theme_outdir <- file.path(gsea_root, "theme_maps")
    dir.create(theme_outdir, showWarnings = FALSE, recursive = TRUE)
    go_gsea_map <- lapply(gsea_results, function(x) x$go)
    kegg_gsea_map <- lapply(gsea_results, function(x) x$kegg)
    drop_empty <- function(lst) lst[sapply(lst, function(x) !is.null(x) && nrow(as.data.frame(x)) > 0)]
    go_gsea_map <- drop_empty(go_gsea_map); kegg_gsea_map <- drop_empty(kegg_gsea_map)
    theme_defs <- default_enrichment_themes()
    if (length(go_gsea_map) >= 1) {
      plot_theme_dotheatmap_from_results(go_gsea_map, filename = file.path(theme_outdir, "Theme_dotheatmap_GO_GSEA.pdf"),
                                         title = "GO GSEA Biological Themes",
                                         subtitle = "GO-BP GSEA | top terms per theme",
                                         theme_defs = theme_defs, ontology_filter = "BP", top_n = 3)
    }
    if (length(kegg_gsea_map) >= 1) {
      plot_theme_dotheatmap_from_results(kegg_gsea_map, filename = file.path(theme_outdir, "Theme_dotheatmap_KEGG_GSEA.pdf"),
                                         title = "KEGG GSEA Pathway Themes",
                                         subtitle = "KEGG GSEA | top terms per theme",
                                         theme_defs = theme_defs, ontology_filter = NULL, top_n = 3)
    }

    # ---- Single-term GSEA figures ----
    single_term_outdir <- file.path(gsea_root, "running_curves")
    dir.create(single_term_outdir, showWarnings = FALSE, recursive = TRUE)
    for (comp_name in names(gsea_results)) {
      ggo <- gsea_results[[comp_name]]$go
      gkegg <- gsea_results[[comp_name]]$kegg
      if (!is.null(ggo)) {
        ggo_df <- as.data.frame(ggo); ggo_df <- ggo_df[order(ggo_df$p.adjust, -abs(ggo_df$NES)), ]
        top_terms <- rbind(utils::head(ggo_df[ggo_df$NES > 0, ], 3), utils::head(ggo_df[ggo_df$NES < 0, ], 3))
        plot_gsea_term_figures_from_df(ggo, top_terms, outdir = file.path(single_term_outdir, paste0("GO_", comp_name)),
                                       contrast_label = comp_name, prefix = "gseaplot2_GO")
      }
      if (!is.null(gkegg)) {
        gkegg_df <- as.data.frame(gkegg); gkegg_df <- gkegg_df[order(gkegg_df$p.adjust, -abs(gkegg_df$NES)), ]
        top_terms <- rbind(utils::head(gkegg_df[gkegg_df$NES > 0, ], 3), utils::head(gkegg_df[gkegg_df$NES < 0, ], 3))
        plot_gsea_term_figures_from_df(gkegg, top_terms, outdir = file.path(single_term_outdir, paste0("KEGG_", comp_name)),
                                       contrast_label = comp_name, prefix = "gseaplot2_KEGG")
      }
    }
    }
  }),
  gsva = quote({
    gs_for_gsva <- list()
    gsva_scores_df <- NULL
    if (!is.null(custom_gene_sets)) {
      row_upper <- toupper(rownames(vsd_mat))
      upper_to_real <- setNames(rownames(vsd_mat), row_upper)
      for (gs_name in names(custom_gene_sets)) {
        found <- unique(upper_to_real[intersect(toupper(custom_gene_sets[[gs_name]]), names(upper_to_real))])
        if (length(found) >= 3) gs_for_gsva[[gs_name]] <- found
      }
      if (length(gs_for_gsva) > 0) {
        if (!exists("REUSE_GSVA_SCORES") || !isTRUE(REUSE_GSVA_SCORES)) {
          params <- gsvaParam(as.matrix(vsd_mat), gs_for_gsva, minSize = 1, maxSize = Inf,
                              kcdf = "Gaussian", tau = 1, maxDiff = TRUE)
          cat("Running GSVA...\n")
          gsva_scores <- gsva(params, verbose = FALSE, BPPARAM = SerialParam())
        }
        gsva_scores_df <- as.data.frame(gsva_scores)
        write.csv(gsva_scores_df, "./2-GSEA/GSVA_scores.csv")

        # Additional covariates use the same additive design as the count model.
        # With condition/pair alone, preserve the configured pairwise test.
        score_design <- if (length(setdiff(formula_term_labels(DESIGN_FORMULA), c("condition", "pair_id")))) DESIGN_FORMULA else NULL
        gsva_pair_id <- if (!is.null(PAIR_ID)) as.character(colData[colnames(gsva_scores_df), "pair_id"]) else NULL
        gsva_comp_pairs <- lapply(COMPARISONS, function(cp) c(cp[3], cp[2]))  # c(control, treat)
        gsva_stats <- pathway_group_comparison(gsva_scores,
                                   group = as.character(colData[colnames(gsva_scores_df), "condition"]),
                                   group_levels = GROUP_LEVELS, comparisons = gsva_comp_pairs,
                                   method = PAIRWISE_TEST_METHOD, p_adjust_method = PAIRWISE_P_ADJUST_METHOD,
                                   pair_id = gsva_pair_id,
                                   sample_metadata = if (!is.null(score_design)) as.data.frame(colData) else NULL,
                                   design_formula = score_design)
        if (!is.null(gsva_stats) && nrow(gsva_stats) > 0) {
          write.csv(gsva_stats, "./2-GSEA/GSVA_group_comparison.csv", row.names = FALSE)
        }

        plot_expression_heatmap_pdf(gsva_scores_df, filename = "./3-Visualization/GSVA_heatmap.pdf",
                                    title = "GSVA Scores",
                                    group = as.character(colData[colnames(gsva_scores_df), "condition"]),
                                    group_levels = GROUP_LEVELS, group_colors = group_colors,
                                    scale_rows = FALSE, show_row_names = TRUE, show_column_names = FALSE,
                                    row_font_size = 10, cluster_rows = TRUE, cluster_columns = TRUE,
                                    width = 8, height = max(3, length(gs_for_gsva) * 0.8), heatmap_name = "GSVA Score")

        sample_conditions <- data.frame(
          sample = colnames(gsva_scores_df),
          condition = factor(as.character(colData[colnames(gsva_scores_df), "condition"]), levels = GROUP_LEVELS))
        if (!is.null(PAIR_ID)) {
          sample_conditions$pair <- as.character(colData[colnames(gsva_scores_df), "pair_id"])
        }
        gsva_long <- gsva_scores_df %>%
          as.data.frame() %>%
          mutate(Signature = rownames(gsva_scores_df)) %>%
          pivot_longer(cols = -Signature, names_to = "sample", values_to = "Score") %>%
          left_join(sample_conditions, by = "sample")
        gsva_pair_col <- if (!is.null(PAIR_ID)) "pair" else NULL
        gsva_plot_stats <- gsva_stats
        gsva_plot_stats$Signature <- gsva_plot_stats$Pathway
        plot_group_boxplot_pdf(gsva_long, value_col = "Score", group_col = "condition", facet_col = "Signature",
                               comparisons = comparison_pairs,
                               method = PAIRWISE_TEST_METHOD, p_adjust_method = PAIRWISE_P_ADJUST_METHOD,
                               title = "GSVA Scores", ylab = "Score", group_colors = group_colors,
                               filename = "./3-Visualization/GSVA_boxplot.pdf", width = 12,
                               height = 3 * ceiling(length(gs_for_gsva) / 2),
                               pair_col = gsva_pair_col, stat_table = gsva_plot_stats)
        dir.create("./3-Visualization/GSVA_boxplots", showWarnings = FALSE, recursive = TRUE)
        for (sig in unique(gsva_long$Signature)) {
          sig_data <- gsva_long %>% filter(Signature == sig)
          plot_group_violin_boxplot_pdf(sig_data, value_col = "Score", group_col = "condition",
                                        comparisons = comparison_pairs,
                                        method = PAIRWISE_TEST_METHOD, p_adjust_method = PAIRWISE_P_ADJUST_METHOD,
                                        title = sig, ylab = "GSVA Score", group_colors = group_colors,
                                        filename = file.path("./3-Visualization/GSVA_boxplots", paste0("GSVA_boxplot_", safe_plot_name(sig), ".pdf")),
                                        width = 5.5, height = 6,
                                        pair_col = gsva_pair_col, stat_table = gsva_plot_stats[gsva_plot_stats$Signature == sig, , drop = FALSE])
        }
      }
    }
    record_general_job("gsva", status = if (length(gs_for_gsva)) "completed" else "not_applicable",
      reason = if (!length(gs_for_gsva)) "No custom gene sets with at least three matched genes" else "")
  }),
  single_genes = quote({
    # Key-gene + custom gene-set heatmaps
    safe_plot_name <- function(x) gsub("[^A-Za-z0-9_.-]+", "_", x)
    key_genes_in_mat <- intersect(KEY_GENES, rownames(vsd_mat))
    if (length(key_genes_in_mat) > 0) {
      plot_expression_heatmap_pdf(vsd_mat[key_genes_in_mat, , drop = FALSE],
                                  filename = "./3-Visualization/Heatmap_key_genes.pdf",
                                  title = "Key Genes",
                                  group = as.character(colData[colnames(vsd_mat), "condition"]),
                                  group_levels = GROUP_LEVELS, group_colors = group_colors,
                                  show_row_names = TRUE, show_column_names = TRUE,
                                  cluster_rows = length(key_genes_in_mat) > 1, cluster_columns = TRUE, row_font_size = 8,
                                  width = 8, height = max(5, 0.28 * length(key_genes_in_mat) + 3))
    }

    if (!is.null(custom_gene_sets) && length(custom_gene_sets) > 0) {
      dir.create("./3-Visualization/CustomGeneSets", showWarnings = FALSE, recursive = TRUE)
      row_upper <- toupper(rownames(vsd_mat))
      upper_to_real <- setNames(rownames(vsd_mat), row_upper)
      custom_heatmap_summary <- lapply(names(custom_gene_sets), function(set_name) {
        found <- unique(upper_to_real[intersect(toupper(custom_gene_sets[[set_name]]), names(upper_to_real))])
        data.frame(Signature = set_name, InputGenes = length(unique(custom_gene_sets[[set_name]])), FoundGenes = length(found))
      }) %>% bind_rows()
      write.csv(custom_heatmap_summary, "./3-Visualization/CustomGeneSets/custom_gene_set_heatmap_summary.csv", row.names = FALSE)
      for (set_name in names(custom_gene_sets)) {
        found <- unique(upper_to_real[intersect(toupper(custom_gene_sets[[set_name]]), names(upper_to_real))])
        if (length(found) < 2) next
        plot_expression_heatmap_pdf(vsd_mat[found, , drop = FALSE],
                                    filename = file.path("./3-Visualization/CustomGeneSets", paste0("Heatmap_", safe_plot_name(set_name), ".pdf")),
                                    title = paste0(set_name, " (", length(found), " genes)"),
                                    group = as.character(colData[colnames(vsd_mat), "condition"]),
                                    group_levels = GROUP_LEVELS, group_colors = group_colors,
                                    show_row_names = TRUE, show_column_names = TRUE,
                                    cluster_rows = TRUE, cluster_columns = TRUE, row_font_size = 8,
                                    width = 8, height = max(4.5, 0.28 * length(found) + 3))
      }
    }

    single_gene_dir <- "./3-Visualization/SingleGene"
    dir.create(single_gene_dir, showWarnings = FALSE, recursive = TRUE)
    found_genes <- intersect(KEY_GENES, rownames(vsd_mat))
    score_design <- if (length(setdiff(formula_term_labels(DESIGN_FORMULA), c("condition", "pair_id")))) DESIGN_FORMULA else NULL
    single_gene_stats <- if (length(found_genes)) pathway_group_comparison(
      vsd_mat[found_genes, , drop = FALSE], group = as.character(colData$condition),
      group_levels = GROUP_LEVELS, comparisons = comparison_pairs,
      method = PAIRWISE_TEST_METHOD, p_adjust_method = PAIRWISE_P_ADJUST_METHOD,
      pair_id = if (!is.null(PAIR_ID)) as.character(colData$pair_id) else NULL,
      sample_metadata = if (!is.null(score_design)) as.data.frame(colData) else NULL,
      design_formula = score_design) else data.frame()
    write.csv(single_gene_stats, file.path(single_gene_dir, "single_gene_statistics.csv"), row.names = FALSE)
    plot_gene_expression <- function(gene_name, vsd_mat_obj, dds_obj) {
      if (!gene_name %in% rownames(vsd_mat_obj)) return(NULL)
      plot_data <- data.frame(
        sample = colnames(vsd_mat_obj),
        expression = as.numeric(vsd_mat_obj[gene_name, colnames(vsd_mat_obj)]),
        condition = as.character(colData(dds_obj)[colnames(vsd_mat_obj), "condition"]))
      if (!is.null(PAIR_ID)) {
        plot_data$pair <- as.character(colData(dds_obj)[colnames(vsd_mat_obj), "pair_id"])
      }
      plot_data$condition <- factor(plot_data$condition, levels = GROUP_LEVELS)
      plot_group_bar_sem_pdf(plot_data, value_col = "expression", group_col = "condition",
                             comparisons = comparison_pairs,
                             method = PAIRWISE_TEST_METHOD, p_adjust_method = PAIRWISE_P_ADJUST_METHOD,
                             title = gene_name, ylab = "VST Expression", group_colors = group_colors,
                             filename = file.path(single_gene_dir, paste0("DEG_barplot_", safe_plot_name(gene_name), ".pdf")),
                             width = 5.5, height = 6, y_from_zero = TRUE,
                             pair_col = if (!is.null(PAIR_ID)) "pair" else NULL,
                             stat_table = single_gene_stats[single_gene_stats$Pathway == gene_name, , drop = FALSE])
    }
    found_genes <- intersect(KEY_GENES, rownames(vsd_mat))
    write.csv(data.frame(gene = found_genes), file.path(single_gene_dir, "key_genes_plotted.csv"), row.names = FALSE)
    for (gene in found_genes) plot_gene_expression(gene, vsd_mat, dds)
    record_general_job("single_genes", artifact = "key_genes",
      status = if (length(found_genes)) "completed" else "not_applicable",
      reason = if (!length(found_genes)) "No requested key genes matched the expression matrix" else "")
  }),
  overlap = quote({
    for (tier in THRESHOLD_GRID$name) {
      th <- THRESHOLD_GRID[THRESHOLD_GRID$name == tier, , drop = FALSE]
      tier_dir <- file.path("3-Visualization", tier)
      dir.create(tier_dir, recursive = TRUE, showWarnings = FALSE)
      for (direction in c("sig", "up", "down")) {
        sets <- build_deg_gene_sets(deg_by_threshold[[tier]], th$p_cutoff, th$log2fc,
          pvalue_column = threshold_p_column(th, DEG_PVALUE_COLUMN), lfc_column = DEG_LFC_COLUMN,
          direction = direction)
        status <- if (length(sets) < 2) "not_applicable" else if (!length(unique(unlist(sets)))) "empty" else "completed"
        prefix <- file.path(tier_dir, paste0("DEG_overlap_", direction))
        if (length(sets) >= 2) {
          write.csv(data.frame(gene = extract_intersection_genes(sets, mode = "all")),
            paste0(prefix, "_common_genes.csv"), row.names = FALSE)
          write.csv(data.frame(comparison = names(sets), genes = lengths(sets)),
            paste0(prefix, "_set_sizes.csv"), row.names = FALSE)
        }
        if (status == "completed") {
          visible_sets <- sets[lengths(sets) > 0]
          if (length(visible_sets) >= 2) {
            plot_deg_upset_pdf(visible_sets, paste0(prefix, "_upset.pdf"),
              title = paste("DEG overlap", tier, direction, "(non-empty sets; see set_sizes.csv)"))
          }
          plot_deg_overlap_heatmap_pdf(sets, paste0(prefix, "_jaccard.pdf"), title = paste(tier, direction))
        }
        record_general_job("overlap", threshold = tier, artifact = direction, status = status,
          reason = if (status == "not_applicable") "Fewer than two comparisons" else "")
      }
    }

    # Expression reversal is an explicit three-condition submodule of the
    # cross-contrast stage. It reuses the one DESeq2 fit and the configured
    # threshold grid, while keeping normal/disease/intervention roles visible.
    reversal_enabled <- exists("RUN_REVERSAL", inherits = TRUE) && isTRUE(RUN_REVERSAL)
    reversal_definitions_available <- exists("reversal_definitions", inherits = TRUE)
    if (reversal_enabled && reversal_definitions_available && nrow(reversal_definitions) > 0) {
      for (analysis_index in seq_len(nrow(reversal_definitions))) {
        analysis <- lapply(reversal_definitions[analysis_index, , drop = FALSE], as.character)
        for (tier in THRESHOLD_GRID$name) {
          th <- THRESHOLD_GRID[THRESHOLD_GRID$name == tier, , drop = FALSE]
          p_col <- threshold_p_column(th, DEG_PVALUE_COLUMN)
          reversal_result <- build_reversal_table(
            res_list = res_list, comparisons = COMPARISONS, analysis = analysis,
            pvalue_thresh = th$p_cutoff, log2fc_thresh = th$log2fc,
            pvalue_column = p_col, lfc_column = DEG_LFC_COLUMN,
            normalization_margin = REVERSAL_NORMALIZATION_MARGIN
          )
          paths <- write_reversal_outputs(
            reversal_result, outdir = "1-DEG", threshold = tier,
            analysis_name = analysis$name
          )
          record_general_job("overlap", comparison = analysis$name, threshold = tier,
            artifact = "reversal_table", status = "completed", reason = "")

          plot_dir <- file.path("3-Visualization", tier, "Reversal", safe_plot_name(analysis$name))
          dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)
          display_column <- result_feature_column(reversal_result$table, "display")
          quadrant_file <- file.path(plot_dir, "Reversal_quadrant.pdf")
          plot_reversal_quadrant_pdf(
            reversal_result$table, quadrant_file,
            title = paste("Expression reversal", analysis$name, tier),
            label_column = display_column
          )
          record_general_job("overlap", comparison = analysis$name, threshold = tier,
            artifact = "reversal_quadrant",
            status = if (file.exists(quadrant_file)) "completed" else "empty",
            reason = if (!file.exists(quadrant_file)) "No finite paired effects" else "")

          candidates <- reversal_result$candidates
          heatmap_file <- file.path(plot_dir, "Heatmap_reversal_candidates.pdf")
          heatmap_genes <- character()
          if (nrow(candidates)) {
            if (all(c("disease_padj", "intervention_padj") %in% colnames(candidates))) {
              score <- apply(candidates[, c("disease_padj", "intervention_padj"), drop = FALSE], 1,
                function(x) if (any(is.finite(x))) max(x[is.finite(x)]) else Inf)
              candidates <- candidates[order(score, -abs(candidates$disease_log2FoldChange),
                                               -abs(candidates$intervention_log2FoldChange)), , drop = FALSE]
            }
            heatmap_genes <- unique(as.character(utils::head(candidates[[display_column]], 50)))
            heatmap_genes <- heatmap_genes[!is.na(heatmap_genes) & nzchar(heatmap_genes)]
            heatmap_genes <- intersect(heatmap_genes, rownames(vsd_mat))
          }
          if (length(heatmap_genes)) {
            plot_expression_heatmap_pdf(
              vsd_mat[heatmap_genes, , drop = FALSE], filename = heatmap_file,
              title = paste("Reversal candidates", analysis$name, tier),
              group = as.character(colData[colnames(vsd_mat), "condition"]),
              group_levels = GROUP_LEVELS, group_colors = group_colors,
              show_row_names = TRUE, show_column_names = TRUE,
              cluster_columns = FALSE, row_font_size = 7, column_font_size = 7,
              width = 10, height = max(5, 0.22 * length(heatmap_genes) + 3)
            )
          }
          record_general_job("overlap", comparison = analysis$name, threshold = tier,
            artifact = "reversal_heatmap",
            status = if (file.exists(heatmap_file)) "completed" else "empty",
            reason = if (!length(heatmap_genes)) "No reversal candidates matched the display matrix" else "")
        }
      }
    } else {
      record_general_job("overlap", artifact = "reversal", status = if (reversal_enabled) "not_applicable" else "disabled",
        reason = if (reversal_enabled) "REVERSAL_ANALYSES is empty" else "RUN_REVERSAL is FALSE")
    }

    # DPM is a separate threshold-free directional ranking. It uses raw
    # per-gene p-values from the disease and intervention contrasts, while the
    # direct intervention-vs-normal contrast remains descriptive recovery
    # evidence in the output table.
    reversal_dpm_enabled <- exists("RUN_REVERSAL_DPM", inherits = TRUE) && isTRUE(RUN_REVERSAL_DPM)
    if (reversal_dpm_enabled && reversal_definitions_available && nrow(reversal_definitions) > 0) {
      for (analysis_index in seq_len(nrow(reversal_definitions))) {
        analysis <- lapply(reversal_definitions[analysis_index, , drop = FALSE], as.character)
        dpm_result <- build_reversal_dpm_table(
          res_list = res_list, comparisons = COMPARISONS, analysis = analysis,
          pvalue_column = "pvalue", lfc_column = DEG_LFC_COLUMN,
          dpm_padj_cutoff = REVERSAL_DPM_PADJ_CUTOFF,
          normalization_margin = REVERSAL_NORMALIZATION_MARGIN
        )
        dpm_paths <- write_reversal_dpm_outputs(
          dpm_result, outdir = "1-DEG", analysis_name = analysis$name
        )
        record_general_job("overlap", comparison = analysis$name, artifact = "reversal_dpm_table",
          status = "completed", reason = "")

        plot_dir <- file.path("3-Visualization", "Reversal", safe_plot_name(analysis$name))
        dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)
        display_column <- result_feature_column(dpm_result$table, "display")
        quadrant_file <- file.path(plot_dir, "Reversal_DPM_quadrant.pdf")
        plot_reversal_quadrant_pdf(
          dpm_result$table, quadrant_file,
          title = paste("DPM expression reversal", analysis$name),
          label_column = display_column,
          candidate_column = "dpm_reversal_candidate",
          direction_column = "dpm_reversal_direction",
          candidate_label = "DPM directional candidates"
        )
        record_general_job("overlap", comparison = analysis$name, artifact = "reversal_dpm_quadrant",
          status = if (file.exists(quadrant_file)) "completed" else "empty",
          reason = if (!file.exists(quadrant_file)) "No finite paired effects" else "")
      }
    } else {
      record_general_job("overlap", artifact = "reversal_dpm", status = if (reversal_dpm_enabled) "not_applicable" else "disabled",
        reason = if (reversal_dpm_enabled) "REVERSAL_ANALYSES is empty" else "RUN_REVERSAL_DPM is FALSE")
    }
  }),
  tme = quote({
    if (isTRUE(RUN_TME)) {
      cat("Running TME deconvolution (requires gene lengths for TPM)...\n")
      tme_outdir <- "4-TME"
      dir.create(tme_outdir, showWarnings = FALSE, recursive = TRUE)

      # Re-read the full input: DEG/biotype filtering must not alter TPM's denominator.
      use_handoff <- exists("HANDOFF_FILE", inherits = FALSE) && !is.null(HANDOFF_FILE)
      tme_raw <- if (!use_handoff) read_count_table(INPUT_FILE, INPUT_FORMAT) else
        read_handoff_counts(INPUT_FILE, FEATURE_ANNOTATION_FILE, COUNT_COLS)
      tme_id_col <- if (exists("TME_GENE_ID_COLUMN") && !is.null(TME_GENE_ID_COLUMN)) {
        TME_GENE_ID_COLUMN
      } else {
        intersect(c("gene_id", "Geneid", GENE_NAME_COL), names(tme_raw))[1]
      }
      tme_count_cols <- detect_count_columns(tme_raw, GENE_NAME_COL, COUNT_COLS)
      tme_count_cols <- if (!is.null(names(SAMPLE_NAMES))) {
        names(SAMPLE_NAMES)[match(colnames(countData), unname(SAMPLE_NAMES))]
      } else tme_count_cols[match(colnames(countData), SAMPLE_NAMES)]
      expr_tpm <- build_tme_tpm(
        tme_raw, gene_column = tme_id_col, count_columns = tme_count_cols,
        sample_names = colnames(countData), length_column = TME_GENE_LENGTH_COLUMN,
        start_column = TME_GENE_START_COL, end_column = TME_GENE_END_COL,
        length_unit = TME_GENE_LENGTH_UNIT,
        allow_interval_length = if (exists("TME_ALLOW_INTERVAL_LENGTH")) isTRUE(TME_ALLOW_INTERVAL_LENGTH) else FALSE
      )
      write.csv(data.frame(gene_id = rownames(expr_tpm), expr_tpm, check.names = FALSE),
                file.path(tme_outdir, "TPM_matrix.csv"), row.names = FALSE)

      tme_inputs <- prepare_tme_inputs(expr_tpm, species = SPECIES,
        need_human = RUN_TME_ESTIMATE || RUN_TME_IOBR || RUN_TME_SSGSEA,
        ortholog_cache = TME_ORTHOLOG_CACHE, outdir = tme_outdir,
        native_symbols = setNames(as.character(tme_raw[[if (use_handoff) "gene_symbol" else GENE_NAME_COL]]),
                                  as.character(tme_raw[[tme_id_col]])))
      expr_tme <- tme_inputs$human

      tme_meta <- data.frame(sample = colnames(countData),
                             condition = as.character(colData[colnames(countData), "condition"]),
                             check.names = FALSE)
      group_df_for_plot <- tme_meta[, c("sample", "condition"), drop = FALSE]
      tme_pair_col <- if ("pair_id" %in% colnames(colData)) "pair" else NULL
      add_tme_pair <- function(x) {
        if (!is.null(tme_pair_col)) x$pair <- as.character(colData[x$sample, "pair_id"])
        x
      }

      # Save one globally adjusted table per method; every related figure reads it.
      tme_statistics <- function(values, value_col, facet_col, outfile) {
        if (anyDuplicated(values[, c("sample", facet_col)])) stop("Duplicate TME sample/feature scores.")
        score_names <- unique(as.character(values[[facet_col]]))
        scores <- matrix(NA_real_, length(score_names), nrow(colData),
          dimnames = list(score_names, rownames(colData)))
        scores[cbind(match(values[[facet_col]], score_names), match(values$sample, colnames(scores)))] <- values[[value_col]]
        score_design <- if (length(setdiff(formula_term_labels(DESIGN_FORMULA), c("condition", "pair_id")))) DESIGN_FORMULA else NULL
        tab <- pathway_group_comparison(scores, group = as.character(colData$condition),
          group_levels = GROUP_LEVELS, comparisons = comparison_pairs,
          method = PAIRWISE_TEST_METHOD, p_adjust_method = PAIRWISE_P_ADJUST_METHOD,
          pair_id = if (!is.null(PAIR_ID)) as.character(colData$pair_id) else NULL,
          sample_metadata = if (!is.null(score_design)) as.data.frame(colData) else NULL,
          design_formula = score_design)
        tab[[facet_col]] <- tab$Pathway
        write.csv(tab, outfile, row.names = FALSE)
        tab
      }

      # ---- Native ESTIMATE ----
      if (isTRUE(RUN_TME_ESTIMATE)) {
        utils::data("common_genes", package = "estimate", envir = environment())
        utils::data("SI_geneset", package = "estimate", envir = environment())
        estimate_df <- data.frame(NAME = rownames(expr_tme), Description = NA, expr_tme, check.names = FALSE)
        write.table(estimate_df, file.path(tme_outdir, "estimate_input.gct"), sep = "\t", quote = FALSE, row.names = FALSE)
        estimate::filterCommonGenes(input.f = file.path(tme_outdir, "estimate_input.gct"),
                                    output.f = file.path(tme_outdir, "estimate_common_genes.gct"), id = "GeneSymbol")
        estimate::estimateScore(file.path(tme_outdir, "estimate_common_genes.gct"),
                                file.path(tme_outdir, "estimate_scores.gct"), platform = "illumina")
        estimate_scores <- read.table(file.path(tme_outdir, "estimate_scores.gct"), skip = 2, header = TRUE, sep = "\t", check.names = FALSE)
        rownames(estimate_scores) <- estimate_scores$NAME
        # Keep only the score rows and the real sample columns. ESTIMATE writes extra
        # Description/Description.1 columns that are not samples; select explicitly.
        score_rows <- setdiff(rownames(estimate_scores), c("NAME", "Description"))
        sample_cols <- intersect(colnames(estimate_scores), colnames(countData))
        estimate_scores <- as.data.frame(t(estimate_scores[score_rows, sample_cols, drop = FALSE]))
        estimate_scores$name <- rownames(estimate_scores)
        estimate_scores <- estimate_scores[, c("name", score_rows), drop = FALSE]
        write.csv(estimate_scores, file.path(tme_outdir, "ESTIMATE_scores.csv"), row.names = FALSE)
        record_general_job("tme", artifact = "ESTIMATE", status = if (nrow(estimate_scores)) "completed" else "empty",
          reason = if (nrow(estimate_scores)) "Native ESTIMATE scores saved" else "No sample scores returned")
        cat("ESTIMATE scores saved.\n")
      } else {
        record_general_job("tme", artifact = "ESTIMATE", status = "disabled", reason = "RUN_TME_ESTIMATE is FALSE")
      }

      # ---- IOBR multi-algorithm deconvolution ----
      iobr_results <- list()
      requested_iobr_methods <- if (exists("TME_IOBR_METHODS")) unique(TME_IOBR_METHODS) else character()
      if (isTRUE(RUN_TME_IOBR) && length(requested_iobr_methods)) {
        iobr_results <- tryCatch(run_iobr_deconvolution(expr_tme, methods = requested_iobr_methods,
          perm = TME_IOBR_PERM, arrays = FALSE, id_column = "sample"), error = identity)
        if (inherits(iobr_results, "error")) {
          for (method in requested_iobr_methods) record_general_job("tme", artifact = paste0("IOBR_", method),
            status = "failed", reason = conditionMessage(iobr_results))
          stop(iobr_results)
        }
        missing_methods <- setdiff(requested_iobr_methods, names(iobr_results))
        if (length(missing_methods)) {
          for (method in missing_methods) record_general_job("tme", artifact = paste0("IOBR_", method),
            status = "failed", reason = "Requested IOBR method returned no result")
          stop("Requested IOBR methods failed: ", paste(missing_methods, collapse = ", "))
        }
        iobr_results <- iobr_results[intersect(requested_iobr_methods, names(iobr_results))]
        for (method in names(iobr_results)) {
          write.csv(iobr_results[[method]], file.path(tme_outdir, paste0("IOBR_", method, ".csv")), row.names = FALSE)
        }
        empty_methods <- names(iobr_results)[vapply(iobr_results, function(x) is.null(x) || nrow(x) == 0L, logical(1))]
        for (method in empty_methods) record_general_job("tme", artifact = paste0("IOBR_", method),
          status = "empty", reason = "Method returned an empty sample score table")
        iobr_results <- iobr_results[setdiff(names(iobr_results), empty_methods)]
        if (length(iobr_results) >= 2) {
          write.csv(combine_tme_results(iobr_results, id_column = "sample"),
                    file.path(tme_outdir, "IOBR_TME_combined.csv"), row.names = FALSE)
        }

        if ("estimate" %in% names(iobr_results)) {
          est_long <- melt_estimate_scores(iobr_results[["estimate"]], id_column = "sample",
                                           group_df = group_df_for_plot, sample_col = "sample", group_col = "condition")
          if (!is.null(est_long) && nrow(est_long)) {
            est_long <- add_tme_pair(est_long)
            est_stats <- tme_statistics(est_long, "score", "score_type", file.path(tme_outdir, "IOBR_ESTIMATE_statistics.csv"))
            plot_group_boxplot_pdf(est_long, value_col = "score", facet_col = "score_type", group_col = "condition",
                                      filename = file.path(tme_outdir, "IOBR_ESTIMATE_scores_boxplot.pdf"),
                                      title = "ESTIMATE Scores by Group", group_colors = group_colors,
                                      comparisons = comparison_pairs, method = PAIRWISE_TEST_METHOD,
                                      p_adjust_method = PAIRWISE_P_ADJUST_METHOD, pair_col = tme_pair_col, stat_table = est_stats)
            for (score_type in unique(est_long$score_type)) {
              plot_group_boxplot_pdf(est_long[est_long$score_type == score_type, ],
                value_col = "score", group_col = "condition", comparisons = comparison_pairs,
                method = PAIRWISE_TEST_METHOD, p_adjust_method = PAIRWISE_P_ADJUST_METHOD, pair_col = tme_pair_col,
                stat_table = est_stats[est_stats$score_type == score_type, , drop = FALSE],
                title = score_type, group_colors = group_colors,
                filename = file.path(tme_outdir, paste0("IOBR_ESTIMATE_", safe_plot_name(score_type), ".pdf")))
            }
            plot_tme_heatmap_pdf(iobr_results[["estimate"]], tme_meta, group_col = "condition",
                                 sample_col = "sample", group_colors = group_colors,
                                 filename = file.path(tme_outdir, "IOBR_ESTIMATE_heatmap.pdf"), title = "IOBR ESTIMATE Scores")
            record_general_job("tme", artifact = "IOBR_estimate", status = "completed",
              reason = "Scores, group statistics and figures saved")
          } else {
            record_general_job("tme", artifact = "IOBR_estimate", status = "not_applicable",
              reason = "Result contains no recognized ESTIMATE score columns")
          }
        }

        for (method_name in setdiff(names(iobr_results), "estimate")) {
          method_label <- toupper(method_name)
          value_columns <- setdiff(names(iobr_results[[method_name]]), "sample")
          value_columns <- value_columns[!grepl("P[._ -]?value|Correlation|RMSE", value_columns, ignore.case = TRUE)]
          if (!length(value_columns)) {
            record_general_job("tme", artifact = paste0("IOBR_", method_name), status = "not_applicable",
              reason = "Result contains no cell-type score columns after diagnostic columns are removed")
            next
          }
          method_table <- iobr_results[[method_name]][, c("sample", value_columns), drop = FALSE]
          method_long <- melt_tme_results(method_table, id_column = "sample",
                                          group_df = group_df_for_plot, sample_col = "sample", group_col = "condition")
          fraction_method <- method_name %in% c("cibersort", "epic")
          value_col <- if (fraction_method) "fraction" else "score"
          value_label <- if (fraction_method) "Cell fractions" else "Scores"
          names(method_long)[names(method_long) == "fraction"] <- value_col
          box_size <- calc_tme_boxplot_size(length(unique(method_long$cell_type)))
          prefix <- file.path(tme_outdir, paste0("IOBR_", method_label))
          if (fraction_method) {
            bar_size <- calc_tme_barplot_size(length(unique(method_long$sample)), length(unique(method_long$cell_type)))
            plot_tme_barplot_pdf(method_long, group_col = "condition", sample_col = "sample",
                                 filename = paste0(prefix, "_barplot.pdf"), title = paste(method_label, value_label),
                                 width = bar_size["width"], height = bar_size["height"], group_colors = group_colors)
          }
          method_long <- add_tme_pair(method_long)
          method_stats <- tme_statistics(method_long, value_col, "cell_type", paste0(prefix, "_statistics.csv"))
          plot_group_boxplot_pdf(method_long, group_col = "condition", value_col = value_col, facet_col = "cell_type",
                               filename = paste0(prefix, "_boxplot.pdf"), title = paste(method_label, value_label, "by Group"),
                               ylab = if (fraction_method) "Cell fraction" else "Score",
                               comparisons = comparison_pairs, method = PAIRWISE_TEST_METHOD,
                               p_adjust_method = PAIRWISE_P_ADJUST_METHOD, pair_col = tme_pair_col, stat_table = method_stats,
                               width = box_size["width"], height = box_size["height"], group_colors = group_colors)
          # Row scaling/clustering needs at least two nonconstant features.
          heatmap_columns <- value_columns[vapply(method_table[value_columns], function(x) stats::sd(x) > 0, logical(1))]
          if (length(heatmap_columns) >= 2L) {
            plot_tme_heatmap_pdf(method_table[, c("sample", heatmap_columns), drop = FALSE], tme_meta,
                                 group_col = "condition", sample_col = "sample", group_colors = group_colors,
                                 filename = paste0(prefix, "_heatmap.pdf"),
                                 title = paste(method_label, value_label, "(variable features; row scaled)"),
                                 width = 10, height = max(5, 0.25 * length(heatmap_columns)))
          } else {
            record_general_job("tme", artifact = paste0("IOBR_", method_name, "_heatmap"), status = "not_applicable",
              reason = "Fewer than two nonconstant cell-type features for row-scaled clustering")
          }
          record_general_job("tme", artifact = paste0("IOBR_", method_name), status = "completed",
            reason = "Scores, group statistics and figures saved")
        }
      } else {
        for (method in if (length(requested_iobr_methods)) paste0("IOBR_", requested_iobr_methods) else "IOBR") {
          record_general_job("tme", artifact = method,
            status = if (isTRUE(RUN_TME_IOBR)) "not_applicable" else "disabled",
            reason = if (isTRUE(RUN_TME_IOBR)) "No IOBR methods configured" else "RUN_TME_IOBR is FALSE")
        }
      }

      # ---- ssGSEA immune signatures ----
      if (isTRUE(RUN_TME_SSGSEA)) {
        immune_scores <- run_tme_ssgsea(expr_tme, outdir = tme_outdir)
        gs <- immune_scores$gene_sets
        ssgsea_scores <- immune_scores$scores
        if (length(gs) > 0) {
          score_df <- as.data.frame(t(ssgsea_scores)) %>% rownames_to_column("sample") %>%
            left_join(tme_meta, by = "sample")
          score_long <- score_df %>% pivot_longer(cols = names(gs), names_to = "signature", values_to = "score")
          score_long$condition <- factor(score_long$condition, levels = GROUP_LEVELS)
          score_long <- add_tme_pair(score_long)
          immune_stats <- tme_statistics(score_long, "score", "signature", file.path(tme_outdir, "ssGSEA_statistics.csv"))
          plot_group_boxplot_pdf(score_long, value_col = "score", group_col = "condition", facet_col = "signature",
                                 comparisons = comparison_pairs, pair_col = tme_pair_col, stat_table = immune_stats,
                                 method = PAIRWISE_TEST_METHOD, p_adjust_method = PAIRWISE_P_ADJUST_METHOD,
                                 title = "ssGSEA Immune Signature Scores", ylab = "ssGSEA score",
                                 group_colors = group_colors,
                                 filename = file.path(tme_outdir, "ssGSEA_group_boxplot.pdf"), width = 12, height = 8)
          record_general_job("tme", artifact = "ssGSEA", status = "completed",
            reason = "Scores, group statistics and figures saved")
          cat("ssGSEA immune signature scores saved.\n")
        } else {
          record_general_job("tme", artifact = "ssGSEA", status = "not_applicable",
            reason = "No immune signature had at least two matched genes; see ssGSEA_signature_coverage.csv")
          cat("ssGSEA skipped: no immune signature had >= 2 matched genes.\n")
        }
      } else {
        record_general_job("tme", artifact = "ssGSEA", status = "disabled", reason = "RUN_TME_SSGSEA is FALSE")
      }

      cat("TME outputs written to", tme_outdir, "\n")
    }
  }),
  tf = quote({
    if (RUN_TF_ANALYSIS) {
      if (SPECIES == "human") { data(dorothea_hs, package = "dorothea"); regulon_df <- dorothea_hs } else { data(dorothea_mm, package = "dorothea"); regulon_df <- dorothea_mm }
      regulon_df <- regulon_df %>% filter(confidence %in% c("A", "B", "C"))
      regulon_list <- dorothea::df2regulon(regulon_df)
      tf_activity_matrix <- viper(eset = vsd_mat, regulon = regulon_list, nes = TRUE, method = "none", verbose = FALSE)
      write.csv(tf_activity_matrix, "./2-GSEA/TF_activity_matrix.csv")

      tf_design <- model.matrix(DESIGN_FORMULA, data = as.data.frame(colData))
      tf_res_list <- list()
      for (comp in COMPARISONS) {
        comp_name <- comp[1]; treat <- comp[2]; ctrl <- comp[3]
        contrast_data <- as.data.frame(colData)[c(1, 1), , drop = FALSE]
        contrast_data$condition <- factor(c(treat, ctrl), levels = GROUP_LEVELS)
        contrast_design <- model.matrix(DESIGN_FORMULA, contrast_data,
          contrasts.arg = attr(tf_design, "contrasts"))
        contrast_mat <- matrix(contrast_design[1, ] - contrast_design[2, ], ncol = 1,
          dimnames = list(colnames(tf_design), comp_name))
        fit2 <- eBayes(contrasts.fit(lmFit(tf_activity_matrix, tf_design), contrast_mat))
        diff_tfs <- topTable(fit2, number = Inf, sort.by = "P")
        diff_tfs$TF <- rownames(diff_tfs)
        diff_tfs$activity_difference <- diff_tfs$logFC
        diff_tfs$effect_unit <- "VIPER NES difference"
        diff_tfs$significance <- ifelse(diff_tfs$adj.P.Val < TF_P_CUTOFF & abs(diff_tfs$logFC) > TF_ACTIVITY_DIFF_CUTOFF,
                                        ifelse(diff_tfs$logFC > 0, "Up", "Down"), "Not_Sig")
        tf_res_list[[comp_name]] <- diff_tfs
        write.csv(diff_tfs, paste0("./2-GSEA/TF_diff_activity_", comp_name, ".csv"), row.names = FALSE)
      }

      if (length(tf_res_list) > 0) {
        top_tfs <- unique(unlist(lapply(tf_res_list, function(df) df %>% filter(adj.P.Val < TF_P_CUTOFF, abs(logFC) > TF_ACTIVITY_DIFF_CUTOFF) %>% head(15) %>% pull(TF))))
        if (length(top_tfs) > 0) {
          tf_heatmap_mat <- tf_activity_matrix[intersect(top_tfs, rownames(tf_activity_matrix)), ]
          plot_expression_heatmap_pdf(tf_heatmap_mat, filename = "./3-Visualization/TF_activity_heatmap.pdf",
                                      title = "TF Activity", group = as.character(colData[colnames(tf_heatmap_mat), "condition"]),
                                      group_levels = GROUP_LEVELS, group_colors = group_colors, scale_rows = FALSE,
                                      show_row_names = TRUE, show_column_names = FALSE, row_font_size = 9,
                                      cluster_rows = TRUE, cluster_columns = TRUE, width = 8,
                                      height = max(4, length(top_tfs) * 0.3), heatmap_name = "TF Activity (NES)")
        }
        comp_name <- names(tf_res_list)[1]
        diff_tfs <- tf_res_list[[comp_name]]
        top_tf <- rbind(diff_tfs %>% filter(adj.P.Val < TF_P_CUTOFF, logFC > TF_ACTIVITY_DIFF_CUTOFF) %>% head(10),
                        diff_tfs %>% filter(adj.P.Val < TF_P_CUTOFF, logFC < -TF_ACTIVITY_DIFF_CUTOFF) %>% head(10))
        if (nrow(top_tf) > 0) {
          top_tf$Regulation <- ifelse(top_tf$logFC > 0, "UP", "DOWN")
          p_tf_bar <- ggplot(top_tf, aes(x = reorder(TF, logFC), y = logFC, fill = Regulation)) +
            geom_bar(stat = "identity", width = 0.7) + coord_flip() +
            scale_fill_manual(values = colors_direction) +
            labs(title = paste("Top Differentially Active TFs -", comp_name), x = NULL, y = "TF activity difference (NES)") +
            theme_publication(base_size = 8) + theme(legend.position = "top")
          save_pdf_plot(
            p_tf_bar,
            paste0("./3-Visualization/TF_barplot_", comp_name, ".pdf"),
            width = mm_to_in(183),
            height = min(mm_to_in(247), max(4.8, 0.34 * nrow(top_tf) + 2.2))
          )
        }
      }
    }
  }),
  report = quote({
    summary_report <- paste0(
      "========================================\n",
      REPORT_TITLE, "\n",
      "========================================\n\n",
      "1. Data Overview\n",
      "   - Species: ", SPECIES, "\n",
      "   - Samples after optional QC exclusion: ", ncol(countData), "\n",
      "   - Samples manually excluded: ", ifelse(length(SAMPLE_EXCLUDE) == 0, "None", paste(SAMPLE_EXCLUDE, collapse = ", ")), "\n",
      "   - Groups after optional QC exclusion: ", paste(unique(as.character(colData$condition)), collapse = ", "), "\n",
      "   - DESeq2 design: ", deparse(DESIGN_FORMULA), "\n",
      "   - DEG p-value column (run-wide): ", DEG_PVALUE_COLUMN, "\n",
      "   - Default-threshold p-value column: ", DEFAULT_DEG_PVALUE_COLUMN, "\n",
      "   - DEG log2FC column: ", DEG_LFC_COLUMN, "\n",
      "   - GSEA rank column: ", GSEA_RANK_COLUMN, "\n",
      "   - Secondary scores: configured pairwise test for condition/pair alone; otherwise additive model using the DEG design\n",
      "   - Multiple testing: ", PAIRWISE_P_ADJUST_METHOD, " across features and requested comparisons within each score table\n",
      "   - Low-count filter: count >= ", MIN_COUNT, " in at least ", min_replicates, " samples\n",
      "   - Genes after filtering: ", nrow(countData), "\n\n",
      "2. Differential Expression Default Threshold: ", DEFAULT_THRESHOLD,
      " (", DEFAULT_DEG_PVALUE_COLUMN, " < ", DEG_P_CUTOFF, " & |", DEG_LFC_COLUMN, "| > ", DEG_LFC_CUTOFF, ")\n"
    )
    for (comp_name in names(default_res_list)) {
      res <- default_res_list[[comp_name]]
      n_up <- sum(res$significance == "Up", na.rm = TRUE)
      n_down <- sum(res$significance == "Down", na.rm = TRUE)
      summary_report <- paste0(summary_report, "   - ", comp_name, ": ", n_up + n_down,
                               " DEGs (Up: ", n_up, ", Down: ", n_down, ")\n")
    }
    summary_report <- paste0(summary_report, "\n3. Output Files\n",
                             "   - ./0-Config/analysis_config_used.R\n",
                             "   - ./1-DEG/ (all-gene, threshold, diagnostics, Excel, Rdata)\n",
                             "   - ./2-GSEA/ (ORA/GSEA/GSVA/TF results)\n",
                             "   - ./3-Visualization/GSEA/ (overview, running curves, theme maps)\n",
                             "   - ./3-Visualization/SingleGene/ (single-gene expression plots)\n",
                             "   - ./3-Visualization/ (QC, DEG, ORA and other PDF figures)\n")
    if (isTRUE(RUN_TME)) {
      summary_report <- paste0(summary_report,
                               "   - ./4-TME/ (TPM matrix, ESTIMATE/IOBR/ssGSEA deconvolution)\n")
    }
    summary_report <- paste0(summary_report, "\n========================================\n")
    cat(summary_report)
    writeLines(summary_report, "./Analysis_summary.txt")
    writeLines(capture.output(sessionInfo()), "./sessionInfo.txt")

    if (isTRUE(SCAFFOLD_REPORT_INTERPRETATION)) {
      scaffold <- scaffold_report_interpretation(".")
      cat("Report interpretation scaffold:", length(scaffold$created), "created,",
          length(scaffold$skipped), "preserved.\n")
    }

    # =============================================================================
    # 15. HTML report
    # =============================================================================
    if (isTRUE(GENERATE_HTML_REPORT)) {
      has_quarto <- requireNamespace("quarto", quietly = TRUE) && nzchar(Sys.which("quarto"))
      has_rmarkdown <- requireNamespace("rmarkdown", quietly = TRUE)
      report_generated <- FALSE
      if (!has_quarto && !has_rmarkdown) {
        stop("Requested HTML report requires Quarto or rmarkdown/Pandoc.")
      }
      report_template <- file.path(dirname(normalizePath(lib_dir)), "reports", "analysis_report.qmd")
      report_path <- render_analysis_report(outdir = ".", report_file = "RNAseq_report.html",
        template = report_template, params = list(title = REPORT_TITLE, author = Sys.info()[["user"]],
        primary_threshold = DEFAULT_THRESHOLD))
      validate_analysis_report(".", report_path, publish = FALSE)
    }
  }),
  finalize = quote({
    lifecycle_fields <- c("RUN_ROLE", "PARENT_RUN_ID", "RUN_CHANGE_NOTE", "RUN_RETENTION")
    presentation_fields <- c("EXPORT_EXCEL", "GENERATE_HTML_REPORT", "REPORT_TITLE",
                             "SCAFFOLD_REPORT_INTERPRETATION")
    analysis_config_objects <- setdiff(config_objects, c(lifecycle_fields, presentation_fields))
    analysis_config <- stats::setNames(lapply(analysis_config_objects, function(obj) {
      if (exists(obj, inherits = TRUE)) get(obj, inherits = TRUE) else NULL
    }), analysis_config_objects)
    manifest_inputs <- c(annotation_db = AnnotationDbi::dbfile(org_db))
    if (!is.null(SAMPLE_METADATA_FILE)) manifest_inputs <- c(manifest_inputs, sample_metadata = SAMPLE_METADATA_FILE)
    if (is.null(HANDOFF_FILE) && !is.null(FEATURE_ANNOTATION_FILE)) {
      manifest_inputs <- c(manifest_inputs, feature_annotation = FEATURE_ANNOTATION_FILE)
    }
    if (!is.null(HANDOFF_FILE)) manifest_inputs <- c(manifest_inputs, handoff_inputs)
    if (isTRUE(RUN_TME) && isTRUE(RUN_TME_SSGSEA)) manifest_inputs <- c(manifest_inputs,
      immune_signatures = file.path(lib_dir, "resources", "charoentong_2017_table_s6.tsv"))
    for (field in c("GO_REFERENCE", "KEGG_REFERENCE")) {
      reference <- get(field)
      if (!is.null(reference)) {
        reference_file <- file.path("0-Config", paste0(field, ".rds"))
        saveRDS(resolve_enrichment_reference(reference), reference_file)
        manifest_inputs <- c(manifest_inputs, setNames(reference_file, tolower(field)))
      }
    }
    if (!is.null(ENRICHMENT_COLLECTIONS)) {
      for (collection_name in names(ENRICHMENT_COLLECTIONS)) {
        reference <- ENRICHMENT_COLLECTIONS[[collection_name]]$reference
        if (!is.null(reference)) {
          reference_file <- file.path("0-Config", paste0("ENRICHMENT_", safe_plot_name(collection_name), ".rds"))
          saveRDS(resolve_enrichment_reference(reference), reference_file)
          # Locked General hashes the original project reference. The resolved
          # snapshot is a derived native artifact, not a second project input.
          if (exists("locked_revision", inherits = FALSE) && is.character(reference) && length(reference) == 1L) {
            reference_file <- reference
          }
          manifest_inputs <- c(manifest_inputs,
            setNames(reference_file, paste0("enrichment_", safe_plot_name(collection_name))))
        }
      }
    }
    live_registry_kegg <- !is.null(ENRICHMENT_COLLECTIONS) && any(vapply(ENRICHMENT_COLLECTIONS,
      function(x) x$type == "KEGG" && is.null(x$reference) && (isTRUE(x$run_ora) || isTRUE(x$run_gsea)), logical(1)))
    if ((is.null(ENRICHMENT_COLLECTIONS) && isTRUE(RUN_KEGG) &&
         (isTRUE(RUN_ORA) || isTRUE(RUN_GSEA)) && is.null(KEGG_REFERENCE)) || live_registry_kegg) {
      manifest_inputs <- c(manifest_inputs, kegg_reference = NA_character_)
    }
    if (isTRUE(RUN_TME)) {
      if (!is.null(TME_ORTHOLOG_CACHE)) {
        manifest_inputs <- c(manifest_inputs, ortholog_cache = TME_ORTHOLOG_CACHE)
      }
      if (isTRUE(RUN_TME_IOBR)) manifest_inputs <- c(manifest_inputs, iobr_references = NA_character_)
    }
    # KEGG's online reference is not snapshotted by this runner; unknown references
    # deliberately prevent the registry from treating two runs as duplicates.
    write_run_manifest(
      run_dir = ".", config_path = "0-Config/analysis_config_used.R", input_file = INPUT_FILE,
      input_files = manifest_inputs,
      analysis_config = analysis_config,
      role = RUN_ROLE, parent_run_id = PARENT_RUN_ID,
      retention = RUN_RETENTION, change_note = RUN_CHANGE_NOTE,
      backend_root = dirname(normalizePath(lib_dir)),
      locked_revision = if (exists("locked_revision", inherits = FALSE)) locked_revision else NULL,
      backend_files = c(
        if (!is.null(HANDOFF_FILE)) handoff_validator,
        file.path(dirname(lib_dir), "templates", "General", "pipeline.R"),
        list.files(lib_dir, pattern = "[.]R$", full.names = TRUE)
      )
    )
  })
)
