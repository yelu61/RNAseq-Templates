# Enrichment helpers for bulk RNA-seq templates.

map_symbols_to_entrez <- function(symbols, org_db) {
  symbols <- unique(symbols[!is.na(symbols) & symbols != ""])
  if (length(symbols) == 0) {
    return(data.frame(SYMBOL = character(), ENTREZID = character()))
  }
  mapped <- clusterProfiler::bitr(symbols, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org_db)
  mapped <- mapped[!is.na(mapped$ENTREZID) & !duplicated(mapped$ENTREZID), ]
  mapped
}

make_entrez_ranked_list <- function(gene_list, org_db) {
  entrez_df <- map_symbols_to_entrez(names(gene_list), org_db)
  if (nrow(entrez_df) == 0) {
    return(numeric())
  }
  entrez_df$score <- gene_list[entrez_df$SYMBOL]
  entrez_df <- entrez_df[!is.na(entrez_df$score), ]
  entrez_df <- entrez_df[order(entrez_df$score, decreasing = TRUE), ]
  entrez_df <- entrez_df[!duplicated(entrez_df$ENTREZID), ]
  entrez_list <- entrez_df$score
  names(entrez_list) <- entrez_df$ENTREZID
  sort(entrez_list, decreasing = TRUE)
}

normalize_enrichment_collections <- function(collections = NULL, go_reference = NULL,
                                             kegg_reference = NULL, run_kegg = TRUE) {
  or_else <- function(value, fallback) if (is.null(value)) fallback else value
  if (is.null(collections)) {
    collections <- list(
      GO = list(type = "GO", reference = go_reference, ontology = "ALL", run_ora = TRUE, run_gsea = TRUE),
      KEGG = list(type = "KEGG", reference = kegg_reference, run_ora = isTRUE(run_kegg), run_gsea = isTRUE(run_kegg))
    )
  }
  if (!is.list(collections) || !length(collections) || is.null(names(collections)) ||
      anyNA(names(collections)) || any(!nzchar(names(collections))) || anyDuplicated(names(collections)) ||
      any(!grepl("^[A-Za-z0-9][A-Za-z0-9_.-]*$", names(collections)))) {
    stop("ENRICHMENT_COLLECTIONS must be a named list with unique path-safe names.")
  }
  normalized <- lapply(names(collections), function(name) {
    item <- collections[[name]]
    if (!is.list(item)) stop("Enrichment collection ", name, " must be a list.")
    type <- toupper(or_else(item$type, "CUSTOM"))
    if (!type %in% c("GO", "KEGG", "CUSTOM")) stop("Unsupported enrichment collection type: ", type)
    reference <- item$reference
    if (type == "CUSTOM" && is.null(reference)) stop("Custom enrichment collection ", name, " requires a frozen reference.")
    ontology <- toupper(or_else(item$ontology, "ALL"))
    if (type == "GO" && !ontology %in% c("ALL", "BP", "CC", "MF")) stop("Invalid GO ontology for ", name, ".")
    list(name = name, type = type, reference = reference, ontology = ontology,
      run_ora = if (is.null(item$run_ora)) TRUE else isTRUE(item$run_ora),
      run_gsea = if (is.null(item$run_gsea)) TRUE else isTRUE(item$run_gsea),
      min_size = as.integer(or_else(item$min_size, 10L)),
      max_size = as.integer(or_else(item$max_size, 500L)),
      ora_min_genes = as.integer(or_else(item$ora_min_genes, 5L)),
      ora_p_cutoff = as.numeric(or_else(item$ora_p_cutoff, 0.05)),
      ora_q_cutoff = as.numeric(or_else(item$ora_q_cutoff, 0.2)),
      gsea_fdr_cutoff = as.numeric(or_else(item$gsea_fdr_cutoff, 0.05)),
      version = as.character(or_else(item$version, NA_character_)))
  })
  names(normalized) <- names(collections)
  for (item in normalized) {
    if (!is.finite(item$min_size) || !is.finite(item$max_size) || item$min_size < 1L || item$max_size < item$min_size ||
        !is.finite(item$ora_min_genes) || item$ora_min_genes < 1L ||
        !is.finite(item$ora_p_cutoff) || item$ora_p_cutoff <= 0 || item$ora_p_cutoff > 1 ||
        !is.finite(item$ora_q_cutoff) || item$ora_q_cutoff <= 0 || item$ora_q_cutoff > 1 ||
        !is.finite(item$gsea_fdr_cutoff) || item$gsea_fdr_cutoff <= 0 || item$gsea_fdr_cutoff > 1) {
      stop("Invalid enrichment size limits for ", item$name, ".")
    }
  }
  normalized
}

eligible_enrichment_features <- function(res_df, threshold, default_pvalue_column = "padj") {
  p_column <- threshold_p_column(threshold, default_pvalue_column)
  validate_pvalue_column(res_df, p_column)
  feature_column <- result_feature_column(res_df, "enrichment")
  values <- as.character(res_df[[feature_column]])
  keep <- is.finite(res_df[[p_column]]) & !is.na(values) & nzchar(values)
  unique(values[keep])
}

# Frozen references contain Entrez IDs. Tables may be data frames or CSV/TSV
# paths; an RDS may contain a GSON, TERM2GENE table, or the named list below.
# TERM2NAME may include ONTOLOGY to freeze BP/CC/MF assignment with GO terms.
resolve_enrichment_reference <- function(reference) {
  read_table <- function(x) {
    if (is.character(x) && length(x) == 1L) {
      x <- if (grepl("[.]csv$", x, ignore.case = TRUE)) {
        utils::read.csv(x, stringsAsFactors = FALSE, colClasses = "character")
      } else {
        utils::read.delim(x, stringsAsFactors = FALSE, colClasses = "character")
      }
    }
    if (!is.data.frame(x) || ncol(x) < 2L) stop("Reference tables require at least two columns.")
    x
  }
  if (is.character(reference) && length(reference) == 1L) {
    reference <- if (grepl("[.]rds$", reference, ignore.case = TRUE)) readRDS(reference) else read_table(reference)
  }
  # Finalized runs snapshot this resolved form so both the gene membership and
  # explicit GO ontology assignments can be reused without external table paths.
  if (is.list(reference) && inherits(reference$reference, "GSON")) {
    resolved <- resolve_enrichment_reference(reference$reference)
    resolved$ontology <- reference$ontology
    return(resolved)
  }
  if (inherits(reference, "GSON")) {
    if (length(reference@keytype) && !tolower(reference@keytype) %in% c("entrezid", "kegg", "ncbi-geneid")) {
      stop("Frozen enrichment reference must use Entrez gene IDs.")
    }
    return(list(reference = reference, ontology = NULL))
  }
  if (is.data.frame(reference)) reference <- list(TERM2GENE = reference)
  if (!is.list(reference) || is.null(reference$TERM2GENE)) {
    stop("Frozen reference requires a GSON or list(TERM2GENE = ..., TERM2NAME = ...).")
  }
  mapping <- read_table(reference$TERM2GENE)[, 1:2, drop = FALSE]
  names(mapping) <- c("gsid", "gene")
  mapping[] <- lapply(mapping, as.character)
  if (anyNA(mapping) || any(!nzchar(mapping$gsid)) || any(!nzchar(mapping$gene))) {
    stop("Frozen TERM2GENE must not contain missing or empty term/gene IDs.")
  }
  mapping <- unique(mapping)
  labels <- if (is.null(reference$TERM2NAME)) {
    data.frame(gsid = unique(mapping$gsid), name = unique(mapping$gsid))
  } else read_table(reference$TERM2NAME)
  ontology <- if ("ONTOLOGY" %in% names(labels)) stats::setNames(as.character(labels$ONTOLOGY), labels[[1]]) else NULL
  labels <- labels[, 1:2, drop = FALSE]
  names(labels) <- c("gsid", "name")
  labels[] <- lapply(labels, as.character)
  if (anyDuplicated(labels$gsid)) stop("Frozen TERM2NAME must have unique term IDs.")
  list(reference = gson::gson(mapping, gsid2name = labels, keytype = "ENTREZID"), ontology = ontology)
}

# Preserve enrichGO's separate BP/CC/MF testing families when ont = ALL.
run_frozen_go_ora <- function(mapped, org_db, universe, frozen, ont, p_cutoff, q_cutoff) {
  reference <- frozen$reference
  ids <- unique(reference@gsid2gene$gsid)
  ontology <- frozen$ontology
  if (is.null(ontology)) ontology <- AnnotationDbi::Ontology(GO.db::GOTERM)
  ontology <- ontology[ids]
  if (anyNA(ontology) || any(!ontology %in% c("BP", "CC", "MF"))) {
    stop("Frozen GO reference needs BP/CC/MF assignments in TERM2NAME$ONTOLOGY for unknown GO IDs.")
  }
  names(ontology) <- ids
  selected <- if (ont == "ALL") c("BP", "CC", "MF") else ont
  results <- lapply(selected, function(branch) {
    branch_ids <- ids[ontology == branch]
    if (!length(branch_ids)) return(NULL)
    branch_reference <- reference
    branch_reference@gsid2gene <- reference@gsid2gene[reference@gsid2gene$gsid %in% branch_ids, , drop = FALSE]
    result <- clusterProfiler::enricher(gene = mapped$ENTREZID, universe = universe,
      gson = branch_reference, pAdjustMethod = "BH", pvalueCutoff = p_cutoff, qvalueCutoff = q_cutoff)
    if (!is.null(result)) result@result$ONTOLOGY <- rep(branch, nrow(result@result))
    result
  })
  results <- Filter(Negate(is.null), results)
  if (!length(results)) return(NULL)
  result <- results[[1]]
  result@result <- dplyr::bind_rows(lapply(results, as.data.frame))
  result@geneSets <- unlist(lapply(results, function(x) x@geneSets), recursive = FALSE)
  result@keytype <- "ENTREZID"
  result@ontology <- ont
  clusterProfiler::setReadable(result, org_db, keyType = "ENTREZID")
}

ora_job_result <- function(result = NULL, status = "empty", reason = "", mapped_genes = NA_integer_, error = NULL) {
  list(result = result, status = status, reason = reason, mapped_genes = mapped_genes,
       terms = if (status == "failed") NA_integer_ else if (is.null(result)) 0L else nrow(as.data.frame(result)),
       error = error)
}

run_ora_job <- function(symbols, org_db, universe, database, organism = NULL,
                        ont = "ALL", p_cutoff = 0.05, q_cutoff = 0.2,
                        min_genes = 5, reference = NULL, enabled = TRUE) {
  if (!isTRUE(enabled)) return(ora_job_result(status = "disabled", reason = "Disabled in configuration."))
  tryCatch({
    mapped <- map_symbols_to_entrez(symbols, org_db)
    n_mapped <- nrow(mapped)
    if (n_mapped < min_genes) {
      return(ora_job_result(status = "not_applicable", mapped_genes = n_mapped,
        reason = paste0("Only ", n_mapped, " mapped Entrez IDs; min_genes = ", min_genes, ".")))
    }
    if (!is.null(universe) && !length(intersect(mapped$ENTREZID, universe))) {
      return(ora_job_result(status = "not_applicable", mapped_genes = n_mapped,
        reason = "No selected genes overlap the analysis universe."))
    }
    if (!is.null(reference)) {
      frozen <- resolve_enrichment_reference(reference)
      if (!length(intersect(mapped$ENTREZID, frozen$reference@gsid2gene$gene))) {
        return(ora_job_result(status = "not_applicable", mapped_genes = n_mapped,
          reason = "No selected genes overlap the frozen reference."))
      }
      result <- if (database == "GO") {
        run_frozen_go_ora(mapped, org_db, universe, frozen, ont, p_cutoff, q_cutoff)
      } else {
        clusterProfiler::enricher(gene = mapped$ENTREZID, universe = universe,
          gson = frozen$reference, pAdjustMethod = "BH", pvalueCutoff = p_cutoff, qvalueCutoff = q_cutoff)
      }
    } else if (database == "GO") {
      result <- clusterProfiler::enrichGO(gene = mapped$ENTREZID, universe = universe,
        OrgDb = org_db, ont = ont, pAdjustMethod = "BH", pvalueCutoff = p_cutoff,
        qvalueCutoff = q_cutoff, readable = TRUE)
    } else {
      result <- clusterProfiler::enrichKEGG(gene = mapped$ENTREZID, universe = universe,
        organism = organism, pAdjustMethod = "BH", pvalueCutoff = p_cutoff, qvalueCutoff = q_cutoff)
    }
    if (is.null(result) || nrow(as.data.frame(result)) == 0L) {
      ora_job_result(result, "empty", "No terms returned at the configured enrichment cutoffs.", n_mapped)
    } else ora_job_result(result, "completed", mapped_genes = n_mapped)
  }, error = function(e) ora_job_result(status = "failed", reason = conditionMessage(e), error = e))
}

# Default calls still return the enrichment object or NULL for empty/inapplicable
# jobs. Failures propagate; batch callers request structured outcomes to persist
# every failed job and its real error before deciding whether a run can pass.
run_go_ora <- function(symbols, org_db, universe, ont = "ALL", p_cutoff = 0.05, q_cutoff = 0.2,
                       min_genes = 5, reference = NULL, return_status = FALSE, enabled = TRUE) {
  ont <- match.arg(toupper(ont), c("ALL", "BP", "MF", "CC"))
  job <- run_ora_job(symbols, org_db, universe, "GO", ont = ont, p_cutoff = p_cutoff,
    q_cutoff = q_cutoff, min_genes = min_genes, reference = reference, enabled = enabled)
  if (return_status) return(job)
  if (!is.null(job$error)) stop(job$error)
  job$result
}

run_kegg_ora <- function(symbols, org_db, universe, organism, p_cutoff = 0.05, min_genes = 5,
                         reference = NULL, return_status = FALSE, enabled = TRUE) {
  job <- run_ora_job(symbols, org_db, universe, "KEGG", organism = organism,
    p_cutoff = p_cutoff, min_genes = min_genes, reference = reference, enabled = enabled)
  if (return_status) return(job)
  if (!is.null(job$error)) stop(job$error)
  job$result
}

# Keep every returned row for audit; validity and BH significance are separate.
# Missing labels may use the known ID in displays, but missing IDs are never
# reconstructed from row names or guessed pathway names.
audit_gsea_table <- function(gsea_result, fdr_cutoff = NULL) {
  df <- if (is.null(gsea_result)) data.frame() else as.data.frame(gsea_result)
  if (is.null(fdr_cutoff)) {
    saved <- if ("fdr_cutoff" %in% names(df)) unique(df$fdr_cutoff) else numeric()
    fdr_cutoff <- if (length(saved) == 1L) saved else 0.05
  }
  if (length(fdr_cutoff) != 1L || !is.finite(fdr_cutoff) || fdr_cutoff < 0 || fdr_cutoff > 1) {
    stop("fdr_cutoff must be a finite number between 0 and 1.")
  }
  for (nm in c("ID", "Description")) if (!nm %in% names(df)) df[[nm]] <- rep(NA_character_, nrow(df))
  for (nm in c("NES", "pvalue", "p.adjust")) if (!nm %in% names(df)) df[[nm]] <- rep(NA_real_, nrow(df))
  issues <- rep("", nrow(df))
  add_issue <- function(bad, label) {
    issues[bad] <<- ifelse(nzchar(issues[bad]), paste(issues[bad], label, sep = "; "), label)
  }
  id <- as.character(df$ID)
  add_issue(is.na(id) | !nzchar(trimws(id)) | id == "NA", "missing_ID")
  add_issue(!is.na(id) & (duplicated(id) | duplicated(id, fromLast = TRUE)), "duplicate_ID")
  for (nm in c("NES", "pvalue", "p.adjust")) {
    value <- suppressWarnings(as.numeric(as.character(df[[nm]])))
    add_issue(!is.finite(value), paste0("nonfinite_", nm))
    if (nm != "NES") add_issue(is.finite(value) & (value < 0 | value > 1), paste0("out_of_range_", nm))
    df[[nm]] <- value
  }
  if ("backend_record_missing" %in% names(df)) {
    add_issue(!is.na(df$backend_record_missing) & df$backend_record_missing, "backend_record_not_returned")
  }
  valid <- !nzchar(issues)
  df$result_issue <- issues
  df$significant <- valid & df$p.adjust <= fdr_cutoff
  df$result_status <- ifelse(!valid, "unusable", ifelse(df$significant, "significant", "not_significant"))
  df$fdr_cutoff <- rep(fdr_cutoff, nrow(df))
  list(table = df, summary = data.frame(
    table_rows = nrow(df), valid_terms = sum(valid), unusable_rows = sum(!valid),
    significant_terms = sum(df$significant), fdr_cutoff = fdr_cutoff,
    stringsAsFactors = FALSE
  ))
}

significant_gsea_terms <- function(gsea_result, fdr_cutoff = NULL) {
  df <- audit_gsea_table(gsea_result, fdr_cutoff)$table
  df <- df[df$significant, , drop = FALSE]
  df[order(df$p.adjust, -abs(df$NES)), , drop = FALSE]
}

write_gsea_tables <- function(gsea_result, filename) {
  if (is.null(gsea_result)) return(invisible(NULL))
  audit <- audit_gsea_table(gsea_result)
  utils::write.csv(audit$table, filename, row.names = FALSE, na = "")
  quality_file <- sub("[.]csv$", "_quality.csv", filename, ignore.case = TRUE)
  if (identical(quality_file, filename)) quality_file <- paste0(filename, "_quality.csv")
  utils::write.csv(audit$summary, quality_file, row.names = FALSE, na = "")
  invisible(audit)
}

# Both backend generations receive the same input-overlap-filtered gene sets.
# enrichit 0.2.0 otherwise filters raw reference sizes and its nominal-P filter
# loses IDs for NA rows. NULL disables that filter; DOSE/fgsea uses cutoff 1.
run_gsea_with_reference <- function(entrez_list, reference, min_size = 10,
                                    max_size = 500, p_cutoff = 0.05, seed = 123) {
  mapping <- unique(reference@gsid2gene[, c("gsid", "gene")])
  mapping <- mapping[!is.na(mapping$gsid) & !is.na(mapping$gene), , drop = FALSE]
  reference_sizes <- table(mapping$gsid)
  mapping <- mapping[mapping$gene %in% names(entrez_list), , drop = FALSE]
  overlap <- table(mapping$gsid)
  eligible <- names(overlap)[overlap >= min_size & overlap <= max_size]
  if (!length(eligible)) {
    message("GSEA skipped: no gene sets meet the input-overlap size limits.")
    return(NULL)
  }
  reference@gsid2gene <- mapping[mapping$gsid %in% eligible, , drop = FALSE]
  if (!is.null(seed)) set.seed(seed)
  enrichit_backend <- "method" %in% names(formals(clusterProfiler::GSEA))
  result <- clusterProfiler::GSEA(
    geneList = entrez_list, gson = reference, minGSSize = min_size, maxGSSize = max_size,
    pAdjustMethod = "BH", pvalueCutoff = if (enrichit_backend) NULL else 1
  )
  if (is.null(result)) {
    result <- methods::new("gseaResult", result = data.frame(),
      geneList = entrez_list, geneSets = split(reference@gsid2gene$gene, reference@gsid2gene$gsid))
  }
  df <- as.data.frame(result)
  # Older backends may omit uncomputable terms. Their identities are known from
  # the eligible reference, but why no record was returned is not inferred.
  missing_ids <- setdiff(eligible, df$ID)
  if (length(missing_ids)) {
    missing <- data.frame(ID = missing_ids, stringsAsFactors = FALSE)
    for (nm in setdiff(names(df), "ID")) missing[[nm]] <- NA
    missing$backend_record_missing <- TRUE
    df$backend_record_missing <- rep(FALSE, nrow(df))
    df <- dplyr::bind_rows(df, missing)
  } else {
    df$backend_record_missing <- rep(FALSE, nrow(df))
  }
  known <- match(df$ID, reference@gsid2name$gsid)
  if (!"Description" %in% names(df)) df$Description <- rep(NA_character_, nrow(df))
  blank_description <- is.na(df$Description) | !nzchar(trimws(df$Description))
  df$Description[blank_description] <- reference@gsid2name$name[known[blank_description]]
  df$input_overlap <- as.integer(overlap[as.character(df$ID)])
  df$reference_size <- as.integer(reference_sizes[as.character(df$ID)])
  result@result <- audit_gsea_table(df, p_cutoff)$table
  result@params$pvalueCutoff <- if (enrichit_backend) NULL else 1
  result@params$fdr_cutoff <- p_cutoff
  result
}

run_go_gsea <- function(entrez_list, org_db, ont = "ALL", min_size = 10, max_size = 500,
                        p_cutoff = 0.05, seed = 123, reference = NULL) {
  if (length(entrez_list) < min_size) {
    message("GO GSEA skipped: ranked list length ", length(entrez_list), " (min_size = ", min_size, ")")
    return(NULL)
  }
  ont <- match.arg(toupper(ont), c("ALL", "BP", "MF", "CC"))
  if (is.null(reference)) {
    reference <- clusterProfiler::gson_GO(org_db, keytype = "ENTREZID", ont = ont)
    ontology <- AnnotationDbi::Ontology(GO.db::GOTERM)
  } else {
    frozen <- resolve_enrichment_reference(reference)
    reference <- frozen$reference
    ontology <- frozen$ontology
    if (is.null(ontology)) ontology <- AnnotationDbi::Ontology(GO.db::GOTERM)
    ids <- unique(reference@gsid2gene$gsid)
    if (anyNA(ontology[ids]) || any(!ontology[ids] %in% c("BP", "CC", "MF"))) {
      stop("Frozen GO reference needs BP/CC/MF assignments in TERM2NAME$ONTOLOGY for unknown GO IDs.")
    }
    if (ont != "ALL") {
      keep <- ids[ontology[ids] == ont]
      reference@gsid2gene <- reference@gsid2gene[reference@gsid2gene$gsid %in% keep, , drop = FALSE]
    }
  }
  result <- run_gsea_with_reference(entrez_list, reference, min_size, max_size, p_cutoff, seed)
  if (!is.null(result)) {
    if (length(reference@species)) result@organism <- reference@species
    result@setType <- ont
    result@keytype <- "ENTREZID"
    result@result$ONTOLOGY <- unname(ontology[result@result$ID])
  }
  result
}

run_kegg_gsea <- function(entrez_list, organism, min_size = 10, max_size = 500,
                          p_cutoff = 0.05, seed = 123, reference = NULL) {
  if (length(entrez_list) < min_size) {
    message("KEGG GSEA skipped: ranked list length ", length(entrez_list), " (min_size = ", min_size, ")")
    return(NULL)
  }
  reference <- if (!is.null(reference)) resolve_enrichment_reference(reference)$reference else {
    if (inherits(organism, "GSON")) organism else clusterProfiler::gson_KEGG(organism)
  }
  result <- run_gsea_with_reference(entrez_list, reference, min_size, max_size, p_cutoff, seed)
  if (!is.null(result)) {
    if (length(reference@species)) result@organism <- reference@species
    result@setType <- "KEGG"
    if (length(reference@keytype)) result@keytype <- reference@keytype
  }
  result
}

run_threshold_ora <- function(res_list, threshold_grid, org_db, universe, organism,
                               pvalue_column = "padj", lfc_column = "log2FoldChange",
                               outdir = "2-GSEA", plotdir = "3-Visualization",
                               go_reference = NULL, kegg_reference = NULL,
                               enabled = TRUE, min_genes = 5, run_kegg = TRUE) {
  dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
  dir.create(plotdir, showWarnings = FALSE, recursive = TRUE)
  summary_rows <- list()
  status_rows <- list()
  ora_results <- list()

  for (i in seq_len(nrow(threshold_grid))) {
    th <- threshold_grid[i, ]
    th_outdir <- file.path(outdir, th$name)
    th_plotdir <- file.path(plotdir, th$name)
    dir.create(th_outdir, showWarnings = FALSE, recursive = TRUE)
    dir.create(th_plotdir, showWarnings = FALSE, recursive = TRUE)
    ora_results[[th$name]] <- list()

    for (comp_name in names(res_list)) {
      genes <- genes_for_enrichment(res_list[[comp_name]], th$p_cutoff, th$log2fc,
        pvalue_column = threshold_p_column(th, pvalue_column), lfc_column = lfc_column)
      ora_results[[th$name]][[comp_name]] <- list()
      counts <- list()
      for (database in c("GO", "KEGG")) {
        direction_rows <- list()
        for (direction in c("all", "up", "down")) {
          selected <- genes[[if (direction == "all") "sig" else direction]]
          suffix <- if (direction == "all") "" else paste0("_", toupper(direction))
          key <- paste0(tolower(database), if (direction == "all") "" else paste0("_", direction))
          job <- if (database == "GO") {
            run_go_ora(selected, org_db, universe, min_genes = min_genes,
              reference = go_reference, return_status = TRUE, enabled = enabled)
          } else {
            run_kegg_ora(selected, org_db, universe, organism, min_genes = min_genes,
              reference = kegg_reference, return_status = TRUE, enabled = enabled && isTRUE(run_kegg))
          }
          if (job$status %in% c("completed", "empty")) {
            prefix <- paste0(database, "_ORA", suffix, "_", comp_name)
            # A successful empty analysis still writes a header-only result table.
            table <- if (is.null(job$result) || ncol(as.data.frame(job$result)) == 0L) data.frame(
              ID = character(), Description = character(), pvalue = numeric(),
              p.adjust = numeric(), qvalue = numeric(), geneID = character(), Count = integer()
            ) else as.data.frame(job$result)
            export_error <- tryCatch({
              utils::write.csv(table, file.path(th_outdir, paste0(prefix, ".csv")), row.names = FALSE)
              if (job$terms > 0L) {
                ora_results[[th$name]][[comp_name]][[key]] <- job$result
                plot_enrich_suite_pdf(job$result, file.path(th_plotdir, prefix),
                  paste(database, "ORA", toupper(direction), "-", comp_name, "-", th$name))
              }
              NULL
            }, error = function(e) e)
            if (!is.null(export_error)) {
              job$status <- "failed"
              job$reason <- paste0("Result export/plot failed: ", conditionMessage(export_error))
            }
          }
          status_rows[[length(status_rows) + 1L]] <- data.frame(
            threshold = th$name, comparison = comp_name, database = database,
            direction = direction, status = job$status, reason = job$reason,
            input_genes = length(selected), mapped_genes = job$mapped_genes,
            terms = job$terms, stringsAsFactors = FALSE)
          direction_rows[[direction]] <- length(status_rows)
        }
        up <- ora_results[[th$name]][[comp_name]][[paste0(tolower(database), "_up")]]
        down <- ora_results[[th$name]][[comp_name]][[paste0(tolower(database), "_down")]]
        if (!is.null(up) || !is.null(down)) {
          plot_error <- tryCatch({
            plot_enrich_bidirectional_barplot_pdf(up, down,
              file.path(th_plotdir, paste0(database, "_ORA_bidirectional_", comp_name, ".pdf")),
              paste(database, "ORA UP/DOWN -", comp_name, "-", th$name))
            NULL
          }, error = function(e) e)
          if (!is.null(plot_error)) {
            for (direction in c("up", "down")) {
              j <- direction_rows[[direction]]
              status_rows[[j]]$status <- "failed"
              status_rows[[j]]$reason <- paste(status_rows[[j]]$reason,
                paste0("Bidirectional plot failed: ", conditionMessage(plot_error)))
            }
          }
        }
        # Aggregate only completed analysis-and-export jobs. Detailed rows keep
        # observed term counts when plotting fails, but summaries must not turn
        # failures, disabled jobs or inapplicability into successful zero findings.
        for (direction in names(direction_rows)) {
          row <- status_rows[[direction_rows[[direction]]]]
          key <- paste0(database, if (direction == "all") "" else paste0("_", direction), "_terms")
          counts[[key]] <- if (row$status %in% c("completed", "empty")) row$terms else NA_integer_
        }
      }
      summary_rows[[length(summary_rows) + 1L]] <- data.frame(
        Threshold = th$name, Comparison = comp_name, SignificantGenes = length(genes$sig),
        UpGenes = length(genes$up), DownGenes = length(genes$down), counts,
        stringsAsFactors = FALSE)
      # Persist after each comparison so a later interruption retains completed
      # jobs and real failure messages for inspection.
      utils::write.csv(dplyr::bind_rows(status_rows), file.path(outdir, "ORA_job_status.csv"), row.names = FALSE)
    }
  }
  summary_df <- dplyr::bind_rows(summary_rows)
  status_df <- dplyr::bind_rows(status_rows)
  utils::write.csv(summary_df, file.path(outdir, "ORA_threshold_summary.csv"), row.names = FALSE)
  list(results = ora_results, summary = summary_df, status = status_df)
}

run_collection_ora_job <- function(symbols, collection, org_db, universe, organism) {
  if (!isTRUE(collection$run_ora)) {
    return(ora_job_result(status = "disabled", reason = "ORA disabled for this collection."))
  }
  if (collection$type == "GO") {
    return(run_go_ora(symbols, org_db, universe, ont = collection$ontology,
      p_cutoff = collection$ora_p_cutoff, q_cutoff = collection$ora_q_cutoff,
      min_genes = collection$ora_min_genes, reference = collection$reference,
      return_status = TRUE, enabled = TRUE))
  }
  if (collection$type == "KEGG") {
    return(run_kegg_ora(symbols, org_db, universe, organism,
      p_cutoff = collection$ora_p_cutoff, min_genes = collection$ora_min_genes,
      reference = collection$reference,
      return_status = TRUE, enabled = TRUE))
  }
  run_ora_job(symbols, org_db, universe, database = "CUSTOM",
    p_cutoff = collection$ora_p_cutoff, q_cutoff = collection$ora_q_cutoff,
    min_genes = collection$ora_min_genes,
    reference = collection$reference, enabled = TRUE)
}

run_threshold_ora_collections <- function(res_list, threshold_grid, collections, org_db,
                                          organism, pvalue_column = "padj",
                                          lfc_column = "log2FoldChange",
                                          outdir = "2-GSEA", plotdir = "3-Visualization",
                                          universe_mode = "eligible_tested", fixed_universe = NULL) {
  collections <- normalize_enrichment_collections(collections)
  universe_mode <- match.arg(universe_mode, c("eligible_tested", "fixed"))
  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
  dir.create(plotdir, recursive = TRUE, showWarnings = FALSE)
  results <- list(); status_rows <- list()
  for (i in seq_len(nrow(threshold_grid))) {
    th <- threshold_grid[i, , drop = FALSE]
    tier <- th$name[[1]]
    results[[tier]] <- list()
    tier_out <- file.path(outdir, tier)
    tier_plots <- file.path(plotdir, tier, "ORA")
    dir.create(tier_out, recursive = TRUE, showWarnings = FALSE)
    dir.create(tier_plots, recursive = TRUE, showWarnings = FALSE)
    for (comparison in names(res_list)) {
      res <- res_list[[comparison]]
      selected <- genes_for_enrichment(res, th$p_cutoff, th$log2fc,
        pvalue_column = threshold_p_column(th, pvalue_column), lfc_column = lfc_column)
      eligible <- eligible_enrichment_features(res, th, pvalue_column)
      universe <- if (universe_mode == "fixed") fixed_universe else
        unique(map_symbols_to_entrez(eligible, org_db)$ENTREZID)
      results[[tier]][[comparison]] <- list()
      for (collection_name in names(collections)) {
        collection <- collections[[collection_name]]
        results[[tier]][[comparison]][[collection_name]] <- list()
        for (direction in c("all", "up", "down")) {
          symbols <- selected[[if (direction == "all") "sig" else direction]]
          job <- run_collection_ora_job(symbols, collection, org_db, universe, organism)
          prefix <- paste(collection_name, "ORA", toupper(direction), comparison, sep = "_")
          if (job$status %in% c("completed", "empty")) {
            table <- if (is.null(job$result) || !ncol(as.data.frame(job$result))) data.frame(
              ID = character(), Description = character(), pvalue = numeric(),
              p.adjust = numeric(), qvalue = numeric(), geneID = character(), Count = integer()
            ) else as.data.frame(job$result)
            error <- tryCatch({
              utils::write.csv(table, file.path(tier_out, paste0(prefix, ".csv")), row.names = FALSE)
              if (job$terms > 0L) {
                results[[tier]][[comparison]][[collection_name]][[direction]] <- job$result
                plot_enrich_suite_pdf(job$result, file.path(tier_plots, prefix),
                  paste(collection_name, "ORA", toupper(direction), "-", comparison, "-", tier))
              }
              NULL
            }, error = identity)
            if (!is.null(error)) {
              job$status <- "failed"
              job$reason <- paste0("Result export/plot failed: ", conditionMessage(error))
            }
          }
          status_rows[[length(status_rows) + 1L]] <- data.frame(
            threshold = tier, comparison = comparison, collection = collection_name,
            direction = direction, status = job$status, reason = job$reason,
            eligible_genes = length(eligible), input_genes = length(symbols),
            mapped_genes = job$mapped_genes, terms = job$terms,
            stringsAsFactors = FALSE)
        }
      }
      utils::write.csv(dplyr::bind_rows(status_rows), file.path(outdir, "ORA_collection_status.csv"), row.names = FALSE)
    }
  }
  status <- dplyr::bind_rows(status_rows)
  utils::write.csv(status, file.path(outdir, "ORA_collection_summary.csv"), row.names = FALSE)
  list(results = results, summary = status, status = status)
}

run_gsea_collections <- function(res_list, collections, org_db, organism,
                                 rank_column = "stat", outdir = "2-GSEA",
                                 plotdir = "3-Visualization/GSEA/overview", seed = 123L) {
  collections <- normalize_enrichment_collections(collections)
  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
  dir.create(plotdir, recursive = TRUE, showWarnings = FALSE)
  results <- list(); status_rows <- list()
  for (comparison in names(res_list)) {
    ranks <- ranked_gene_list(res_list[[comparison]], rank_column)
    entrez <- make_entrez_ranked_list(ranks, org_db)
    results[[comparison]] <- list()
    for (collection_name in names(collections)) {
      collection <- collections[[collection_name]]
      result <- NULL; status <- "disabled"; reason <- "GSEA disabled for this collection."
      if (isTRUE(collection$run_gsea)) {
        prefix <- paste0("GSEA_", collection_name, "_", comparison)
        error <- tryCatch({
          result <- if (collection$type == "GO") {
            run_go_gsea(entrez, org_db, ont = collection$ontology,
              min_size = collection$min_size, max_size = collection$max_size,
              p_cutoff = collection$gsea_fdr_cutoff, seed = seed, reference = collection$reference)
          } else if (collection$type == "KEGG") {
            run_kegg_gsea(entrez, organism, min_size = collection$min_size,
              max_size = collection$max_size, p_cutoff = collection$gsea_fdr_cutoff,
              seed = seed, reference = collection$reference)
          } else {
            frozen <- resolve_enrichment_reference(collection$reference)$reference
            run_gsea_with_reference(entrez, frozen, min_size = collection$min_size,
              max_size = collection$max_size, p_cutoff = collection$gsea_fdr_cutoff, seed = seed)
          }
          if (is.null(result) || !nrow(as.data.frame(result))) {
            status <- "empty"; reason <- "No eligible or returned pathways."
            utils::write.csv(data.frame(ID = character(), Description = character(),
              NES = numeric(), pvalue = numeric(), p.adjust = numeric()),
              file.path(outdir, paste0(prefix, ".csv")), row.names = FALSE)
          } else {
            status <- "completed"; reason <- ""
            results[[comparison]][[collection_name]] <- result
            write_gsea_tables(result, file.path(outdir, paste0(prefix, ".csv")))
            plot_gsea_suite_pdf(result, file.path(plotdir, prefix),
              paste("GSEA", collection_name, "-", comparison))
          }
          NULL
        }, error = identity)
        if (!is.null(error)) {
          status <- "failed"; reason <- conditionMessage(error)
        }
      }
      status_rows[[length(status_rows) + 1L]] <- data.frame(
        comparison = comparison, collection = collection_name, status = status,
        reason = reason, ranked_genes = length(entrez), rank_column = rank_column,
        terms = if (is.null(result)) 0L else nrow(as.data.frame(result)),
        stringsAsFactors = FALSE)
      utils::write.csv(dplyr::bind_rows(status_rows), file.path(outdir, "GSEA_collection_status.csv"), row.names = FALSE)
    }
  }
  list(results = results, status = dplyr::bind_rows(status_rows))
}

# Convert a clusterProfiler enrichResult/gseaResult (or compareClusterResult)
# to a plain data frame with standard columns.
enrich_result_to_df <- function(enrich_result) {
  if (is.null(enrich_result)) return(data.frame())
  df <- tryCatch(as.data.frame(enrich_result), error = function(e) data.frame())
  if (nrow(df) == 0) return(df)
  required <- c("ID", "Description", "p.adjust")
  missing <- setdiff(required, colnames(df))
  if (length(missing) > 0) {
    stop("enrich_result is missing required columns: ", paste(missing, collapse = ", "))
  }
  if (!"Count" %in% colnames(df) && "setSize" %in% colnames(df)) {
    df$Count <- df$setSize
  }
  if (!"Count" %in% colnames(df)) {
    df$Count <- NA_integer_
  }
  if (!"ONTOLOGY" %in% colnames(df)) {
    # For enrichResult objects with a single ontology, fill from the object slot.
    ontology <- tryCatch(slot(enrich_result, "ontology"), error = function(e) NA_character_)
    df$ONTOLOGY <- if (length(ontology) == 1 && !is.na(ontology)) ontology else NA_character_
  }
  df
}

# Build a combined enrichment data frame across multiple comparisons.
# result_map: named list where each element is an enrichResult/gseaResult or data frame.
build_multi_comparison_enrich_df <- function(result_map,
                                             comparison_col = "comparison",
                                             direction_col = NULL,
                                             ontology_filter = NULL) {
  rows <- list()
  for (comp_name in names(result_map)) {
    obj <- result_map[[comp_name]]
    df <- enrich_result_to_df(obj)
    if (nrow(df) == 0) next
    df[[comparison_col]] <- comp_name
    if (!is.null(direction_col)) {
      df[[direction_col]] <- NA_character_
    }
    rows[[length(rows) + 1]] <- df
  }
  out <- dplyr::bind_rows(rows)
  if (nrow(out) == 0) return(out)
  if (!is.null(ontology_filter) && "ONTOLOGY" %in% colnames(out)) {
    # Keep NA-ontology rows: enrichResult objects already carry a real ONTOLOGY,
    # but a plain data.frame (e.g. read back from a saved ORA csv) gets NA here
    # and would otherwise be silently dropped by the filter.
    out <- out[is.na(out$ONTOLOGY) | out$ONTOLOGY %in% ontology_filter, , drop = FALSE]
  }
  out
}

# Opt-in loader for Omics-Resources pre-baked omics-bundle-manifest/v1 JSON.
# Keeps RNAseq-Templates completely independent when no bundle manifest is used.
load_omics_bundle_manifest <- function(manifest_path,
                                       collections = NULL,
                                       run_ora = TRUE,
                                       run_gsea = TRUE,
                                       verify_sha256 = TRUE) {
  if (!is.character(manifest_path) || length(manifest_path) != 1L || !file.exists(manifest_path)) {
    stop("Bundle manifest does not exist: ", manifest_path)
  }
  if (!requireNamespace("jsonlite", quietly = TRUE)) {
    stop("Package 'jsonlite' is required to read omics-bundle-manifest/v1.")
  }
  manifest <- jsonlite::fromJSON(manifest_path, simplifyVector = FALSE)
  if (!identical(manifest$schema, "omics-bundle-manifest/v1")) {
    stop("Unsupported bundle manifest schema: ", as.character(manifest$schema))
  }
  bundle_dir <- dirname(normalizePath(manifest_path, mustWork = TRUE))
  items <- manifest$collections
  if (!length(items)) stop("Bundle manifest contains no collections.")

  if (!is.null(collections)) {
    want <- tolower(as.character(collections))
    items <- Filter(function(x) tolower(x$name) %in% want, items)
    if (!length(items)) stop("No matching collections found in bundle manifest.")
  }

  out <- list()
  for (item in items) {
    nm <- as.character(item$name)
    rds_path <- file.path(bundle_dir, item$rds)
    if (!file.exists(rds_path)) stop("Missing bundle RDS file: ", rds_path)
    if (isTRUE(verify_sha256) && !is.null(item$rds_sha256) && nzchar(item$rds_sha256)) {
      if (!requireNamespace("digest", quietly = TRUE)) {
        stop("Package 'digest' is required for verify_sha256 = TRUE.")
      }
      actual <- unname(digest::digest(file = rds_path, algo = "sha256"))
      if (!identical(actual, as.character(item$rds_sha256))) {
        stop("SHA-256 mismatch for bundle collection ", nm, ": ", rds_path)
      }
    }
    is_go <- grepl("^go_(bp|cc|mf)$", tolower(nm))
    is_kegg <- grepl("^kegg", tolower(nm))
    type <- if (is_go) "GO" else if (is_kegg) "KEGG" else "CUSTOM"
    ontology <- if (is_go) toupper(sub("^go_", "", tolower(nm))) else "ALL"
    out[[nm]] <- list(
      type = type,
      reference = rds_path,
      ontology = ontology,
      run_ora = isTRUE(run_ora),
      run_gsea = isTRUE(run_gsea),
      version = as.character(manifest$version),
      resource_id = as.character(item$resource_id),
      sha256 = as.character(item$rds_sha256)
    )
  }
  out
}
