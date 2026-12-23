# Tests for enrichment_utils.R helpers

test_that("enrich_result_to_df returns empty df for NULL", {
  out <- enrich_result_to_df(NULL)
  expect_s3_class(out, "data.frame")
  expect_equal(nrow(out), 0)
})

test_that("enrich_result_to_df returns empty df for empty object", {
  out <- enrich_result_to_df(data.frame())
  expect_equal(nrow(out), 0)
})

test_that("build_multi_comparison_enrich_df handles empty list", {
  out <- build_multi_comparison_enrich_df(list())
  expect_s3_class(out, "data.frame")
  expect_equal(nrow(out), 0)
})

test_that("collection registry accepts frozen custom collections and legacy defaults", {
  frozen <- data.frame(term = rep(c("A", "B"), each = 2), gene = as.character(1:4))
  custom <- normalize_enrichment_collections(list(
    Hallmark = list(type = "CUSTOM", reference = frozen, run_ora = TRUE, run_gsea = TRUE),
    GO_BP = list(type = "GO", reference = frozen, ontology = "BP")
  ))
  expect_setequal(names(custom), c("Hallmark", "GO_BP"))
  expect_identical(custom$Hallmark$type, "CUSTOM")
  expect_identical(custom$GO_BP$ontology, "BP")
  expect_error(normalize_enrichment_collections(list(Bad = list(type = "CUSTOM"))), "reference")

  legacy <- normalize_enrichment_collections(NULL, go_reference = frozen,
    kegg_reference = frozen, run_kegg = FALSE)
  expect_setequal(names(legacy), c("GO", "KEGG"))
  expect_false(legacy$KEGG$run_ora)
})

test_that("eligible ORA universe follows each threshold p-value column", {
  result <- data.frame(gene_symbol = c("A", "B", "C"),
    gene_name = c("id1", "id2", "id3"), pvalue = c(.01, .02, .03),
    padj = c(.02, NA, .04), stat = 1:3, log2FoldChange = c(2, 2, -2))
  grid <- data.frame(name = c("adjusted", "nominal"), p_cutoff = .05,
    log2fc = 1, p_column = c("padj", "pvalue"))
  expect_identical(eligible_enrichment_features(result, grid[1, ], "padj"), c("A", "C"))
  expect_identical(eligible_enrichment_features(result, grid[2, ], "padj"), c("A", "B", "C"))
})

test_that("collection ORA emits the complete threshold comparison collection direction grid", {
  env <- new.env(parent = environment(run_threshold_ora_collections))
  run <- run_threshold_ora_collections
  environment(run) <- env
  env$map_symbols_to_entrez <- function(symbols, org_db) {
    data.frame(SYMBOL = symbols, ENTREZID = symbols, stringsAsFactors = FALSE)
  }
  env$run_collection_ora_job <- function(...) ora_job_result(status = "empty", reason = "fixture")
  res <- data.frame(gene_name = paste0("id", 1:3), gene_symbol = LETTERS[1:3],
    pvalue = c(.01, .02, .03), padj = c(.02, .03, .04),
    log2FoldChange = c(2, -2, 1.5), stat = c(3, -2, 1))
  grid <- data.frame(name = c("adjusted", "nominal"), p_cutoff = .05,
    log2fc = 1, p_column = c("padj", "pvalue"))
  collections <- setNames(rep(list(list(type = "GO", run_gsea = FALSE)), 4),
    c("GO", "REACTOME", "KEGG", "HALLMARK"))
  root <- tempfile("ora-collection-grid-"); on.exit(unlink(root, recursive = TRUE))
  out <- run(list(A = res, B = res), grid, collections, org_db = NULL,
    organism = "hsa", outdir = root, plotdir = file.path(root, "plots"))
  expect_equal(nrow(out$status), 2 * 2 * 4 * 3)
  expect_setequal(unique(out$status$threshold), grid$name)
  expect_setequal(unique(out$status$comparison), c("A", "B"))
  expect_setequal(unique(out$status$collection), names(collections))
  expect_setequal(unique(out$status$direction), c("all", "up", "down"))
  expect_true(file.exists(file.path(root, "ORA_collection_status.csv")))
})

test_that("collection GSEA emits every comparison collection job", {
  env <- new.env(parent = environment(run_gsea_collections))
  run <- run_gsea_collections
  environment(run) <- env
  env$make_entrez_ranked_list <- function(gene_list, org_db) gene_list
  env$run_go_gsea <- function(...) NULL
  res <- data.frame(gene_name = paste0("id", 1:12), gene_symbol = paste0("G", 1:12),
    stat = seq(6, -5), stringsAsFactors = FALSE)
  collections <- setNames(rep(list(list(type = "GO", run_ora = FALSE)), 4),
    c("GO", "REACTOME", "KEGG", "HALLMARK"))
  root <- tempfile("gsea-collection-grid-"); on.exit(unlink(root, recursive = TRUE))
  out <- run(list(A = res, B = res), collections, org_db = NULL, organism = "hsa",
    outdir = root, plotdir = file.path(root, "plots"))
  expect_equal(nrow(out$status), 2 * 4)
  expect_setequal(unique(out$status$comparison), c("A", "B"))
  expect_setequal(unique(out$status$collection), names(collections))
  expect_true(all(out$status$status == "empty"))
  expect_true(file.exists(file.path(root, "GSEA_collection_status.csv")))
})

test_that("build_multi_comparison_enrich_df binds comparison column", {
  df1 <- data.frame(
    ID = "GO:001",
    Description = "term1",
    p.adjust = 0.01,
    Count = 5,
    stringsAsFactors = FALSE
  )
  df2 <- data.frame(
    ID = "GO:002",
    Description = "term2",
    p.adjust = 0.02,
    Count = 3,
    stringsAsFactors = FALSE
  )
  out <- build_multi_comparison_enrich_df(list(A = df1, B = df2))
  expect_equal(nrow(out), 2)
  expect_equal(out$comparison, c("A", "B"))
})

test_that("build_multi_comparison_enrich_df applies ontology filter", {
  df1 <- data.frame(
    ID = "GO:001",
    Description = "term1",
    p.adjust = 0.01,
    Count = 5,
    ONTOLOGY = "BP",
    stringsAsFactors = FALSE
  )
  df2 <- data.frame(
    ID = "GO:002",
    Description = "term2",
    p.adjust = 0.02,
    Count = 3,
    ONTOLOGY = "MF",
    stringsAsFactors = FALSE
  )
  out <- build_multi_comparison_enrich_df(list(A = df1, B = df2), ontology_filter = "BP")
  expect_equal(nrow(out), 1)
  expect_equal(out$ID, "GO:001")
})

test_that("run_go_gsea is reproducible with a fixed seed", {
  skip_if_not_installed("clusterProfiler")
  skip_if_not_installed("org.Hs.eg.db")
  skip_if_not_installed("AnnotationDbi")

  # Fixed ranked ENTREZ list; the function's internal seed governs permutation.
  set.seed(42)
  ids <- AnnotationDbi::keys(org.Hs.eg.db::org.Hs.eg.db, keytype = "ENTREZID")
  ids <- sample(ids, 2000)
  ranked <- sort(stats::setNames(stats::rnorm(length(ids)), ids), decreasing = TRUE)

  r1 <- run_go_gsea(ranked, org_db = org.Hs.eg.db::org.Hs.eg.db, ont = "BP", p_cutoff = 0.05)
  r2 <- run_go_gsea(ranked, org_db = org.Hs.eg.db::org.Hs.eg.db, ont = "BP", p_cutoff = 0.05)
  expect_s4_class(r1, "gseaResult")
  expect_s4_class(r2, "gseaResult")
  expect_identical(as.data.frame(r1), as.data.frame(r2))
  df <- as.data.frame(r1)
  expect_true(all(!is.na(df$ID)))
  expect_true(all(df$input_overlap >= 10 & df$input_overlap <= 500))
  expect_equal(df$p.adjust, p.adjust(df$pvalue, "BH"))
})

test_that("run_go_gsea returns NULL for a too-short ranked list", {
  skip_if_not_installed("clusterProfiler")
  out <- run_go_gsea(c("1" = 1, "2" = 2), org_db = NULL, min_size = 10)
  expect_null(out)
})

test_that("GSEA audit retains all-NA and partial-NA rows without inventing IDs", {
  df <- data.frame(ID = c(NA, "GO:partial", "GO:finite", "GO:inf", ""),
    Description = c(NA, "partial", NA, "infinite", "unknown"),
    NES = c(NA, 2, -1, Inf, 3), pvalue = c(NA, NA, 0.01, 0.01, 0.001),
    p.adjust = c(NA, NA, 0.2, 0.02, 0.005))
  audit <- audit_gsea_table(df)
  expect_equal(nrow(audit$table), nrow(df))
  expect_identical(audit$table$ID, df$ID)
  expect_equal(audit$summary$valid_terms, 1)
  expect_equal(audit$summary$unusable_rows, 4)
  expect_equal(audit$summary$significant_terms, 0)
  expect_match(audit$table$result_issue[1], "missing_ID")
  expect_match(audit$table$result_issue[2], "nonfinite_pvalue")
  expect_equal(nrow(significant_gsea_terms(df)), 0)
})

test_that("GSEA audit never substitutes nominal P for FDR", {
  df <- data.frame(ID = c("a", "b", "c", "d", "e"), NES = c(1, 2, 3, 4, 5),
                   pvalue = c(0.001, 0.001, 0.001, 0.001, 0.001),
                   p.adjust = c(0.2, 0.05, NA, Inf, -0.01))
  expect_equal(significant_gsea_terms(df)$ID, "b")
  df$p.adjust <- NULL
  expect_equal(nrow(significant_gsea_terms(df)), 0)
  expect_error(audit_gsea_table(df, NA), "finite")
})

test_that("GSEA exports retain unusable rows and explicit zero-significant counts", {
  df <- data.frame(ID = c("known", NA), NES = c(1, NA),
                   pvalue = c(0.001, NA), p.adjust = c(0.1, NA))
  root <- tempfile()
  dir.create(root)
  on.exit(unlink(root, recursive = TRUE))
  file <- file.path(root, "GSEA_GO_test.csv")
  write_gsea_tables(df, file)
  saved <- read.csv(file)
  quality <- read.csv(file.path(root, "GSEA_GO_test_quality.csv"))
  expect_equal(nrow(saved), 2)
  expect_equal(quality$table_rows, 2)
  expect_equal(quality$valid_terms, 1)
  expect_equal(quality$significant_terms, 0)
  expect_identical(saved$significant, c(FALSE, FALSE))
})

test_that("GSEA tests the input-overlap family and BH adjusts that same family", {
  skip_if_not_installed("clusterProfiler")
  skip_if_not_installed("gson")
  set.seed(19)
  ranked <- sort(setNames(rnorm(100), as.character(seq_len(100))), decreasing = TRUE)
  sets <- list(large_reference = c(names(ranked)[1:15], paste0("absent", 1:100)),
               valid = names(ranked)[seq(3, 60, by = 6)],
               tiny_overlap = c(names(ranked)[1:2], paste0("absent", 1:30)),
               too_large_overlap = names(ranked)[1:21],
               no_overlap = paste0("absent", 1:30))
  mapping <- do.call(rbind, lapply(names(sets), function(id)
    data.frame(gsid = id, gene = sets[[id]])))
  reference <- gson::gson(mapping,
    gsid2name = data.frame(gsid = names(sets), name = names(sets)),
    species = "synthetic", gsname = "KEGG", keytype = "kegg")
  result <- suppressWarnings(run_kegg_gsea(ranked, organism = reference, min_size = 5,
                                         max_size = 20, seed = 41))
  expect_s4_class(result, "gseaResult")
  df <- as.data.frame(result)
  expect_setequal(df$ID, c("large_reference", "valid"))
  observed <- vapply(sets[df$ID], function(gs) length(intersect(gs, names(ranked))), integer(1))
  expect_equal(df$setSize, unname(observed))
  expect_equal(df$input_overlap, unname(observed))
  expect_equal(df$reference_size[df$ID == "large_reference"], 115)
  expect_equal(df$p.adjust, p.adjust(df$pvalue, "BH"))
  expect_false(any(is.na(df$ID)))
  repeated <- suppressWarnings(run_kegg_gsea(ranked, organism = reference, min_size = 5,
                                           max_size = 20, seed = 41))
  expect_identical(as.data.frame(result), as.data.frame(repeated))
})

test_that("ORA distinguishes disabled, inapplicable, empty and real failures", {
  skip_if_not_installed("clusterProfiler")
  env <- new.env(parent = environment(run_ora_job))
  job <- run_ora_job
  environment(job) <- env
  env$map_symbols_to_entrez <- function(symbols, org_db) {
    data.frame(SYMBOL = symbols, ENTREZID = as.character(seq_along(symbols)))
  }
  testthat::local_mocked_bindings(enrichKEGG = function(...) NULL, .package = "clusterProfiler")
  disabled <- job(letters[1:8], NULL, NULL, "KEGG", enabled = FALSE)
  small <- job(letters[1:2], NULL, NULL, "KEGG")
  empty <- job(letters[1:8], NULL, NULL, "KEGG")
  expect_equal(disabled$status, "disabled")
  expect_equal(small$status, "not_applicable")
  expect_equal(small$mapped_genes, 2)
  expect_equal(empty$status, "empty")
  expect_equal(empty$terms, 0)
  testthat::local_mocked_bindings(enrichKEGG = function(...) stop("KEGG service unavailable"), .package = "clusterProfiler")
  failed <- job(letters[1:8], NULL, NULL, "KEGG")
  expect_equal(failed$status, "failed")
  expect_match(failed$reason, "KEGG service unavailable")
  expect_true(is.na(failed$terms))
  expect_s3_class(failed$error, "error")
  env$run_ora_job <- job
  wrapper <- run_kegg_ora
  environment(wrapper) <- env
  expect_error(wrapper(letters[1:8], NULL, NULL, "hsa"), "KEGG service unavailable")
})

test_that("ORA records all mixed-threshold jobs, empty tables and failures", {
  env <- new.env(parent = environment(run_threshold_ora))
  run <- run_threshold_ora
  environment(run) <- env
  env$run_go_ora <- function(symbols, ...) {
    if (length(symbols) < 2L) return(ora_job_result(status = "empty", reason = "No enriched terms."))
    ora_job_result(data.frame(ID = "GO:test", Description = "test", p.adjust = 0.01, Count = 2), "completed")
  }
  env$run_kegg_ora <- function(...) ora_job_result(status = "failed", reason = "Reference unavailable")
  env$plot_enrich_suite_pdf <- function(...) invisible(NULL)
  env$plot_enrich_bidirectional_barplot_pdf <- function(...) invisible(NULL)
  res <- data.frame(gene_name = c("A", "B"), pvalue = c(0.001, 0.02),
    padj = c(0.01, 0.3), log2FoldChange = c(2, -2))
  grid <- data.frame(name = c("adjusted", "nominal"), p_cutoff = 0.05,
    log2fc = 1, p_column = c("padj", "pvalue"))
  root <- tempfile("ora-status-")
  on.exit(unlink(root, recursive = TRUE))
  out <- run(list(case = res), grid, NULL, NULL, "hsa", outdir = root, plotdir = file.path(root, "plots"))
  jobs <- read.csv(file.path(root, "ORA_job_status.csv"), na.strings = c("NA", ""))
  expect_equal(nrow(jobs), 12)
  expect_setequal(jobs$direction, c("all", "up", "down"))
  expect_true(all(jobs$status[jobs$database == "KEGG"] == "failed"))
  expect_true(all(is.na(out$summary$KEGG_terms)))
  expect_equal(out$summary$SignificantGenes, c(1, 2))
  expect_equal(out$summary$GO_terms, c(0, 1))
  expect_equal(out$results$nominal$case$go$ID, "GO:test")
  expect_equal(nrow(read.csv(file.path(root, "adjusted", "GO_ORA_case.csv"))), 0)
  expect_false(file.exists(file.path(root, "adjusted", "KEGG_ORA_case.csv")))
})

test_that("ORA plot failures remain failed jobs with the analysis term count", {
  env <- new.env(parent = environment(run_threshold_ora))
  run <- run_threshold_ora
  environment(run) <- env
  env$run_go_ora <- env$run_kegg_ora <- function(...) {
    ora_job_result(data.frame(ID = "term", Description = "test", p.adjust = 0.01, Count = 2), "completed")
  }
  env$plot_enrich_suite_pdf <- function(...) stop("Plot device failed")
  env$plot_enrich_bidirectional_barplot_pdf <- function(...) invisible(NULL)
  res <- data.frame(gene_name = "A", padj = 0.01, log2FoldChange = 2)
  grid <- data.frame(name = "adjusted", p_cutoff = 0.05, log2fc = 1)
  root <- tempfile("ora-plot-error-")
  on.exit(unlink(root, recursive = TRUE))
  out <- run(list(case = res), grid, NULL, NULL, "hsa", outdir = root, plotdir = file.path(root, "plots"))
  expect_true(all(out$status$status == "failed"))
  expect_true(all(grepl("Plot device failed", out$status$reason)))
  expect_true(all(out$status$terms == 1))
  expect_true(all(is.na(out$summary[grepl("_terms$", names(out$summary))])))
})

test_that("frozen references accept tables, paths and RDS without losing Entrez IDs", {
  skip_if_not_installed("gson")
  root <- tempfile("frozen-ref-")
  dir.create(root)
  on.exit(unlink(root, recursive = TRUE))
  mapping <- data.frame(term = c("t1", "t1", "t2"), gene = c("1", "2", "3"))
  labels <- data.frame(term = c("t1", "t2"), name = c("first", "second"), ONTOLOGY = c("BP", "MF"))
  utils::write.csv(mapping, file.path(root, "terms.csv"), row.names = FALSE)
  utils::write.table(labels, file.path(root, "names.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
  ref <- list(TERM2GENE = file.path(root, "terms.csv"), TERM2NAME = file.path(root, "names.tsv"))
  saveRDS(ref, file.path(root, "reference.rds"))
  out <- resolve_enrichment_reference(file.path(root, "reference.rds"))
  expect_s4_class(out$reference, "GSON")
  expect_identical(out$reference@gsid2gene$gene, c("1", "2", "3"))
  expect_equal(out$ontology, c(t1 = "BP", t2 = "MF"))
  saveRDS(out, file.path(root, "resolved-reference.rds"))
  expect_identical(resolve_enrichment_reference(out), out)
  expect_identical(resolve_enrichment_reference(file.path(root, "resolved-reference.rds")), out)
  expect_equal(resolve_enrichment_reference(mapping)$reference@gsid2gene, out$reference@gsid2gene)
  expect_error(resolve_enrichment_reference(list(TERM2GENE = data.frame(term = "t1", gene = NA))), "missing")
})

test_that("frozen KEGG ORA and GSEA bypass live KEGG acquisition", {
  skip_if_not_installed("clusterProfiler")
  skip_if_not_installed("gson")
  testthat::local_mocked_bindings(
    enrichKEGG = function(...) stop("Unexpected live ORA"),
    gson_KEGG = function(...) stop("Unexpected live reference"), .package = "clusterProfiler")
  mapping <- data.frame(term = rep(c("path_a", "path_b"), each = 15),
    gene = as.character(c(1:15, 31:45)))
  env <- new.env(parent = environment(run_ora_job))
  job <- run_ora_job
  environment(job) <- env
  env$map_symbols_to_entrez <- function(symbols, org_db) data.frame(SYMBOL = symbols, ENTREZID = symbols)
  result <- suppressWarnings(suppressMessages(job(as.character(1:12), NULL, as.character(1:100), "KEGG",
    reference = mapping, p_cutoff = 1, q_cutoff = 1)))
  expect_equal(result$status, "completed")
  expect_true("path_a" %in% as.data.frame(result$result)$ID)
  set.seed(42)
  ranked <- sort(setNames(rnorm(100), as.character(1:100)), decreasing = TRUE)
  gsea <- suppressWarnings(run_kegg_gsea(ranked, organism = "hsa", reference = mapping,
    min_size = 5, max_size = 20))
  expect_s4_class(gsea, "gseaResult")
  expect_setequal(as.data.frame(gsea)$ID, c("path_a", "path_b"))
})

test_that("frozen GO preserves separate ontology adjustment and explicit reference failures", {
  skip_if_not_installed("clusterProfiler")
  skip_if_not_installed("gson")
  testthat::local_mocked_bindings(
    enrichGO = function(...) stop("Unexpected live GO"),
    setReadable = function(x, ...) x, .package = "clusterProfiler")
  sets <- list(bp_a = as.character(1:20), bp_b = as.character(11:30), bp_c = as.character(31:50),
    mf_a = as.character(1:15), mf_b = as.character(6:20), mf_c = as.character(16:30))
  mapping <- do.call(rbind, lapply(names(sets), function(id) data.frame(term = id, gene = sets[[id]])))
  labels <- data.frame(term = names(sets), name = names(sets), ONTOLOGY = c(rep("BP", 3), rep("MF", 3)))
  env <- new.env(parent = environment(run_ora_job))
  job <- run_ora_job
  environment(job) <- env
  env$map_symbols_to_entrez <- function(symbols, org_db) data.frame(SYMBOL = symbols, ENTREZID = symbols)
  ref <- list(TERM2GENE = mapping, TERM2NAME = labels)
  result <- suppressWarnings(suppressMessages(job(as.character(1:18), NULL, as.character(1:100), "GO",
    reference = ref, p_cutoff = 1, q_cutoff = 1)))
  expect_equal(result$status, "completed")
  df <- as.data.frame(result$result)
  expect_setequal(df$ONTOLOGY, c("BP", "MF"))
  for (branch in c("BP", "MF")) {
    rows <- df[df$ONTOLOGY == branch, ]
    expect_equal(rows$p.adjust, p.adjust(rows$pvalue, "BH"))
  }
  broken <- job(as.character(1:18), NULL, as.character(1:100), "GO", reference = list())
  expect_equal(broken$status, "failed")
  expect_match(broken$reason, "Frozen reference requires")
  set.seed(27)
  ranked <- sort(setNames(rnorm(100), as.character(1:100)), decreasing = TRUE)
  gsea <- suppressWarnings(run_go_gsea(ranked, org_db = NULL, ont = "MF", reference = ref))
  expect_s4_class(gsea, "gseaResult")
  expect_setequal(as.data.frame(gsea)$ID, names(sets)[4:6])
  expect_true(all(as.data.frame(gsea)$ONTOLOGY == "MF"))
})

test_that("ORA can disable KEGG independently while completing all GO jobs", {
  skip_if_not_installed("clusterProfiler")
  testthat::local_mocked_bindings(
    enrichKEGG = function(...) stop("Unexpected live KEGG"), .package = "clusterProfiler")
  env <- new.env(parent = environment(run_threshold_ora))
  run <- run_threshold_ora
  environment(run) <- env
  env$run_go_ora <- function(symbols, ...) {
    ora_job_result(data.frame(ID = "GO:test", Description = "test", p.adjust = 0.01, Count = 2), "completed")
  }
  env$plot_enrich_suite_pdf <- function(...) invisible(NULL)
  env$plot_enrich_bidirectional_barplot_pdf <- function(...) invisible(NULL)
  res <- data.frame(gene_name = letters[1:12], padj = 0.01, log2FoldChange = rep(c(2, -2), each = 6))
  grid <- data.frame(name = "adjusted", p_cutoff = 0.05, log2fc = 1)
  root <- tempfile("ora-go-only-")
  on.exit(unlink(root, recursive = TRUE))
  # org_db = NULL would fail symbol mapping if the disabled KEGG job reached it.
  out <- run(list(case = res), grid, NULL, NULL, "hsa", outdir = root,
    plotdir = file.path(root, "plots"), run_kegg = FALSE)
  expect_equal(nrow(out$status), 6)
  expect_true(all(out$status$status[out$status$database == "GO"] == "completed"))
  expect_true(all(out$status$status[out$status$database == "KEGG"] == "disabled"))
  expect_true(all(is.na(out$status$mapped_genes[out$status$database == "KEGG"])))
  expect_equal(out$summary$GO_terms, 1)
  expect_true(is.na(out$summary$KEGG_terms))
  expect_false(file.exists(file.path(root, "adjusted", "KEGG_ORA_case.csv")))
})

test_that("ORA summary excludes inapplicable jobs and final bidirectional plot failures", {
  env <- new.env(parent = environment(run_threshold_ora))
  run <- run_threshold_ora
  environment(run) <- env
  env$run_go_ora <- function(...) {
    ora_job_result(data.frame(ID = "term", Description = "test", p.adjust = 0.01, Count = 2), "completed")
  }
  env$run_kegg_ora <- function(...) ora_job_result(status = "not_applicable", reason = "Insufficient mapped genes")
  env$plot_enrich_suite_pdf <- function(...) invisible(NULL)
  env$plot_enrich_bidirectional_barplot_pdf <- function(...) stop("Bidirectional device failed")
  res <- data.frame(gene_name = c("A", "B"), padj = 0.01, log2FoldChange = c(2, -2))
  grid <- data.frame(name = "adjusted", p_cutoff = 0.05, log2fc = 1)
  root <- tempfile("ora-summary-status-")
  on.exit(unlink(root, recursive = TRUE))
  out <- run(list(case = res), grid, NULL, NULL, "hsa", outdir = root, plotdir = file.path(root, "plots"))
  expect_equal(out$summary$GO_terms, 1)
  expect_true(is.na(out$summary$GO_up_terms))
  expect_true(is.na(out$summary$GO_down_terms))
  expect_true(all(is.na(out$summary[c("KEGG_terms", "KEGG_up_terms", "KEGG_down_terms")])))
  directions <- out$status[out$status$database == "GO" & out$status$direction != "all", ]
  expect_true(all(directions$status == "failed"))
  expect_true(all(directions$terms == 1))
  expect_true(all(out$status$terms[out$status$database == "KEGG"] == 0))
  saved <- read.csv(file.path(root, "ORA_threshold_summary.csv"))
  expect_true(is.na(saved$GO_up_terms))
})
