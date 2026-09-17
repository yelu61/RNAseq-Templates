# Execute the runner's actual input/model statements with local synthetic counts.
# This protects the wiring, which function-only alignment tests cannot cover.
limma_runner_expressions <- function(entry = c("runner", "notebook")) {
  entry <- match.arg(entry)
  root <- rprojroot::find_root(rprojroot::is_git_root)
  if (entry == "runner") return(parse(file.path(root, "templates", "Limma_Voom", "run_analysis.R")))
  nb <- jsonlite::fromJSON(file.path(root, "notebooks", "RNAseq_limma_voom_Template.ipynb"), simplifyVector = FALSE)
  code <- vapply(Filter(function(x) x$cell_type == "code", nb$cells),
    function(x) paste(unlist(x$source), collapse = ""), character(1))
  parse(text = paste(code, collapse = "\n"))
}

limma_assignment <- function(x, name) {
  is.call(x) && identical(x[[1]], as.name("<-")) && identical(x[[2]], as.name(name))
}

run_limma_model_fixture <- function(input, output, groups, batch, metadata = NULL,
                                    design_formula = NULL, entry = "runner") {
  for (d in c("0-Config", "1-DEG", "2-GSEA", "3-Visualization")) {
    dir.create(file.path(output, d), recursive = TRUE, showWarnings = FALSE)
  }
  e <- list2env(list(INPUT_FILE = input, INPUT_FORMAT = "csv", GENE_NAME_COL = "gene_name",
    BIOTYPE_COL = NULL, BIOTYPE_FILTER = NULL, COUNT_COLS = NULL,
    SAMPLE_NAMES = paste0("s", 1:8), GROUPS = groups, GROUP_LEVELS = c("C", "T"),
    BATCH_VECTOR = batch, SAMPLE_METADATA_FILE = metadata, SAMPLE_ID_COLUMN = "sample",
    DESIGN_FORMULA = design_formula, COMPARISONS = list(c("T_vs_C", "T", "C")),
    OUTDIR = output, MIN_COUNT = 10, MIN_SAMPLE_FRAC = 0, DEG_PADJ_CUTOFF = .01,
    DEG_LFC_CUTOFF = 1, config_objects = c("GROUPS", "SAMPLE_NAMES", "DESIGN_FORMULA")),
    parent = globalenv())
  code <- limma_runner_expressions(entry)
  first <- which(vapply(code, limma_assignment, logical(1), name = "rawcount"))
  last <- which(vapply(code, limma_assignment, logical(1), name = "deg_summary"))
  invisible(capture.output(eval(code[first:last], e)))
  e
}

test_that("actual limma runner aligns named annotations and reproduces the correct count model", {
  skip_if_not_installed("edgeR"); skip_if_not_installed("limma")
  root <- tempfile(); dir.create(root); on.exit(unlink(root, recursive = TRUE))
  set.seed(291)
  samples <- paste0("s", 1:8)
  groups <- setNames(rep(c("C", "T"), each = 4), samples)
  batch <- setNames(rep(c("B1", "B2"), 4), samples)
  counts <- matrix(rnbinom(800 * 8, mu = 100, size = 50), 800, 8,
    dimnames = list(paste0("g", 1:800), samples))
  counts[1:40, 5:8] <- counts[1:40, 5:8] * 8L
  counts[701:800, ] <- 0L
  input <- file.path(root, "counts.csv")
  write.csv(data.frame(gene_name = rownames(counts), counts), input, row.names = FALSE)
  ordered <- run_limma_model_fixture(input, file.path(root, "ordered"), groups, batch)
  reversed <- run_limma_model_fixture(input, file.path(root, "reversed"), groups[8:1], batch[c(2,1,4,3,6,5,8,7)])
  expect_identical(reversed$GROUPS, unname(groups))
  expect_identical(reversed$BATCH_VECTOR, unname(batch))
  expect_equal(reversed$res_list, ordered$res_list, tolerance = 1e-12)
  expect_gt(reversed$res_list[[1]]$log2FoldChange[reversed$res_list[[1]]$gene_name == "g1"], 2)
  saved <- read.csv(file.path(root, "reversed", "1-DEG", "limma_voom_DEG_summary.csv"))
  expected <- summarize_limma_deg(reversed$res_list, padj_cutoff = .01, lfc_cutoff = 1)
  expect_equal(saved$Total, expected$Total)
  expect_equal(saved$p_cutoff, .01)
  notebook <- run_limma_model_fixture(input, file.path(root, "notebook"), groups[8:1], batch[8:1],
    entry = "notebook")
  expect_equal(notebook$res_list, ordered$res_list, tolerance = 1e-12)
  expect_equal(notebook$deg_summary, ordered$deg_summary)

  # Execute the real ORA loop's background preparation while replacing only ID
  # mapping with a deterministic fixture; enrichment itself needs no network.
  reversed$comp_name <- "T_vs_C"
  reversed$species_org <- NULL
  missing_p_gene <- reversed$res_list[[1]]$gene_name[nrow(reversed$res_list[[1]])]
  reversed$res_list[[1]]$padj[nrow(reversed$res_list[[1]])] <- NA_real_
  reversed$map_symbols_to_entrez <- function(symbols, ...) data.frame(SYMBOL = symbols, ENTREZID = symbols)
  for (entry in c("runner", "notebook")) {
    code <- limma_runner_expressions(entry)
    loop <- Filter(function(x) is.call(x) && identical(x[[1]], as.name("for")) &&
      identical(x[[2]], as.name("comp_name")) &&
      limma_assignment(x[[4]][[2]], "tested"), as.list(code))[[1]]
    body <- as.list(loop[[4]])[-1]
    stop_at <- which(vapply(body, limma_assignment, logical(1), name = "genes"))
    eval(as.expression(body[seq_len(stop_at - 1L)]), reversed)
    background <- read.csv(file.path(root, "reversed", "2-GSEA", "ORA_background_T_vs_C.csv"))
    expect_setequal(background$SYMBOL, setdiff(rownames(reversed$dge), missing_p_gene))
    expect_false(missing_p_gene %in% background$SYMBOL)
    expect_false(any(paste0("g", 701:800) %in% background$SYMBOL))
    expect_setequal(read.csv(file.path(root, "reversed", "2-GSEA", "ORA_tested_genes_T_vs_C.csv"))$gene_name,
                    background$SYMBOL)
  }

  # Metadata is authoritative even when old inline labels are stale.
  metadata <- data.frame(sample = samples, condition = unname(groups), batch = unname(batch),
    age = c(30, 32, 39, 40, 31, 38, 35, 42))
  metadata_file <- file.path(root, "metadata.csv")
  write.csv(metadata[8:1, ], metadata_file, row.names = FALSE)
  using_metadata <- run_limma_model_fixture(input, file.path(root, "metadata"), rep("obsolete", 8), NULL,
    metadata_file, ~ condition + batch + age)
  expect_identical(using_metadata$GROUPS, unname(groups))
  expect_identical(rownames(using_metadata$design), samples)
  expect_true(all(c("C", "T", "batchB2", "age") %in% colnames(using_metadata$design)))
  expect_equal(using_metadata$design[, "age"], setNames(metadata$age, samples))
  notebook_metadata <- run_limma_model_fixture(input, file.path(root, "notebook-metadata"),
    rep("obsolete", 8), NULL, metadata_file, ~ condition + batch + age, entry = "notebook")
  expect_equal(notebook_metadata$res_list, using_metadata$res_list, tolerance = 1e-12)
})
