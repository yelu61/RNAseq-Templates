source(testthat::test_path("..", "..", "RNAseq_lib", "delivery_utils.R"))

delivery_fixture <- function() {
  root <- tempfile("delivery-test-")
  dir.create(root)
  run <- file.path(root, "primary")
  dir.create(run)
  status <- data.frame(stage = .delivery_stages, status = "completed", reason = "")
  status$status[status$stage %in% c("ora", "gsva", "tf", "tme", "report")] <- "disabled"
  utils::write.csv(status, file.path(run, "workflow_status.csv"), row.names = FALSE)
  utils::write.csv(data.frame(module = "deg_plots", comparison = "T_vs_C", threshold = "standard",
                              artifact = "topDEG heatmap", status = "not_applicable", reason = "No DEGs"),
                   file.path(run, "workflow_jobs.csv"), row.names = FALSE)
  dir.create(file.path(run, "0-Config"))
  grid <- data.frame(name = c("standard", "nominal"), p_cutoff = 0.05,
                     log2fc = 1, p_column = c("padj", "pvalue"))
  writeLines(c("THRESHOLD_GRID <-", capture.output(dput(grid)),
               "DEFAULT_THRESHOLD <- 'standard'"), file.path(run, "0-Config", "analysis_config_used.R"))
  paths <- c("1-DEG/all_genes/DESeq2_all_genes_T_vs_C.csv",
             "1-DEG/marked/standard/DESeq2_marked_T_vs_C.csv", "1-DEG/marked/nominal/DESeq2_marked_T_vs_C.csv",
             "1-DEG/standard/DEG_results_T_vs_C.csv", "1-DEG/nominal/DEG_results_T_vs_C.csv",
             "1-DEG/vsd_matrix.csv", "1-DEG/colData.csv",
             "2-GSEA/standard/GO_ORA_T_vs_C.csv", "2-GSEA/nominal/GO_ORA_T_vs_C.csv",
             "2-GSEA/GSEA_GO_T_vs_C.csv", "2-GSEA/GSVA_scores.csv",
             "3-Visualization/Sample_QC_metrics.csv",
             "3-Visualization/standard/Overlap/DEG_overlap_common_genes.csv",
             "1-DEG/reversal/fixture_rescue/standard/reversal_candidates.csv",
             "1-DEG/reversal_dpm/fixture_rescue/reversal_dpm_candidates.csv")
  for (path in paths) {
    dir.create(dirname(file.path(run, path)), recursive = TRUE, showWarnings = FALSE)
    utils::write.csv(data.frame(gene = character(), value = numeric()), file.path(run, path), row.names = FALSE)
  }
  plots <- c("3-Visualization/standard/DEG/Volcano_T_vs_C.pdf",
             "3-Visualization/nominal/DEG/Volcano_T_vs_C.pdf",
             "3-Visualization/standard/GO_ORA_T_vs_C_dotplot.pdf",
             "3-Visualization/nominal/ORA/Theme_dotheatmap_GO_ORA.pdf",
             "3-Visualization/GSEA/overview/GSEA_GO_T_vs_C_dotplot.pdf",
             "3-Visualization/CustomGeneSets/Heatmap_my_genes.pdf",
             "4-TME/IOBR_xCell_heatmap.pdf",
             "3-Visualization/standard/Reversal/fixture_rescue/Reversal_quadrant.pdf",
             "3-Visualization/Reversal/fixture_rescue/Reversal_DPM_quadrant.pdf")
  for (path in plots) {
    dir.create(dirname(file.path(run, path)), recursive = TRUE, showWarnings = FALSE)
    grDevices::pdf(file.path(run, path)); graphics::plot(1, 1); grDevices::dev.off()
  }
  saveRDS(list(model = "cache"), file.path(run, "1-DEG", "model.rds"))
  saveRDS(list(version = 1), file.path(run, "workflow_state.rds"))
  writeLines('<html><img src="../../outside.png"></html>', file.path(run, "RNAseq_report.html"))
  list(root = root, run = run, status = status, native_paths = c(paths, plots))
}

test_that("delivery maps complete tables and plots with consistent threshold directories", {
  f <- delivery_fixture()
  on.exit(unlink(f$root, recursive = TRUE))
  output <- file.path(f$root, "results")
  manifest <- export_results(f$run, output)
  expect_true(all(f$native_paths %in% manifest$source_path))
  expect_true(all(c("path", "source_path", "source_run_id", "md5", "bytes", "threshold") %in% names(manifest)))
  expect_true(all(manifest$source_run_id == "primary"))
  jobs <- utils::read.csv(file.path(output, "00_report/provenance/workflow_jobs.csv"))
  expect_identical(jobs$reason, "No DEGs")
  expect_true(file.exists(file.path(output, "02_degs/tables/standard/DEG_results_T_vs_C.csv")))
  expect_true(file.exists(file.path(output, "02_degs/tables/standard/marked/DESeq2_marked_T_vs_C.csv")))
  expect_identical(manifest$threshold[manifest$source_path == "1-DEG/marked/nominal/DESeq2_marked_T_vs_C.csv"], "nominal")
  expect_true(file.exists(file.path(output, "02_degs/figures/nominal/Volcano_T_vs_C.pdf")))
  expect_true(file.exists(file.path(output, "03_ORA/tables/nominal/GO_ORA_T_vs_C.csv")))
  expect_true(file.exists(file.path(output, "03_ORA/figures/standard/GO_ORA_T_vs_C_dotplot.pdf")))
  expect_true(file.exists(file.path(output, "03_ORA/figures/nominal/Theme_dotheatmap_GO_ORA.pdf")))
  expect_true(file.exists(file.path(output, "01_qc/tables/vsd_matrix.csv")))
  expect_true(file.exists(file.path(output, "02_degs/tables/standard/reversal/fixture_rescue/reversal_candidates.csv")))
  expect_true(file.exists(file.path(output, "02_degs/figures/standard/Reversal/fixture_rescue/Reversal_quadrant.pdf")))
  expect_true(file.exists(file.path(output, "02_degs/tables/reversal_dpm/fixture_rescue/reversal_dpm_candidates.csv")))
  expect_true(file.exists(file.path(output, "02_degs/figures/Reversal/fixture_rescue/Reversal_DPM_quadrant.pdf")))
  expect_equal(sum(grepl("Volcano_T_vs_C.pdf$", manifest$path)), 2L)
  expect_equal(nrow(utils::read.csv(file.path(output, "03_ORA/tables/nominal/GO_ORA_T_vs_C.csv"))), 0L)
  expect_false(any(grepl("[.]rds$|RNAseq_report.html$", list.files(output, recursive = TRUE))))
  expect_false(any(vapply(list.files(output, recursive = TRUE, full.names = TRUE), .delivery_is_link, logical(1))))
})

test_that("delivery links and checksums survive relocation without the source run", {
  f <- delivery_fixture()
  on.exit(unlink(f$root, recursive = TRUE))
  output <- file.path(f$root, "results")
  export_results(f$run, output)
  moved <- file.path(f$root, "shared results")
  expect_true(file.rename(output, moved))
  unlink(f$run, recursive = TRUE)
  html <- paste(readLines(file.path(moved, "README.html")), collapse = "\n")
  matches <- regmatches(html, gregexpr('(href|src)="[^"]+"', html))[[1]]
  links <- sub('^(href|src)="(.*)"$', '\\2', matches)
  links <- links[!startsWith(links, "#")]
  expect_true(length(links) > 10L)
  expect_true(all(file.exists(file.path(moved, vapply(links, utils::URLdecode, character(1))))))
  expect_false(any(grepl("^/|^[a-z]+:|(^|/)\\.\\.(/|$)", links)))
  manifest <- utils::read.delim(file.path(moved, "MANIFEST.tsv"), stringsAsFactors = FALSE)
  expect_equal(unname(tools::md5sum(file.path(moved, manifest$path))), manifest$md5)
})

test_that("delivery refuses missing, failed, incomplete and reused primary stages", {
  f <- delivery_fixture()
  on.exit(unlink(f$root, recursive = TRUE))
  output <- file.path(f$root, "results")
  write_status <- function(status) utils::write.csv(status, file.path(f$run, "workflow_status.csv"), row.names = FALSE)
  write_status(f$status[f$status$stage != "model", ])
  expect_error(export_results(f$run, output), "missing required stages")
  for (bad in c("failed", "pending", "running", "reused")) {
    status <- f$status
    status$status[status$stage == "model"] <- bad
    write_status(status)
    expect_error(export_results(f$run, output), "incomplete or failed")
  }
  unlink(file.path(f$run, "workflow_status.csv"))
  expect_error(export_results(f$run, output), "Missing workflow_status")
  expect_false(dir.exists(output))
})

test_that("ORA failures block delivery while explicit empty results remain shareable", {
  f <- delivery_fixture()
  on.exit(unlink(f$root, recursive = TRUE))
  output <- file.path(f$root, "results")
  status <- f$status
  status$status[status$stage == "ora"] <- "empty"
  status$reason[status$stage == "ora"] <- "No enriched terms"
  utils::write.csv(status, file.path(f$run, "workflow_status.csv"), row.names = FALSE)
  expect_error(export_results(f$run, output), "Missing ORA status")
  jobs <- data.frame(threshold = "standard", comparison = "T_vs_C", database = "GO",
                     direction = "all", status = "failed", reason = "Network unavailable")
  job_file <- file.path(f$run, "2-GSEA", "ORA_job_status.csv")
  utils::write.csv(jobs, job_file, row.names = FALSE)
  expect_error(export_results(f$run, output), "failed ORA jobs")
  jobs$status <- "empty"
  jobs$reason <- "No enriched terms"
  utils::write.csv(jobs, job_file, row.names = FALSE)
  expect_silent(export_results(f$run, output))
  expect_match(paste(readLines(file.path(output, "README.html")), collapse = ""), "No enriched terms")
  expect_true(file.exists(file.path(output, "03_ORA/tables/ORA_job_status.csv")))
})

test_that("collection-mode ORA and GSEA status tables are required and exported", {
  f <- delivery_fixture()
  on.exit(unlink(f$root, recursive = TRUE))
  output <- file.path(f$root, "results")
  status <- f$status
  status$status[status$stage == "ora"] <- "empty"
  utils::write.csv(status, file.path(f$run, "workflow_status.csv"), row.names = FALSE)
  ora <- data.frame(threshold = "standard", comparison = "T_vs_C", collection = "HALLMARK",
    direction = c("all", "up", "down"), status = "empty", reason = "No terms")
  utils::write.csv(ora, file.path(f$run, "2-GSEA", "ORA_collection_status.csv"), row.names = FALSE)
  expect_error(export_results(f$run, output), "Missing GSEA_collection_status")
  gsea <- data.frame(comparison = "T_vs_C", collection = "HALLMARK",
    status = "empty", reason = "No terms")
  utils::write.csv(gsea, file.path(f$run, "2-GSEA", "GSEA_collection_status.csv"), row.names = FALSE)
  expect_silent(export_results(f$run, output))
  expect_true(file.exists(file.path(output, "03_ORA/tables/ORA_collection_status.csv")))
  expect_true(file.exists(file.path(output, "04_GSEA/tables/GSEA_collection_status.csv")))
})

test_that("delivery preserves existing destinations and rejects source or destination links", {
  f <- delivery_fixture()
  on.exit(unlink(f$root, recursive = TRUE))
  output <- file.path(f$root, "results")
  dir.create(output)
  writeLines("keep", file.path(output, "existing.txt"))
  expect_error(export_results(f$run, output), "populated")
  expect_identical(readLines(file.path(output, "existing.txt")), "keep")
  link <- file.path(f$run, "1-DEG", "linked.csv")
  expect_true(file.symlink(file.path(output, "existing.txt"), link))
  expect_error(export_results(f$run, file.path(f$root, "fresh")), "Symbolic links")
  unlink(link)
  linked_output <- file.path(f$root, "linked-results")
  expect_true(file.symlink(output, linked_output))
  expect_error(export_results(f$run, linked_output), "symbolic link")
  expect_error(export_results(f$run, file.path(f$run, "delivery")), "separate directories")
})

test_that("configuration discovery does not execute arbitrary snapshot code", {
  f <- delivery_fixture()
  on.exit(unlink(f$root, recursive = TRUE))
  marker <- file.path(f$root, "executed")
  config <- file.path(f$run, "0-Config", "analysis_config_used.R")
  writeLines(c(paste0("file.create(", deparse(marker), ")"),
               "THRESHOLD_GRID <- data.frame(name = c('standard', 'nominal'))"), config)
  export_results(f$run, file.path(f$root, "results"))
  expect_false(file.exists(marker))
})

test_that("the CLI exports to an empty directory with spaces in its path", {
  f <- delivery_fixture()
  on.exit(unlink(f$root, recursive = TRUE))
  output <- file.path(f$root, "shared results")
  dir.create(output)
  script <- normalizePath(testthat::test_path("..", "..", "tools", "export_results.R"))
  result <- system2(file.path(R.home("bin"), "Rscript"),
                    shQuote(c(script, f$run, output)), stdout = TRUE, stderr = TRUE)
  expect_null(attr(result, "status"))
  expect_match(paste(result, collapse = "\n"), "Portable results:")
  expect_true(file.exists(file.path(output, "MANIFEST.tsv")))
})

test_that("first delivery preserves a scaffold README verbatim without accepting other files", {
  f <- delivery_fixture()
  on.exit(unlink(f$root, recursive = TRUE))
  output <- file.path(f$root, "results")
  dir.create(output)
  notes <- file.path(output, "README.md")
  writeLines(c("# 研究结果", "Project-owned notes; preserve these bytes."), notes, useBytes = TRUE)
  checksum <- unname(tools::md5sum(notes))
  export_results(f$run, output)
  expect_identical(unname(tools::md5sum(notes)), checksum)
  expect_true(file.exists(file.path(output, "README.html")))
  expect_match(paste(readLines(file.path(output, "README.html")), collapse = ""), 'href="README.md"')
  expect_error(export_results(f$run, output), "populated")
  blocked <- file.path(f$root, "blocked")
  dir.create(blocked)
  file.copy(notes, file.path(blocked, "README.md"))
  writeLines("keep", file.path(blocked, "other.txt"))
  expect_error(export_results(f$run, blocked), "populated")
  expect_identical(readLines(file.path(blocked, "other.txt")), "keep")
  linked <- file.path(f$root, "linked-readme")
  dir.create(linked)
  expect_true(file.symlink(notes, file.path(linked, "README.md")))
  expect_error(export_results(f$run, linked), "populated")
})

test_that("derivative overlays retain parent artifacts and individual provenance", {
  f <- delivery_fixture()
  on.exit(unlink(f$root, recursive = TRUE))
  derivative <- file.path(f$root, "new-plots")
  dir.create(derivative)
  status <- f$status
  status$status <- "reused"
  status$status[status$stage %in% c("deg_plots", "finalize")] <- "completed"
  utils::write.csv(status, file.path(derivative, "workflow_status.csv"), row.names = FALSE)
  lineage <- data.frame(parent_run_id = "primary", parent_run_dir = f$run,
                        parent_state_md5 = unname(tools::md5sum(file.path(f$run, "workflow_state.rds"))),
                        status = "completed", stages = "deg_plots", thresholds = "standard,nominal")
  utils::write.csv(lineage, file.path(derivative, "derivative_manifest.csv"), row.names = FALSE)
  replacement <- "3-Visualization/standard/DEG/Volcano_T_vs_C.pdf"
  dir.create(dirname(file.path(derivative, replacement)), recursive = TRUE)
  grDevices::pdf(file.path(derivative, replacement)); graphics::plot(2, 2); grDevices::dev.off()
  output <- file.path(f$root, "results")
  manifest <- export_results(f$run, output, derivative)
  replaced <- manifest[manifest$path == "02_degs/figures/standard/Volcano_T_vs_C.pdf", ]
  expect_equal(nrow(replaced), 1L)
  expect_identical(replaced$source_run_id, "new-plots")
  expect_identical(replaced$md5, unname(tools::md5sum(file.path(derivative, replacement))))
  expect_false("02_degs/figures/nominal/Volcano_T_vs_C.pdf" %in% manifest$path)
  expect_identical(manifest$source_run_id[manifest$path == "02_degs/tables/nominal/DEG_results_T_vs_C.csv"], "primary")
  expect_true(file.exists(file.path(output, "00_report/provenance/workflow_status.csv")))
  expect_true(file.exists(file.path(output, "00_report/derivative_provenance/workflow_status.csv")))
  expect_false(any(grepl("derivative_manifest", manifest$path)))
  lineage$parent_state_md5 <- "changed"
  utils::write.csv(lineage, file.path(derivative, "derivative_manifest.csv"), row.names = FALSE)
  expect_error(export_results(f$run, file.path(f$root, "bad-lineage"), derivative), "does not match")
  status$status[status$stage == "deg_plots"] <- "failed"
  utils::write.csv(status, file.path(derivative, "workflow_status.csv"), row.names = FALSE)
  expect_error(export_results(f$run, file.path(f$root, "failed-derivative"), derivative), "incomplete or failed")
})

test_that("recomputed empty thresholds remove stale parent results but retain fitted statistics", {
  f <- delivery_fixture()
  on.exit(unlink(f$root, recursive = TRUE))
  derivative <- file.path(f$root, "new-thresholds")
  dir.create(derivative)
  stages <- c("thresholds", "deg_plots", "ora", "overlap")
  status <- f$status
  status$status <- "reused"
  status$status[status$stage %in% stages] <- "empty"
  status$status[status$stage == "finalize"] <- "completed"
  utils::write.csv(status, file.path(derivative, "workflow_status.csv"), row.names = FALSE)
  lineage <- data.frame(parent_run_id = "primary", parent_run_dir = f$run,
                        parent_state_md5 = unname(tools::md5sum(file.path(f$run, "workflow_state.rds"))),
                        status = "completed", stages = paste(stages, collapse = ","), thresholds = "strict")
  utils::write.csv(lineage, file.path(derivative, "derivative_manifest.csv"), row.names = FALSE)
  dir.create(file.path(derivative, "1-DEG", "strict"), recursive = TRUE)
  utils::write.csv(data.frame(gene = character()), file.path(derivative, "1-DEG/strict/DEG_results_T_vs_C.csv"), row.names = FALSE)
  dir.create(file.path(derivative, "2-GSEA"))
  utils::write.csv(data.frame(threshold = "strict", status = "empty", reason = "No DEGs"),
                   file.path(derivative, "2-GSEA/ORA_job_status.csv"), row.names = FALSE)
  manifest <- export_results(f$run, file.path(f$root, "results"), derivative)
  expect_true("02_degs/tables/strict/DEG_results_T_vs_C.csv" %in% manifest$path)
  expect_false(any(manifest$threshold %in% c("standard", "nominal")))
  expect_false(any(manifest$stage == "deg_plots"))
  expect_true(any(manifest$stage == "model"))
  expect_true(any(manifest$stage == "gsea"))
  expect_true(any(manifest$stage == "gsva"))
})

test_that("public inventory is read-only and layout freely groups artifacts without losing ancestry", {
  f <- delivery_fixture()
  on.exit(unlink(f$root, recursive = TRUE))
  before <- list.files(f$root, recursive = TRUE, all.files = TRUE)
  description <- describe_results(f$run)
  expect_identical(description$backend, "rnaseq-templates")
  expect_identical(description$scientific_readiness, "not_assessed")
  expect_identical(list.files(f$root, recursive = TRUE, all.files = TRUE), before)
  layout <- data.frame(source_run_id = "primary",
                       source_path = c("3-Visualization/standard/DEG/Volcano_T_vs_C.pdf",
                                       "1-DEG/standard/DEG_results_T_vs_C.csv"),
                       path = c("主要比较/差异表达.pdf", "主要比较/候选基因.csv"))
  output <- file.path(f$root, "results")
  manifest <- export_results(f$run, output, layout = layout)
  expect_true(all(file.exists(file.path(output, layout$path))))
  expect_setequal(manifest$source_path, description$artifacts$source_path)
  selected <- manifest[match(layout$path, manifest$path), ]
  expect_identical(selected$source_path, layout$source_path)
  expect_identical(selected$md5, unname(tools::md5sum(file.path(f$run, layout$source_path))))
  expect_true(file.exists(file.path(output, "00_report/provenance/workflow_status.csv")))
  html <- paste(readLines(file.path(output, "README.html")), collapse = "\n")
  expect_match(html, utils::URLencode("主要比较", reserved = TRUE), fixed = TRUE)
})

test_that("unsafe or ambiguous delivery layouts are rejected before writing", {
  f <- delivery_fixture()
  on.exit(unlink(f$root, recursive = TRUE))
  description <- describe_results(f$run)
  layout <- data.frame(source_run_id = "primary", source_path = f$native_paths[[1]], path = "ok.csv")
  output <- file.path(f$root, "results")
  for (bad in c("../escape.csv", "/absolute.csv", "nested/../escape.csv", "nested//file.csv",
                "~/escape.csv", "C:/escape.csv", "dir\\file.csv", "README.html", "MANIFEST.tsv")) {
    layout$path <- bad
    expect_error(export_results(f$run, output, layout = layout), "safe relative")
    expect_false(dir.exists(output))
  }
  layout$path <- "safe.csv"
  layout$source_path <- "absent.csv"
  expect_error(export_results(f$run, output, layout = layout), "absent")
  layout$source_path <- "workflow_status.csv"
  expect_error(export_results(f$run, output, layout = layout), "provenance")
  layout$source_path <- f$native_paths[[1]]
  expect_error(export_results(f$run, output, layout = rbind(layout, layout)), "duplicate source")
  layout <- rbind(layout, transform(layout, source_path = f$native_paths[[2]], path = "SAFE.csv"))
  expect_error(export_results(f$run, output, layout = layout), "duplicate destinations")
  layout$path <- c("folder", "folder/file.csv")
  expect_error(export_results(f$run, output, layout = layout), "file/directory")
})

test_that("CLI accepts a free layout while preserving its original positional interface", {
  f <- delivery_fixture()
  on.exit(unlink(f$root, recursive = TRUE))
  layout <- data.frame(source_run_id = "primary", source_path = f$native_paths[[1]],
                       path = "shared topic/all genes.csv")
  layout_file <- file.path(f$root, "layout.tsv")
  utils::write.table(layout, layout_file, sep = "\t", row.names = FALSE, quote = TRUE)
  output <- file.path(f$root, "shared results")
  script <- normalizePath(testthat::test_path("..", "..", "tools", "export_results.R"))
  result <- system2(file.path(R.home("bin"), "Rscript"),
                    shQuote(c(script, f$run, output, "--layout", layout_file)), stdout = TRUE, stderr = TRUE)
  expect_null(attr(result, "status"))
  expect_true(file.exists(file.path(output, layout$path)))
})
