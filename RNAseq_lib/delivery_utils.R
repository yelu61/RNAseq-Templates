# Export saved analysis artifacts as a portable, module-oriented delivery.
# This deliberately does not execute configuration files or recompute analyses.

.delivery_stages <- c("input", "qc", "model", "thresholds", "deg_plots", "ora",
                      "gsea", "gsva", "single_genes", "overlap", "tf", "tme", "report", "finalize")

.delivery_is_link <- function(path) {
  target <- Sys.readlink(path)
  !is.na(target) && nzchar(target)
}

.delivery_files <- function(path) {
  if (.delivery_is_link(path)) stop("Symbolic links are not allowed in delivery sources: ", path)
  if (!dir.exists(path)) return(if (file.exists(path)) path else character())
  entries <- list.files(path, full.names = TRUE, all.files = TRUE, no.. = TRUE)
  unlist(lapply(entries, .delivery_files), use.names = FALSE)
}

.delivery_check_status <- function(run_dir, derivative = FALSE) {
  path <- file.path(run_dir, "workflow_status.csv")
  if (!file.exists(path)) stop("Missing workflow_status.csv; a completed General workflow is required.")
  .delivery_files(path)
  status <- utils::read.csv(path, stringsAsFactors = FALSE, check.names = FALSE, colClasses = "character")
  if (!all(c("stage", "status", "reason") %in% names(status)) ||
      anyNA(status$stage) || anyDuplicated(status$stage) ||
      !all(.delivery_stages %in% status$stage)) {
    stop("workflow_status.csv is missing required stages or has invalid columns/duplicate stages.")
  }
  acceptable <- c("completed", "empty", "not_applicable", "disabled")
  if (derivative) acceptable <- c(acceptable, "reused")
  if (anyNA(status$status) || any(!status$status %in% acceptable) ||
      status$status[status$stage == "finalize"] != "completed") {
    stop("Cannot export an incomplete or failed workflow: ",
         paste(status$stage[is.na(status$status) | !status$status %in% acceptable], collapse = ", "))
  }
  ora_status_files <- file.path(run_dir, "2-GSEA", c("ORA_collection_status.csv", "ORA_job_status.csv"))
  available_ora_status <- ora_status_files[file.exists(ora_status_files)]
  if (status$status[status$stage == "ora"] %in% c("completed", "empty") && !length(available_ora_status)) {
    stop("Missing ORA status table for an executed ORA stage.")
  }
  for (jobs_file in available_ora_status) {
    .delivery_files(jobs_file)
    jobs <- utils::read.csv(jobs_file, stringsAsFactors = FALSE, check.names = FALSE)
    if (!"status" %in% names(jobs) || anyNA(jobs$status) || any(!jobs$status %in% setdiff(acceptable, "reused"))) {
      stop("Cannot export incomplete or failed ORA jobs.")
    }
  }
  collection_mode <- file.exists(file.path(run_dir, "2-GSEA", "ORA_collection_status.csv")) ||
    !is.null(.delivery_config_value(run_dir, "ENRICHMENT_COLLECTIONS"))
  gsea_status_file <- file.path(run_dir, "2-GSEA", "GSEA_collection_status.csv")
  if (collection_mode && status$status[status$stage == "gsea"] %in% c("completed", "empty") && !file.exists(gsea_status_file)) {
    stop("Missing GSEA_collection_status.csv for a collection-mode GSEA stage.")
  }
  if (file.exists(gsea_status_file)) {
    .delivery_files(gsea_status_file)
    jobs <- utils::read.csv(gsea_status_file, stringsAsFactors = FALSE, check.names = FALSE)
    if (!"status" %in% names(jobs) || anyNA(jobs$status) || any(!jobs$status %in% setdiff(acceptable, "reused"))) {
      stop("Cannot export incomplete or failed GSEA collection jobs.")
    }
  }
  status
}

.delivery_config_value <- function(run_dir, name) {
  path <- file.path(run_dir, "0-Config", "analysis_config_used.R")
  if (!file.exists(path)) return(NULL)
  .delivery_files(path)
  # The saved snapshot uses dput; accept literal constructors only, never source().
  literal <- function(x) {
    if (is.atomic(x) || is.null(x)) return(TRUE)
    if (is.name(x)) return(as.character(x) %in% c("NA", "NA_integer_", "NA_real_", "NA_character_", "TRUE", "FALSE", "NULL"))
    is.call(x) && as.character(x[[1]]) %in% c("structure", "list", "data.frame", "c", "-", ":") &&
      all(vapply(as.list(x)[-1], literal, logical(1)))
  }
  expressions <- tryCatch(parse(path), error = function(e) expression())
  for (x in expressions) {
    if (is.call(x) && identical(x[[1]], as.name("<-")) &&
        identical(x[[2]], as.name(name)) && literal(x[[3]])) {
      return(tryCatch(eval(x[[3]], envir = baseenv()), error = function(e) NULL))
    }
  }
  NULL
}

.delivery_mapping <- function(paths, thresholds, default_threshold) {
  rows <- lapply(paths, function(path) {
    parts <- strsplit(path, "/", fixed = TRUE)[[1]]
    root <- parts[[1]]
    rest <- paste(parts[-1], collapse = "/")
    name <- basename(path)
    ext <- tolower(tools::file_ext(path))
    kind <- if (ext %in% c("pdf", "svg", "png", "jpg", "jpeg", "tif", "tiff")) "figures" else "tables"
    threshold <- ""
    module <- "09_other"
    if (root %in% c("1-DEG", "1-DEG_Timepoint")) {
      module <- "02_degs"
      if (name %in% c("vsd_matrix.csv", "vsd_feature_matrix.csv", "feature_annotation.csv",
                      "colData.csv", "Duplicated_gene_symbols.csv", "Duplicated_feature_ids.csv")) module <- "01_qc"
    } else if (root == "2-GSEA") {
      module <- if (grepl("ORA|CompareCluster", path, ignore.case = TRUE)) "03_ORA" else "04_GSEA"
      if (grepl("^(GSVA|TF_)", name)) module <- "05_custom_genes"
    } else if (root == "3-Visualization") {
      module <- "01_qc"
      if (grepl("(DEG|Volcano|Overlap|overlap)", rest)) module <- "02_degs"
      if (grepl("Reversal|reversal", rest, ignore.case = TRUE)) module <- "02_degs"
      if (grepl("GSEA", rest)) module <- "04_GSEA"
      if (grepl("ORA|CompareCluster|ThemeEnrichment", rest)) module <- "03_ORA"
      if (grepl("GSVA|SingleGene|CustomGeneSets|key_genes|^TF_", rest)) module <- "05_custom_genes"
    } else if (grepl("^[0-9]+-TME$", root)) {
      module <- "06_TME"
    } else if (grepl("^[0-9]+-TimeCourse$", root)) {
      module <- "07_timecourse"
    } else if (grepl("^[0-9]+-WGCNA$", root)) {
      module <- "08_WGCNA"
    }
    stage <- switch(module, "01_qc" = "qc", "02_degs" = "thresholds", "03_ORA" = "ora",
                    "04_GSEA" = "gsea", "05_custom_genes" = "single_genes", "06_TME" = "tme",
                    "07_timecourse" = "timecourse", "08_WGCNA" = "wgcna", "other")
    if (startsWith(path, "1-DEG/all_genes/") || path == "1-DEG/interaction_LRT.csv") stage <- "model"
    if (root == "3-Visualization" && (module == "02_degs" || grepl("Heatmap_top[0-9]+_variable", name))) stage <- "deg_plots"
    if (grepl("[Oo]verlap", rest)) stage <- "overlap"
    if (grepl("Reversal|reversal", rest, ignore.case = TRUE)) stage <- "overlap"
    if (grepl("GSVA", rest)) stage <- "gsva"
    if (grepl("^TF_", name)) stage <- "tf"
    if (root == "1-DEG" && length(parts) > 4 && parts[[2]] == "reversal" && parts[[4]] %in% thresholds) {
      threshold <- parts[[4]]
      rest <- paste(c("reversal", parts[[3]], parts[-c(1, 2, 3, 4)]), collapse = "/")
    } else if (root == "1-DEG" && length(parts) > 3 && parts[[2]] == "reversal_dpm") {
      rest <- paste(c("reversal_dpm", parts[-c(1, 2)]), collapse = "/")
    } else if (root == "1-DEG" && length(parts) > 3 && parts[[2]] == "marked" && parts[[3]] %in% thresholds) {
      threshold <- parts[[3]]
      rest <- paste(c("marked", parts[-c(1, 2, 3)]), collapse = "/")
    } else if (length(parts) > 2 && parts[[2]] %in% thresholds) {
      threshold <- parts[[2]]
      # Remove the shared plot category; retain Overlap to avoid basename collisions.
      rest <- paste(parts[-c(1, 2)], collapse = "/")
      if (root == "3-Visualization") rest <- sub("^(DEG|ORA)/", "", rest)
    } else if (root == "3-Visualization" && grepl("^Volcano_", name)) {
      matches <- thresholds[vapply(thresholds, function(t) endsWith(name, paste0("_", t, ".", ext)), logical(1))]
      if (length(matches)) threshold <- matches[[which.max(nchar(matches))]]
    }
    if (!nzchar(threshold) && module %in% c("02_degs", "03_ORA") &&
        grepl("Heatmap_topDEG|DEG_.*overlap|Theme_dotheatmap_.*ORA|CompareCluster", name)) {
      threshold <- default_threshold
    }
    destination <- paste(c(module, kind, if (nzchar(threshold)) threshold, rest), collapse = "/")
    data.frame(source_path = path, path = destination, module = module, kind = kind,
               threshold = threshold, stage = stage, stringsAsFactors = FALSE)
  })
  do.call(rbind, rows)
}

.delivery_escape <- function(x) {
  x <- gsub("&", "&amp;", x, fixed = TRUE)
  x <- gsub("<", "&lt;", x, fixed = TRUE)
  x <- gsub(">", "&gt;", x, fixed = TRUE)
  gsub('"', "&quot;", x, fixed = TRUE)
}

.delivery_index <- function(manifest, status, run_id, output, project_notes = FALSE) {
  link <- function(path) paste(vapply(strsplit(path, "/", fixed = TRUE)[[1]], utils::URLencode,
                                     character(1), reserved = TRUE), collapse = "/")
  labels <- c("00_report" = "Run summary and provenance", "01_qc" = "Sample QC",
              "02_degs" = "Differential expression", "03_ORA" = "ORA enrichment",
              "04_GSEA" = "Rank-based GSEA", "05_custom_genes" = "Custom genes and gene sets",
              "06_TME" = "Tumor microenvironment", "07_timecourse" = "Time course",
              "08_WGCNA" = "WGCNA", "09_other" = "Additional native results")
  html <- c('<!doctype html><html lang="en"><meta charset="utf-8">',
            '<meta name="viewport" content="width=device-width,initial-scale=1">',
            '<title>RNA-seq results</title><style>body{font:16px system-ui;max-width:1100px;margin:3rem auto;padding:0 1rem;color:#23313d}a{color:#126582}li{margin:.4rem 0;overflow-wrap:anywhere}table{border-collapse:collapse;width:100%}td,th{padding:.4rem;text-align:left;border-bottom:1px solid #dbe3e8}summary{cursor:pointer}img{max-width:100%;max-height:500px}nav{display:flex;gap:1rem;flex-wrap:wrap}</style>',
            paste0('<h1>RNA-seq results</h1><p>Source run: ', .delivery_escape(run_id), '</p>'),
            '<p>This folder contains saved tables and figures. Empty and inapplicable analyses are recorded below. Workflow completion is an execution check; scientific interpretation still requires review.</p>',
            '<p><a href="MANIFEST.tsv">Artifact inventory and checksums</a></p>',
            if (project_notes) '<p><a href="README.md">Existing project notes</a> (preserved from the destination folder)</p>',
            '<nav>')
  for (module in sort(unique(manifest$module))) {
    html <- c(html, paste0('<a href="#', module, '">', labels[[module]], '</a>'))
  }
  html <- c(html, '</nav><h2>Execution status</h2><table><tr><th>Stage</th><th>Status</th><th>Reason</th></tr>')
  for (i in seq_len(nrow(status))) {
    html <- c(html, paste0('<tr>', paste0('<td>', .delivery_escape(as.character(status[i, c("stage", "status", "reason")])), '</td>', collapse = ''), '</tr>'))
  }
  html <- c(html, '</table>')
  for (module in sort(unique(manifest$module))) {
    html <- c(html, paste0('<section id="', module, '"><h2>', labels[[module]], '</h2>'))
    subset <- manifest[manifest$module == module, , drop = FALSE]
    for (folder in unique(dirname(subset$path))) {
      html <- c(html, paste0('<h3>', .delivery_escape(sub(paste0('^', module, '/'), '', folder)), '</h3><ul>'))
      for (path in subset$path[dirname(subset$path) == folder]) {
        href <- .delivery_escape(link(path))
        html <- c(html, paste0('<li><a href="', href, '">', .delivery_escape(basename(path)), '</a>'))
        if (tolower(tools::file_ext(path)) %in% c("png", "jpg", "jpeg")) {
          html <- c(html, paste0('<details><summary>Preview</summary><img loading="lazy" src="', href, '" alt="', .delivery_escape(basename(path)), '"></details>'))
        }
        html <- c(html, '</li>')
      }
      html <- c(html, '</ul>')
    }
    html <- c(html, '</section>')
  }
  writeLines(c(html, '</html>'), output, useBytes = TRUE)
}

.delivery_inventory <- function(run_dir, thresholds = character(), default = "legacy_default",
                                provenance_folder = "00_report/provenance") {
  roots <- list.files(run_dir, pattern = "^[1-9][0-9]*-", full.names = TRUE)
  files <- unlist(lapply(roots, .delivery_files), use.names = FALSE)
  files <- files[tolower(tools::file_ext(files)) %in% c("csv", "tsv", "xlsx", "xls", "pdf", "svg", "png", "jpg", "jpeg", "tif", "tiff", "txt")]
  paths <- substring(files, nchar(run_dir) + 2L)
  grid <- .delivery_config_value(run_dir, "THRESHOLD_GRID")
  if (is.data.frame(grid) && "name" %in% names(grid)) thresholds <- union(thresholds, as.character(grid$name))
  deg_paths <- paths[startsWith(paths, "1-DEG/") & grepl("/DEG_results_", paths)]
  thresholds <- unique(c(thresholds, vapply(strsplit(deg_paths, "/", fixed = TRUE), function(x) if (length(x) > 2) x[[2]] else "", character(1))))
  thresholds <- thresholds[!is.na(thresholds) & nzchar(thresholds)]
  snapshot_default <- .delivery_config_value(run_dir, "DEFAULT_THRESHOLD")
  if (is.character(snapshot_default) && length(snapshot_default) == 1 && !is.na(snapshot_default)) default <- snapshot_default
  mapped <- if (length(paths)) .delivery_mapping(paths, thresholds, default) else
    data.frame(source_path = character(), path = character(), module = character(), kind = character(), threshold = character(), stage = character())
  provenance <- c("workflow_status.csv", "workflow_jobs.csv", "run_manifest.csv", "run_inputs.csv", "run_runtime.csv",
                  "sessionInfo.txt", "Analysis_summary.txt", "report_validation.csv", "report_review_checklist.csv",
                  "report_coverage_manifest.csv", "0-Config/analysis_config_used.R", "0-Config/sample_metadata_used.csv",
    "0-Config/design_matrix.csv", "0-Config/reduced_design_matrix.csv", "0-Config/contrast_weights.csv",
    "0-Config/upstream_handoff.json", "0-Config/locked_execution.json")
  provenance <- provenance[file.exists(file.path(run_dir, provenance))]
  invisible(lapply(file.path(run_dir, provenance), .delivery_files))
  mapped <- rbind(mapped, data.frame(source_path = provenance,
                     path = paste0(provenance_folder, "/", basename(provenance)),
                     module = "00_report", kind = "provenance", threshold = "", stage = "provenance", stringsAsFactors = FALSE))
  if (anyDuplicated(mapped$path)) stop("Delivery mapping has duplicate destinations; refusing to lose artifacts.")
  if (any(grepl("(^|/)\\.\\.(/|$)", mapped$path))) stop("Invalid relative delivery path.")
  mapped <- mapped[order(mapped$path), , drop = FALSE]
  source_files <- file.path(run_dir, mapped$source_path)
  manifest_path <- file.path(run_dir, "run_manifest.csv")
  run_manifest <- if (file.exists(manifest_path)) utils::read.csv(manifest_path, stringsAsFactors = FALSE) else data.frame()
  mapped$source_run_id <- if (nrow(run_manifest) && "run_id" %in% names(run_manifest)) as.character(run_manifest$run_id[[1]]) else basename(run_dir)
  mapped$backend_revision <- if (nrow(run_manifest) && "backend_revision" %in% names(run_manifest)) as.character(run_manifest$backend_revision[[1]]) else NA_character_
  mapped$bytes <- file.info(source_files)$size
  mapped$md5 <- unname(tools::md5sum(source_files))
  mapped$parent_run_id <- ""
  mapped$parent_state_md5 <- ""
  mapped$source_root <- run_dir
  list(artifacts = mapped, thresholds = thresholds, default = default)
}

# Public, read-only inventory shared by notebook, CLI and delivery adapters.
# Derivatives replace their recomputed stages, including stages with no outputs.
describe_results <- function(run_dir, derivative_dir = NULL) {
  if (.delivery_is_link(run_dir)) stop("Source run cannot be a symbolic link.")
  run_dir <- normalizePath(path.expand(run_dir), mustWork = TRUE)
  if (!dir.exists(run_dir)) stop("run_dir must be a directory.")
  status <- .delivery_check_status(run_dir)
  inventory <- .delivery_inventory(run_dir)
  mapped <- inventory$artifacts
  source_dirs <- run_dir
  title <- basename(run_dir)
  if (!is.null(derivative_dir)) {
    if (.delivery_is_link(derivative_dir)) stop("Derivative cannot be a symbolic link.")
    derivative_dir <- normalizePath(path.expand(derivative_dir), mustWork = TRUE)
    status <- .delivery_check_status(derivative_dir, derivative = TRUE)
    lineage_file <- file.path(derivative_dir, "derivative_manifest.csv")
    if (!file.exists(lineage_file)) stop("Missing derivative_manifest.csv.")
    .delivery_files(lineage_file)
    lineage <- utils::read.csv(lineage_file, stringsAsFactors = FALSE)
    state_file <- file.path(run_dir, "workflow_state.rds")
    if (nrow(lineage) != 1L ||
        !all(c("parent_run_id", "parent_state_md5", "status", "stages", "thresholds") %in% names(lineage)) ||
        !identical(lineage$status[[1]], "completed") ||
        !identical(lineage$parent_run_id[[1]], basename(run_dir)) ||
        !file.exists(state_file) || .delivery_is_link(state_file) ||
        !identical(lineage$parent_state_md5[[1]], unname(tools::md5sum(state_file)[[1]]))) {
      stop("Derivative lineage is incomplete or does not match the parent run state.")
    }
    stages <- trimws(strsplit(as.character(lineage$stages[[1]]), ",", fixed = TRUE)[[1]])
    if (!length(stages) || anyNA(stages) || any(!stages %in% .delivery_stages) ||
        any(status$status[match(stages, status$stage)] == "reused")) {
      stop("Derivative stages must identify the stages actually recomputed.")
    }
    derivative <- .delivery_inventory(derivative_dir, inventory$thresholds, inventory$default,
                                      "00_report/derivative_provenance")$artifacts
    derivative$parent_run_id <- lineage$parent_run_id[[1]]
    derivative$parent_state_md5 <- lineage$parent_state_md5[[1]]
    # Remove old stage outputs even when the new calculation yields no figure.
    # Path-only overlay would silently retain stale nonempty plots or removed tiers.
    mapped <- rbind(mapped[!mapped$stage %in% stages & !mapped$path %in% derivative$path, , drop = FALSE], derivative)
    source_dirs <- c(source_dirs, derivative_dir)
    title <- paste(basename(run_dir), "+", basename(derivative_dir))
  }
  if (!any(mapped$kind %in% c("tables", "figures"))) stop("No saved analysis tables or figures to export.")
  list(backend = "rnaseq-templates", status = status, artifacts = mapped,
       source_dirs = source_dirs, title = title,
       scientific_readiness = "not_assessed")
}

.delivery_layout <- function(mapped, layout) {
  if (is.null(layout)) return(mapped)
  required <- c("source_run_id", "source_path", "path")
  if (!is.data.frame(layout) || !all(required %in% names(layout))) {
    stop("layout must be a data.frame with source_run_id, source_path and path.")
  }
  layout <- layout[, required, drop = FALSE]
  if (anyNA(layout) || any(!nzchar(as.matrix(layout)))) stop("Layout fields must not be missing or empty.")
  key <- function(x) paste(x$source_run_id, x$source_path, sep = "\n")
  if (anyDuplicated(key(layout))) stop("Layout has duplicate source identities.")
  index <- match(key(layout), key(mapped))
  if (anyNA(index)) stop("Layout source is absent from the effective run/derivative inventory.")
  # Provenance and navigation retain stable locations; presentation files may
  # use any safe project-chosen name, without figure or panel numbering.
  if (any(mapped$kind[index] == "provenance")) stop("Layout cannot relocate provenance files.")
  parts <- strsplit(as.character(layout$path), "/", fixed = TRUE)
  unsafe <- vapply(parts, function(x) any(!nzchar(x) | x %in% c(".", "..")), logical(1))
  if (any(unsafe) || any(endsWith(layout$path, "/")) || any(grepl("^[~/]|^[A-Za-z]:|[\\\\\t\r\n]", layout$path)) ||
      any(grepl("(^|/)(MANIFEST.tsv|README.html|README.md)$", layout$path))) {
    stop("Layout destinations must be safe relative file paths, excluding reserved index names.")
  }
  mapped$path[index] <- as.character(layout$path)
  folded <- tolower(mapped$path)
  if (anyDuplicated(folded)) stop("Layout has duplicate destinations (including case-only collisions).")
  for (path in folded) {
    if (any(startsWith(folded, paste0(path, "/")))) stop("Layout has file/directory collisions.")
  }
  mapped
}

# A populated destination is never overwritten, except a lone README.md is
# preserved during first export. Current-selection updates/rollback belong to
# the generic project manager, which reads registered immutable artifacts.
export_results <- function(run_dir, output_dir, derivative_dir = NULL, layout = NULL) {
  description <- describe_results(run_dir, derivative_dir)
  mapped <- .delivery_layout(description$artifacts, layout)
  status <- description$status
  source_dirs <- description$source_dirs
  title <- description$title
  output_dir <- path.expand(output_dir)
  parent <- normalizePath(dirname(output_dir), mustWork = TRUE)
  output_dir <- file.path(parent, basename(output_dir))
  if (.delivery_is_link(output_dir)) stop("Delivery destination cannot be a symbolic link.")
  for (source in source_dirs) {
    if (output_dir == source || startsWith(output_dir, paste0(source, "/")) ||
        startsWith(source, paste0(output_dir, "/"))) stop("Delivery and source run must be separate directories.")
  }
  entries <- if (dir.exists(output_dir)) list.files(output_dir, all.files = TRUE, no.. = TRUE) else character()
  notes <- file.path(output_dir, "README.md")
  keep_notes <- identical(entries, "README.md") && !dir.exists(notes) && !.delivery_is_link(notes)
  if (file.exists(output_dir) && (!dir.exists(output_dir) || (length(entries) && !keep_notes))) {
    stop("Refusing to overwrite a populated delivery destination: ", output_dir)
  }
  notes_md5 <- if (keep_notes) unname(tools::md5sum(notes)) else NULL
  mapped <- mapped[order(mapped$path), , drop = FALSE]
  source_files <- file.path(mapped$source_root, mapped$source_path)
  mapped$source_root <- NULL
  staging <- tempfile(".rnaseq-delivery-", tmpdir = parent)
  dir.create(staging)
  on.exit(unlink(staging, recursive = TRUE), add = TRUE)
  if (keep_notes) {
    copied_notes <- file.path(staging, "README.md")
    if (!file.copy(notes, copied_notes, copy.mode = FALSE) ||
        !identical(unname(tools::md5sum(copied_notes)), notes_md5)) stop("Could not preserve existing README.md.")
  }
  for (i in seq_len(nrow(mapped))) {
    destination <- file.path(staging, mapped$path[[i]])
    dir.create(dirname(destination), recursive = TRUE, showWarnings = FALSE)
    if (!file.copy(source_files[[i]], destination, copy.mode = FALSE)) stop("Failed to copy: ", source_files[[i]])
  }
  copied <- unname(tools::md5sum(file.path(staging, mapped$path)))
  if (anyNA(copied) || !identical(copied, mapped$md5)) stop("Delivery checksum verification failed.")
  utils::write.table(mapped, file.path(staging, "MANIFEST.tsv"), sep = "\t", quote = TRUE, row.names = FALSE, na = "")
  .delivery_index(mapped, status, title, file.path(staging, "README.html"), project_notes = keep_notes)
  backup <- NULL
  if (dir.exists(output_dir)) {
    if (!identical(list.files(output_dir, all.files = TRUE, no.. = TRUE), entries) ||
        (keep_notes && !identical(unname(tools::md5sum(notes)), notes_md5))) {
      stop("Delivery destination changed during export; existing files were preserved.")
    }
    backup <- tempfile(".rnaseq-delivery-backup-", tmpdir = parent)
    if (!file.rename(output_dir, backup)) stop("Could not stage existing delivery directory.")
  }
  if (!file.rename(staging, output_dir)) {
    if (!is.null(backup)) file.rename(backup, output_dir)
    stop("Could not finalize delivery directory.")
  }
  if (!is.null(backup)) unlink(backup, recursive = TRUE)
  invisible(mapped)
}
