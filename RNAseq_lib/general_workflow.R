# One stateful General workflow, shared by notebook cells and the CLI.
general_stages <- function() c("input", "qc", "model", "thresholds", "deg_plots",
  "ora", "gsea", "gsva", "single_genes", "overlap", "tf", "tme", "report", "finalize")

.general_source <- function(file, local = parent.frame(), ...) {
  if (isTRUE(local)) local <- parent.frame()
  base::source(file, local = local, ...)
}

.general_validate_thresholds <- function(e) {
  grid <- e$THRESHOLD_GRID
  if (!is.data.frame(grid) || !nrow(grid) ||
      !all(c("name", "p_cutoff", "log2fc") %in% names(grid)) || anyNA(grid$name) ||
      anyDuplicated(grid$name) || any(!grepl("^[A-Za-z0-9][A-Za-z0-9_.-]*$", grid$name))) {
    stop("THRESHOLD_GRID requires unique, path-safe names and p_cutoff/log2fc columns.")
  }
  if (!e$DEFAULT_THRESHOLD %in% grid$name) stop("DEFAULT_THRESHOLD is absent from THRESHOLD_GRID.")
  if (any(!is.finite(grid$p_cutoff) | grid$p_cutoff <= 0 | grid$p_cutoff > 1 |
          !is.finite(grid$log2fc) | grid$log2fc < 0)) stop("Invalid threshold cutoffs.")
  if (!e$DEG_PVALUE_COLUMN %in% c("padj", "pvalue") ||
      ("p_column" %in% names(grid) && any(!is.na(grid$p_column) & !grid$p_column %in% c("padj", "pvalue")))) {
    stop("Threshold P columns must be padj or pvalue.")
  }
  if (length(e$DESEQ_ALPHA) != 1L || !is.finite(e$DESEQ_ALPHA) || e$DESEQ_ALPHA <= 0 || e$DESEQ_ALPHA > 1) {
    stop("DESEQ_ALPHA must be a fixed value in (0, 1].")
  }
}

.general_write_status <- function(workflow) {
  write.csv(workflow$status, file.path(workflow$run_dir, "workflow_status.csv"), row.names = FALSE)
  write.csv(workflow$data$jobs, file.path(workflow$run_dir, "workflow_jobs.csv"), row.names = FALSE)
}

.general_save_state <- function(workflow) {
  # OrgDb wraps a live SQLite connection and cannot be serialized safely.
  # Reopen it from the verified installed annotation package at the next stage.
  e <- workflow$data
  org <- e$org_db
  if (!is.null(org)) {
    dbfile <- AnnotationDbi::dbfile(org)
    checksum <- unname(tools::md5sum(dbfile))
    if (dbfile %in% names(workflow$source_md5) && workflow$source_md5[[dbfile]] != checksum) {
      stop("Annotation database changed during this workflow.")
    }
    workflow$source_md5[dbfile] <- checksum
    rm("org_db", envir = e)
    on.exit(e$org_db <- org, add = TRUE)
  }
  temporary <- tempfile(".workflow-state-", tmpdir = workflow$run_dir)
  on.exit(unlink(temporary), add = TRUE)
  saveRDS(workflow, temporary)
  if (!file.rename(temporary, file.path(workflow$run_dir, "workflow_state.rds"))) stop("Cannot atomically save workflow checkpoint.")
}

record_general_job <- function(module, comparison = "", threshold = "", artifact = "",
                               status = "completed", reason = "", collection = "", direction = "") {
  env <- parent.frame()
  env$jobs <- rbind(env$jobs, data.frame(module, comparison, threshold, collection,
    direction, artifact, status, reason, stringsAsFactors = FALSE))
  invisible(status)
}

.general_snapshot <- function(workflow) {
  e <- workflow$data
  values <- mget(e$config_objects, envir = e, ifnotfound = list(NULL), inherits = FALSE)
  lines <- c("# Effective configuration; shared notebook/CLI workflow.",
    unlist(Map(function(name, value) c(paste0(name, " <- "), capture.output(dput(value))),
               names(values), values)))
  dir.create(file.path(workflow$run_dir, "0-Config"), showWarnings = FALSE)
  writeLines(lines, file.path(workflow$run_dir, "0-Config", "analysis_config_used.R"))
  if (!is.null(e$HANDOFF_FILE)) {
    receipt <- file.path(workflow$run_dir, "0-Config", "upstream_handoff.json")
    if (!file.exists(receipt) && !file.copy(e$HANDOFF_FILE, receipt, overwrite = FALSE)) {
      stop("Cannot record upstream handoff.")
    }
    if (!identical(unname(tools::md5sum(receipt)), unname(tools::md5sum(e$HANDOFF_FILE)))) {
      stop("Recorded upstream handoff has changed.")
    }
  }
}

.general_check_interaction <- function(e) {
  if (!is.logical(e$RUN_INTERACTION_LRT) || length(e$RUN_INTERACTION_LRT) != 1L ||
      is.na(e$RUN_INTERACTION_LRT)) stop("RUN_INTERACTION_LRT must be TRUE or FALSE.")
  if (is.null(e$INTERACTION_FACTOR)) {
    if (length(e$INTERACTION_CONTRASTS) || e$RUN_INTERACTION_LRT ||
        any(attr(terms(e$DESIGN_FORMULA), "order") > 1)) {
      stop("Set INTERACTION_FACTOR and explicit INTERACTION_CONTRASTS for an interaction.")
    }
    return(invisible(NULL))
  }
  if (is.null(e$SAMPLE_METADATA_FILE)) stop("Interaction requires a sample metadata table.")
  if (isTRUE(e$RUN_GSVA) || isTRUE(e$RUN_TME) || isTRUE(e$RUN_TF_ANALYSIS) ||
      isTRUE(e$RUN_REVERSAL) || isTRUE(e$RUN_REVERSAL_DPM) || length(e$KEY_GENES)) {
    stop("Interaction supports count contrasts, ORA and GSEA. Disable GSVA, TME, TF, reversal and set KEY_GENES <- character().")
  }
}

.general_bind_handoff <- function(e, run_dir, lib_dir, default_input) {
  if (is.null(e$HANDOFF_FILE)) return(invisible(NULL))
  path <- e$HANDOFF_FILE
  if (!is.character(path) || length(path) != 1L || is.na(path) || !nzchar(path)) {
    stop("HANDOFF_FILE must point to one manifest.json.")
  }
  path <- path.expand(path)
  if (!grepl("^(/|[A-Za-z]:)", path)) {
    # The fresh run directory need not exist yet.
    base <- run_dir
    while (startsWith(path, "../")) {
      base <- dirname(base)
      path <- substring(path, 4L)
    }
    path <- file.path(base, path)
  }
  validator <- file.path(dirname(lib_dir), "tools", "bulk_handoff.py")
  python <- Sys.which("python3")
  if (!nzchar(python) || !file.exists(validator)) stop("HANDOFF_FILE requires python3 and tools/bulk_handoff.py.")
  errors <- tempfile()
  on.exit(unlink(errors), add = TRUE)
  output <- suppressWarnings(system2(python, c("-I", shQuote(validator), "--manifest", shQuote(path)),
                                      stdout = TRUE, stderr = errors))
  if (!is.null(attr(output, "status"))) {
    stop("Invalid bulk handoff. ", paste(readLines(errors, warn = FALSE), collapse = "\n"))
  }
  info <- jsonlite::fromJSON(paste(output, collapse = "\n"))
  path <- normalizePath(path, mustWork = TRUE)
  if (!identical(info$species, e$SPECIES)) stop("HANDOFF_FILE species conflicts with SPECIES.")
  if (length(info$qc_warnings)) warning("Review upstream QC warnings for ", paste(info$qc_warnings, collapse = ", "))
  files <- setNames(file.path(dirname(path), names(info$files)), names(info$files))
  mappings <- c(INPUT_FILE = "counts.tsv", SAMPLE_METADATA_FILE = "samples.tsv",
                FEATURE_ANNOTATION_FILE = "features.tsv")
  for (key in names(mappings)) {
    supplied <- e[[key]]
    resolved <- files[[mappings[[key]]]]
    if (!is.null(supplied) && !identical(supplied, resolved) &&
        !(key == "INPUT_FILE" && identical(supplied, default_input))) {
      stop("HANDOFF_FILE conflicts with ", key, ". Use one source of inputs.")
    }
    e[[key]] <- resolved
  }
  if (!is.null(e$COUNT_COLS) && !identical(e$COUNT_COLS, info$samples)) stop("COUNT_COLS conflicts with HANDOFF_FILE.")
  e$HANDOFF_FILE <- path
  e$handoff_validator <- validator
  e$handoff_inputs <- c(upstream_handoff = path, files[setdiff(names(files), unname(mappings[1:2]))])
  e$handoff_info <- info
  e$INPUT_FORMAT <- "tsv"
  e$SAMPLE_ID_COLUMN <- "sample"
  e$COUNT_COLS <- info$samples
  e$FEATURE_ID_COL <- e$GENE_NAME_COL <- "feature_id"
  e$FEATURE_ID_TYPE <- info$feature_id_type
  e$FEATURE_SYMBOL_COL <- "gene_symbol"
  e$FEATURE_ENTREZ_COL <- e$BIOTYPE_COL <- NULL
  e$TME_GENE_ID_COLUMN <- "feature_id"
  e$TME_GENE_LENGTH_COLUMN <- "Length"
  e$TME_GENE_LENGTH_UNIT <- "bp"
  message("Validated ", info$schema, " run ", info$run_id, " (", info$genes, " features, ",
          length(info$samples), " samples).")
}

create_general_workflow <- function(config_file, run_dir, lib_dir = Sys.getenv("RNASEQ_LIB_DIR")) {
  config_file <- normalizePath(path.expand(config_file), mustWork = TRUE)
  lib_dir <- normalizePath(path.expand(lib_dir), mustWork = TRUE)
  run_dir <- normalizePath(path.expand(run_dir), mustWork = FALSE)
  bootstrap <- new.env(parent = globalenv())
  sys.source(file.path(lib_dir, "run_utils.R"), envir = bootstrap)
  bootstrap$assert_fresh_run_dir(run_dir)
  if (file.exists(file.path(run_dir, "workflow_status.csv"))) stop("Refusing to reuse a workflow run.")
  wf <- new.env(parent = emptyenv())
  wf$run_dir <- run_dir
  wf$config_path <- config_file
  wf$lib_dir <- lib_dir
  e <- new.env(parent = globalenv())
  e$source <- .general_source
  # Defaults and overrides are isolated from other notebooks/runs in this R session.
  sys.source(file.path(dirname(lib_dir), "templates", "General", "config.R"), envir = e)
  default_input <- e$INPUT_FILE
  sys.source(config_file, envir = e)
  e$config_objects <- setdiff(ls(e, all.names = TRUE), c("source", "config_objects", "default_threshold_config", "default_row_p_col", "bad_col"))
  defaults <- list(RUN_ORA = TRUE, RUN_GSEA = TRUE, RUN_GSVA = TRUE, RUN_KEGG = TRUE,
    GO_REFERENCE = NULL, KEGG_REFERENCE = NULL, ENRICHMENT_COLLECTIONS = NULL,
    ORA_UNIVERSE_MODE = "eligible_tested",
    FEATURE_ID_COL = NULL, FEATURE_ID_TYPE = "symbol", FEATURE_SYMBOL_COL = NULL, FEATURE_ENTREZ_COL = NULL,
    FEATURE_ANNOTATION_FILE = NULL,
    GROUP_COLORS = NULL, DESEQ_ALPHA = 0.1, ANALYSIS_SEED = 123L,
    TF_P_CUTOFF = 0.05, TF_ACTIVITY_DIFF_CUTOFF = 1.0,
    RUN_REVERSAL = FALSE, REVERSAL_ANALYSES = list(), REVERSAL_NORMALIZATION_MARGIN = NULL,
    RUN_REVERSAL_DPM = FALSE, REVERSAL_DPM_PADJ_CUTOFF = 0.05,
    SAMPLE_METADATA_FILE = NULL, SAMPLE_ID_COLUMN = "sample",
    TME_ALLOW_INTERVAL_LENGTH = FALSE)
  for (name in names(defaults)) if (!exists(name, e, inherits = FALSE)) e[[name]] <- defaults[[name]]
  .general_bind_handoff(e, run_dir, lib_dir, default_input)
  .general_check_interaction(e)
  if (is.null(e$FEATURE_ID_COL)) e$FEATURE_ID_COL <- e$GENE_NAME_COL
  e$FEATURE_ID_TYPE <- match.arg(e$FEATURE_ID_TYPE, c("symbol", "ensembl", "entrez", "other"))
  e$GENE_NAME_COL <- e$FEATURE_ID_COL
  e$config_objects <- unique(c(e$config_objects, names(defaults)))
  if (exists("TF_LFC_CUTOFF", e, inherits = FALSE)) {
    warning("TF_LFC_CUTOFF is deprecated: it denotes a difference in activity NES, not log2 fold change.")
    e$TF_ACTIVITY_DIFF_CUTOFF <- e$TF_LFC_CUTOFF
  }
  .general_validate_thresholds(e)
  if (!e$PAIRWISE_TEST_METHOD %in% c("t.test", "wilcox.test")) stop("Unsupported PAIRWISE_TEST_METHOD.")
  if (!e$PAIRWISE_P_ADJUST_METHOD %in% stats::p.adjust.methods) stop("Unsupported PAIRWISE_P_ADJUST_METHOD.")
  resolve_path <- function(value) {
    if (is.character(value) && length(value) == 1L && !is.na(value)) {
      if (!grepl("^(/|[A-Za-z]:)", value)) value <- file.path(run_dir, value)
      value <- normalizePath(value, mustWork = TRUE)
    }
    value
  }
  for (field in c("INPUT_FILE", "GO_REFERENCE", "KEGG_REFERENCE", "SAMPLE_METADATA_FILE", "FEATURE_ANNOTATION_FILE")) {
    value <- e[[field]]
    if (is.list(value) && !is.data.frame(value)) value <- lapply(value, resolve_path) else value <- resolve_path(value)
    e[[field]] <- value
  }
  if (!is.null(e$ENRICHMENT_COLLECTIONS)) {
    e$ENRICHMENT_COLLECTIONS <- lapply(e$ENRICHMENT_COLLECTIONS, function(item) {
      if (!is.list(item)) return(item)
      if (!is.null(item$reference) && is.character(item$reference) && length(item$reference) == 1L) {
        item$reference <- resolve_path(item$reference)
      }
      item
    })
  }
  e$lib_dir <- lib_dir
  e$config_path <- config_file
  e$file_arg <- file.path(dirname(lib_dir), "templates", "General", "run_analysis.R")
  e$invocation_dir <- run_dir
  e$jobs <- data.frame(module = character(), comparison = character(), threshold = character(),
                      collection = character(), direction = character(), artifact = character(),
                      status = character(), reason = character())
  for (file in c("run_utils.R", "plot_utils.R", "io_utils.R", "data_utils.R", "deg_utils.R",
                 "enrichment_utils.R", "pathway_utils.R", "batch_utils.R", "design_utils.R", "report_utils.R")) {
    sys.source(file.path(lib_dir, file), envir = e)
  }
  if (!is.logical(e$RUN_REVERSAL) || length(e$RUN_REVERSAL) != 1L || is.na(e$RUN_REVERSAL)) {
    stop("RUN_REVERSAL must be one non-missing logical value.")
  }
  if (!is.logical(e$RUN_REVERSAL_DPM) || length(e$RUN_REVERSAL_DPM) != 1L || is.na(e$RUN_REVERSAL_DPM)) {
    stop("RUN_REVERSAL_DPM must be one non-missing logical value.")
  }
  if (!is.numeric(e$REVERSAL_DPM_PADJ_CUTOFF) || length(e$REVERSAL_DPM_PADJ_CUTOFF) != 1L ||
      !is.finite(e$REVERSAL_DPM_PADJ_CUTOFF) || e$REVERSAL_DPM_PADJ_CUTOFF <= 0 ||
      e$REVERSAL_DPM_PADJ_CUTOFF > 1) {
    stop("REVERSAL_DPM_PADJ_CUTOFF must be one finite value in (0, 1].")
  }
  e$reversal_definitions <- e$validate_reversal_analyses(e$REVERSAL_ANALYSES, e$GROUP_LEVELS)
  if (!is.null(e$REVERSAL_NORMALIZATION_MARGIN) &&
      (!is.numeric(e$REVERSAL_NORMALIZATION_MARGIN) || length(e$REVERSAL_NORMALIZATION_MARGIN) != 1L ||
       !is.finite(e$REVERSAL_NORMALIZATION_MARGIN) || e$REVERSAL_NORMALIZATION_MARGIN < 0)) {
    stop("REVERSAL_NORMALIZATION_MARGIN must be NULL or one finite non-negative value.")
  }
  e$ORA_UNIVERSE_MODE <- match.arg(e$ORA_UNIVERSE_MODE, c("eligible_tested", "fixed"))
  if (!is.null(e$ENRICHMENT_COLLECTIONS)) {
    e$ENRICHMENT_COLLECTIONS <- e$normalize_enrichment_collections(e$ENRICHMENT_COLLECTIONS)
  }
  if (!is.null(e$SAMPLE_METADATA_FILE)) {
    metadata <- e$read_sample_metadata(e$SAMPLE_METADATA_FILE, sample_id_col = e$SAMPLE_ID_COLUMN,
                                      required_columns = "condition")
    if (!all(metadata$condition %in% e$GROUP_LEVELS)) stop("GROUP_LEVELS must include every condition in SAMPLE_METADATA_FILE.")
    if (!is.null(e$HANDOFF_FILE) && "patient_id" %in% names(metadata) &&
        anyDuplicated(stats::na.omit(metadata$patient_id)) && !"patient_id" %in% all.vars(e$DESIGN_FORMULA)) {
      if (!"pair_id" %in% names(metadata) || anyNA(metadata$patient_id) || anyNA(metadata$pair_id) ||
          !identical(match(metadata$patient_id, unique(metadata$patient_id)),
                     match(metadata$pair_id, unique(metadata$pair_id)))) {
        stop("Repeated patient_id requires an explicit patient design or matching pair_id blocks.")
      }
    }
    e$SAMPLE_NAMES <- setNames(rownames(metadata), rownames(metadata))
    e$GROUPS <- setNames(metadata$condition, rownames(metadata))
    e$BATCH_VECTOR <- if ("batch" %in% names(metadata)) setNames(metadata$batch, rownames(metadata)) else NULL
    e$PAIR_ID <- if ("pair_id" %in% names(metadata)) setNames(metadata$pair_id, rownames(metadata)) else NULL
  }
  e$validate_comparisons(e$COMPARISONS, e$GROUP_LEVELS)
  e$record_general_job <- record_general_job
  th <- e$THRESHOLD_GRID[e$THRESHOLD_GRID$name == e$DEFAULT_THRESHOLD, , drop = FALSE]
  e$DEFAULT_DEG_PVALUE_COLUMN <- e$threshold_p_column(th, e$DEG_PVALUE_COLUMN)
  e$DEG_P_CUTOFF <- e$PADJ_THRESH <- th$p_cutoff
  e$DEG_LFC_CUTOFF <- e$LOG2FC_THRESH <- th$log2fc
  if (any(vapply(e$COMPARISONS, function(x) length(x) != 3 ||
                 !grepl("^[A-Za-z0-9][A-Za-z0-9_.-]*$", x[1]), logical(1)))) {
    stop("COMPARISONS require a path-safe name, treatment and control.")
  }
  if (anyDuplicated(vapply(e$COMPARISONS, `[[`, character(1), 1L))) stop("Comparison names must be unique.")
  e$comparison_pairs <- lapply(e$COMPARISONS, function(x) c(x[3], x[2]))
  e$safe_plot_name <- function(x) gsub("[^A-Za-z0-9_.-]+", "_", x)
  wf$data <- e
  code <- new.env(parent = baseenv())
  pipeline <- file.path(dirname(lib_dir), "templates", "General", "pipeline.R")
  sys.source(pipeline, envir = code)
  wf$code <- code$general_stage_code
  wf$status <- data.frame(stage = general_stages(), status = "pending", reason = "",
                          stringsAsFactors = FALSE)
  collection_references <- if (is.null(e$ENRICHMENT_COLLECTIONS)) list() else
    lapply(e$ENRICHMENT_COLLECTIONS, function(x) if (is.list(x)) x$reference else NULL)
  reference_files <- unlist(lapply(c(list(e$GO_REFERENCE, e$KEGG_REFERENCE), collection_references), function(x) {
    if (is.character(x)) x else if (is.list(x) && !is.data.frame(x)) unlist(Filter(is.character, x)) else character()
  }))
  source_files <- unique(c(config_file, e$INPUT_FILE, e$SAMPLE_METADATA_FILE, e$FEATURE_ANNOTATION_FILE, pipeline,
    e$handoff_inputs, e$handoff_validator,
    file.path(dirname(lib_dir), "templates", "General", "config.R"),
    list.files(file.path(dirname(lib_dir), "reports"), "[.](qmd|Rmd)$", full.names = TRUE),
    list.files(file.path(lib_dir, "resources"), recursive = TRUE, full.names = TRUE),
    list.files(lib_dir, "[.]R$", full.names = TRUE), reference_files))
  wf$source_md5 <- tools::md5sum(source_files[file.exists(source_files)])
  wf$derivative <- FALSE
  dir.create(run_dir, recursive = TRUE, showWarnings = FALSE)
  for (d in c("0-Config", "1-DEG", "2-GSEA", "3-Visualization")) {
    dir.create(file.path(run_dir, d), recursive = TRUE, showWarnings = FALSE)
  }
  .general_snapshot(wf)
  .general_write_status(wf)
  wf
}

.general_load_packages <- function(e) {
  packages <- c("DESeq2", "clusterProfiler", "ComplexHeatmap", "circlize", "matrixStats",
    "EnhancedVolcano", "GSVA", "ggplot2", "dplyr", "tidyr", "RColorBrewer", "ggrepel",
    "DOSE", "enrichplot", "ggpubr", "tibble", "data.table", "pheatmap", "ashr", "BiocParallel")
  suppressPackageStartupMessages(for (package in packages) library(package, character.only = TRUE))
  org_package <- if (e$SPECIES == "human") "org.Hs.eg.db" else "org.Mm.eg.db"
  if (!e$SPECIES %in% c("human", "mouse")) stop("SPECIES must be human or mouse.")
  e$org_db <- getExportedValue(org_package, org_package)
  e$n_groups <- length(unique(e$GROUPS))
  e$group_colors <- if (is.null(e$GROUP_COLORS)) e$make_group_colors(e$GROUP_LEVELS) else e$GROUP_COLORS
  if (is.null(names(e$group_colors)) || !all(e$GROUP_LEVELS %in% names(e$group_colors))) {
    stop("GROUP_COLORS must name every GROUP_LEVELS value.")
  }
  e$colors_direction <- c(UP = "#d6604d", DOWN = "#4393c3", Not_Sig = "#999999")
  ggplot2::theme_set(e$theme_publication())
}

.general_verify_sources <- function(workflow) {
  actual <- tools::md5sum(names(workflow$source_md5))
  if (anyNA(actual) || !identical(unname(actual), unname(workflow$source_md5))) {
    stop("Workflow input/config/backend/reference changed; do not reuse this checkpoint. Start a new analysis.")
  }
  invisible(TRUE)
}

run_general_stage <- function(workflow, stage) {
  .general_verify_sources(workflow)
  if (!stage %in% workflow$status$stage) stop("Unknown General stage: ", stage)
  i <- match(stage, workflow$status$stage)
  if (workflow$status$status[i] %in% c("completed", "empty", "disabled", "not_applicable", "reused")) {
    return(invisible(workflow))
  }
  dependencies <- list(input = character(), qc = "input", model = "qc", thresholds = "model",
    deg_plots = "thresholds", ora = "thresholds", gsea = "model", gsva = "qc",
    single_genes = "model", overlap = c("thresholds", "qc"), tf = "qc", tme = "input",
    report = setdiff(general_stages(), c("report", "finalize")),
    finalize = setdiff(general_stages(), "finalize"))
  deps <- match(dependencies[[stage]], workflow$status$stage)
  if (any(workflow$status$status[deps] %in% c("pending", "running", "failed"))) {
    stop("Run prerequisite stages first: ", paste(workflow$status$stage[deps], collapse = ", "))
  }
  old <- setwd(workflow$run_dir)
  on.exit(setwd(old), add = TRUE)
  e <- workflow$data
  e$jobs <- e$jobs[e$jobs$module != stage, , drop = FALSE]
  flag <- c(ora = "RUN_ORA", gsea = "RUN_GSEA", gsva = "RUN_GSVA", tf = "RUN_TF_ANALYSIS",
            tme = "RUN_TME")
  if (stage %in% names(flag) && !isTRUE(e[[flag[[stage]]]])) {
    workflow$status$status[i] <- "disabled"
    workflow$status$reason[i] <- paste(flag[[stage]], "is FALSE")
    .general_write_status(workflow)
    .general_save_state(workflow)
    return(invisible(workflow))
  }
  workflow$status$status[i] <- "running"
  cat(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), stage, "running\n",
      file = file.path(workflow$run_dir, "workflow.log"), append = TRUE)
  .general_write_status(workflow)
  tryCatch({
    .general_load_packages(e)
    if (stage == "input") set.seed(e$ANALYSIS_SEED)
    if (stage == "tf") {
      suppressPackageStartupMessages({library(dorothea); library(viper); library(limma)})
    }
    if (stage == "tme") {
      sys.source(file.path(workflow$lib_dir, "tme_utils.R"), envir = e)
      if (isTRUE(e$RUN_TME_IOBR) && !requireNamespace("IOBR", quietly = TRUE)) stop("Requested IOBR is unavailable.")
      if (isTRUE(e$RUN_TME_ESTIMATE) && !requireNamespace("estimate", quietly = TRUE)) stop("Requested ESTIMATE is unavailable.")
    }
    withCallingHandlers(eval(workflow$code[[stage]], envir = e), warning = function(w) {
      cat(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), stage, "warning:", conditionMessage(w), "\n",
          file = file.path(workflow$run_dir, "workflow.log"), append = TRUE)
    })
    .general_verify_sources(workflow)
    jobs <- e$jobs[e$jobs$module == stage, , drop = FALSE]
    if (nrow(jobs) && any(!jobs$status %in% c("completed", "empty", "not_applicable", "disabled"))) {
      stop("Stage has an unsuccessful requested task: ", stage)
    }
    outcome <- if (!nrow(jobs) || any(jobs$status == "completed")) "completed" else
      if (any(jobs$status == "empty")) "empty" else
      if (all(jobs$status == "disabled")) "disabled" else "not_applicable"
    workflow$status$status[i] <- outcome
    workflow$status$reason[i] <- if (outcome == "completed") "" else "See workflow_jobs.csv for per-task reasons."
    cat(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), stage, paste0(outcome, "\n"),
        file = file.path(workflow$run_dir, "workflow.log"), append = TRUE)
    .general_snapshot(workflow)
    .general_write_status(workflow)
    .general_save_state(workflow)
    if (isTRUE(workflow$derivative) && stage == "finalize") {
      write.csv(data.frame(parent_run_id = basename(workflow$parent_run),
        parent_state_md5 = workflow$parent_state_md5, status = "completed",
        stages = paste(workflow$affected_stages, collapse = ","),
        thresholds = paste(workflow$data$THRESHOLD_GRID$name, collapse = ",")),
        file.path(workflow$run_dir, "derivative_manifest.csv"), row.names = FALSE)
    }
  }, error = function(error) {
    workflow$status$status[i] <- "failed"
    workflow$status$reason[i] <- conditionMessage(error)
    cat(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), stage, "failed:", conditionMessage(error), "\n",
        file = file.path(workflow$run_dir, "workflow.log"), append = TRUE)
    .general_write_status(workflow)
    .general_save_state(workflow)
    stop(error)
  })
  invisible(workflow)
}

run_general_workflow <- function(workflow) {
  for (stage in general_stages()) run_general_stage(workflow, stage)
  invisible(workflow)
}

# Notebook previews render saved PDFs; they never refit or recalculate statistics.
show_general_stage <- function(workflow, stage, max_figures = 4L) {
  print(workflow$status[workflow$status$stage == stage, , drop = FALSE])
  jobs <- workflow$data$jobs[workflow$data$jobs$module == stage, , drop = FALSE]
  if (nrow(jobs)) print(jobs)
  patterns <- c(input = "Raw_count|Sample_QC|raw_counts|Filter_retention", qc = "PCA|Sample_distance|Batch_",
    deg_plots = "Volcano|Heatmap_top|DEG_.*summary", ora = "ORA|compareCluster",
    gsea = "/GSEA/", gsva = "GSVA", single_genes = "SingleGene|CustomGeneSets|Heatmap_key",
    overlap = "overlap|Reversal", tf = "TF", tme = "4-TME")
  if (!stage %in% names(patterns)) return(invisible(jobs))
  files <- list.files(workflow$run_dir, "[.]pdf$", recursive = TRUE, full.names = TRUE)
  files <- files[grepl(patterns[[stage]], files)]
  if (length(files)) print(sub(paste0(workflow$run_dir, "/"), "", files, fixed = TRUE))
  if ((interactive() || "IRkernel" %in% loadedNamespaces()) && requireNamespace("IRdisplay", quietly = TRUE)) {
    for (file in head(files, max_figures)) {
      if (requireNamespace("pdftools", quietly = TRUE) && requireNamespace("png", quietly = TRUE)) {
        IRdisplay::display_png(png::writePNG(pdftools::pdf_render_page(file, page = 1, dpi = 90), target = raw()))
      } else if (nzchar(Sys.which("pdftoppm"))) {
        preview <- tempfile("rnaseq-preview-")
        status <- system2(Sys.which("pdftoppm"), c("-f", "1", "-singlefile", "-r", "90", "-png",
                          shQuote(file), shQuote(preview)), stdout = FALSE, stderr = FALSE)
        png_file <- paste0(preview, ".png")
        if (identical(status, 0L) && file.exists(png_file)) IRdisplay::display_png(file = png_file)
        unlink(png_file)
      } else {
        message("PDF previews need the R pdftools package or Poppler's pdftoppm; saved PDFs are listed above.")
        break
      }
    }
  }
  invisible(files)
}

load_general_workflow <- function(run_dir, verify = TRUE) {
  run_dir <- normalizePath(run_dir, mustWork = TRUE)
  wf <- readRDS(file.path(run_dir, "workflow_state.rds"))
  if (verify) .general_verify_sources(wf)
  wf$run_dir <- run_dir
  wf
}

.general_derivative_plan <- function(overrides) {
  affected <- c("report", "finalize")
  if (any(overrides %in% c("THRESHOLD_GRID", "DEFAULT_THRESHOLD", "DEG_PVALUE_COLUMN", "DEG_LFC_COLUMN"))) {
    affected <- c(affected, "thresholds", "deg_plots", "ora", "overlap")
  }
  if ("KEY_GENES" %in% overrides) affected <- c(affected, "single_genes")
  if ("custom_gene_sets" %in% overrides) affected <- c(affected, "gsva", "single_genes")
  if ("GROUP_COLORS" %in% overrides) affected <- c(affected, "deg_plots", "single_genes", "gsva")
  if (any(overrides %in% c("RUN_REVERSAL", "REVERSAL_ANALYSES", "REVERSAL_NORMALIZATION_MARGIN",
                           "RUN_REVERSAL_DPM", "REVERSAL_DPM_PADJ_CUTOFF"))) {
    affected <- c(affected, "overlap")
  }
  if (any(overrides %in% c("RUN_ORA", "GO_REFERENCE", "KEGG_REFERENCE", "ENRICHMENT_COLLECTIONS", "ORA_UNIVERSE_MODE", "RUN_KEGG"))) {
    affected <- c(affected, "ora")
  }
  if (any(overrides %in% c("RUN_GSEA", "GO_REFERENCE", "KEGG_REFERENCE", "ENRICHMENT_COLLECTIONS", "RUN_KEGG"))) {
    affected <- c(affected, "gsea")
  }
  if ("RUN_GSVA" %in% overrides) affected <- c(affected, "gsva")
  unique(affected)
}

derive_general_workflow <- function(run_dir, output_dir, overrides = list()) {
  wf <- load_general_workflow(run_dir)
  if (wf$status$status[wf$status$stage == "finalize"] != "completed") stop("Source workflow is not complete.")
  allowed <- c("THRESHOLD_GRID", "DEFAULT_THRESHOLD", "DEG_PVALUE_COLUMN", "DEG_LFC_COLUMN",
    "KEY_GENES", "custom_gene_sets", "GROUP_COLORS", "REPORT_TITLE",
    "RUN_ORA", "RUN_GSEA", "RUN_GSVA", "RUN_KEGG", "GO_REFERENCE", "KEGG_REFERENCE",
    "ENRICHMENT_COLLECTIONS", "ORA_UNIVERSE_MODE", "RUN_REVERSAL",
    "REVERSAL_ANALYSES", "REVERSAL_NORMALIZATION_MARGIN", "RUN_REVERSAL_DPM",
    "REVERSAL_DPM_PADJ_CUTOFF")
  if (!length(overrides) || is.null(names(overrides)) || any(!names(overrides) %in% allowed)) {
    stop("Supply named derivative overrides only; input/design/model changes require a new analysis.")
  }
  output_dir <- normalizePath(output_dir, mustWork = FALSE)
  if (dir.exists(output_dir)) stop("Derivative output directory already exists.")
  if (startsWith(output_dir, paste0(wf$run_dir, .Platform$file.sep))) stop("Derivative must be outside source run.")
  wf$parent_run <- wf$run_dir
  wf$parent_state_md5 <- unname(tools::md5sum(file.path(wf$run_dir, "workflow_state.rds")))
  wf$run_dir <- output_dir
  wf$derivative <- TRUE
  wf$data$RUN_ROLE <- "sensitivity"
  wf$data$PARENT_RUN_ID <- basename(wf$parent_run)
  wf$data$RUN_CHANGE_NOTE <- paste("Derived stages:", paste(names(overrides), collapse = ", "))
  for (name in names(overrides)) wf$data[[name]] <- overrides[[name]]
  .general_check_interaction(wf$data)
  if (!is.logical(wf$data$RUN_REVERSAL) || length(wf$data$RUN_REVERSAL) != 1L || is.na(wf$data$RUN_REVERSAL)) {
    stop("RUN_REVERSAL must be one non-missing logical value.")
  }
  if (!is.logical(wf$data$RUN_REVERSAL_DPM) || length(wf$data$RUN_REVERSAL_DPM) != 1L || is.na(wf$data$RUN_REVERSAL_DPM)) {
    stop("RUN_REVERSAL_DPM must be one non-missing logical value.")
  }
  if (!is.numeric(wf$data$REVERSAL_DPM_PADJ_CUTOFF) || length(wf$data$REVERSAL_DPM_PADJ_CUTOFF) != 1L ||
      !is.finite(wf$data$REVERSAL_DPM_PADJ_CUTOFF) || wf$data$REVERSAL_DPM_PADJ_CUTOFF <= 0 ||
      wf$data$REVERSAL_DPM_PADJ_CUTOFF > 1) {
    stop("REVERSAL_DPM_PADJ_CUTOFF must be one finite value in (0, 1].")
  }
  wf$data$reversal_definitions <- wf$data$validate_reversal_analyses(
    wf$data$REVERSAL_ANALYSES, wf$data$GROUP_LEVELS
  )
  if (!is.null(wf$data$REVERSAL_NORMALIZATION_MARGIN) &&
      (!is.numeric(wf$data$REVERSAL_NORMALIZATION_MARGIN) || length(wf$data$REVERSAL_NORMALIZATION_MARGIN) != 1L ||
       !is.finite(wf$data$REVERSAL_NORMALIZATION_MARGIN) || wf$data$REVERSAL_NORMALIZATION_MARGIN < 0)) {
    stop("REVERSAL_NORMALIZATION_MARGIN must be NULL or one finite non-negative value.")
  }
  resolve_override_path <- function(value) {
    if (is.character(value) && length(value) == 1L && !is.na(value)) {
      value <- normalizePath(path.expand(value), mustWork = TRUE)
    }
    value
  }
  for (field in intersect(c("GO_REFERENCE", "KEGG_REFERENCE"), names(overrides))) {
    value <- wf$data[[field]]
    if (is.list(value) && !is.data.frame(value)) value <- lapply(value, resolve_override_path) else value <- resolve_override_path(value)
    wf$data[[field]] <- value
  }
  if ("ENRICHMENT_COLLECTIONS" %in% names(overrides) && !is.null(wf$data$ENRICHMENT_COLLECTIONS)) {
    wf$data$ENRICHMENT_COLLECTIONS <- lapply(wf$data$ENRICHMENT_COLLECTIONS, function(item) {
      if (is.list(item) && !is.null(item$reference)) item$reference <- resolve_override_path(item$reference)
      item
    })
    wf$data$ENRICHMENT_COLLECTIONS <- wf$data$normalize_enrichment_collections(wf$data$ENRICHMENT_COLLECTIONS)
  }
  wf$data$ORA_UNIVERSE_MODE <- match.arg(wf$data$ORA_UNIVERSE_MODE, c("eligible_tested", "fixed"))
  collection_references <- if (is.null(wf$data$ENRICHMENT_COLLECTIONS)) list() else
    lapply(wf$data$ENRICHMENT_COLLECTIONS, function(x) x$reference)
  new_reference_files <- unlist(lapply(c(list(wf$data$GO_REFERENCE, wf$data$KEGG_REFERENCE), collection_references), function(x) {
    if (is.character(x)) x else if (is.list(x) && !is.data.frame(x)) unlist(Filter(is.character, x)) else character()
  }))
  new_reference_files <- unique(new_reference_files[file.exists(new_reference_files)])
  if (length(new_reference_files)) wf$source_md5[new_reference_files] <- tools::md5sum(new_reference_files)
  .general_validate_thresholds(wf$data)
  th <- wf$data$THRESHOLD_GRID[wf$data$THRESHOLD_GRID$name == wf$data$DEFAULT_THRESHOLD, , drop = FALSE]
  if (nrow(th) != 1L) stop("DEFAULT_THRESHOLD must identify one threshold.")
  wf$data$DEG_P_CUTOFF <- wf$data$PADJ_THRESH <- th$p_cutoff
  wf$data$DEG_LFC_CUTOFF <- wf$data$LOG2FC_THRESH <- th$log2fc
  wf$data$DEFAULT_DEG_PVALUE_COLUMN <- wf$data$threshold_p_column(th, wf$data$DEG_PVALUE_COLUMN)
  affected <- .general_derivative_plan(names(overrides))
  wf$data$REUSE_GSVA_SCORES <- "GROUP_COLORS" %in% names(overrides) && !"custom_gene_sets" %in% names(overrides)
  wf$affected_stages <- unique(affected)
  wf$status$status <- "reused"
  wf$status$reason <- paste("Read from parent run", basename(wf$parent_run))
  wf$status$status[wf$status$stage %in% affected] <- "pending"
  wf$status$reason[wf$status$stage %in% affected] <- ""
  wf$data$jobs <- wf$data$jobs[FALSE, ]
  dir.create(output_dir, recursive = TRUE)
  for (d in c("0-Config", "1-DEG", "2-GSEA", "3-Visualization")) dir.create(file.path(output_dir, d))
  # Report rendering needs a complete bundle; the exported navigation composes
  # parent and derivative instead of copying model/cache files into this run.
  wf$data$GENERATE_HTML_REPORT <- FALSE
  .general_snapshot(wf)
  .general_write_status(wf)
  run_general_workflow(wf)
}
