# Read saved design metadata for review-only derivatives; never fit or alter a run.
load_general_review_design <- function(run_dir, coldata, samples, descriptive_only = FALSE) {
  required <- c("GROUP_LEVELS", "COMPARISONS", "PAIRWISE_TEST_METHOD",
                "PAIRWISE_P_ADJUST_METHOD", "DEFAULT_THRESHOLD")
  fields <- c(required, "PAIR_ID", "DESIGN_FORMULA", "GROUP_COLORS", "THRESHOLD_GRID",
              "DEG_PVALUE_COLUMN", "DEG_LFC_COLUMN")
  extract <- function(x) {
    if (!is.environment(x) && !is.list(x)) return(list())
    names_available <- if (is.environment(x)) ls(x, all.names = TRUE) else names(x)
    stats::setNames(lapply(intersect(fields, names_available), function(name) x[[name]]),
                    intersect(fields, names_available))
  }
  config_file <- file.path(run_dir, "0-Config", "analysis_config_used.R")
  state_file <- file.path(run_dir, "workflow_state.rds")
  config <- list()
  source <- "unavailable"
  source_file <- NA_character_
  if (file.exists(config_file)) {
    env <- new.env(parent = baseenv())
    sys.source(config_file, envir = env)
    config <- extract(env)
    source <- "analysis_config_used.R"
    source_file <- config_file
  }
  if (!all(required %in% names(config)) && file.exists(state_file)) {
    state <- readRDS(state_file)
    saved <- extract(state$data)
    if (all(required %in% names(saved))) {
      config <- saved
      source <- "workflow_state.rds"
      source_file <- state_file
    }
  }
  missing <- setdiff(required, names(config))
  if (length(missing) && !isTRUE(descriptive_only)) {
    stop("Source run lacks complete statistical configuration: ", paste(missing, collapse = ", "),
         ". Recover its source configuration or set DESCRIPTIVE_ONLY = TRUE; no default tests are inferred.")
  }
  if (!all(c("sample", "condition") %in% names(coldata))) stop("colData.csv requires sample and condition columns.")
  if (anyNA(samples) || any(!nzchar(samples)) || anyDuplicated(samples) ||
      anyNA(coldata$sample) || anyDuplicated(coldata$sample) || !setequal(samples, coldata$sample)) {
    stop("Saved colData sample IDs must uniquely match the VST matrix samples.")
  }
  coldata <- coldata[match(samples, coldata$sample), , drop = FALSE]
  rownames(coldata) <- samples
  groups <- as.character(coldata$condition)
  if (anyNA(groups) || any(!nzchar(groups))) stop("Saved sample conditions must be complete.")
  group_levels <- if (is.null(config$GROUP_LEVELS)) unique(groups) else as.character(config$GROUP_LEVELS)
  if (anyNA(group_levels) || anyDuplicated(group_levels) || any(!nzchar(group_levels)) ||
      !all(groups %in% group_levels)) stop("Source GROUP_LEVELS does not match saved sample conditions.")
  comparisons <- config$COMPARISONS
  if (is.null(comparisons)) comparisons <- list()
  if (!is.list(comparisons) || any(vapply(comparisons, function(x) {
    length(x) != 3L || anyNA(x) || any(!nzchar(x)) || x[2] == x[3] || !all(x[2:3] %in% groups)
  }, logical(1)))) stop("Source COMPARISONS must contain named treatment/control contrasts present in colData.")
  comparison_names <- vapply(comparisons, `[[`, character(1), 1L)
  if (anyDuplicated(comparison_names)) stop("Source comparison names must be unique.")
  pairs <- lapply(comparisons, function(x) c(x[3], x[2]))
  if (!length(missing)) {
    if (length(config$PAIRWISE_TEST_METHOD) != 1L ||
        !config$PAIRWISE_TEST_METHOD %in% c("t.test", "wilcox.test")) stop("Unsupported source PAIRWISE_TEST_METHOD.")
    if (length(config$PAIRWISE_P_ADJUST_METHOD) != 1L ||
        !config$PAIRWISE_P_ADJUST_METHOD %in% stats::p.adjust.methods) stop("Unsupported source PAIRWISE_P_ADJUST_METHOD.")
    if (length(config$DEFAULT_THRESHOLD) != 1L || is.na(config$DEFAULT_THRESHOLD) ||
        !nzchar(config$DEFAULT_THRESHOLD)) stop("Source DEFAULT_THRESHOLD is incomplete.")
  }
  pair_id <- NULL
  expected_paired <- !is.null(config$PAIR_ID) ||
    (!is.null(config$DESIGN_FORMULA) && "pair_id" %in% all.vars(config$DESIGN_FORMULA))
  if (expected_paired && !"pair_id" %in% names(coldata)) stop("Source paired design requires pair_id in saved colData.")
  if ("pair_id" %in% names(coldata)) {
    pair_id <- as.character(coldata$pair_id)
    if (anyNA(pair_id) || any(!nzchar(trimws(pair_id)))) stop("Saved pair_id metadata is incomplete.")
    if (anyDuplicated(data.frame(condition = groups, pair_id = pair_id))) {
      stop("Saved pair_id metadata has duplicate samples within a group.")
    }
    for (pair in pairs) {
      ids1 <- pair_id[groups == pair[1]]
      ids2 <- pair_id[groups == pair[2]]
      if (!setequal(ids1, ids2) || length(ids1) < 2L) {
        stop("Incomplete paired comparison: ", pair[2], " vs ", pair[1], "; require at least two complete pairs.")
      }
    }
    names(pair_id) <- samples
  }
  for (name in setdiff(names(coldata), "sample")) {
    if (is.character(coldata[[name]])) coldata[[name]] <- factor(coldata[[name]])
  }
  coldata$condition <- factor(groups, levels = group_levels)
  score_design <- NULL
  if (!isTRUE(descriptive_only) && !is.null(config$DESIGN_FORMULA) &&
      length(setdiff(attr(stats::terms(config$DESIGN_FORMULA), "term.labels"), c("condition", "pair_id")))) {
    score_design <- config$DESIGN_FORMULA
    missing_design <- setdiff(all.vars(score_design), names(coldata))
    if (length(missing_design)) stop("Saved colData lacks source design variables: ", paste(missing_design, collapse = ", "))
  }
  list(coldata = coldata, group_levels = group_levels, group_colors = config$GROUP_COLORS,
       comparisons = comparisons, comparison_names = comparison_names,
       comparison_pairs = if (isTRUE(descriptive_only)) list() else pairs,
       method = config$PAIRWISE_TEST_METHOD, p_adjust_method = config$PAIRWISE_P_ADJUST_METHOD,
       pair_id = pair_id, score_design = score_design, default_threshold = config$DEFAULT_THRESHOLD,
       threshold_grid = config$THRESHOLD_GRID, pvalue_column = config$DEG_PVALUE_COLUMN,
       lfc_column = config$DEG_LFC_COLUMN, descriptive_only = isTRUE(descriptive_only),
       source = source, source_file = source_file)
}
