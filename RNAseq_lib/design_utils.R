# Experimental design helpers for bulk RNA-seq templates.

# Read one authoritative sample table. IDs are kept as text (including leading
# zeroes); analysis columns are converted only after IDs have been validated.
read_sample_metadata <- function(file, sample_names = NULL, sample_id_col = "sample",
                                 required_columns = character()) {
  if (!is.character(file) || length(file) != 1L || !file.exists(file)) stop("Sample metadata file not found: ", file)
  ext <- tolower(tools::file_ext(file))
  if (!ext %in% c("csv", "tsv", "txt")) stop("Sample metadata must be CSV or TSV.")
  tab <- utils::read.table(file, header = TRUE, sep = if (ext == "csv") "," else "\t",
    quote = "\"", comment.char = "", colClasses = "character", check.names = FALSE,
    na.strings = c("", "NA"), stringsAsFactors = FALSE)
  if (!nrow(tab) || anyDuplicated(names(tab))) stop("Sample metadata must have rows and unique column names.")
  missing <- setdiff(c(sample_id_col, required_columns), names(tab))
  if (length(missing)) stop("Missing sample metadata columns: ", paste(missing, collapse = ", "))
  ids <- tab[[sample_id_col]]
  if (anyNA(ids) || any(!nzchar(ids)) || any(ids != trimws(ids)) || anyDuplicated(ids)) {
    stop("Sample metadata IDs must be unique, non-empty and have no surrounding whitespace.")
  }
  rownames(tab) <- ids
  if (!is.null(sample_names)) {
    if (anyNA(sample_names) || anyDuplicated(sample_names) || !setequal(ids, sample_names)) {
      stop("Sample metadata IDs must exactly match expression samples; missing/extra samples are not dropped.")
    }
    tab <- tab[sample_names, , drop = FALSE]
  }
  protected <- c(sample_id_col, "sample", "condition", "batch", "pair_id", "patient_id", "subject_id", "animal_id")
  for (col in setdiff(names(tab), protected)) tab[[col]] <- type.convert(tab[[col]], as.is = TRUE)
  for (col in required_columns) {
    if (anyNA(tab[[col]])) stop("Missing values in sample metadata column: ", col)
  }
  tab
}

# These templates extract simple condition contrasts. Reject formulas whose
# interpretation would require an interaction/transform-specific contrast API.
validate_additive_design <- function(design_formula, col_data, condition_col = "condition") {
  if (!inherits(design_formula, "formula")) stop("DESIGN_FORMULA must be a formula.")
  terms <- stats::terms(design_formula)
  labels <- attr(terms, "term.labels")
  if (attr(terms, "response") != 0L || any(attr(terms, "order") > 1L) ||
      !condition_col %in% labels || any(!labels %in% names(col_data))) {
    stop("Only additive, named metadata columns including '", condition_col,
         "' are supported; interactions, transformations and missing variables require a dedicated contrast workflow.")
  }
  if (anyNA(col_data[, labels, drop = FALSE])) stop("Design variables contain missing values.")
  design <- stats::model.matrix(design_formula, data = col_data)
  if (nrow(design) != nrow(col_data) || any(!is.finite(design)) || qr(design)$rank < ncol(design)) {
    stop("Design matrix is not full rank; check confounding and redundant covariates.")
  }
  if (nrow(design) <= ncol(design)) stop("Design has no residual degrees of freedom; independent replication is required.")
  invisible(design)
}

# One categorical condition-by-modifier interaction. Use the same numeric
# matrix for both Wald estimates and the optional reduced-model test.
interaction_design <- function(col_data, formula, comparisons, modifier, weights) {
  d <- as.data.frame(col_data)
  term <- stats::terms(formula)
  labels <- attr(term, "term.labels")
  order <- attr(term, "order")
  vars <- all.vars(formula)
  if (!is.character(modifier) || length(modifier) != 1L || is.na(modifier) ||
      modifier %in% c("condition", "sample", "pair_id", "patient_id") ||
      !all(vars %in% names(d)) || attr(term, "response") || attr(term, "intercept") != 1L ||
      !all(labels[order == 1] %in% names(d)) || !all(c("condition", modifier) %in% labels) ||
      sum(order > 1) != 1 || !labels[order > 1] %in% c(paste("condition",modifier,sep=":"),
                                                       paste(modifier,"condition",sep=":"))) {
    stop("Expected one condition-by-factor interaction with both main effects and named additive covariates.")
  }
  if (anyNA(d[, vars, drop=FALSE])) stop("Missing interaction design metadata.")
  for (v in vars) if (is.character(d[[v]])) d[[v]] <- factor(d[[v]])
  if (!is.factor(d[[modifier]]) || is.ordered(d[[modifier]]) || !is.factor(d$condition) ||
      nlevels(d[[modifier]]) < 2L) stop("Interaction modifier must be categorical with at least two levels.")
  validate_comparisons(comparisons, levels(d$condition))
  ids <- vapply(comparisons, function(x) x[[1]], character(1))
  if (!is.list(weights) || anyDuplicated(names(weights)) || !setequal(ids, names(weights))) {
    stop("Specify INTERACTION_CONTRASTS for exactly the named comparisons.")
  }
  nested <- "pair_id" %in% names(d)
  if (nested) {
    if (!"pair_id" %in% labels || any(table(d$pair_id, d$condition) != 1L)) {
      stop("Paired interaction requires one complete observation per pair and condition.")
    }
    if (any(vapply(split(d[[modifier]],d$pair_id),function(x) length(unique(x))!=1L, logical(1)))) {
      stop("Paired interaction requires the modifier to be constant within each pair.")
    }
  }
  cells <- table(d$condition, d[[modifier]])
  if (any(cells < 2L)) stop("Every condition-by-modifier cell requires at least two replicates.")
  mm <- stats::model.matrix(formula, d)
  assignment <- attr(mm, "assign")
  # A subject fixed effect absorbs the between-subject modifier main
  # effect. Remove those columns only, never prune arbitrary aliases.
  keep <- if (nested) assignment != match(modifier, labels) else rep(TRUE, ncol(mm))
  full <- mm[,keep,drop=FALSE]
  if (any(!is.finite(full)) || anyDuplicated(colnames(full)) ||
      qr(full)$rank != ncol(full)) stop("Interaction design is not full rank. Review confounding.")
  if (nrow(full) <= ncol(full)) stop("Interaction model has no residual degrees of freedom.")
  reduced <- mm[,keep & assignment != which(order > 1),drop=FALSE]
  vectors <- list()
  rows <- lapply(comparisons, function(cp) {
    id <- cp[[1]]
    w <- weights[[id]]
    if (!is.numeric(w) || any(!is.finite(w)) || anyDuplicated(names(w)) ||
        !(identical(as.numeric(w),1) || identical(sort(as.numeric(w)), c(-1,1)))) {
      stop("Expected one +1 weight or a +1/-1 difference for ",id)
    }
    if (is.null(names(w)) || !all(names(w) %in% levels(d[[modifier]]))) {
      stop("Unknown or unnamed interaction level for ",id)
    }
    contrast <- Reduce(`+`, lapply(names(w), function(level) {
      frame <- d[c(1,1),,drop=FALSE]
      frame$condition <- factor(cp[2:3],levels=levels(d$condition))
      frame[[modifier]] <- factor(rep(level,2),levels=levels(d[[modifier]]))
      x <- stats::model.matrix(formula, frame, contrasts.arg=attr(mm,"contrasts"))
      w[[level]]*(x[1,keep]-x[2,keep])
    }))
    vectors[[id]] <<- contrast
    data.frame(comparison=id,numerator=cp[[2]],denominator=cp[[3]],
      coefficient=names(contrast),weight=as.numeric(contrast),
      design_formula=paste(deparse(formula),collapse=" "),
      estimand=paste(if (length(w)==1) "simple effect" else "difference of effects",
                     modifier, paste(names(w),w,sep="=",collapse=", ")),
      subject_absorbs_modifier=nested)
  })
  list(full=full,reduced=reduced,contrasts=vectors,weights=do.call(rbind,rows),nested=nested)
}

interaction_lrt <- function(dds, plan, alpha) {
  # Reuse the full-model size factors and dispersions. Never pass the
  # arbitrary last coefficient returned by results(LRT) to a directional plot.
  fit <- DESeq2::nbinomLRT(dds,full=plan$full,reduced=plan$reduced,quiet=TRUE)
  res <- as.data.frame(DESeq2::results(fit,alpha=alpha))
  data.frame(feature_id=rownames(res),baseMean=res$baseMean,stat=res$stat,
             df=ncol(plan$full)-ncol(plan$reduced),pvalue=res$pvalue,padj=res$padj)
}

write_design_contract <- function(col_data, design_formula, comparisons, outdir = "0-Config", plan = NULL) {
  col_data <- as.data.frame(col_data)
  # Preserve all categorical levels when constructing two hypothetical rows.
  # model.matrix() would otherwise infer a single level from a character column.
  for (name in intersect(all.vars(design_formula), names(col_data))) {
    if (is.character(col_data[[name]])) col_data[[name]] <- factor(col_data[[name]])
  }
  design <- if (is.null(plan)) validate_additive_design(design_formula, col_data) else plan$full
  validate_comparisons(comparisons, levels(col_data$condition))
  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
  meta <- as.data.frame(col_data)
  meta$sample <- rownames(meta)
  utils::write.csv(meta[, c("sample", setdiff(names(meta), "sample")), drop = FALSE],
                   file.path(outdir, "sample_metadata_used.csv"), row.names = FALSE)
  utils::write.csv(data.frame(sample = rownames(design), design, check.names = FALSE),
                   file.path(outdir, "design_matrix.csv"), row.names = FALSE)
  if (!is.null(plan)) {
    utils::write.csv(plan$weights, file.path(outdir,"contrast_weights.csv"),row.names=FALSE)
    utils::write.csv(data.frame(sample=rownames(plan$reduced),plan$reduced,check.names=FALSE),
                     file.path(outdir,"reduced_design_matrix.csv"),row.names=FALSE)
    return(invisible(design))
  }
  weights <- do.call(rbind, lapply(comparisons, function(comp) {
    frame <- col_data[c(1, 1), , drop = FALSE]
    frame$condition <- factor(c(comp[2], comp[3]), levels = levels(col_data$condition))
    mm <- stats::model.matrix(design_formula, frame, contrasts.arg = attr(design, "contrasts"))
    data.frame(comparison = comp[1], numerator = comp[2], denominator = comp[3],
      coefficient = colnames(mm), weight = mm[1, ] - mm[2, ],
      design_formula = paste(deparse(design_formula), collapse = " "),
      estimand = "additive condition effect adjusted for specified covariates", row.names = NULL)
  }))
  utils::write.csv(weights, file.path(outdir, "contrast_weights.csv"), row.names = FALSE)
  invisible(design)
}

# Build colData with condition and optional pair ID for paired designs.
make_paired_col_data <- function(sample_names, groups, group_levels, pair_id) {
  pair_id <- align_to_sample_order(pair_id, sample_names, "PAIR_ID")
  groups <- align_to_sample_order(groups, sample_names, "GROUPS")
  if (length(pair_id) != length(sample_names)) {
    stop("pair_id length (", length(pair_id), ") must equal SAMPLE_NAMES length (", length(sample_names), ").")
  }
  if (length(groups) != length(sample_names)) {
    stop("GROUPS length must equal SAMPLE_NAMES length.")
  }

  pair_table <- data.frame(
    pair_id = factor(pair_id),
    condition = factor(groups, levels = group_levels),
    stringsAsFactors = FALSE
  )
  if (any(table(pair_table$pair_id, pair_table$condition) < 1)) {
    warning("Some pair_id groups do not contain all conditions; paired design may be unbalanced.")
  }

  data.frame(
    row.names = sample_names,
    sample = sample_names,
    condition = pair_table$condition,
    pair_id = pair_table$pair_id,
    stringsAsFactors = FALSE
  )
}

# Return a paired design formula for DESeq2 / limma.
build_paired_design_formula <- function(condition_col = "condition", pair_col = "pair_id") {
  stats::as.formula(paste0("~ ", pair_col, " + ", condition_col))
}

# Validate that pair_id covers all samples and has both conditions within each pair.
validate_paired_design <- function(sample_names, groups, pair_id, group_levels = NULL) {
  if (length(pair_id) != length(sample_names)) {
    stop("pair_id length must equal sample_names length.")
  }
  df <- data.frame(
    sample = sample_names,
    condition = groups,
    pair_id = pair_id,
    stringsAsFactors = FALSE
  )
  cond_per_pair <- stats::aggregate(condition ~ pair_id, data = df, FUN = function(x) length(unique(x)))
  if (any(cond_per_pair$condition < 2)) {
    bad_pairs <- cond_per_pair$pair_id[cond_per_pair$condition < 2]
    stop("Paired design requires both conditions in each pair. Problematic pair_id(s): ",
         paste(bad_pairs, collapse = ", "))
  }
  if (!is.null(group_levels) && !all(groups %in% group_levels)) {
    stop("Some groups not in group_levels: ", paste(setdiff(groups, group_levels), collapse = ", "))
  }
  invisible(TRUE)
}

formula_term_labels <- function(design_formula) {
  if (is.null(design_formula)) return(character(0))
  labels <- attr(stats::terms(design_formula), "term.labels")
  if (is.null(labels)) character(0) else labels
}

# Append a batch covariate column to colData so DESIGN_FORMULA can reference it.
# Pairs with validate_batch_design(): that helper warns when the formula expects a
# batch term, this one actually writes it. batch_vector is aligned to
# rownames(colData) by name when named, otherwise positionally to match
# SAMPLE_NAMES / rownames(colData).
add_batch_col <- function(colData, batch_vector, batch_term = "batch") {
  if (is.null(batch_vector)) {
    return(colData)
  }
  batch_vector <- align_to_sample_order(batch_vector, rownames(colData), "BATCH_VECTOR")
  if (nrow(colData) != length(batch_vector)) {
    stop("BATCH_VECTOR length (", length(batch_vector),
         ") does not match number of samples in colData (", nrow(colData), ").")
  }
  colData[[batch_term]] <- factor(batch_vector)
  colData
}

validate_batch_design <- function(batch_vector = NULL, design_formula = ~ condition,
                                  sample_names = NULL,
                                  batch_term = "batch") {
  if (is.null(batch_vector)) {
    return(invisible(TRUE))
  }
  if (length(batch_vector) == 0) {
    stop("BATCH_VECTOR is empty. Use NULL when there is no batch variable.")
  }
  if (any(is.na(batch_vector) | batch_vector == "")) {
    stop("BATCH_VECTOR contains NA or empty values.")
  }
  if (!is.null(sample_names) && length(batch_vector) != length(sample_names)) {
    stop("BATCH_VECTOR length (", length(batch_vector),
         ") must equal SAMPLE_NAMES length (", length(sample_names), ").")
  }
  if (length(unique(batch_vector)) < 2) {
    warning("BATCH_VECTOR has fewer than two unique batches; batch adjustment is not meaningful.")
    return(invisible(TRUE))
  }

  terms <- formula_term_labels(design_formula)
  if (!batch_term %in% terms) {
    warning(
      "BATCH_VECTOR is provided but DESIGN_FORMULA does not include '", batch_term, "'.\n",
      "Batch diagnostics will still be shown, but DEG testing will not adjust for batch.\n",
      "Use DESIGN_FORMULA <- ~ ", batch_term, " + condition if batch is a real design covariate."
    )
  }
  invisible(TRUE)
}
