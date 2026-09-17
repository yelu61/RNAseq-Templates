root <- '/Users/luye/Library/Mobile Documents/com~apple~CloudDocs/Projects/RNAseq-Templates'
outdir <- '/tmp/rnaseq-audit-20260917-pathways'
source(file.path(root, 'RNAseq_lib/plot_utils.R'))
source(file.path(root, 'RNAseq_lib/pathway_utils.R'))
source(file.path(root, 'RNAseq_lib/narrative_utils.R'))
source(file.path(root, 'RNAseq_lib/report_utils.R'))

# 1. A paired design must preserve subject blocks in the randomization null.
baseline <- seq(100, 600, by = 100)
delta <- c(1, 2, 3, 4, 5, 6)
mat <- matrix(c(baseline, baseline + delta), nrow = 1,
              dimnames = list('PathwayA', c(paste0('A', 1:6), paste0('B', 1:6))))
result <- pathway_group_comparison(mat, rep(c('A', 'B'), each = 6),
  comparisons = list(c('A', 'B')), pair_id = rep(as.character(1:6), 2),
  exact_permutation = TRUE, include_effect_size = TRUE)
signs <- as.matrix(expand.grid(rep(list(c(-1, 1)), 6)))
paired_perm <- mean(abs(drop(signs %*% delta) / length(delta)) >= abs(mean(delta)))
cat('PAIRED_PERMUTATION\n')
print(result)
cat('Block-preserving exact p:', paired_perm, '; assignments:', nrow(signs), '\n')
stopifnot(result$permutation_count == choose(12, 6), paired_perm == 2 / 64,
          abs(result$p.permutation - paired_perm) > 0.1)

# 2. Missing ORA output is not evidence of a successful empty enrichment test.
missing_run <- file.path(outdir, 'missing_run')
dir.create(missing_run, showWarnings = FALSE)
citers <- make_report_citers(missing_run)
cat('MISSING_ORA_CITATION:', citers$ora_terms('T_vs_C', 'UP', 'GO'), '\n')
stopifnot(identical(citers$ora_terms('T_vs_C', 'UP', 'GO'), '（无显著条目）'))

# 3. Current scientific signoff validator accepts deletion of every review row.
empty_checklist <- report_review_items()[0, ]
empty_pass <- validate_report_review(empty_checklist, require_signoff = TRUE)
one_item <- report_review_items()[1, ]
one_item$status <- 'approved'; one_item$reviewer <- 'audit'; one_item$reviewed_at <- '2026-09-17'
one_pass <- validate_report_review(one_item, require_signoff = TRUE)
cat('SCIENTIFIC_REVIEW_EMPTY_PASSES:', empty_pass, '\n')
cat('SCIENTIFIC_REVIEW_ONE_OF_TEN_PASSES:', one_pass, '\n')
stopifnot(isTRUE(empty_pass), isTRUE(one_pass))

cat('R_VERSION:', R.version.string, '\n')
