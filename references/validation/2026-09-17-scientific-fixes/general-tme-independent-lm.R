source('RNAseq_lib/plot_utils.R')
source('RNAseq_lib/pathway_utils.R')
source('RNAseq_lib/design_utils.R')
pipeline <- new.env()
sys.source('templates/General/pipeline.R', pipeline)
definition <- NULL
walk <- function(x) {
  if (missing(x)) return(invisible(NULL))
  if (is.call(x) && identical(x[[1]], as.name('<-')) && identical(x[[2]], as.name('tme_statistics'))) definition <<- x
  if (is.call(x) || is.expression(x) || is.pairlist(x)) for (part in as.list(x)) walk(part)
}
walk(pipeline$general_stage_code$tme)
stopifnot(!is.null(definition))
set.seed(479)
e <- new.env(parent = globalenv())
e$colData <- data.frame(condition = factor(rep(c('C','T'), each = 6)),
  batch = factor(rep(c('a','b'), 6)), age = c(24,31,44,52,32,60,25,34,47,61,41,66),
  row.names = paste0('s', 1:12))
e$GROUP_LEVELS <- c('C','T'); e$comparison_pairs <- list(c('C','T'))
e$PAIRWISE_TEST_METHOD <- 't.test'; e$PAIRWISE_P_ADJUST_METHOD <- 'BH'; e$PAIR_ID <- NULL
e$DESIGN_FORMULA <- ~batch + age + condition
eval(definition, e)
values <- data.frame(sample = rep(rownames(e$colData), 3),
  cell_type = rep(c('X','Y','Z'), each=12), fraction = rnorm(36))
values <- values[sample(nrow(values)), ]
outfile <- '/tmp/rnaseq-general-tme-review-20260917.csv'
tab <- e$tme_statistics(values, 'fraction', 'cell_type', outfile)
for (i in seq_len(nrow(tab))) {
  scores <- values[values$cell_type == tab$cell_type[i], ]
  y <- scores$fraction[match(rownames(e$colData), scores$sample)]
  fit <- lm(y ~ batch + age + condition, data = e$colData)
  estimates <- summary(fit)$coefficients['conditionT', ]
  stopifnot(isTRUE(all.equal(tab$delta[i], unname(estimates[1]), tolerance=1e-12)),
    isTRUE(all.equal(tab$se[i], unname(estimates[2]), tolerance=1e-12)),
    isTRUE(all.equal(tab$p[i], unname(estimates[4]), tolerance=1e-12)))
}
stopifnot(isTRUE(all.equal(tab$p.adj, p.adjust(tab$p, 'BH'))),
  all(tab$effect_type == 'adjusted_score_difference'))
cat('PASS: actual General TME closure aligns shuffled sample rows; 3 cell types match independent lm effect/SE/P and shared BH.\n')
