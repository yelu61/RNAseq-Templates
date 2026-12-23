test_that('sample table preserves ID text and rejects ambiguity', {
  f <- tempfile(fileext='.csv'); on.exit(unlink(f),add=TRUE)
  writeLines(c('sample,condition,age','002,T,42','001,C,31'),f)
  tab <- read_sample_metadata(f,c('001','002'),required_columns='condition')
  expect_identical(rownames(tab),c('001','002'))
  expect_identical(tab$condition,c('C','T'))
  expect_equal(tab$age,c(31,42))
  expect_error(read_sample_metadata(f,c('001','003')),'exactly match')
  writeLines(c('sample,condition','001,C','001,T'),f)
  expect_error(read_sample_metadata(f),'unique')
})

test_that('additive contracts reject unsupported estimands and confounding', {
  md <- data.frame(sample=paste0('s',1:8),condition=factor(rep(c('C','T'),each=4)),
    batch=factor(rep(c('a','b'),4)),age=c(24,35,48,50,20,39,51,60))
  rownames(md) <- md$sample
  expect_equal(nrow(validate_additive_design(~batch+age+condition,md)),8)
  expect_error(validate_additive_design(~batch*condition,md),'Only additive')
  expect_error(validate_additive_design(~age+missing+condition,md),'missing variables')
  md$batch <- md$condition
  expect_error(validate_additive_design(~batch+condition,md),'full rank')
})

test_that('design contracts retain categorical covariate levels in contrasts', {
  md <- data.frame(condition=rep(c('C','T'),each=4),batch=rep(c('a','b'),4),
    age=c(24,35,48,50,20,39,51,60),row.names=paste0('s',1:8))
  out <- withr::local_tempdir()
  expect_no_error(write_design_contract(md,~batch+age+condition,list(c('T_vs_C','T','C')),out))
  weights <- read.csv(file.path(out,'contrast_weights.csv'))
  expect_equal(weights$weight[weights$coefficient=='conditionT'],1)
  expect_equal(weights$weight[weights$coefficient=='batchb'],0)
})

test_that('General input consumes shuffled authoritative metadata in count order', {
  root <- if(exists('repo_root')) repo_root else rprojroot::find_root(rprojroot::is_git_root)
  api <- new.env(parent=globalenv()); sys.source(file.path(root,'RNAseq_lib/general_workflow.R'),api)
  tmp <- tempfile();dir.create(tmp);on.exit(unlink(tmp,recursive=TRUE),add=TRUE)
  set.seed(182)
  counts <- matrix(rpois(200*8,100),200,8,dimnames=list(NULL,paste0('s',1:8)))
  write.table(data.frame(gene_name=paste0('g',1:200),counts),file.path(tmp,'counts.tsv'),sep='\t',quote=FALSE,row.names=FALSE)
  md <- data.frame(sample=colnames(counts),condition=rep(c('C','T'),each=4),batch=rep(c('a','b'),4),age=c(24,35,48,50,20,39,51,60))
  write.csv(md[8:1,],file.path(tmp,'samples.csv'),row.names=FALSE)
  cfg <- file.path(tmp,'config.R')
  writeLines(c(paste0('INPUT_FILE <- ',deparse(file.path(tmp,'counts.tsv'))),
    paste0('SAMPLE_METADATA_FILE <- ',deparse(file.path(tmp,'samples.csv'))),
    'BIOTYPE_COL <- NULL','GROUP_LEVELS <- c("C","T")',
    'COMPARISONS <- list(c("T_vs_C","T","C"))','DESIGN_FORMULA <- ~batch+age+condition'),cfg)
  wf <- api$create_general_workflow(cfg,file.path(tmp,'run'),file.path(root,'RNAseq_lib'))
  api$run_general_stage(wf,'input')
  expect_identical(rownames(wf$data$colData),colnames(counts))
  expect_identical(as.character(wf$data$colData$condition),md$condition)
  expect_equal(wf$data$colData$age,md$age)
  weights <- read.csv(file.path(wf$run_dir,'0-Config/contrast_weights.csv'))
  expect_equal(weights$weight[weights$coefficient=='conditionT'],1)
  expect_equal(weights$weight[weights$coefficient=='age'],0)
  expect_error(api$run_general_stage(wf,'report'),'prerequisite')
  cat('\n',file=file.path(tmp,'samples.csv'),append=TRUE)
  expect_error(api$run_general_stage(wf,'qc'),'changed')
})

test_that('empty sets remain part of the actual General overlap output', {
  root <- if(exists('repo_root')) repo_root else rprojroot::find_root(rprojroot::is_git_root)
  code <- new.env();sys.source(file.path(root,'templates/General/pipeline.R'),code)
  e <- new.env(parent=globalenv());e$THRESHOLD_GRID <- data.frame(name='test',p_cutoff=.05,log2fc=1)
  e$DEG_PVALUE_COLUMN <- 'padj';e$DEG_LFC_COLUMN <- 'log2FoldChange'
  yes <- data.frame(gene_name='g1',padj=.01,log2FoldChange=2)
  no <- transform(yes,padj=.7)
  e$deg_by_threshold <- list(test=list(A=yes,B=yes,D=no))
  e$record_general_job <- function(...) invisible(NULL)
  e$plot_deg_upset_pdf <- e$plot_deg_overlap_heatmap_pdf <- function(...) invisible(NULL)
  withr::local_dir(withr::local_tempdir())
  eval(code$general_stage_code$overlap,e)
  expect_equal(nrow(read.csv('3-Visualization/test/DEG_overlap_sig_common_genes.csv')),0)
  expect_equal(read.csv('3-Visualization/test/DEG_overlap_sig_set_sizes.csv')$genes,c(1,1,0))
})

test_that('General overlap stage writes configured expression-reversal outputs', {
  root <- if(exists('repo_root')) repo_root else rprojroot::find_root(rprojroot::is_git_root)
  code <- new.env();sys.source(file.path(root,'templates/General/pipeline.R'),code)
  ids <- c('g_partial_up','g_partial_down','g_not_reversed','g_weak_disease',
    'g_near_normal','g_overshoot')
  result <- function(lfc) data.frame(
    feature_id=ids, gene_name=ids, gene_symbol=toupper(ids),
    log2FoldChange_raw=lfc, lfcSE_raw=.2, pvalue=.001, padj=.002,
    stringsAsFactors=FALSE)
  comparisons <- list(
    c('Disease_vs_Normal','Disease','Normal'),
    c('Intervention_vs_Disease','Intervention','Disease'),
    c('Intervention_vs_Normal','Intervention','Normal'))
  results <- list(
    Disease_vs_Normal=result(c(-2,2,2,.2,-2,2)),
    Intervention_vs_Disease=result(c(1.2,-1.2,-.5,.8,2,-3)),
    Intervention_vs_Normal=result(c(-1,1,1.5,.2,0,-1)))
  e <- new.env(parent=globalenv())
  e$THRESHOLD_GRID <- data.frame(name='standard',p_cutoff=.05,log2fc=1,
    stringsAsFactors=FALSE)
  e$DEG_PVALUE_COLUMN <- 'padj';e$DEG_LFC_COLUMN <- 'log2FoldChange_raw'
  e$deg_by_threshold <- list(standard=lapply(results, mark_deg_by_threshold,
    pvalue_thresh=.05, log2fc_thresh=1, pvalue_column='padj', lfc_column='log2FoldChange_raw'))
  e$RUN_REVERSAL <- TRUE
  e$RUN_REVERSAL_DPM <- TRUE
  e$REVERSAL_DPM_PADJ_CUTOFF <- .05
  e$reversal_definitions <- validate_reversal_analyses(list(
    list(name='fixture_rescue',normal='Normal',disease='Disease',intervention='Intervention')),
    c('Normal','Disease','Intervention'))
  e$REVERSAL_NORMALIZATION_MARGIN <- .1
  e$res_list <- results;e$COMPARISONS <- comparisons
  e$vsd_mat <- matrix(seq_len(length(ids)*6),nrow=length(ids),
    dimnames=list(toupper(ids),paste0('s',1:6)))
  e$colData <- data.frame(condition=factor(rep(c('Normal','Disease','Intervention'),each=2),
    levels=c('Normal','Disease','Intervention')),row.names=paste0('s',1:6))
  e$GROUP_LEVELS <- c('Normal','Disease','Intervention')
  e$group_colors <- c(Normal='#777777',Disease='#CC79A7',Intervention='#56B4E9')
  e$safe_plot_name <- function(x) gsub('[^A-Za-z0-9_.-]+','_',x)
  e$record_general_job <- function(...) invisible(NULL)
  e$plot_deg_upset_pdf <- function(...) invisible(NULL)
  e$plot_deg_overlap_heatmap_pdf <- function(...) invisible(NULL)
  e$plot_reversal_quadrant_pdf <- function(reversal_table, filename, ...) {
    dir.create(dirname(filename), recursive=TRUE, showWarnings=FALSE)
    file.create(filename)
    invisible(NULL)
  }
  e$build_reversal_dpm_table <- function(res_list, comparisons, analysis, ...) {
    build_reversal_dpm_table(
      res_list, comparisons, analysis, dpm_padj_cutoff = .05,
      dpm_fn = function(p_values, scores_direction, constraints_vector) {
        stats::setNames(rowMeans(p_values), rownames(p_values))
      }
    )
  }
  e$plot_expression_heatmap_pdf <- function(mat, filename, ...) {
    dir.create(dirname(filename), recursive=TRUE, showWarnings=FALSE)
    file.create(filename)
    invisible(NULL)
  }
  withr::local_dir(withr::local_tempdir())
  eval(code$general_stage_code$overlap,e)
  candidates <- read.csv('1-DEG/reversal/fixture_rescue/standard/reversal_candidates.csv')
  expect_equal(nrow(candidates),4)
  expect_true(file.exists('1-DEG/reversal/fixture_rescue/standard/reversal_all_genes.csv'))
  expect_true(file.exists('1-DEG/reversal/fixture_rescue/standard/reversal_contrasts.csv'))
  expect_true(file.exists('3-Visualization/standard/Reversal/fixture_rescue/Reversal_quadrant.pdf'))
  expect_true(file.exists('3-Visualization/standard/Reversal/fixture_rescue/Heatmap_reversal_candidates.pdf'))
  dpm_candidates <- read.csv('1-DEG/reversal_dpm/fixture_rescue/reversal_dpm_candidates.csv')
  expect_gt(nrow(dpm_candidates), 0)
  expect_true(file.exists('1-DEG/reversal_dpm/fixture_rescue/reversal_dpm_all_genes.csv'))
  expect_true(file.exists('1-DEG/reversal_dpm/fixture_rescue/reversal_dpm_summary.csv'))
  expect_true(file.exists('1-DEG/reversal_dpm/fixture_rescue/reversal_dpm_contrasts.csv'))
  expect_true(file.exists('3-Visualization/Reversal/fixture_rescue/Reversal_DPM_quadrant.pdf'))
})
