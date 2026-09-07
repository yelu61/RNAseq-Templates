root_general <- if (exists('repo_root')) repo_root else rprojroot::find_root(rprojroot::is_git_root)
general_api <- new.env(parent = globalenv())
sys.source(file.path(root_general, 'RNAseq_lib', 'general_workflow.R'), general_api)

new_test_workflow <- function(base, extra = character()) {
  dir.create(base, recursive = TRUE, showWarnings = FALSE)
  config <- file.path(base, 'config.R')
  writeLines(c(paste0('INPUT_FILE <- ', deparse(file.path(root_general, 'examples/demo_data/demo_counts.tsv'))), extra), config)
  general_api$create_general_workflow(config, file.path(base, 'run'), file.path(root_general, 'RNAseq_lib'))
}

test_that('workflow settings are isolated and invalid statistical choices fail early', {
  base <- tempfile(); on.exit(unlink(base, recursive=TRUE), add=TRUE)
  wf <- new_test_workflow(base, 'KEY_GENES <- "A"')
  expect_identical(wf$data$KEY_GENES, 'A')
  expect_identical(wf$data$DESEQ_ALPHA, .1)
  expect_error(new_test_workflow(paste0(base, '-bad'), 'PAIRWISE_TEST_METHOD <- "ttest"'), 'Unsupported')
  unlink(paste0(base, '-bad'), recursive=TRUE)
  expect_error(general_api$run_general_stage(wf, 'qc'), 'prerequisite')
  expect_error(general_api$run_general_stage(wf, 'typo'), 'Unknown')
})

test_that('failed stages persist their error, and changed inputs invalidate reuse', {
  base <- tempfile(); on.exit(unlink(base, recursive=TRUE), add=TRUE)
  wf <- new_test_workflow(base)
  previous <- general_api$.general_load_packages
  general_api$.general_load_packages <- function(e) invisible(NULL)
  on.exit(general_api$.general_load_packages <- previous, add=TRUE)
  wf$code$input <- quote(stop('fixture computation failure'))
  expect_error(general_api$run_general_stage(wf, 'input'), 'fixture computation failure')
  saved <- general_api$load_general_workflow(wf$run_dir)
  expect_equal(saved$status$status[1], 'failed')
  expect_match(saved$status$reason[1], 'fixture computation failure')
  cat('\nKEY_GENES <- "changed"\n', file=wf$config_path, append=TRUE)
  expect_error(general_api$load_general_workflow(wf$run_dir), 'changed')
})

test_that('OrgDb connection is reopened rather than serialized into checkpoints', {
  skip_if_not_installed('org.Mm.eg.db')
  base <- tempfile(); on.exit(unlink(base, recursive=TRUE), add=TRUE)
  wf <- new_test_workflow(base)
  wf$data$org_db <- getExportedValue('org.Mm.eg.db','org.Mm.eg.db')
  expect_error(general_api$.general_save_state(wf), NA)
  expect_false(is.null(wf$data$org_db))
  saved <- general_api$load_general_workflow(wf$run_dir)
  expect_null(saved$data$org_db)
  expect_true(AnnotationDbi::dbfile(wf$data$org_db) %in% names(saved$source_md5))
})

test_that('plots accept saved global GSVA adjustments in tibble facets', {
  plot_env <- new.env(parent = globalenv())
  sys.source(file.path(root_general, 'RNAseq_lib', 'plot_utils.R'), plot_env)
  values <- tibble::tibble(Signature=c('A','A','B','B'), score=c(1,2,3,4))
  stats <- data.frame(Signature=c('A','B'), group1='C',group2='T',p.adj=c(.012,.21))
  prepared <- plot_env$.prepare_plot_stat_table(stats,values,'score','Signature')
  expect_equal(prepared$p.adj,stats$p.adj)
  expect_true(all(is.finite(prepared$y.position)))
})

test_that('identical DEG sets produce a valid constant Jaccard heatmap', {
  out <- tempfile(fileext='.pdf'); on.exit(unlink(out),add=TRUE)
  expect_error(plot_deg_overlap_heatmap_pdf(list(A=c('x','y'),B=c('x','y')),out), NA)
  expect_gt(file.info(out)$size,0)
})

test_that('summary rendering honors a title change without invoking model code', {
  code <- new.env(); sys.source(file.path(root_general,'templates/General/pipeline.R'),code)
  env <- list2env(list(REPORT_TITLE='Revised study summary',SPECIES='mouse',
    countData=matrix(1,2,4),SAMPLE_EXCLUDE=character(),colData=data.frame(condition=c('C','C','T','T')),
    DESIGN_FORMULA=~condition,DEG_PVALUE_COLUMN='padj',DEFAULT_DEG_PVALUE_COLUMN='padj',
    DEG_LFC_COLUMN='log2FoldChange_raw',GSEA_RANK_COLUMN='stat',PAIRWISE_TEST_METHOD='t.test',
    PAIRWISE_P_ADJUST_METHOD='BH',MIN_COUNT=10,min_replicates=2,DEFAULT_THRESHOLD='primary',
    DEG_P_CUTOFF=.05,DEG_LFC_CUTOFF=1,default_res_list=list(),RUN_TME=FALSE,
    SCAFFOLD_REPORT_INTERPRETATION=FALSE,GENERATE_HTML_REPORT=FALSE),parent=globalenv())
  withr::local_dir(withr::local_tempdir())
  invisible(capture.output(eval(code$general_stage_code$report,env)))
  expect_match(paste(readLines('Analysis_summary.txt'),collapse='\n'),'Revised study summary',fixed=TRUE)
})
