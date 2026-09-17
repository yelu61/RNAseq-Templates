root <- '/Users/luye/Library/Mobile Documents/com~apple~CloudDocs/Projects/RNAseq-Templates'
outdir <- '/tmp/rnaseq-audit-20260917-pathways'
source(file.path(root, 'RNAseq_lib/report_utils.R'))
source(file.path(root, 'RNAseq_lib/enrichment_utils.R'))
qmd <- readLines(file.path(root, 'reports/analysis_report.qmd'))
start <- grep('^ora_top_terms <- function', qmd)
end <- start + which(qmd[(start + 1):length(qmd)] == '}')[1]
eval(parse(text = qmd[start:end]))
gsea_dir <- file.path(outdir, 'report_fixture', '2-GSEA')
dir.create(file.path(gsea_dir, 'standard'), recursive = TRUE, showWarnings = FALSE)
primary_threshold <- function() 'standard'
target <- data.frame(ID = 'GO:1', Description = 'Intended comparison only', Count = 6, p.adjust = 0.02)
other <- data.frame(ID = 'GO:2', Description = 'Different comparison only', Count = 9, p.adjust = 0.001)
write.csv(target, file.path(gsea_dir, 'standard', 'GO_ORA_UP_A_vs_C.csv'), row.names = FALSE)
write.csv(other, file.path(gsea_dir, 'standard', 'GO_ORA_UP_B_A_vs_C.csv'), row.names = FALSE)
cat('ORA_REPORT_WRONG_COMPARISON\n')
print(ora_top_terms('A_vs_C'))
stopifnot(nrow(ora_top_terms('A_vs_C')) == 2)

gsea <- data.frame(ID = 'GO:1', Description = 'Known term', NES = 2, pvalue = 0.001, p.adjust = 0.01)
write_gsea_tables(gsea, file.path(gsea_dir, 'GSEA_GO_A_vs_C.csv'))
# Run the complete current report source, including the _quality.csv exclusion.
# An earlier isolated-regex suspicion was withdrawn after tracing this block.
gsea_start <- grep('^gsea_files <- list.files', qmd)
gsea_end <- grep('^contrasts_gsea <- unique', qmd)
eval(parse(text = qmd[gsea_start:gsea_end]))
cat('GSEA_REPORT_CONTRASTS_QUALITY_CORRECTLY_EXCLUDED:', paste(contrasts_gsea, collapse = ', '), '\n')
stopifnot(identical(contrasts_gsea, 'A_vs_C'))
