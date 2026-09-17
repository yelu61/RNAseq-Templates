root <- '/Users/luye/Library/Mobile Documents/com~apple~CloudDocs/Projects/RNAseq-Templates'
source(file.path(root,'RNAseq_lib/deg_utils.R'))
source(file.path(root,'templates/General/pipeline.R'))
out <- '/tmp/rnaseq-audit-20260917-deg/overlap-stage'
dir.create(out,showWarnings=FALSE);setwd(out)
THRESHOLD_GRID<-data.frame(name='standard',p_cutoff=.05,log2fc=1)
DEFAULT_THRESHOLD<-'standard'
DEG_PVALUE_COLUMN<-'padj';DEG_LFC_COLUMN<-'log2FoldChange_raw'
res_list <- list(A_vs_C=data.frame(gene_name='G1',padj=.001,log2FoldChange_raw=2),B_vs_C=data.frame(gene_name='G1',padj=.001,log2FoldChange_raw=2),D_vs_C=data.frame(gene_name='G1',padj=.8,log2FoldChange_raw=.1))
deg_by_threshold<-build_deg_threshold_sets(res_list,THRESHOLD_GRID,lfc_column=DEG_LFC_COLUMN)
# Isolate only graphics calls; numeric selection and CSV writer execute real stage code unchanged.
plot_deg_upset_pdf<-function(...)invisible(NULL)
plot_deg_overlap_heatmap_pdf<-function(...)invisible(NULL)
record_general_job<-function(...)print(list(...))
eval(general_stage_code$overlap)
cat('Configured comparison names:',names(res_list),'\n')
cat('Returned nonempty sets:',names(build_deg_gene_sets(res_list,.05,1,lfc_column=DEG_LFC_COLUMN)),'\n')
cat('Actual stage common_genes.csv:\n')
print(read.csv('3-Visualization/standard/DEG_overlap_sig_common_genes.csv'))
cat('Expected intersection across all configured comparisons: character(0)\n')
