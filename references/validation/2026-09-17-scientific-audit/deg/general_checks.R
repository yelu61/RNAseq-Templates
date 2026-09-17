options(stringsAsFactors=FALSE)
root <- '/Users/luye/Library/Mobile Documents/com~apple~CloudDocs/Projects/RNAseq-Templates'
source(file.path(root,'RNAseq_lib/deg_utils.R'))
source(file.path(root,'RNAseq_lib/io_utils.R'))
suppressPackageStartupMessages(library(DESeq2))
set.seed(174)
cat('A. General arbitrary DESIGN_FORMULA + simple group contrast:\n')
meta <- expand.grid(rep=1:4,condition=c('C','T'),batch=c('B1','B2'))
rownames(meta) <- paste0('S',1:nrow(meta));meta$condition<-factor(meta$condition);meta$batch<-factor(meta$batch)
ct <- matrix(rnbinom(2000*nrow(meta),mu=100,size=50),2000,nrow(meta),dimnames=list(paste0('g',1:2000),rownames(meta)))
for(i in 1:nrow(meta)) {
 mu <- if(meta$condition[i]=='C') 100 else if(meta$batch[i]=='B1') 400 else 25
 ct[1:100,i] <- rnbinom(100,mu=mu,size=100)
}
dds <- run_deseq2_model(ct,meta,~batch*condition)
r <- extract_deseq2_results(dds,list(c('T_vs_C','T','C')),shrink_type=NULL)[[1]]
print(resultsNames(dds))
contrast <- c(0,0,1,.5)
averaged <- as.data.frame(results(dds,contrast=contrast))
i<-match('g1',r$gene_name)
print(data.frame(gene='g1',exported_LFC=r$log2FoldChange_raw[i],reference_batch_true_LFC=2,equal_batch_average_LFC=averaged['g1','log2FoldChange'],equal_batch_average_padj=averaged['g1','padj']))
cat('\nB. lfcThreshold not used; pointwise effect cutoff is post hoc selection:\n')
# 8 sample balanced single contrast; most genes have a precisely measured true effect below LFC cutoff.
set.seed(175)
meta2 <- data.frame(condition=factor(rep(c('C','T'),each=12)));rownames(meta2)<-paste0('S',1:24)
ct2 <- matrix(rnbinom(3000*24,mu=500,size=100),3000,24,dimnames=list(paste0('g',1:3000),rownames(meta2)))
ct2[1:100,13:24]<-matrix(rnbinom(100*12,mu=500*2^1.05,size=100),100,12)
dds2<-run_deseq2_model(ct2,meta2,~condition)
r2<-extract_deseq2_results(dds2,list(c('T_vs_C','T','C')),shrink_type=NULL)[[1]]
marked<-mark_deg_by_threshold(r2,.05,1,pvalue_column='padj',lfc_column='log2FoldChange_raw')
effecttest<-as.data.frame(results(dds2,contrast=c('condition','T','C'),lfcThreshold=1,altHypothesis='greaterAbs',alpha=.05))
cat('padj<.05 + point LFC>1 selected:',sum(marked$significance!='Not_Sig'),'\n')
cat('hypothesis |true LFC|>1 padj<.05:',sum(effecttest$padj<.05,na.rm=TRUE),'\n')
cat('\nC. Symbol collisions choose one row rather than infer symbol-level total:\n')
x<-data.frame(gene_name=c('X','X','Y'),C1=c(100,10,50),C2=c(100,10,50),T1=c(10,100,50),T2=c(10,100,50))
b<-build_count_matrix(x,'gene_name',c('C1','C2','T1','T2'),c('C1','C2','T1','T2'),duplicate_report_file='/tmp/rnaseq-audit-20260917-deg/duplicate_report.csv')
a<-build_count_matrix(x[c(2,1,3),],'gene_name',c('C1','C2','T1','T2'),c('C1','C2','T1','T2'))
print(b['X',]);print(a['X',]);print(read.csv('/tmp/rnaseq-audit-20260917-deg/duplicate_report.csv'))
cat('\nSession:\n');print(sessionInfo())
