# Synthetic paired counts and frozen annotation for an offline workflow check.
suppressPackageStartupMessages(library(org.Mm.eg.db))
base <- normalizePath(commandArgs(TRUE)[1], mustWork=TRUE)
dir.create(file.path(base,'data','raw'),recursive=TRUE,showWarnings=FALSE)
dir.create(file.path(base,'workflows','bulk-rnaseq'),recursive=TRUE,showWarnings=FALSE)
x <- AnnotationDbi::select(org.Mm.eg.db, keys=AnnotationDbi::keys(org.Mm.eg.db,keytype='SYMBOL'), columns='ENTREZID', keytype='SYMBOL')
x <- x[!is.na(x$ENTREZID) & !duplicated(x$SYMBOL) & !duplicated(x$ENTREZID),][1:1500,]
set.seed(72)
mu <- matrix(150,1500,6); mu[1:40,4:6] <- 2400; mu[41:80,4:6] <- 10
counts <- matrix(rnbinom(length(mu),mu=c(mu),size=30),1500,6)
colnames(counts) <- c(paste0('C',1:3),paste0('T',1:3))
write.table(data.frame(gene_name=x$SYMBOL,counts),file.path(base,'data','raw','counts.tsv'),sep='\t',row.names=FALSE,quote=FALSE)
sets <- c(list(up=1:40,down=41:80),setNames(split(81:1500,rep(1:71,each=20)),paste0('bg',1:71)))
ref <- list(TERM2GENE=do.call(rbind,lapply(names(sets),function(k)data.frame(term=k,gene=x$ENTREZID[sets[[k]]]))),TERM2NAME=data.frame(term=names(sets),name=c('T cell activation','Inflammatory response',paste('Background',1:71)),ONTOLOGY='BP'))
saveRDS(ref,file.path(base,'workflows','bulk-rnaseq','reference.rds'))
cfg <- c(paste0('INPUT_FILE <- ',deparse(file.path(base,'data','raw','counts.tsv'))),'BIOTYPE_COL <- NULL','SAMPLE_NAMES <- c("C1","C2","C3","T1","T2","T3")','GROUPS <- rep(c("C","T"), each=3)','GROUP_LEVELS <- c("C","T")','PAIR_ID <- rep(c("P1","P2","P3"),2)','COMPARISONS <- list(c("T_vs_C","T","C"),c("C_vs_T","C","T"))','THRESHOLD_GRID <- data.frame(name=c("adjusted","nominal","zero"),p_cutoff=c(.05,.1,1e-100),log2fc=c(1,.5,99),p_column=c("padj","pvalue","padj"))','DEFAULT_THRESHOLD <- "adjusted"','RUN_TF_ANALYSIS <- FALSE','RUN_TME <- FALSE','GENERATE_HTML_REPORT <- FALSE',paste0('KEY_GENES <- ',paste(deparse(x$SYMBOL[1:2]),collapse='')),paste0('custom_gene_sets <- ',paste(deparse(list(up=x$SYMBOL[1:20],down=x$SYMBOL[41:60])),collapse='')),paste0('GO_REFERENCE <- ',deparse(file.path(base,'workflows','bulk-rnaseq','reference.rds'))),paste0('KEGG_REFERENCE <- ',deparse(file.path(base,'workflows','bulk-rnaseq','reference.rds'))))
writeLines(cfg,file.path(base,'workflows','bulk-rnaseq','config.R'))
