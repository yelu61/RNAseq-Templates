root <- '/Users/luye/Library/Mobile Documents/com~apple~CloudDocs/Projects/RNAseq-Templates'
source(file.path(root, 'RNAseq_lib/enrichment_utils.R'))
db <- org.Hs.eg.db::org.Hs.eg.db
ids <- head(AnnotationDbi::keys(db, keytype = 'ENTREZID'), 400)
tab <- AnnotationDbi::select(db, keys = ids, columns = 'SYMBOL', keytype = 'ENTREZID')
tab <- tab[!is.na(tab$SYMBOL) & !duplicated(tab$SYMBOL) & !duplicated(tab$ENTREZID), ]
tab <- head(tab, 100)
reference <- data.frame(term = c(rep('target', 20), rep('other', 80)), gene = tab$ENTREZID)
job <- run_ora_job(tab$SYMBOL[1:8], db, universe = tab$ENTREZID,
  database = 'KEGG', reference = reference, p_cutoff = 1, q_cutoff = 1)
cat('ORA_STATUS:', job$status, '\n')
print(as.data.frame(job$result))
expected <- phyper(7, 20, 80, 8, lower.tail = FALSE)
observed <- as.data.frame(job$result)$pvalue[as.data.frame(job$result)$ID == 'target']
cat('Independent hypergeometric p:', expected, '\n')
cat('Absolute difference:', abs(observed - expected), '\n')
stopifnot(length(observed) == 1, isTRUE(all.equal(observed, expected)))
cat('Result universe:', length(job$result@universe), '\n')
