root <- '/Users/luye/Library/Mobile Documents/com~apple~CloudDocs/Projects/RNAseq-Templates'
source(file.path(root, 'RNAseq_lib/enrichment_utils.R'))
source(file.path(root, 'RNAseq_lib/deg_utils.R'))
set.seed(19)
table <- data.frame(gene_name = as.character(1:200), stat = rnorm(200),
                    pvalue = 1, padj = 1, log2FoldChange_raw = 0)
ranked <- ranked_gene_list(table)
stopifnot(length(ranked) == 200, all(diff(ranked) <= 0))
sets <- list(top = names(ranked)[1:20], bottom = tail(names(ranked), 20),
             distributed = names(ranked)[seq(1, 200, by = 10)],
             huge_raw_small_overlap = c(names(ranked)[50:70], paste0('absent', 1:600)),
             tiny = names(ranked)[1:3])
mapping <- do.call(rbind, lapply(names(sets), function(id) data.frame(gsid = id, gene = sets[[id]])))
reference <- gson::gson(mapping,
                       gsid2name = data.frame(gsid = names(sets), name = names(sets)),
                       keytype = 'ENTREZID')
result <- run_gsea_with_reference(ranked, reference, min_size = 10, max_size = 500, p_cutoff = 0.05, seed = 123)
df <- as.data.frame(result)
cat('GSEA_COMPLETE_NON_DEG_FILTERED_RANK:', length(ranked), '\n')
print(df[, intersect(c('ID', 'setSize', 'input_overlap', 'reference_size', 'NES', 'pvalue', 'p.adjust', 'result_status'), names(df))])
cat('BH max absolute deviation:', max(abs(df$p.adjust - p.adjust(df$pvalue, 'BH')), na.rm = TRUE), '\n')
stopifnot(setequal(df$ID, setdiff(names(sets), 'tiny')),
          isTRUE(all.equal(df$p.adjust, p.adjust(df$pvalue, 'BH'))))
cat('CLUSTERPROFILER:', as.character(packageVersion('clusterProfiler')), '\n')
