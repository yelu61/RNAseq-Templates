args <- commandArgs(TRUE)
root <- normalizePath(args[1]); project <- normalizePath(args[2])
source(file.path(root,'RNAseq_lib/general_workflow.R'))
source(file.path(root,'RNAseq_lib/delivery_utils.R'))
parent <- file.path(project,'analysis/runs/bulk-rnaseq__cli')
notebook <- file.path(project,'analysis/runs/bulk-rnaseq__notebook')
a <- load_general_workflow(parent); b <- load_general_workflow(notebook)
stopifnot(all(a$status$status %in% c('completed','disabled')),all(b$status$status %in% c('completed','disabled')))
stopifnot(isTRUE(all.equal(a$data$res_list,b$data$res_list)),
          isTRUE(all.equal(a$data$vsd_mat,b$data$vsd_mat)),
          isTRUE(all.equal(a$data$gsva_stats,b$data$gsva_stats)),
          isTRUE(all.equal(a$data$ora_threshold$summary,b$data$ora_threshold$summary)))
for (comparison in names(a$data$gsea_results)) for (db in c('go','kegg')) {
  stopifnot(isTRUE(all.equal(as.data.frame(a$data$gsea_results[[comparison]][[db]]),
                            as.data.frame(b$data$gsea_results[[comparison]][[db]]))))
}
stopifnot(file.exists(file.path(parent,'RNAseq_report.html')),
          file.exists(file.path(notebook,'RNAseq_report.html')),
          file.info(file.path(parent,'RNAseq_report.html'))$size > 10000)
# Both entrypoints consume a shuffled source table and freeze the actual model.
stopifnot(identical(rownames(a$data$colData),colnames(a$data$countData)),
          identical(as.character(a$data$colData$pair_id),rep(paste0('P',1:3),2)))
weights <- read.csv(file.path(parent,'0-Config/contrast_weights.csv'))
stopifnot(weights$weight[weights$comparison=='T_vs_C' & weights$coefficient=='conditionT']==1,
          weights$weight[weights$comparison=='C_vs_T' & weights$coefficient=='conditionT']==-1)
manifest <- read.csv(file.path(parent,'run_manifest.csv'))
manifest_nb <- read.csv(file.path(notebook,'run_manifest.csv'))
stopifnot(manifest$inputs_complete, manifest$analysis_signature==manifest_nb$analysis_signature,
          manifest$backend_signature==manifest_nb$backend_signature)
for(tier in a$data$THRESHOLD_GRID$name) for(comp in names(a$data$res_list)) {
  filtered <- read.csv(file.path(parent,'1-DEG',tier,paste0('DEG_results_',comp,'.csv')))
  marked <- read.csv(file.path(parent,'1-DEG','marked',tier,paste0('DESeq2_marked_',comp,'.csv')))
  stopifnot(all(filtered$significance %in% c('Up','Down')),nrow(marked)==1500,
            file.exists(file.path(parent,'3-Visualization',tier,paste0('Volcano_',comp,'.pdf'))))
  if(tier=='zero') stopifnot(nrow(filtered)==0)
}
status <- read.csv(file.path(parent,'2-GSEA/ORA_job_status.csv'))
stopifnot(nrow(status)==36, !any(status$status=='failed'),
          all(status$status[status$threshold=='zero']=='not_applicable'))
# Compare the machine-readable GSVA table against an independent paired test.
scores <- a$data$gsva_scores
manual_p <- vapply(rownames(scores),function(g) t.test(scores[g,1:3],scores[g,4:6],paired=TRUE)$p.value,numeric(1))
stopifnot(isTRUE(all.equal(a$data$gsva_stats$p,rep(manual_p,each=2),check.attributes=FALSE)),
          isTRUE(all.equal(a$data$gsva_stats$p.adj,p.adjust(a$data$gsva_stats$p,'BH'))))
files_before <- list.files(parent,recursive=TRUE,full.names=TRUE)
hashes_before <- tools::md5sum(files_before)
zero <- data.frame(name='zero_only',p_cutoff=1e-100,log2fc=99,p_column='padj')
derivative <- file.path(project,'analysis/runs/bulk-rnaseq__derivative')
wf <- derive_general_workflow(parent,derivative,overrides=list(THRESHOLD_GRID=zero,
  DEFAULT_THRESHOLD='zero_only',KEY_GENES=a$data$KEY_GENES[1],
  custom_gene_sets=list(revised=rownames(a$data$vsd_mat)[1:12])))
stopifnot(wf$status$status[wf$status$stage=='model']=='reused',
          wf$status$status[wf$status$stage=='gsea']=='reused',
          wf$status$status[wf$status$stage=='gsva']=='completed',
          isTRUE(all.equal(wf$data$res_list,a$data$res_list)),
          identical(tools::md5sum(files_before),hashes_before))
stopifnot(inherits(try(derive_general_workflow(parent,file.path(project,'invalid'),list(DESIGN_FORMULA=~1)),silent=TRUE),'try-error'))
# A manager scaffold's README survives the first export.
out <- file.path(project,'results')
dir.create(out,showWarnings=FALSE)
if(!file.exists(file.path(out,'README.md'))) writeLines('Project results documentation.',file.path(out,'README.md'))
readme <- tools::md5sum(file.path(out,'README.md'))
export_results(parent,out)
stopifnot(identical(tools::md5sum(file.path(out,'README.md')),readme))
combined <- file.path(project,'results-derived')
export_results(parent,combined,derivative)
moveto <- file.path(project,'relocated-delivery')
stopifnot(file.rename(combined,moveto))
m <- read.delim(file.path(moveto,'MANIFEST.tsv'),check.names=FALSE)
stopifnot(all(tools::md5sum(file.path(moveto,m$path))==m$md5),
          !any(m$threshold %in% c('adjusted','nominal','zero')),
          any(m$stage=='model'),any(m$stage=='gsea'),
          !any(grepl('Heatmap_topDEGs|ORA.*[.]pdf|compareCluster',m$path)),
          all(!nzchar(Sys.readlink(file.path(moveto,m$path)))) )
html <- paste(readLines(file.path(moveto,'README.html')),collapse='\n')
links <- regmatches(html,gregexpr('href="[^"]+"',html))[[1]]
links <- sub('^href="','',sub('"$','',links))
links <- links[!startsWith(links,'#')]
stopifnot(all(file.exists(file.path(moveto,utils::URLdecode(links)))))
cat('PASS: CLI/notebook model and downstream numerical parity; all 36 ORA jobs; paired GSVA; HTML report rendered;\n')
cat('PASS: zero-result derivative reuses model/GSEA, preserves parent bytes, replaces stale outputs;\n')
cat('PASS: complete delivery survives relocation, preserves README, links and checksums.\n')
