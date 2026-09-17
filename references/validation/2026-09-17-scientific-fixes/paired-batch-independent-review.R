root <- '/Users/luye/Library/Mobile Documents/com~apple~CloudDocs/Projects/RNAseq-Templates'
for (f in c('io_utils.R','design_utils.R','plot_utils.R','pathway_utils.R','limma_voom_utils.R')) source(file.path(root,'RNAseq_lib',f))
set.seed(44)
m <- data.frame(sample=paste0('s',1:8),condition=factor(rep(c('C','T'),each=4),levels=c('C','T')),
 pair_id=factor(rep(paste0('p',1:4),2)),batch=factor(c('B1','B1','B2','B2','B2','B1','B1','B2')))
rownames(m)<-m$sample
values <- 2*(m$condition=='T') + 1.5*(m$batch=='B2') + rep(c(1,8,-3,4),2) + rnorm(8,0,.4)
scores <- rbind(A=values,B=values+rnorm(8,0,.2));colnames(scores)<-m$sample
model <- ~pair_id+batch+condition
out <- pathway_group_comparison(scores, setNames(as.character(m$condition),m$sample), c('C','T'),list(c('C','T')),
 pair_id=setNames(as.character(m$pair_id),m$sample),sample_metadata=m[8:1,],design_formula=model)
reversed <- pathway_group_comparison(scores[,8:1],setNames(as.character(m$condition),m$sample), c('C','T'),list(c('C','T')),
 pair_id=setNames(as.character(m$pair_id),m$sample),sample_metadata=m,design_formula=model)
for(i in 1:2) {
 m$y <- scores[i,]
 f <- summary(lm(y~pair_id+batch+condition,m))$coefficients['conditionT',]
 stopifnot(abs(out$delta[i]-f[1])<1e-10, abs(out$se[i]-f[2])<1e-10, abs(out$p[i]-f[4])<1e-10)
}
stopifnot(isTRUE(all.equal(out,reversed,tolerance=1e-10)))
dir.create('/tmp/rnaseq-fix-deg-20260917/design-final',showWarnings=FALSE)
write_design_contract(m,model,list(c('T_vs_C','T','C')),'/tmp/rnaseq-fix-deg-20260917/design-final')
w <- read.csv('/tmp/rnaseq-fix-deg-20260917/design-final/contrast_weights.csv')
stopifnot(w$weight[w$coefficient=='conditionT']==1,all(w$weight[w$coefficient!='conditionT']==0))
print(out[,c('Pathway','delta','se','p','df','n')])
cat('PASS paired+batch score models match independent lm and remain invariant to sample/metadata order; design contract direction is T-C.\n')
