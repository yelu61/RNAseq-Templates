repo <- "/Users/luye/Library/Mobile Documents/com~apple~CloudDocs/Projects/RNAseq-Templates"
work <- "/tmp/rnaseq-audit-20260917-topics"
source(file.path(repo,"RNAseq_lib/tme_utils.R"))
d <- readxl::read_excel(file.path(work,"charoentong_mmc3.xlsx"),skip=2)
normalize <- function(x) {
  x <- gsub("memeory","memory",trimws(x),fixed=TRUE)
  x <- gsub(" +"," ",x)
  x <- sub("^NK CD56bright cell$","CD56bright natural killer cell",x)
  x <- sub("^NK CD56dim cell$","CD56dim natural killer cell",x)
  x
}
orig <- lapply(split(d$Metagene,normalize(d[["Cell type"]])),function(x) unique(trimws(x)))
stopifnot(length(orig)==28,length(immune_gene_sets)==28)
audit <- do.call(rbind,lapply(names(immune_gene_sets),function(n) {
  a <- unique(immune_gene_sets[[n]]); b <- orig[[normalize(n)]]
  stopifnot(length(b)>0)
  data.frame(cell_type=n,original_n=length(b),template_n=length(a),shared=length(intersect(a,b)),
    removed_n=length(setdiff(b,a)),added_n=length(setdiff(a,b)),equal=setequal(a,b),
    removed=paste(setdiff(b,a),collapse=";"),added=paste(setdiff(a,b),collapse=";"))
}))
write.csv(audit,file.path(work,"signature_original_vs_template.csv"),row.names=FALSE)
print(audit[,1:7],row.names=FALSE)
cat("Exact matched signatures:",sum(audit$equal),"/",nrow(audit),"\n")
cat("Original total gene entries:",sum(lengths(orig)),"Template:",sum(lengths(immune_gene_sets)),"\n")
cat("Original unique genes:",length(unique(unlist(orig))),"Template:",length(unique(unlist(immune_gene_sets))),"\n")
print(tools::md5sum(file.path(work,"charoentong_mmc3.xlsx")))
