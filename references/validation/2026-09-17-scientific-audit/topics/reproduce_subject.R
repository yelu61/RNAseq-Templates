repo <- "/Users/luye/Library/Mobile Documents/com~apple~CloudDocs/Projects/RNAseq-Templates"
setwd("/tmp/rnaseq-audit-20260917-topics")
source(file.path(repo,"RNAseq_lib/timecourse_utils.R"))
# Inspect the actual fitted DESeq2 design instead of exporting contrasts.
extract_deseq2_results <- function(dds, ...) list(actual_design=deparse(DESeq2::design(dds)), ncol=ncol(dds))
set.seed(901)
counts <- matrix(rnbinom(500*12,mu=100,size=5),500,dimnames=list(paste0("g",1:500),paste0("S",1:12)))
meta <- data.frame(time=rep(c("T0","T1"),each=6),patient=rep(paste0("p",1:6),2), row.names=colnames(counts))
cat("REQUESTED SUBJECT COLUMN MISSING\n")
print(run_timepoint_vs_baseline_deseq2(counts,meta,time_col="time",baseline_time="T0",subject_col="patient_id"))
cat("VALID SUBJECT COLUMN\n")
print(run_timepoint_vs_baseline_deseq2(counts,meta,time_col="time",baseline_time="T0",subject_col="patient"))
