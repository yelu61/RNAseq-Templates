#!/usr/bin/env Rscript
# Paired post-stage. The Python launcher stages outputs and verifies both parents.
args <- commandArgs(trailingOnly=TRUE)
if (length(args)!=2L) stop("Expected a verified job JSON and an empty staging directory.")
job <- jsonlite::read_json(args[1],simplifyVector=FALSE)
source(file.path(Sys.getenv("RNASEQ_LIB_DIR"),"xenograft_utils.R"))
integrate_xenograft(job,args[2])
