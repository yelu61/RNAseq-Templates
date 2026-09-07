#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)
if (!length(args) %in% 2:3) stop("Usage: Rscript tools/export_results.R <run_dir> <delivery_dir> [derivative_dir]")
file_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
script <- gsub("~\\+~", " ", sub("^--file=", "", file_arg[[1]]))
repo_root <- dirname(dirname(normalizePath(script, mustWork = TRUE)))
source(file.path(repo_root, "RNAseq_lib", "delivery_utils.R"))
export_results(args[[1]], args[[2]], if (length(args) == 3L) args[[3]] else NULL)
cat("Portable results: ", normalizePath(args[[2]]), "\n", sep = "")
