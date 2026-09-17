#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)
layout <- NULL
layout_flag <- which(args == "--layout")
if (length(layout_flag)) {
  if (length(layout_flag) != 1L || layout_flag == length(args)) stop("--layout requires one TSV file.")
  layout <- utils::read.delim(args[[layout_flag + 1L]], stringsAsFactors = FALSE,
                             check.names = FALSE, colClasses = "character")
  args <- args[-c(layout_flag, layout_flag + 1L)]
}
if (!length(args) %in% 2:3) stop("Usage: Rscript tools/export_results.R <run_dir> <delivery_dir> [derivative_dir] [--layout layout.tsv]")
file_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
script <- gsub("~\\+~", " ", sub("^--file=", "", file_arg[[1]]))
repo_root <- dirname(dirname(normalizePath(script, mustWork = TRUE)))
source(file.path(repo_root, "RNAseq_lib", "delivery_utils.R"))
export_results(args[[1]], args[[2]], if (length(args) == 3L) args[[3]] else NULL, layout = layout)
cat("Portable results: ", normalizePath(args[[2]]), "\n", sep = "")
