#!/usr/bin/env Rscript
# Derive threshold/gene-set/plot outputs from a completed shared General workflow.
# Rscript visualize_results.R RUN_DIR DERIVATIVE_DIR OVERRIDES.R
# OVERRIDES.R defines overrides <- list(KEY_GENES = c(...), ...).
file_arg <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
file_arg <- gsub("~\\+~", " ", file_arg)
args <- commandArgs(TRUE)
if (length(args) != 3L) stop("Usage: visualize_results.R RUN_DIR DERIVATIVE_DIR OVERRIDES.R")
lib_dir <- Sys.getenv("RNASEQ_LIB_DIR")
if (!nzchar(lib_dir)) lib_dir <- file.path(dirname(normalizePath(file_arg[1])), "..", "..", "RNAseq_lib")
source(file.path(lib_dir, "general_workflow.R"))
settings <- new.env(parent = baseenv())
sys.source(normalizePath(args[3], mustWork = TRUE), settings)
if (!exists("overrides", settings, inherits = FALSE)) stop("OVERRIDES.R must define overrides <- list(...).")
workflow <- derive_general_workflow(args[1], args[2], settings$overrides)
print(workflow$status)
