#!/usr/bin/env Rscript
# The notebook and CLI use the same stateful stages in General/pipeline.R.
# Rscript run_analysis.R CONFIG.R [RUN_DIR]
# Relative input/reference paths are resolved from RUN_DIR (default: current directory).
options(stringsAsFactors = FALSE)
invocation_dir <- normalizePath(getwd(), mustWork = TRUE)
file_arg <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
file_arg <- gsub("~\\+~", " ", file_arg)
script_dir <- if (length(file_arg)) dirname(normalizePath(file_arg[1])) else invocation_dir
user_args <- commandArgs(TRUE)
config_path <- if (length(user_args)) normalizePath(path.expand(user_args[1]), mustWork = FALSE) else file.path(script_dir, "config.R")
run_dir <- if (length(user_args) >= 2) user_args[2] else invocation_dir
# ---- Resolve RNAseq_lib -------------------------------------------------------
lib_dir <- Sys.getenv("RNASEQ_LIB_DIR", unset = NA_character_)
if (is.na(lib_dir) || !dir.exists(lib_dir)) {
  if (dir.exists(file.path(invocation_dir, "RNAseq_lib"))) {
    lib_dir <- file.path(invocation_dir, "RNAseq_lib")
  } else if (dir.exists(file.path(script_dir, "RNAseq_lib"))) {
    lib_dir <- file.path(script_dir, "RNAseq_lib")
  } else {
    repo_root <- tryCatch(rprojroot::find_root(rprojroot::is_git_root, path = script_dir), error = function(e) NA_character_)
    if (!is.na(repo_root) && dir.exists(file.path(repo_root, "RNAseq_lib"))) {
      lib_dir <- file.path(repo_root, "RNAseq_lib")
    } else if (dir.exists(file.path(dirname(script_dir), "RNAseq_lib"))) {
      lib_dir <- file.path(dirname(script_dir), "RNAseq_lib")
    } else {
      stop("Could not locate RNAseq_lib. Set RNASEQ_LIB_DIR or run from a project ",
           "that has RNAseq_lib/ alongside run_analysis.R.")
    }
  }
}
cat("RNAseq_lib  :", normalizePath(lib_dir), "\n\n")

source(file.path(lib_dir, "general_workflow.R"))
workflow <- create_general_workflow(config_path, run_dir, lib_dir)
run_general_workflow(workflow)
print(workflow$status)
