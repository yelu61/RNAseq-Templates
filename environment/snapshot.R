# Capture the installed dependency closure used for validation; never installs.
# Run from the repository root: Rscript environment/snapshot.R
args <- commandArgs(trailingOnly = TRUE)
root <- normalizePath(if (length(args)) args[[1]] else ".", mustWork = TRUE)
if (!requireNamespace("renv", quietly = TRUE)) stop("renv is required to capture a lockfile.")
config <- new.env(parent = baseenv())
for (expression in parse(file.path(root, "install_dependencies.R"))) {
  if (is.call(expression) && identical(expression[[1]], as.name("<-")) &&
      as.character(expression[[2]]) %in% c("cran_packages", "bioc_packages")) eval(expression, config)
}
requested <- unique(c(config$cran_packages, config$bioc_packages, "estimate", "IOBR", "renv",
                      "dorothea", "viper"))
installed <- installed.packages()
available <- requested[requested %in% rownames(installed)]
missing <- setdiff(requested, available)
out <- file.path(root, "environment")
write.csv(data.frame(package = requested, available = requested %in% available),
          file.path(out, "coverage.csv"), row.names = FALSE)
repos <- c(CRAN = "https://cloud.r-project.org", "R-Forge" = "https://R-Forge.R-project.org",
           BioCsoft = "https://bioconductor.org/packages/3.23/bioc",
           BioCann = "https://bioconductor.org/packages/3.23/data/annotation",
           BioCexp = "https://bioconductor.org/packages/3.23/data/experiment")
renv::snapshot(project = root, library = .libPaths(), lockfile = file.path(out, "renv.lock"),
               packages = available, repos = repos, prompt = FALSE, force = TRUE)
writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo.txt"))
if (length(missing)) message("NOT LOCKED (not installed): ", paste(missing, collapse = ", "))
