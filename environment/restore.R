# Explicit opt-in restoration into a new, isolated library. No global library edits.
# Rscript environment/restore.R /absolute/path/to/new/library [package ...]
args <- commandArgs(trailingOnly = TRUE)
if (!length(args)) stop("Supply an isolated destination library (not your global R library).")
destination <- normalizePath(path.expand(args[1]), mustWork = FALSE)
if (destination %in% normalizePath(.libPaths(), mustWork = FALSE)) stop("Refusing an active/global library.")
if (dir.exists(destination) && length(list.files(destination, all.files = TRUE, no.. = TRUE))) {
  stop("Destination library must be empty; existing files will not be replaced.")
}
dir.create(destination, recursive = TRUE, showWarnings = FALSE)
root <- rprojroot::find_root(rprojroot::has_file("environment/renv.lock"))
lockfile <- file.path(root, "environment/renv.lock")
if (length(args) > 1) {
  lock <- renv::lockfile_read(lockfile)
  selected <- args[-1]
  if (length(setdiff(selected, names(lock$Packages)))) stop("Requested package is absent from the captured lockfile.")
  repeat {
    deps <- unique(sub("[[:space:]]*\\(.*$", "", unlist(lapply(lock$Packages[selected],
      function(x) unlist(x[c("Depends", "Imports", "LinkingTo")], use.names = FALSE)))))
    expanded <- union(selected, intersect(deps, names(lock$Packages)))
    if (setequal(expanded, selected)) break
    selected <- expanded
  }
  lock$Packages <- lock$Packages[selected]
  # Do not query an unrelated, intermittently unavailable R-Forge index when
  # restoring a subset that has no R-Forge packages. Package versions are unchanged.
  if (!any(vapply(lock$Packages, function(x) identical(x$Repository, "R-Forge"), logical(1)))) {
    lock$R$Repositories <- lock$R$Repositories[names(lock$R$Repositories) != "R-Forge"]
  }
  lockfile <- tempfile(fileext = ".lock")
  renv::lockfile_write(lock, lockfile)
}
renv::restore(project = root, library = destination, lockfile = lockfile, prompt = FALSE)
if (length(args) > 1) unlink(lockfile)
