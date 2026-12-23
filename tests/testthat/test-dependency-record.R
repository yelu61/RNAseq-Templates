test_that("ActivePathways is present in the installer and lock record", {
  root <- if (exists("repo_root")) repo_root else rprojroot::find_root(rprojroot::is_git_root)
  installer <- paste(readLines(file.path(root, "install_dependencies.R"), warn = FALSE), collapse = "\n")
  lock <- jsonlite::fromJSON(file.path(root, "environment", "renv.lock"), simplifyVector = FALSE)

  expect_match(installer, '"ActivePathways"')
  expect_true("ActivePathways" %in% names(lock$Packages))
  expect_identical(lock$Packages$ActivePathways$Version, "2.0.6")
  expect_identical(lock$Packages$ActivePathways$Repository, "CRAN")
  expect_true(all(c("data.table", "ggplot2") %in% lock$Packages$ActivePathways$Imports))
})
