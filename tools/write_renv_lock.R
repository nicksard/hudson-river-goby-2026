# =============================================================================
# tools/write_renv_lock.R
#
# Writes renv.lock: the version of every package the analysis uses, as installed
# on the computer that produced the results. It does not switch the project to
# an renv library, so the way you run the scripts does not change.
#
# Author:          Nick Sard
# Code assistance: Claude (Anthropic)
#
# strataG (08c, a cross-check) and jagsUI (12, optional check) are not needed
# for any reported number and are left out.
#
# Usage:    source("tools/write_renv_lock.R")   # in the RStudio project
# To reinstall these versions elsewhere: renv::restore()
# =============================================================================

packages <- c("vcfR", "adegenet", "ade4", "hierfstat", "pegas", "readxl",
              "dplyr", "tidyr", "tibble", "readr", "stringr", "purrr",
              "ggplot2", "gridExtra", "renv")
missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Not installed: ", paste(missing, collapse = ", "))

renv::snapshot(project = getwd(), packages = packages, prompt = FALSE)
message("renv.lock: R ", getRversion(), ", ",
        length(renv::lockfile_read("renv.lock")$Packages), " packages")
