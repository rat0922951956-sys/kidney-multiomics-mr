#!/usr/bin/env Rscript
# ------------------------------------------------------------------------------
# 00_check_env.R
# Verify R package dependencies for kidney_multiomics_public and print exact
# CRAN / Bioconductor / GitHub installation commands for any missing packages.
# ------------------------------------------------------------------------------

required_pkgs <- data.frame(
  package = c(
    "TwoSampleMR",
    "MendelianRandomization",
    "coloc",
    "ieugwasr",
    "data.table",
    "dplyr",
    "ggplot2",
    "optparse",
    "clusterProfiler",
    "Seurat",
    "readxl",
    "CellChat",
    "ComplexHeatmap"
  ),
  source = c(
    "GitHub:MRCIEU/TwoSampleMR",
    "CRAN",
    "CRAN",
    "CRAN",
    "CRAN",
    "CRAN",
    "CRAN",
    "CRAN",
    "Bioconductor",
    "CRAN",
    "CRAN",
    "GitHub:jinworks/CellChat",
    "Bioconductor"
  ),
  tier = c(
    "Core_MR",
    "Core_MR",
    "Core_Coloc",
    "Core_MR",
    "Core_IO",
    "Core_IO",
    "Core_Viz",
    "Core_CLI",
    "Downstream_Pathway",
    "Downstream_scRNA",
    "Core_IO",
    "Downstream_scRNA",
    "Downstream_Viz"
  ),
  stringsAsFactors = FALSE
)

check_one <- function(pkg) {
  is_ok <- requireNamespace(pkg, quietly = TRUE)
  ver <- if (is_ok) as.character(utils::packageVersion(pkg)) else NA_character_
  list(installed = is_ok, version = ver)
}

status_list <- lapply(required_pkgs$package, check_one)
required_pkgs$installed <- vapply(status_list, `[[`, logical(1), "installed")
required_pkgs$version   <- vapply(status_list, `[[`, character(1), "version")

cat("\n=== R Environment Check (R ", R.version.string, ") ===\n", sep = "")
print(required_pkgs, row.names = FALSE)

missing <- required_pkgs[!required_pkgs$installed, ]
if (nrow(missing) == 0) {
  cat("\nAll required and downstream R packages are installed.\n")
} else {
  cat("\nMissing packages (", nrow(missing), "):\n", sep = "")
  cran_pkgs <- missing$package[missing$source == "CRAN"]
  bioc_pkgs <- missing$package[missing$source == "Bioconductor"]
  gh_pkgs   <- missing$source[grepl("^GitHub:", missing$source)]

  cat("\n# Copy-paste the relevant lines into an R session:\n")
  if (length(cran_pkgs) > 0) {
    cat(sprintf('install.packages(c(%s))\n', paste(sprintf('"%s"', cran_pkgs), collapse = ", ")))
  }
  if (length(bioc_pkgs) > 0) {
    cat('if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")\n')
    cat(sprintf('BiocManager::install(c(%s))\n', paste(sprintf('"%s"', bioc_pkgs), collapse = ", ")))
  }
  if (length(gh_pkgs) > 0) {
    cat('if (!requireNamespace("remotes", quietly = TRUE)) install.packages("remotes")\n')
    for (repo in sub("^GitHub:", "", gh_pkgs)) {
      cat(sprintf('remotes::install_github("%s")\n', repo))
    }
  }
}
