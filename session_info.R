# Records the R version, operating system and package versions used for the
# analysis. Loads every package the scripts and QC_stats.ipynb use, then writes
# sessionInfo() to a text file. Run it with the same R installation and library
# as the analysis.
#
# Usage: Rscript session_info.R [<output_file>]   (default: session_info.txt)

args <- commandArgs(trailingOnly = TRUE)
output_file <- if (length(args) >= 1) args[1] else "session_info.txt"

packages <- c("scPrimeR", "tidyverse", "SingleCellExperiment", "S4Vectors",
              "scran", "scater", "scuttle", "Seurat", "nebula", "lme4", "lmerTest",
              "mixsmsn", "sn", "Matrix", "stringr", "ggrepel", "ggthemes",
              "patchwork", "pheatmap", "progeny", "MAYA")

# Load each package; note the ones that are missing instead of stopping
loaded <- vapply(packages, function(p) {
  suppressWarnings(suppressPackageStartupMessages(
    require(p, character.only = TRUE, quietly = TRUE)))
}, logical(1))

# Commit of a package installed from GitHub, if known
github_commit <- function(p) {
  sha <- if (loaded[[p]]) packageDescription(p)$RemoteSha else NULL
  if (is.null(sha)) "not recorded" else sha
}
script_commit <- tryCatch(
  suppressWarnings(system2("git", c("rev-parse", "HEAD"), stdout = TRUE, stderr = FALSE)),
  error = function(e) character(0))
if (length(script_commit) != 1) script_commit <- "not recorded"

versions <- data.frame(
  package = packages,
  version = vapply(packages, function(p)
    if (loaded[[p]]) as.character(packageVersion(p)) else "NOT INSTALLED", character(1)))

writeLines(c(
  paste("Date:", format(Sys.time(), "%Y-%m-%d %H:%M")),
  paste("Commit of the analysis scripts:", script_commit),
  paste("Commit of scPrimeR:", github_commit("scPrimeR")),
  paste("Commit of MAYA:", github_commit("MAYA")),
  "", "Packages used by the analysis:",
  capture.output(print(versions, row.names = FALSE, right = FALSE)),
  "", "sessionInfo():", capture.output(print(sessionInfo()))), output_file)

if (!all(loaded)) message("Not installed: ", paste(packages[!loaded], collapse = ", "))
message("Written to ", output_file)
