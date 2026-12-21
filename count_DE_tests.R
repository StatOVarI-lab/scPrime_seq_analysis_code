# Writes the number of pegRNAs tested for differential expression in one sample.
# run_analysis.sh uses it to run exactly one job per test in step 5. The pegRNAs
# are selected with the same function and cut-off as in DE_per_peg_all_samples.R.

args <- commandArgs(trailingOnly = TRUE)

intermediate_results_folder <- args[1]
id <- args[2]
output_file <- args[3]

library(scPrimeR)
library(tidyverse)
library(scran)

source("helper_functions.R")

sce_info <- filter_and_classify_pegs(id, intermediate_results_folder, min_cells = 20)
writeLines(as.character(length(sce_info$pegs_tested)), output_file)
