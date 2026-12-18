# Compares the demo results with the SIMULATED ground truth.
# Usage: Rscript demo/check_demo_results.R <demo_dir>

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1) stop("Usage: Rscript demo/check_demo_results.R <demo_dir>")
d <- args[1]

suppressPackageStartupMessages(library(dplyr))

cat("\n*** Demo results on SIMULATED data, compared with the simulated truth ***\n")
for (id in c("A427PE_Control", "A427PE_RMC", "PC9PE_Control")) {
  truth <- read.csv(file.path(d, "simulated_ground_truth", paste0(id, "_truth.csv")))
  calls <- read.csv(file.path(d, "intermediate", "puro_peg",
                              paste0("merged_puro_peg_assignments_extended_", id, ".csv")))
  m <- inner_join(calls, truth, by = "cell", suffix = c("", "_true")) %>%
    filter(!is.na(peg), !is.na(puro), !grepl(";", peg), !grepl(";", puro)) %>%
    # cells with the barcodes of two lineages: either one counts as correct
    mutate(peg_ok  = peg == peg_true | (!is.na(peg2) & peg == peg2),
           puro_ok = puro == puro_true | (!is.na(puro2) & puro == puro2))
  cat(sprintf("\n%s: %d of %d cells assigned one puro barcode and one pegRNA (%.0f%%); %.1f%% of pegRNA and %.1f%% of puro calls correct\n",
              id, nrow(m), nrow(truth), 100 * nrow(m) / nrow(truth),
              100 * mean(m$peg_ok), 100 * mean(m$puro_ok)))

  genes <- read.csv(file.path(d, "intermediate", paste0("DE_results_", id, "_genes_improved_colnames.csv")))
  cat("Genes at FDR <= 0.1 per pegRNA:\n")
  print(as.data.frame(genes %>% group_by(peg) %>%
                        summarise(genes_FDR_0.1 = sum(FDR <= 0.1, na.rm = TRUE))), row.names = FALSE)

  pathways <- read.csv(file.path(d, "intermediate", paste0("DE_results_", id, "_pathways_improved_colnames.csv")))
  cat("Pathways at FDR <= 0.1:\n")
  print(pathways %>% filter(FDR <= 0.1) %>% select(peg, pathway = DE_gene, FDR) %>% arrange(FDR),
        row.names = FALSE)
}
