# SIMULATED DEMO DATA 
#
# Writes a small, fully simulated scPrime-seq dataset in the layout the
# analysis scripts expect, so that the whole demo analysis run can be run on a laptop.
#
# Usage: Rscript demo/simulate_demo_data.R <demo_dir>
#
# Writes
#   <demo_dir>/simulated_cellranger/{puro_v2,pegRNAs_v2}/<sample>/filtered_feature_bc_matrix/
#   <demo_dir>/simulated_pegRNA_metadata.csv
#   <demo_dir>/simulated_pathway_scores.csv  (used instead of PROGENy and MAYA scores)
#   <demo_dir>/simulated_ground_truth/<sample>_truth.csv  (true lineage and pegRNA per cell)

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1) stop("Usage: Rscript demo/simulate_demo_data.R <demo_dir>")
demo_dir <- args[1]

suppressPackageStartupMessages(library(Matrix))

message("*** Simulating demo data. These data are SIMULATED. ***")
set.seed(2026)

ids <- c("A427PE_Control", "A427PE_RMC", "PC9PE_Control")

# pegRNAs (simulated; all IDs start with "sim_")
pegs <- data.frame(
  id        = c("sim_SYN_1", "sim_SYN_2", "sim_GeneA_mut", "sim_GeneB_mut"),
  gene      = c("SimGeneA", "SimGeneB", "SimGeneA", "SimGeneB"),
  mutation  = c("syn", "syn", "mut", "mut"),
  lib_class = c("synonymous", "synonymous", "missense", "nonsense")
)

# Genes: names are simulated, except for the cell-cycle genes, because the
# analysis scores the cell cycle with Seurat's gene lists. All expression is
# simulated. The prefix "MT-" marks mitochondrial genes for QC.
# Seurat's cell-cycle scoring needs at least about 1,050 genes in total.
cc_genes      <- unique(unlist(Seurat::cc.genes.updated.2019))
mt_genes      <- sprintf("MT-Sim%02d", 1:13)
genes <- c(mt_genes, cc_genes, sprintf("SimGene%04d", 1:1200))
gene_ids <- sprintf("ENSGSIM%08d", seq_along(genes))

# Simulated effects, the same in every sample:
# - sim_GeneA_mut: 20 genes up and 20 down three-fold (gene-level DE)
# - sim_GeneB_mut: score of SimPathway1 raised by 2 (pathway level)
other_genes <- setdiff(genes, c(mt_genes, cc_genes))
de_genes    <- sample(other_genes, 40)
de_up       <- de_genes[1:20]
de_down     <- de_genes[21:40]

# Simulated pathways: the pathways are made up and the scores are random
# numbers, not computed by PROGENy or MAYA, as with the analysis of the real
# scPerturb-seq data.
pathways <- paste0("SimPathway", 1:10)

random_barcodes <- function(n) {
  b <- unique(replicate(n * 2, paste(sample(c("A", "C", "G", "T"), 16, TRUE), collapse = "")))
  paste0(b[seq_len(n)], "-1")
}

write_10x <- function(counts, feature_ids, feature_names, feature_types, cells, out) {
  out <- file.path(out, "filtered_feature_bc_matrix")
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  tmp <- tempfile()
  writeMM(as(counts, "CsparseMatrix"), tmp)
  con <- gzfile(file.path(out, "matrix.mtx.gz"), "w")
  writeLines(readLines(tmp), con); close(con)
  con <- gzfile(file.path(out, "features.tsv.gz"), "w")
  write.table(data.frame(feature_ids, feature_names, feature_types), con,
              sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
  close(con)
  con <- gzfile(file.path(out, "barcodes.tsv.gz"), "w")
  writeLines(cells, con); close(con)
}

simulate_sample <- function(id, n_lineages = 24, mean_cells = 16) {
  # Lineages (puro-barcodes), each carrying one pegRNA
  lineage_names <- sprintf("sim_puro_%03d", seq_len(n_lineages))
  lineage_peg   <- setNames(sample(rep_len(pegs$id, n_lineages)), lineage_names)
  lineage <- sample(rep(lineage_names, rpois(n_lineages, mean_cells) + 3))
  n_cells <- length(lineage)
  cells   <- random_barcodes(n_cells)
  # About 15% of cells also carry the barcodes of a second lineage
  lineage2 <- sample(lineage)
  lineage2[runif(n_cells) > 0.15 | lineage2 == lineage] <- NA
  truth   <- data.frame(cell = paste0(cells, id), puro = lineage,
                        peg = unname(lineage_peg[lineage]),
                        puro2 = lineage2, peg2 = unname(lineage_peg[lineage2]))

  # Barcode UMI counts: ambient background in 5% of cell-barcode pairs, plus
  # the true barcode(s) with about 2^5 = 32 UMIs and dropout in 20% of cells,
  # plus a random stray barcode with a similarly high count in 8% of cells
  # (10% before dropout)
  barcode_counts <- function(features, true_feature, second_feature) {
    n_entries <- length(features) * n_cells
    ambient <- (runif(n_entries) < 0.05) * (1 + rnbinom(n_entries, mu = 1, size = 1))
    m <- matrix(ambient, length(features), n_cells)
    stray_feature <- sample(features, n_cells, replace = TRUE)
    stray_feature[runif(n_cells) > 0.10] <- NA
    for (feature in list(true_feature, second_feature, stray_feature)) {
      detected <- !is.na(feature) & runif(n_cells) > 0.20
      idx <- cbind(match(feature, features), seq_len(n_cells))[detected, , drop = FALSE]
      m[idx] <- m[idx] + round(2^rnorm(sum(detected), 5, 0.8))
    }
    m
  }
  puro <- barcode_counts(lineage_names, truth$puro, truth$puro2)
  peg  <- barcode_counts(pegs$id, truth$peg, truth$peg2)

  # mRNA counts: negative binomial with lineage effect and pegRNA effects
  base_mean <- rgamma(length(genes), shape = 0.6, rate = 0.3)
  names(base_mean) <- genes
  base_mean[mt_genes] <- 3
  lineage_eff <- setNames(rnorm(n_lineages, 0, 0.15), lineage_names)
  size_factor <- exp(rnorm(n_cells, 0, 0.3))
  mu <- outer(base_mean, size_factor * exp(lineage_eff[lineage]))
  rownames(mu) <- genes
  gene_a <- truth$peg == "sim_GeneA_mut"
  mu[de_up,   gene_a] <- mu[de_up,   gene_a] * 3
  mu[de_down, gene_a] <- mu[de_down, gene_a] / 3
  # A few damaged cells (low counts, high mitochondrial fraction) for QC to remove
  damaged <- sample(n_cells, round(0.03 * n_cells))
  mu[, damaged] <- mu[, damaged] * 0.2
  mu[mt_genes, damaged] <- mu[mt_genes, damaged] * 25
  rna <- matrix(rnbinom(length(mu), mu = mu, size = 5), nrow(mu))

  # Cell Ranger-style output: puro barcodes in puro_v2, pegRNAs in pegRNAs_v2,
  # mRNA in both
  base <- file.path(demo_dir, "simulated_cellranger")
  write_10x(rbind(rna, puro), c(gene_ids, lineage_names), c(genes, lineage_names),
            rep(c("Gene Expression", "CRISPR Guide Capture"), c(length(genes), n_lineages)),
            cells, file.path(base, "puro_v2", id))
  write_10x(rbind(rna, peg), c(gene_ids, pegs$id), c(genes, pegs$id),
            rep(c("Gene Expression", "CRISPR Guide Capture"), c(length(genes), nrow(pegs))),
            cells, file.path(base, "pegRNAs_v2", id))
  dir.create(file.path(demo_dir, "simulated_ground_truth"), recursive = TRUE, showWarnings = FALSE)
  write.csv(truth, file.path(demo_dir, "simulated_ground_truth", paste0(id, "_truth.csv")),
            row.names = FALSE)
  message(sprintf("  %s: %d simulated cells, %d lineages", id, n_cells, n_lineages))

  # Pathway scores per cell: noise plus a lineage effect, and the true effect
  scores <- sapply(pathways, function(pw) {
    rnorm(n_cells) + setNames(rnorm(n_lineages, 0, 0.3), lineage_names)[lineage]
  })
  gene_b <- truth$peg == "sim_GeneB_mut"
  scores[gene_b, "SimPathway1"] <- scores[gene_b, "SimPathway1"] + 2
  data.frame(cell = truth$cell, scores, row.names = NULL)
}

scores <- do.call(rbind, lapply(ids, simulate_sample))
write.csv(scores, file.path(demo_dir, "simulated_pathway_scores.csv"), row.names = FALSE)

# pegRNA metadata, one row per pegRNA and condition (simulated)
conditions <- data.frame(drug = c("control", "RMC6236", "control"),
                         cell_model = c("A427", "A427", "PC9"))
meta <- merge(pegs, conditions)
write.csv(meta, file.path(demo_dir, "simulated_pegRNA_metadata.csv"), row.names = FALSE)

writeLines(c(
  "SIMULATED DATA",
  "Generated by demo/simulate_demo_data.R (seed 2026) to demonstrate the analysis scripts.",
  "None of these data come from the experiments in the paper.",
  "Gene, pegRNA and pathway names are made up, except for the cell-cycle genes.",
  "Pathway scores are simulated, not computed by PROGENy or MAYA.",
  "Simulated effects: sim_GeneA_mut changes 40 genes three-fold;",
  "sim_GeneB_mut raises the score of SimPathway1 by 2.",
  "The other two pegRNAs are synonymous controls and have no effect."),
  file.path(demo_dir, "README_SIMULATED_DATA.txt"))
message("*** Done. Simulated data written to ", demo_dir, " ***")
