# scPrime-seq analysis code

This repository contains the analysis scripts behind the results in
*[manuscript citation to be added]*. The methods themselves (barcode and
pegRNA calling, differential expression with lineage random effects, plots)
are implemented in the R package
[scPrimeR](https://github.com/StatOVarI-lab/scPrimeR); the scripts here apply
them to the three scPrime-seq samples in the paper:

| Sample ID | Cell line | Treatment |
|---|---|---|
| `A427PE_Control` | A427 | control |
| `A427PE_RMC` | A427 | RMC-6236 |
| `PC9PE_Control` | PC9 | control |

Source code: <https://github.com/StatOVarI-lab/scPrime_seq_analysis_code>

## System requirements

- **Operating system:** *[Linux distribution and version of the HPC
  cluster to be added]*. The scripts are plain R and also run on macOS and
  Windows, apart from the LSF job array in step 5 (see below for running it
  without LSF).
- **R** 4.4 (the analysis was run with R 4.4.3).
- **scPrimeR**, version *[tag/commit to be added]*. Use this exact version:
  later versions write extra files that earlier versions of these scripts
  did not expect (see `DE_combine_per_sample.R`).
- **Additional packages**, which are *not* installed with scPrimeR; see the
  table below.
- **Hardware:** the analysis was run on an HPC cluster with the LSF scheduler.
  The per-pegRNA differential expression step is an LSF job array (see
  below).

### Additional packages needed for this analysis

Installing scPrimeR does **not** install the following. They are needed only
for the analysis in this repository, not for scPrimeR itself.

| Package | Source | Used for | Needed for the demo? |
|---|---|---|---|
| tidyverse | CRAN | data handling and plots in most steps | yes |
| ggthemes | CRAN | plot colours (steps 3 and 9) | yes |
| [progeny](https://bioconductor.org/packages/progeny/) | Bioconductor | calculating PROGENy pathway scores (step 3) | no, the demo uses simulated pathway scores |
| [MAYA](https://github.com/one-biosciences/maya) | GitHub | Hallmark and KEGG pathway scores (step 4) | no, the demo uses simulated pathway scores |
| Jupyter and IRkernel | [jupyter.org](https://jupyter.org/install), CRAN | running `QC_stats.ipynb` (step 9) | no, step 9 is skipped without them |

To reproduce the results in the paper, all of them are needed. The other
packages the scripts load (such as Seurat, scran, scater, SingleCellExperiment,
ggrepel, pheatmap and patchwork) are installed together with scPrimeR.

*[Versions used to be added: run `sessionInfo()` on the cluster after
loading these packages.]*

## Installation

**1. scPrimeR and its dependencies**

```r
install.packages(c("BiocManager", "remotes"))
BiocManager::install(c("SingleCellExperiment", "SummarizedExperiment",
                       "scater", "scran"))
remotes::install_github("StatOVarI-lab/scPrimeR")  # add @<tag> to pin the version
```

**2. Additional packages for this analysis**

```r
install.packages(c("tidyverse", "ggthemes"))

# Needed for the full analysis, not for the demo:
BiocManager::install("progeny")                  # step 3
remotes::install_github("one-biosciences/maya")  # step 4
install.packages("IRkernel")                     # step 9, after installing Jupyter
IRkernel::installspec()                          # makes R available in Jupyter
```

Then clone this repository. The scripts need no installation of their own.

## Demo (simulated data)

> **The demo data are simulated, including the pathway scores.** All simulated
> pegRNA and lineage names start with `sim_`. Gene and pathway names are made up
> (`SimGene0001`, `SimPathway1`), except for the cell-cycle genes, which keep
> their real names because the cell cycle is scored with Seurat's gene lists.

The demo simulates a small dataset in the same layout as the real input, and
runs the complete analysis on it with `run_analysis.sh`, the same script you
use for the real data (see below). It runs on a laptop/desktop, with no cluster
needed.

**Instructions.** From the root of this repository:

```bash
bash demo/run_demo.sh
```

This writes everything to `simulated_demo/`:

- **Simulated inputs:** `simulated_cellranger/`, `simulated_pegRNA_metadata.csv`,
  `simulated_pathway_scores.csv`, the true lineage and pegRNA of every cell in
  `simulated_ground_truth/`, and `README_SIMULATED_DATA.txt`.
- **Outputs:** the same files as for the real data, described under
  *Reproducing the results in the paper* below, except that the figure
  `progeny.pdf` is replaced by `simulated_pathway_scores.pdf`.

At the end, `demo/check_demo_results.R` compares the results with the
simulated truth and prints a summary.

**What is simulated** (`demo/simulate_demo_data.R`, seed 2026):

- About 800–900 cells per sample, from 60 lineages, each carrying one of
  seven pegRNAs: two synonymous controls, one non-targeting, and four
  targeting pegRNAs.
- Barcode and pegRNA counts with ambient background and dropout.
- mRNA counts with a lineage random effect and a few damaged cells.
- Pathway scores for ten made-up pathways: random numbers with a lineage
  effect. PROGENy and MAYA are not used in the demo.
- Two true effects:
  - `sim_GeneA_mut` changes 80 genes three-fold;
  - `sim_GeneB_mut` raises the score of `SimPathway1` by 2.

  The other pegRNAs have no effect.

**Expected output:**

- About 70% of cells per sample (68–73%) are assigned a puro barcode and a
  pegRNA, and all of these assignments match the simulated truth.
- Gene-level differential expression at FDR ≤ 0.1:
  - `sim_GeneA_mut`: about 65–75 of its 80 changed genes;
  - the other pegRNAs: none or almost none.
- Pathway-level testing at FDR ≤ 0.1: only `SimPathway1` for `sim_GeneB_mut`,
  in `A427PE_Control` and `A427PE_RMC`. In `PC9PE_Control` no pathway is
  listed: the model fit for this effect is singular (the lineage variance is
  estimated as zero), and step 7 removes singular fits.
- Volcano plots in `intermediate/volcano_plots_<id>/`: genes for
  `sim_GeneA_mut` in all three samples, and pathways for `sim_GeneB_mut` in the
  two A427 samples.

**Expected run time:** about 9 minutes on a normal desktop computer (519 s
on an Apple M3 Pro laptop).

**Steps that may be skipped.** The demo always skips the MAYA step (4), because
it uses simulated pathway scores. The QC notebook (9) runs only if Jupyter has
an R kernel (IRkernel). The demo prints a message for each step it skips.

## Input data

*[Data availability statement and accession numbers to be added.]*

The scripts expect:

- **Cell Ranger output** in `<cellranger_base>/puro_v2/<sample ID>/` (puro
  barcode libraries) and `<cellranger_base>/pegRNAs_v2/<sample ID>/` (pegRNA
  and mRNA libraries). Each folder contains Cell Ranger's
  `filtered_feature_bc_matrix`.
- **pegRNA metadata**, `scRNAseq_zscores.csv`, with one row per pegRNA and
  columns including `id`, `gene`, `mutation`, `lib_class`, `drug` and
  `cell_model`. In `lib_class`, synonymous pegRNAs are used as controls.

## Instructions for use: reproducing the results in the paper

### Running everything with one command

`run_analysis.sh` runs all steps one after the other on one machine. It is
the same script the demo uses. From the root of this repository:

```bash
bash run_analysis.sh <cellranger_base> <meta> <out_dir>
```

For example, with the data laid out as described under *Input data*:

```bash
bash run_analysis.sh /data/scPrime/cellranger \
    /data/scPrime/input_files/scRNAseq_zscores.csv /data/scPrime/analysis
```

- `<cellranger_base>` must contain `puro_v2/<id>/` and `pegRNAs_v2/<id>/` for
  all three samples. The script checks this before it starts.
- `<meta>` is the pegRNA metadata file, `scRNAseq_zscores.csv`.
- All outputs go to `<out_dir>`:
  - `intermediate/`: assignments, objects and result tables;
  - `figures/`: per-sample figures;
  - `work/`: QC plots and the QC statistics tables from step 9;
  - `results/`: per-cell QC tables.
- Install MAYA, and Jupyter with the R kernel (IRkernel), first (see
  *System requirements*). Otherwise steps 4 and 9 are skipped, and the
  results will differ from the paper's.

On the full dataset, step 5 (one NEBULA model per pegRNA and sample) is
by far the slowest. `run_analysis.sh` runs these models one after the other.
On an LSF cluster it is much faster to run the steps individually, as
below, and submit step 5 as a job array.

### Running the steps individually (e.g. on an LSF cluster)

The arguments used below:

| Argument | Meaning |
|---|---|
| `<work_dir>` | Working directory; some QC plots are written here |
| `<cellranger_base>` | Folder with the Cell Ranger output (see above) |
| `<intermediate>` | Folder for intermediate results; all steps read and write here |
| `<meta>` | Path to `scRNAseq_zscores.csv` |
| `<id>` | Sample ID, one of the three above |

Run all commands from the root of this repository: some scripts load
`helper_functions.R` from the current directory.

```bash
mkdir -p <intermediate>/puro_peg
```

1. **Assign puro barcodes and pegRNAs to cells** (seed 12345):
   ```bash
   Rscript puro_peg_assignment.R <work_dir> <cellranger_base> <intermediate>
   ```
   Writes `<intermediate>/puro_peg/merged_puro_peg_assignments_extended_<id>.csv`
   and QC plots of the barcode calling (`barcode_QC_<id>_puro_param<n>.pdf` and
   `barcode_QC_<id>_peg_param<n>.pdf`).

   **Check these plots before continuing**, together with the share of assigned
   cells per sample. An unusually low share, or an upper threshold inside the
   background peak, means that a model fit may have failed. scPrimeR warns only if
   the lower threshold is above the upper one. See *Checking the thresholds*
   in the scPrimeR vignette.

2. **QC of the mRNA data** (outlier-based, seed 42):
   ```bash
   Rscript QC.R <work_dir> <cellranger_base> <intermediate>
   ```
   Writes `mRNA_matrices.rds`, `mRNA_matrices_QC.rds`, `sce_list.rds`,
   `cell_counts_summary.csv` and `qc_cutoffs_summary.csv` to `<intermediate>`,
   and `QC_<id>_QC_plot.pdf` to `<work_dir>`.

3. **Per-sample analysis**: adds assignments and pegRNA metadata, cell-cycle
   phase and PROGENy scores. Run once per sample:
   ```bash
   Rscript scRNAseq_analysis_per_sample.R <work_dir> <intermediate> <meta> <id> [<figure_dir>]
   ```
   Writes `<intermediate>/sce_<id>.rds`, and figures to
   `<figure_dir>/<id>/` (default `~/scPrime/figures/<id>/`).

4. **MAYA pathway scores** (Hallmark and KEGG). Note that this **overwrites**
   the input files with the updated objects:
   ```bash
   Rscript MAYA_pathway_analysis.R <intermediate>/sce_A427PE_Control.rds \
       <intermediate>/sce_A427PE_RMC.rds <intermediate>/sce_PC9PE_Control.rds
   ```

5. **Gene-level differential expression** (NEBULA, lineage as random effect),
   one pegRNA per LSF array job. Submit an array at least as large as the
   number of pegRNAs tested; surplus jobs exit without doing anything. Per
   sample, for example:
   ```bash
   bsub -J "DE_<id>[1-500]" Rscript DE_per_peg_all_samples.R <intermediate> <meta> <id>
   ```
   Writes per-pegRNA results to `<intermediate>/temp_DE/<id>/`. Without
   LSF, loop over the index instead, e.g.
   `for i in $(seq 1 500); do LSB_JOBINDEX=$i Rscript DE_per_peg_all_samples.R <intermediate> <meta> <id>; done`.

6. **Pathway-level differential testing** (linear mixed models), per sample:
   ```bash
   Rscript DE_pathways_all_samples.R <intermediate> <meta> <id>
   ```

7. **Combine results and compute FDR within each pegRNA**, per sample:
   ```bash
   Rscript DE_combine_per_sample.R <work_dir> <intermediate> <meta> <id>
   ```
   Writes `DE_result_<id>_genes.csv` and `DE_result_<id>_pathways.csv`.

8. **Volcano plots**, per sample:
   ```bash
   Rscript DE_plot.R <work_dir> <intermediate> <meta> <id>
   ```
   Writes `<intermediate>/volcano_plots_<id>/` and the final tables
   `DE_results_<id>_genes_improved_colnames.csv` and
   `DE_results_<id>_pathways_improved_colnames.csv`.

9. **QC statistics** (`QC_stats.ipynb`): set the input folders, then start
   Jupyter from the root of this repository and run all cells:
   ```bash
   export SCPRIME_INTERMEDIATE=<intermediate>
   export SCPRIME_RESULTS=<results>
   export SCPRIME_META=<meta>
   jupyter notebook QC_stats.ipynb
   ```
   Writes per-cell QC tables to `<results>/QC_tables/`. Writes to the
   working directory:
   - the QC plot `p_QC.pdf`;
   - per-sample **means** of total UMI count, number of detected genes and
     mitochondrial percentage, in `per_sample_mean_before_QC.csv`,
     `per_sample_mean_after_QC.csv` and `per_sample_mean_single_peg.csv`
     (these are means, not medians);
   - cell numbers at each filtering stage (`cell_numbers_*.csv`);
   - the number of pegRNAs per cell (`<id>_nr_peg_table.csv` and
     `nr_peg_per_cell_<id>.pdf`).

Steps 1 and 2 are independent of each other; every later step needs the
earlier ones.

## Outputs and figures

*[Mapping from output files to the figures and tables in the paper to be
added.]*

## Reproducibility

Barcode calling and QC use fixed random seeds (12345 and 42). To reproduce
the results exactly, use the scPrimeR version given above.
*[Add `sessionInfo()` from the original run, or an `renv.lock` file.]*

## License

GPL-3. See [LICENSE](LICENSE).
