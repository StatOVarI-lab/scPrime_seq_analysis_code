# scPrime-seq analysis code

This repository contains the analysis scripts behind the results in
*[manuscript citation to be added]*. The methods themselves (barcode and
pegRNA calling, differential expression with lineage random effects, plots)
are implemented in the R package
[scPrimeR](https://github.com/StatOVarI-lab/scPrimeR); the scripts here apply
them to the three scPrime-seq samples in the paper.

Source code: <https://github.com/StatOVarI-lab/scPrime_seq_analysis_code>

## System requirements

- **Operating system:** The scripts are plain R and have been tested on MacOS 
  and Linux. 
- **R** 4.4 (the analysis was run with R 4.4.3).
- **Additional packages**, which are *not* installed with scPrimeR; see the
  table below.
- **Hardware:** the analysis was run on an HPC cluster with the LSF scheduler.
  `run_analysis.sh` also supports other schedulers (see below). The tests on simulated data were run on both MacOS and Linux. 

### Additional packages needed for this analysis

Installing scPrimeR does **not** install the following. Th following packages are needed only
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

This writes the following to `simulated_demo/`:

- **Simulated inputs:** `simulated_cellranger/`, `simulated_pegRNA_metadata.csv`,
  `simulated_pathway_scores.csv`, the true lineage and pegRNA of every cell in
  `simulated_ground_truth/`, and `README_SIMULATED_DATA.txt`.
- **Outputs:** equivalent files as for the real data, described under
  *Reproducing the results in the paper* below, except that the figure
  `progeny.pdf` is replaced by `simulated_pathway_scores.pdf`.

At the end, `demo/check_demo_results.R` compares the results with the
simulated truth and prints a summary.

**What is simulated** (`demo/simulate_demo_data.R`, seed 2026):

- About 450–500 cells per sample, from 24 lineages, each carrying one of
  four pegRNAs: two synonymous controls and two targeting pegRNAs.
- Barcode and pegRNA counts with about 32 UMIs for the true barcode, dropout in
  20% of cells, ambient background in 5% of the cells a barcode does not
  belong to, and 15% of cells with the barcodes of a second lineage. In 8% of
  cells a random stray puro barcode also has a high count, and separately the same
  for pegRNAs.
- mRNA counts with a lineage random effect and a few damaged cells.
- Pathway scores for ten made-up pathways: random numbers with a lineage
  effect. PROGENy and MAYA are not used in the demo.
- Two true effects:
  - `sim_GeneA_mut` changes 40 genes three-fold;
  - `sim_GeneB_mut` raises the score of `SimPathway1` by 2.

  The two control pegRNAs have no effect.

**Expected output:**

- About 30–50% of cells per sample are assigned one puro barcode and one pegRNA.
  About 96–100% of the puro-barcode and pegRNA calls match the simulated truth.
  Cells simulated with the barcodes of two lineages are left out of this comparison.
- Gene-level differential expression at FDR ≤ 0.1:
  - `sim_GeneA_mut`: about 25–35 of its 40 changed genes;
  - `sim_GeneB_mut`: none or almost none.
- Pathway-level testing at FDR ≤ 0.1: `SimPathway1` for `sim_GeneB_mut` in all
  three samples, with at most one false positive.
- Plots of the UMI count distributions of the puro barcodes and pegRNAs, with the
  fitted thresholds, in `intermediate/puro_peg/` (`barcode_QC_<id>_puro_param<n>` and
  `barcode_QC_<id>_peg_param<n>`, as `.pdf` and `.png`).
- Volcano plots in `intermediate/volcano_plots_<id>/`: genes for
  `sim_GeneA_mut` and pathways for `sim_GeneB_mut`.

**Expected run time:** about one minute on a normal desktop computer (64 s on an
Apple M3 Pro laptop). The demo runs up to six R processes at the same time; on a
computer with fewer cores it takes longer.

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

`run_analysis.sh` runs all steps, on a cluster or on one machine. It is
the same script the demo uses. From the root of this repository:

```bash
bash run_analysis.sh <cellranger_base> <meta> <out_dir>
```

- `<cellranger_base>` must contain `puro_v2/<id>/` and `pegRNAs_v2/<id>/` for
  all three samples. The script checks this before it starts.
- `<meta>` is the pegRNA metadata file, `scRNAseq_zscores.csv`.
- All outputs go to `<out_dir>`:
  - `intermediate/`: assignments, objects and result tables;
  - `figures/`: per-sample figures;
  - `work/`: QC plots and the QC statistics tables from step 9;
  - `results/`: per-cell QC tables;
  - `session_info.txt`: R version, operating system and package versions;
  - `jobs/`: for each step, the commands (`tasks.txt`), their exit status and, on
    a cluster, the logs.
- Install MAYA, and Jupyter with the R kernel (IRkernel), first (see
  *System requirements*). Otherwise steps 4 and 9 are skipped, and the
  results will differ from the paper's.

**On a cluster**, start the script on a node that can submit jobs, with R
available (for example after `module load R`). `<out_dir>`, the inputs, this
repository and the R library must be on a file system that all nodes share. The
script detects the scheduler (Slurm, LSF, SGE, PBS Pro/OpenPBS or Torque) and
submits every step as jobs. Step 5, by far the slowest (one NEBULA model per
pegRNA and sample), runs in parallel as job arrays with one job per model. The
number of jobs is not fixed: it is the number of pegRNAs with enough cells in
each sample, which `count_DE_tests.R` counts just before step 5. The
script waits for the jobs, so run it in `tmux` or `screen`. If it is stopped, it
cancels its jobs.

Give the partition or queue, account, memory and time limit as your scheduler
expects them, for example:

```bash
# Slurm
export SCPRIME_SUBMIT_ARGS="--partition=<name> --mem=<memory> --time=<time>"
# LSF
export SCPRIME_SUBMIT_ARGS='-q <queue> -M <memory> -R "rusage[mem=<memory>]"'
# SGE
export SCPRIME_SUBMIT_ARGS="-q <queue> -l h_vmem=<memory>"
# PBS
export SCPRIME_SUBMIT_ARGS="-q <queue> -l mem=<memory>,walltime=<time>"

bash run_analysis.sh <cellranger_base> <meta> <out_dir>
```

To use at most, say, 20 jobs at the same time, also set `export SCPRIME_JOBS=20`.
All tests still run: the scheduler starts the next one as soon as one finishes.
The resources in `SCPRIME_SUBMIT_ARGS` are for each job, so the most in use at any
time is 20 times that.

To check the submission on your cluster first, run the demo there with the same
settings: `SCPRIME_EXECUTOR=auto bash demo/run_demo.sh`.

**On one machine**, or with any other scheduler inside a single large job, set
`SCPRIME_EXECUTOR=local` and `SCPRIME_JOBS` to the number of R processes to run at
the same time.

| Setting | Meaning |
|---|---|
| `SCPRIME_EXECUTOR` | `auto` (default), `local`, `slurm`, `lsf`, `sge`, `pbs` or `torque` |
| `SCPRIME_JOBS` | Most jobs to run at the same time, e.g. 20. Default: 1 on one machine; on a cluster, as many as the scheduler allows |
| `SCPRIME_SUBMIT_ARGS` | Arguments for `sbatch`, `bsub` or `qsub` |
| `SCPRIME_SUBMIT_ARGS_DE` | The same for step 5 only (default: `SCPRIME_SUBMIT_ARGS`) |
| `SCPRIME_MAX_ARRAY_SIZE` | Most jobs your scheduler allows in one array (default 1000). It does not limit the number of tests: if there are more, several arrays are submitted |
| `SCPRIME_POLL` | Seconds between checks of the jobs (default 20) |
| `SCPRIME_RESUME` | `1`: after a failed run, skip the tasks that had finished. Use it only with the same inputs, scripts and `<out_dir>` |

The analysis does not depend on these settings: the same R commands run in the
same order of steps, and each pegRNA is always tested in its own R process. If any
job fails or is killed, the script stops after that step and lists it, so results
are never combined from an incomplete set.

### Running the steps individually 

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

10. **Record the package versions**, with the same R installation as the analysis:
    ```bash
    Rscript session_info.R <intermediate>/session_info.txt
    ```
    Loads all packages used in the analysis and saves the R version, operating
    system, package versions and `sessionInfo()` to a text file.

Steps 1 and 2 are independent of each other; every later step up to step 9
depends on the earlier ones.

## License

GPL-3. See [LICENSE](LICENSE).

## AI support

Claude Opus 5.5 was used to support with documentation and testing. All AI contributions 
have been reviewed by the author.