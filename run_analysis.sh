#!/usr/bin/env bash
# Runs the complete scPrime-seq analysis (steps 1-9 of the README) on one
# machine, one step after the other.
#
# Usage, from the root of this repository:
#   bash run_analysis.sh <cellranger_base> <meta> <out_dir>
#
#   <cellranger_base>  folder containing puro_v2/<sample>/ and pegRNAs_v2/<sample>/
#                      (Cell Ranger output, see "Input data" in the README)
#   <meta>             pegRNA metadata file (scRNAseq_zscores.csv)
#   <out_dir>          folder for all outputs; created if needed
#
# The sample IDs are fixed in the scripts: A427PE_Control, A427PE_RMC,
# PC9PE_Control.
#
# Outputs go to <out_dir>/intermediate (results and tables),
# <out_dir>/figures, <out_dir>/work (QC plots) and <out_dir>/results
# (QC statistics). Step 4 runs only if the MAYA package is installed; step 9
# only if Jupyter with an R kernel ("ir") is available.
#
# Demo only: if SCPRIME_SIMULATED_PATHWAY_SCORES is set to a file with simulated
# pathway scores, these replace the PROGENy and MAYA scores. Do not set it for
# real data.
#
# Step 5 runs every pegRNA one after the other. For the full dataset this is
# slow; on an LSF cluster submit step 5 as a job array instead (see README).

set -euo pipefail

if [ $# -ne 3 ]; then
  echo "Usage: bash run_analysis.sh <cellranger_base> <meta> <out_dir>" >&2
  exit 1
fi
if [ ! -f helper_functions.R ]; then
  echo "Run this script from the root of the repository." >&2
  exit 1
fi

abspath() { (cd "$(dirname "$1")" && echo "$(pwd)/$(basename "$1")"); }
CR=$(abspath "$1")      # the scripts need absolute paths
META=$(abspath "$2")
mkdir -p "$3"
OUT=$(abspath "$3")

INT="$OUT/intermediate"
WORK="$OUT/work"
IDS="A427PE_Control A427PE_RMC PC9PE_Control"
mkdir -p "$INT/puro_peg" "$WORK"

for id in $IDS; do
  for lib in puro_v2 pegRNAs_v2; do
    if [ ! -d "$CR/$lib/$id/filtered_feature_bc_matrix" ]; then
      echo "Missing input folder: $CR/$lib/$id/filtered_feature_bc_matrix" >&2
      exit 1
    fi
  done
done

# Number of pegRNAs in the metadata: an upper bound for the step 5 array index
N_PEGS=$(Rscript -e 'cat(length(unique(read.csv(commandArgs(TRUE)[1])$id)))' "$META")

SIM_SCORES="${SCPRIME_SIMULATED_PATHWAY_SCORES:-}"
if [ -n "$SIM_SCORES" ]; then
  export SCPRIME_SIMULATED_PATHWAY_SCORES=$(abspath "$SIM_SCORES")
  echo "*** Pathway scores are SIMULATED (demo): PROGENy and MAYA are not used. ***"
fi

start=$(date +%s)

echo "--- Step 1: puro barcode and pegRNA assignment"
Rscript puro_peg_assignment.R "$WORK" "$CR" "$INT"

echo "--- Step 2: mRNA QC"
Rscript QC.R "$WORK" "$CR" "$INT"

echo "--- Step 3: per-sample analysis"
for id in $IDS; do
  Rscript scRNAseq_analysis_per_sample.R "$WORK" "$INT" "$META" "$id" "$OUT/figures"
done

echo "--- Step 4: MAYA pathway scores"
if [ -n "$SIM_SCORES" ]; then
  echo "Skipped: the demo uses simulated pathway scores instead."
elif Rscript -e 'quit(status = !requireNamespace("MAYA", quietly = TRUE))' >/dev/null 2>&1; then
  Rscript MAYA_pathway_analysis.R $(for id in $IDS; do echo "$INT/sce_$id.rds"; done)
else
  echo "MAYA is not installed: skipping (pathway tests then use PROGENy scores only)."
fi

echo "--- Steps 5-8: differential expression, combining results, volcano plots"
for id in $IDS; do
  # Step 5 without LSF: one run per array index, up to the number of pegRNAs
  for i in $(seq 1 "$N_PEGS"); do
    LSB_JOBINDEX=$i Rscript DE_per_peg_all_samples.R "$INT" "$META" "$id"
  done
  Rscript DE_pathways_all_samples.R "$INT" "$META" "$id"
  Rscript DE_combine_per_sample.R "$WORK" "$INT" "$META" "$id"
  Rscript DE_plot.R "$WORK" "$INT" "$META" "$id"
done

echo "--- Step 9: QC statistics notebook"
if command -v jupyter >/dev/null 2>&1 && jupyter kernelspec list 2>/dev/null | grep -qw ir; then
  cp QC_stats.ipynb helper_functions.R "$WORK/"
  SCPRIME_INTERMEDIATE="$INT" SCPRIME_RESULTS="$OUT/results" SCPRIME_META="$META" \
    jupyter nbconvert --to notebook --execute --inplace "$WORK/QC_stats.ipynb"
else
  echo "Jupyter with the R kernel (IRkernel) is not available: skipping."
fi

end=$(date +%s)
echo "=== Analysis finished in $((end - start)) s. Outputs in $OUT ==="
