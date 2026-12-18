#!/usr/bin/env bash
# Runs the complete scPrime-seq analysis (steps 1-9 of the README) 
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
# pathway scores, these replace the PROGENy and MAYA scores. 
#
# Optional: SCPRIME_JOBS sets how many R processes run at the same time
# (default 1. 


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

# Number of non-control pegRNAs in the metadata: an upper bound for the step 5
# array index (synonymous pegRNAs are the controls and are not tested)
N_PEGS=$(Rscript -e 'm <- read.csv(commandArgs(TRUE)[1])
  cat(length(unique(m$id[!m$lib_class %in% "synonymous" | grepl("Non", m$id)])))' "$META")

SIM_SCORES="${SCPRIME_SIMULATED_PATHWAY_SCORES:-}"
if [ -n "$SIM_SCORES" ]; then
  export SCPRIME_SIMULATED_PATHWAY_SCORES=$(abspath "$SIM_SCORES")
  echo "*** Pathway scores are SIMULATED (demo): PROGENy and MAYA are not used. ***"
fi

JOBS="${SCPRIME_JOBS:-1}"
start=$(date +%s)

echo "--- Step 1: puro barcode and pegRNA assignment"
Rscript puro_peg_assignment.R "$WORK" "$CR" "$INT" &
STEP1=$!
[ "$JOBS" -gt 1 ] || wait "$STEP1"   # steps 1 and 2 are independent

echo "--- Step 2: mRNA QC"
Rscript QC.R "$WORK" "$CR" "$INT"
wait "$STEP1"

echo "--- Step 3: per-sample analysis"
printf '%s\n' $IDS | xargs -P "$JOBS" -I{} \
  Rscript scRNAseq_analysis_per_sample.R "$WORK" "$INT" "$META" {} "$OUT/figures"

echo "--- Step 4: MAYA pathway scores"
if [ -n "$SIM_SCORES" ]; then
  echo "Skipped: the demo uses simulated pathway scores instead."
elif Rscript -e 'quit(status = !requireNamespace("MAYA", quietly = TRUE))' >/dev/null 2>&1; then
  Rscript MAYA_pathway_analysis.R $(for id in $IDS; do echo "$INT/sce_$id.rds"; done)
else
  echo "MAYA is not installed: skipping (pathway tests then use PROGENy scores only)."
fi

echo "--- Step 5: gene-level differential expression"
# Without LSF: one run per sample and array index, up to the number of pegRNAs
for id in $IDS; do
  for i in $(seq 1 "$N_PEGS"); do echo "$id $i"; done
done | xargs -P "$JOBS" -n 2 sh -c \
  'LSB_JOBINDEX=$4 Rscript DE_per_peg_all_samples.R "$1" "$2" "$3"' _ "$INT" "$META"

echo "--- Steps 6-8: pathway testing, combining results, volcano plots"
printf '%s\n' $IDS | xargs -P "$JOBS" -n 1 sh -c \
  'Rscript DE_pathways_all_samples.R "$2" "$3" "$4" &&
   Rscript DE_combine_per_sample.R "$1" "$2" "$3" "$4" &&
   Rscript DE_plot.R "$1" "$2" "$3" "$4"' _ "$WORK" "$INT" "$META"

echo "--- Step 9: QC statistics notebook"
if command -v jupyter >/dev/null 2>&1 && jupyter kernelspec list 2>/dev/null | grep -qw ir; then
  cp QC_stats.ipynb helper_functions.R "$WORK/"
  SCPRIME_INTERMEDIATE="$INT" SCPRIME_RESULTS="$OUT/results" SCPRIME_META="$META" \
    jupyter nbconvert --to notebook --execute --inplace "$WORK/QC_stats.ipynb"
else
  echo "Jupyter with the R kernel (IRkernel) is not available: skipping."
fi

if [ -z "$SIM_SCORES" ]; then   # real data only
  echo "--- Step 10: recording the package versions"
  Rscript session_info.R "$OUT/session_info.txt"
fi

end=$(date +%s)
echo "=== Analysis finished in $((end - start)) s. Outputs in $OUT ==="
