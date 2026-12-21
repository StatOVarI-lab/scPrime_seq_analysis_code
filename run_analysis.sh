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
# On a cluster (Slurm, LSF, SGE, PBS Pro/OpenPBS or Torque), start this script on a
# node that can submit jobs. The scheduler is detected and all steps are submitted
# as jobs; step 5 becomes job arrays with one job per test (pegRNA and
# sample), however many there are. The
# script waits for the jobs, so keep it running (for example in tmux). Without a
# scheduler everything runs on this machine. The commands are the same either way.
#
# Optional settings (environment variables):
#   SCPRIME_EXECUTOR        auto (default), local, slurm, lsf, sge, pbs or torque
#   SCPRIME_JOBS            most jobs to run at the same time, e.g. 20; the next one
#                           starts when one finishes (default: 1 on one machine;
#                           on a cluster, as many as the scheduler allows)
#   SCPRIME_SUBMIT_ARGS     arguments for sbatch, bsub or qsub, such as partition,
#                           account, memory and time
#   SCPRIME_SUBMIT_ARGS_DE  the same for step 5 (default: SCPRIME_SUBMIT_ARGS)
#   SCPRIME_MAX_ARRAY_SIZE  most jobs the scheduler allows in one array (default
#                           1000); if there are more tests, several arrays are used
#   SCPRIME_POLL            seconds between checks of the jobs (default 20)
#   SCPRIME_RESUME          1: after a failed run with the same inputs and <out_dir>,
#                           skip the tasks that had already finished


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

. ./run_tasks.sh
EXECUTOR="${SCPRIME_EXECUTOR:-auto}"
[ "$EXECUTOR" != auto ] || EXECUTOR=$(detect_executor)
case $EXECUTOR in
  local|slurm|lsf|sge|pbs|torque) ;;
  *) echo "Unknown SCPRIME_EXECUTOR: $EXECUTOR" >&2; exit 1 ;;
esac
case ${SCPRIME_JOBS:-1} in
  0*|*[!0-9]*) echo "SCPRIME_JOBS must be a positive whole number." >&2; exit 1 ;;
esac
RESUME="${SCPRIME_RESUME:-0}"
trap cancel_jobs EXIT      # do not leave jobs behind if this script stops
trap 'exit 129' HUP; trap 'exit 130' INT; trap 'exit 143' TERM

TASKS="$OUT/jobs/new_tasks.txt"      # command lines of the next step, one per line
mkdir -p "$OUT/jobs"

# Quotes the arguments for use in a command line
q() { printf '%q ' "$@"; }

for id in $IDS; do
  for lib in puro_v2 pegRNAs_v2; do
    if [ ! -d "$CR/$lib/$id/filtered_feature_bc_matrix" ]; then
      echo "Missing input folder: $CR/$lib/$id/filtered_feature_bc_matrix" >&2
      exit 1
    fi
  done
done

SIM_SCORES="${SCPRIME_SIMULATED_PATHWAY_SCORES:-}"
if [ -n "$SIM_SCORES" ]; then
  export SCPRIME_SIMULATED_PATHWAY_SCORES=$(abspath "$SIM_SCORES")
  echo "*** Pathway scores are SIMULATED (demo): PROGENy and MAYA are not used. ***"
fi

start=$(date +%s)
echo "=== Running the analysis: $EXECUTOR ==="

echo "--- Steps 1-2: puro barcode and pegRNA assignment; mRNA QC"
{
  echo "Rscript puro_peg_assignment.R $(q "$WORK" "$CR" "$INT")"
  echo "Rscript QC.R $(q "$WORK" "$CR" "$INT")"
} > "$TASKS"
run_tasks step1-2

echo "--- Step 3: per-sample analysis"
for id in $IDS; do
  echo "Rscript scRNAseq_analysis_per_sample.R $(q "$WORK" "$INT" "$META" "$id" "$OUT/figures")"
done > "$TASKS"
run_tasks step3

echo "--- Step 4: MAYA pathway scores"
if [ -n "$SIM_SCORES" ]; then
  echo "Skipped: the demo uses simulated pathway scores instead."
elif Rscript -e 'quit(status = !requireNamespace("MAYA", quietly = TRUE))' >/dev/null 2>&1; then
  echo "Rscript MAYA_pathway_analysis.R $(for id in $IDS; do q "$INT/sce_$id.rds"; done)" > "$TASKS"
  run_tasks step4
else
  echo "MAYA is not installed: skipping (pathway tests then use PROGENy scores only)."
fi

echo "--- Step 5: gene-level differential expression"
# One R process per test. First count the tests, that is the pegRNAs with enough
# cells in each sample, so that there are exactly as many jobs as tests.
for id in $IDS; do
  echo "Rscript count_DE_tests.R $(q "$INT" "$id" "$OUT/jobs/n_DE_tests_$id.txt")"
done > "$TASKS"
run_tasks step5n

# The R script reads the index from LSB_JOBINDEX, set here for every scheduler
for id in $IDS; do
  n_tests=$(cat "$OUT/jobs/n_DE_tests_$id.txt")
  echo "$id: $n_tests pegRNAs to test" >&2
  for ((i = 1; i <= n_tests; i++)); do
    echo "LSB_JOBINDEX=$i Rscript DE_per_peg_all_samples.R $(q "$INT" "$META" "$id")"
  done
done > "$TASKS"
run_tasks step5 "${SCPRIME_SUBMIT_ARGS_DE:-}"

echo "--- Steps 6-8: pathway testing, combining results, volcano plots"
for id in $IDS; do
  echo "Rscript DE_pathways_all_samples.R $(q "$INT" "$META" "$id") &&" \
    "Rscript DE_combine_per_sample.R $(q "$WORK" "$INT" "$META" "$id") &&" \
    "Rscript DE_plot.R $(q "$WORK" "$INT" "$META" "$id")"
done > "$TASKS"
run_tasks step6-8

echo "--- Step 9: QC statistics notebook"
if command -v jupyter >/dev/null 2>&1 && jupyter kernelspec list 2>/dev/null | grep -qw ir; then
  echo "cp QC_stats.ipynb helper_functions.R $(q "$WORK/") &&" \
    "SCPRIME_INTERMEDIATE=$(q "$INT")SCPRIME_RESULTS=$(q "$OUT/results")SCPRIME_META=$(q "$META")" \
    "jupyter nbconvert --to notebook --execute --inplace $(q "$WORK/QC_stats.ipynb")" > "$TASKS"
  run_tasks step9
else
  echo "Jupyter with the R kernel (IRkernel) is not available: skipping."
fi

if [ -z "$SIM_SCORES" ]; then   # real data only
  echo "--- Step 10: recording the package versions"
  echo "Rscript session_info.R $(q "$OUT/session_info.txt")" > "$TASKS"
  run_tasks step10
fi

end=$(date +%s)
echo "=== Analysis finished in $((end - start)) s. Outputs in $OUT ==="
