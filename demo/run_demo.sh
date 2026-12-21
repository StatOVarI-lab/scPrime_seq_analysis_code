#!/usr/bin/env bash
# Demo: simulates a small dataset and runs the complete analysis on it.
# THE DEMO DATA ARE SIMULATED, NOT REAL DATA.
#
# Usage, from the root of this repository:
#   bash demo/run_demo.sh [demo_dir]
#
# demo_dir defaults to ./simulated_demo. The simulated inputs and all
# outputs are written there. To run the same analysis on real data, use
# run_analysis.sh (see the README).
#
# The demo runs on this machine. To test the job submission on a cluster, set
# SCPRIME_EXECUTOR=auto (and SCPRIME_SUBMIT_ARGS if your cluster needs it).

set -euo pipefail

if [ ! -f helper_functions.R ]; then
  echo "Run this script from the root of the repository." >&2
  exit 1
fi

DEMO_DIR="${1:-simulated_demo}"
mkdir -p "$DEMO_DIR"

echo "=== Demo on SIMULATED data (not real data): $DEMO_DIR ==="
start=$(date +%s)

# To keep the demo short, up to 6 R processes run at the same time, each on one
# core (MC_CORES=1 stops NEBULA from starting extra workers; results are the same).
CORES=$(getconf _NPROCESSORS_ONLN 2>/dev/null || echo 1)
JOBS="${SCPRIME_JOBS:-$((CORES < 6 ? CORES : 6))}"

Rscript demo/simulate_demo_data.R "$DEMO_DIR"
# Simulated pathway scores replace PROGENy and MAYA, so neither is needed
SCPRIME_SIMULATED_PATHWAY_SCORES="$DEMO_DIR/simulated_pathway_scores.csv" \
  SCPRIME_EXECUTOR="${SCPRIME_EXECUTOR:-local}" SCPRIME_JOBS="$JOBS" MC_CORES=1 \
  bash run_analysis.sh "$DEMO_DIR/simulated_cellranger" \
  "$DEMO_DIR/simulated_pegRNA_metadata.csv" "$DEMO_DIR"
Rscript demo/check_demo_results.R "$DEMO_DIR"

end=$(date +%s)
echo "=== Demo finished in $((end - start)) s. Outputs (from SIMULATED data) in $DEMO_DIR ==="
