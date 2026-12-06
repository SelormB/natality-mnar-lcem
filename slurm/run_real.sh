#!/bin/bash
# Real data, version 2 (outcome-stratified latent-class model, combined smoking item, corrected MNAR tilt).
# Archives the version-1 results, then submits: EM (step 2) -> causal analysis, 6 deltas (step 3) -> combine.
# Usage:   bash /projects/$USER/natem/slurm/run_real.sh
set -e
cd /projects/$USER/natem
mkdir -p results/v1_superseded
mv results/03_* results/04_causal_* results/05_* results/v1_superseded/ 2>/dev/null || true
j2=$(sbatch --parsable slurm/03_lcem.sh)
j3=$(sbatch --parsable --dependency=afterok:$j2 slurm/04_causal.sh)
j4=$(sbatch --parsable --dependency=afterok:$j3 slurm/05_combine.sh)
echo "submitted: EM $j2 -> causal $j3 (6 tasks) -> combine $j4"
