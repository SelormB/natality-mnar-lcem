#!/bin/bash
# Simulation study, version 3 (adds MICE; each replicate keeps its own random stream). Archives version 2, then submits
# 200 tasks -> summary -> figures.
# Usage:   bash /projects/$USER/natem/slurm/run_sim.sh
set -e
cd /projects/$USER/natem
mkdir -p results/v2_superseded
[ -d results/sim ] && mv results/sim results/v2_superseded/sim_v2
mv results/07_sim_summary.* results/v2_superseded/ 2>/dev/null || true
j6=$(sbatch --parsable slurm/06_simulation.sh)
j7=$(sbatch --parsable --dependency=afterok:$j6 slurm/07_sim_summary.sh)
j9=$(sbatch --parsable --dependency=afterok:$j7 slurm/09_figures.sh)
echo "submitted: simulation $j6 (200 tasks) -> summary $j7 -> figures $j9"
