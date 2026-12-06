#!/bin/bash
# Simulation study (fully synthetic data, no real births): 200 small tasks x 1 replicate = 200 replicates per scenario,
# 8 scenarios (MCAR, MAR, MNAR-cov, MNAR-smoking at real and 10x missing rates).
# Methods: oracle, complete case, latent-class EM (MAR and true-delta MNAR), MICE. Small jobs (1 CPU, 4 GB, up to 4 h) so they fit into scheduler gaps despite low fair-share.
# Run:   sbatch /projects/$USER/natem/slurm/06_simulation.sh
#SBATCH --account=rmacc-general
#SBATCH --partition=acpu
#SBATCH --qos=cpu-normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=04:00:00
#SBATCH --array=0-199
#SBATCH --job-name=natem_sim
#SBATCH --output=/projects/%u/natem/logs/06_sim_%A_%a.out
set -eo pipefail
export PATH=/curc/sw/install/R/4.4.0/bin:$PATH NATEM=/projects/$USER/natem OMP_NUM_THREADS=1
cd $NATEM
SIM_N=100000 SIM_M=5 SIM_MULT=1,10 Rscript sim/06_simulation.R $SLURM_ARRAY_TASK_ID 1
