#!/bin/bash
# Step 3: imputation (MAR and MNAR tilts) + causal effect of quitting smoking; one array task per delta.
# Run after step 2 (03_lcem) finishes:   sbatch /projects/$USER/natem/slurm/04_causal.sh
#SBATCH --account=rmacc-general
#SBATCH --partition=acpu
#SBATCH --qos=cpu-normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=10:00:00
#SBATCH --array=0-5
#SBATCH --job-name=natem_causal
#SBATCH --output=/projects/%u/natem/logs/04_causal_%A_%a.out
set -eo pipefail
export PATH=/curc/sw/install/R/4.4.0/bin:$PATH NATEM=/projects/$USER/natem OMP_NUM_THREADS=1
cd $NATEM
DELTAS=(-1 -0.5 0 0.5 1 2)
D=${DELTAS[$SLURM_ARRAY_TASK_ID]}
CC=0; [ "$D" = "0" ] && CC=1                       # the complete-case analysis runs once, with delta 0
NAT_DELTAS=$D NAT_TAG=d$D NAT_CC=$CC NAT_M=10 NAT_TREES=300 Rscript R/04_impute_causal.R
