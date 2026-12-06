#!/bin/bash
# Step 6: real-data validation by masking (hide reported values, predict them, compare with the truth).
# Run:   sbatch /projects/$USER/natem/slurm/08_masking.sh
#SBATCH --account=rmacc-general
#SBATCH --partition=acpu
#SBATCH --qos=cpu-normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=24G
#SBATCH --time=06:00:00
#SBATCH --job-name=natem_mask
#SBATCH --output=/projects/%u/natem/logs/08_masking_%j.out
set -eo pipefail
export PATH=/curc/sw/install/R/4.4.0/bin:$PATH NATEM=/projects/$USER/natem OMP_NUM_THREADS=1
cd $NATEM
Rscript R/08_masking_validation.R
