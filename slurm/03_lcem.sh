#!/bin/bash
# Step 2: latent-class EM, one model per gestation level (choose K on subsamples, full fits, EM vs SQUAREM vs BFGS).
# Run after the profile:   sbatch /projects/$USER/natem/slurm/03_lcem.sh
#SBATCH --account=rmacc-general
#SBATCH --partition=acpu
#SBATCH --qos=cpu-normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=14:00:00
#SBATCH --job-name=natem_lcem
#SBATCH --output=/projects/%u/natem/logs/03_lcem_%j.out
set -eo pipefail
export PATH=/curc/sw/install/R/4.4.0/bin:$PATH NATEM=/projects/$USER/natem OMP_NUM_THREADS=1
cd $NATEM
Rscript R/03_fit_lcem.R
