#!/bin/bash
# Step 7: knowledge distillation and class imbalance (very preterm risk score), temporal validation on 2024-2025.
# Run:   sbatch /projects/$USER/natem/slurm/10_distill.sh
#SBATCH --account=rmacc-general
#SBATCH --partition=acpu
#SBATCH --qos=cpu-normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=10:00:00
#SBATCH --job-name=natem_kd
#SBATCH --output=/projects/%u/natem/logs/10_distill_%j.out
set -eo pipefail
export PATH=/curc/sw/install/R/4.4.0/bin:$PATH NATEM=/projects/$USER/natem OMP_NUM_THREADS=1
cd $NATEM
Rscript -e 'if (!requireNamespace("glmnet", quietly = TRUE)) install.packages("glmnet", repos = "https://cloud.r-project.org")'
KD_TREES=300 KD_B=200 KD_TEACH_FRAC=0.25 MAX_TERMS=20 Rscript R/10_distill.R
