#!/bin/bash
# Combine the per-delta results. Run after all 04_causal array tasks finish:
#   sbatch --dependency=afterok:<04 job id> /projects/$USER/natem/slurm/05_combine.sh
#SBATCH --account=rmacc-general
#SBATCH --partition=acpu
#SBATCH --qos=cpu-normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --mem=4G
#SBATCH --time=00:20:00
#SBATCH --job-name=natem_combine
#SBATCH --output=/projects/%u/natem/logs/05_combine_%j.out
export PATH=/curc/sw/install/R/4.4.0/bin:$PATH NATEM=/projects/$USER/natem
cd $NATEM && Rscript R/05_combine.R
