#!/bin/bash
# Summarise the simulation. Run after all 06_simulation tasks finish:
#   sbatch --dependency=afterok:<06 job id> /projects/$USER/natem/slurm/07_sim_summary.sh
#SBATCH --account=rmacc-general
#SBATCH --partition=acpu
#SBATCH --qos=cpu-normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --mem=4G
#SBATCH --time=00:20:00
#SBATCH --job-name=natem_simsum
#SBATCH --output=/projects/%u/natem/logs/07_simsum_%j.out
export PATH=/curc/sw/install/R/4.4.0/bin:$PATH NATEM=/projects/$USER/natem
cd $NATEM && Rscript sim/07_sim_summary.R
