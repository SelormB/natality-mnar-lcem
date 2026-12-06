#!/bin/bash
# Draw all figures from the saved result files into /projects/$USER/natem/figures/.
# Run:   sbatch /projects/$USER/natem/slurm/09_figures.sh
#SBATCH --account=rmacc-general
#SBATCH --partition=acpu
#SBATCH --qos=cpu-normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --mem=4G
#SBATCH --time=00:20:00
#SBATCH --job-name=natem_figs
#SBATCH --output=/projects/%u/natem/logs/09_figures_%j.out
export PATH=/curc/sw/install/R/4.4.0/bin:$PATH NATEM=/projects/$USER/natem
cd $NATEM && Rscript R/09_figures.R
