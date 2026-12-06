#!/bin/bash
# Read the 10 years and build the missing-data profile.
# Run after the download:   sbatch /projects/$USER/natem/slurm/01_profile.sh
#SBATCH --account=rmacc-general
#SBATCH --partition=acpu
#SBATCH --qos=cpu-normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=160G
#SBATCH --time=04:00:00
#SBATCH --job-name=natem_profile
#SBATCH --output=/projects/%u/natem/logs/01_profile_%j.out
set -eo pipefail
export PATH=/curc/sw/install/R/4.4.0/bin:$PATH NATEM=/projects/$USER/natem
cd $NATEM
Rscript -e 'if (!requireNamespace("data.table", quietly = TRUE)) install.packages("data.table", repos = "https://cloud.r-project.org")'
Rscript R/01_read_natality.R
Rscript R/02_missing_profile.R
