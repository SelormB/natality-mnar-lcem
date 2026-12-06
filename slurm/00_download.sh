#!/bin/bash
# Download the NCHS natality public-use files 2016-2025 (about 2.3 GB) with resume and retries.
# Run:   sbatch /projects/$USER/natem/slurm/00_download.sh
#SBATCH --account=rmacc-general
#SBATCH --partition=acpu
#SBATCH --qos=cpu-normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --mem=4G
#SBATCH --time=03:00:00
#SBATCH --job-name=natem_dl
#SBATCH --output=/projects/%u/natem/logs/00_download_%j.out
cd /projects/$USER/natem/data/raw
BASE=https://ftp.cdc.gov/pub/Health_Statistics/NCHS/Datasets/DVS/natality
# exact file names as listed on the CDC server (capitalisation varies by year)
for f in Nat2016us.zip Nat2017US.zip Nat2018us.zip Nat2019us.zip Nat2020us.zip nat2021us.zip nat2022us.zip \
         Nat2023us.zip Nat2024us.zip Nat2025US.zip; do
  for try in $(seq 1 30); do
    curl -sSfL -C - --retry 5 -o $f $BASE/$f && break
    sleep 10
  done
  if unzip -tq $f >/dev/null 2>&1; then echo "$f ok $(du -h $f | cut -f1)"; else echo "$f FAILED"; fi
done
