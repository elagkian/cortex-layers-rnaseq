#!/bin/bash
# Runs the whole pipeline inside ONE cluster job (12 CPUs, 72 GB). Submit from the repository folder,
# after the downloads (compute nodes have no internet):   sbatch snakemake.sbatch
# Settings below are for ETH Euler (SLURM); adjust them for another cluster.
#SBATCH --job-name=rnaseq-layers
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=12
#SBATCH --mem-per-cpu=6G
#SBATCH --time=24:00:00
#SBATCH --output=pipeline_%j.log

# Where conda is installed and which environment to use (override with: sbatch --export=ALL,CONDA_ENV=myenv ...)
CONDA_BASE=${CONDA_BASE:-$HOME/miniforge3}
CONDA_ENV=${CONDA_ENV:-rnaseq-layers}
source "$CONDA_BASE/etc/profile.d/conda.sh"
conda activate "$CONDA_ENV" || { echo "could not activate conda environment $CONDA_ENV"; exit 1; }

snakemake --unlock
# --cores 12: one STAR job (10 threads) at a time. Finished steps are skipped when you submit again.
snakemake --cores 12 --rerun-triggers mtime --rerun-incomplete --keep-going
