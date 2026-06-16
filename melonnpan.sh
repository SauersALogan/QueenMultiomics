#!/bin/bash
#SBATCH -t 1-0
#SBATCH -p multicore_small
#SBATCH -n 8
#SBATCH -J melonnpan_cv
#SBATCH -o SLURM_outputs/%A_%a.out
#SBATCH -e SLURM_errors/%A_%a.err
#SBATCH --array=0-4
module use -a /mnt/bmh01-rds/coyte_lab_sequencing/software/common/modulesfiles
module load apps/binapps/anaconda3/2023.03
module load conda_envs
mamba activate r_env

# Create logs directory if it doesn't exist
mkdir -p CV_genes_strict

FOLD=$((SLURM_ARRAY_TASK_ID + 1))

# Run the fold script, passing the array task ID as the fold number
Rscript melonnpan_fold.R $FOLD
