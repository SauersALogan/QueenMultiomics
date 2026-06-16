#!/bin/bash --login
#SBATCH -p serial
#SBATCH -n 1
#SBATCH -t 0-1:00
#SBATCH -J parse_quast
#SBATCH -o SLURM_outputs/parse_quast.out
#SBATCH -e SLURM_errors/parse_quast.err

python annotation_merge_and_summary.py --input --output merged_features.txt --metric TPM
