#!/bin/bash --login
#SBATCH -t 4-0           # days-hours
#SBATCH -p multicore
#SBATCH -n 8
#SBATCH -J binning
#SBATCH -o SLURM_outputs/dereplication.out
#SBATCH -e SLURM_errors/dereplication.err
module use -a /mnt/bmh01-rds/coyte_lab_sequencing/software/common/modulesfiles
module load apps/binapps/anaconda3/2023.03
module load conda_envs
mamba activate drep2

dRep dereplicate species_dereplicated_bins \
    -g initial_bins/*.fa \
    --S_algorithm fastANI \
    -sa 0.95 \
    -nc 0.30 \
    -comp 50 \
    -con 5 \
    --genomeInfo genome_info.csv
