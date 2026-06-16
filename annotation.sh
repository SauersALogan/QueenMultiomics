#!/bin/bash --login
#SBATCH -t 4-0           # days-hours
#SBATCH -p multicore
#SBATCH -n 6
#SBATCH -J bin_annotation
#SBATCH -o SLURM_outputs/%A_%a.out
#SBATCH -e SLURM_errors/%A_%a.err
#SBATCH --array=1-16
module use -a /mnt/bmh01-rds/coyte_lab_sequencing/software/common/modulesfiles
module load apps/binapps/anaconda3/2023.03
module load conda_envs
mamba activate bakta

mapfile -t samples < bins.txt
sample_id=${samples[$SLURM_ARRAY_TASK_ID]}

bakta --db ../Databases/bakta/db_new/db/ \
    --output species_annotations/${sample_id} \
    --prefix "${sample_id}" \
    --threads $SLURM_NTASKS \
    --locus "Bin.${SLURM_ARRAY_TASK_ID}" \
    --locus-tag "Bin.${SLURM_ARRAY_TASK_ID}.locus" \
    --verbose \
    --force \
    species_representative_bins/${sample_id}.fa
