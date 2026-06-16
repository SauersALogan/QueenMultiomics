#!/bin/bash --login
#SBATCH -t 4-0           # days-hours
#SBATCH -p multicore_small
#SBATCH -n 2
#SBATCH -J CoverM
#SBATCH -o SLURM_outputs/%A_%a.out
#SBATCH -e SLURM_errors/%A_%a.err
#SBATCH --array=1-147
module use -a /mnt/bmh01-rds/coyte_lab_sequencing/software/common/modulesfiles
module load apps/binapps/anaconda3/2023.03
module load conda_envs
mamba activate CoverM

mapfile -t samples < samples.txt
sample_id=${samples[$SLURM_ARRAY_TASK_ID]}

samtools view -b -q 20 -F 4 species_mapping/${sample_id}_mapped.sam | \
    samtools sort -o species_mapping/${sample_id}_mapped_q20.bam
samtools index species_mapping/${sample_id}_mapped_q20.bam

coverm genome \
    --bam-files species_mapping/${sample_id}_mapped_q20.bam \
    --genome-fasta-files species_representative_bins/*.fa \
    -t $SLURM_NTASKS -m trimmed_mean tpm -o species_abundances/${sample_id}_bin_abundance_coverm.tsv
