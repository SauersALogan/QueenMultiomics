#!/bin/bash --login
#SBATCH -t 4-0           # days-hours
#SBATCH -p multicore
#SBATCH -n 6
#SBATCH -J featureCounts
#SBATCH -o SLURM_outputs/%A_%a.out
#SBATCH -e SLURM_errors/%A_%a.err
#SBATCH --array=0-147
module use -a /mnt/bmh01-rds/coyte_lab_sequencing/software/common/modulesfiles
module load apps/binapps/anaconda3/2023.03
module load conda_envs
mamba activate EvoPipe

mapfile -t samples < samples.txt
sample_id=${samples[$SLURM_ARRAY_TASK_ID]}

samtools view -b -q 20 -F 4 species_mapping/${sample_id}_mapped.sam | \
    samtools sort -o species_mapping/${sample_id}_mapped_q20.bam
samtools index species_mapping/${sample_id}_mapped_q20.bam

featureCounts -T 1 -t CDS -g ID -a species_merged_annotations_fixed.gff \
    -o species_featureCounts/${sample_id}_counts.txt -p -B -C species_mapping/${sample_id}_mapped_q20.bam 
