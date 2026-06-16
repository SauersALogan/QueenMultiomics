#!/bin/bash --login
#SBATCH -t 4-0           # days-hours
#SBATCH -p himem
#SBATCH -C icelake
#SBATCH -n 24
#SBATCH -J assembly_metaspades_only
#SBATCH -o SLURM_outputs/%A_%a.out
#SBATCH -e SLURM_errors/%A_%a.err
#SBATCH --array=0-3
module use -a /mnt/bmh01-rds/coyte_lab_sequencing/software/common/modulesfiles
module load apps/binapps/anaconda3/2023.03
module load conda_envs
mamba activate metawrap

mapfile -t samples < samples_redo.txt
sample_id=${samples[$SLURM_ARRAY_TASK_ID]}

metawrap assembly -t 8 -o assembly/${sample_id} \
	-1 raw_data/CM5_10.R1.raw.fastq.gz \
	-2 raw_data/CM5_10.R2.raw.fastq.gz -m 80000 --metaspades
