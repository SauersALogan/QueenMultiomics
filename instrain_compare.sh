#!/bin/bash --login
#SBATCH -t 4-0           # days-hours
#SBATCH -p himem
#SBATCH -C cascadelake
#SBATCH -n 8
#SBATCH -J instrain
#SBATCH -o SLURM_outputs/instrain.%A_%a.out
#SBATCH -e SLURM_errors/instrain.%A_%a.err
module use -a /mnt/bmh01-rds/coyte_lab_sequencing/software/common/modulesfiles
module load apps/binapps/anaconda3/2023.03
module load conda_envs
module load apps/binapps/trimmomatic/0.39
mamba activate instrain

mapfile -t samples < scripts/samples.txt
sample_id=${samples[$SLURM_ARRAY_TASK_ID]}

inStrain compare -i profiles/* -o inStrain_compare_output -p 8 --stb scaffold_to_bin.tsv
