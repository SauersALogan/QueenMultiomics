#!/bin/bash --login
#SBATCH -t 4-0           # days-hours
#SBATCH -p himem
#SBATCH -C cascadelake
#SBATCH -n 6
#SBATCH -J CheckM2
#SBATCH -o SLURM_outputs/CheckM2.out
#SBATCH -e SLURM_errors/CheckM2.err
module use -a /mnt/bmh01-rds/coyte_lab_sequencing/software/common/modulesfiles
module load apps/binapps/anaconda3/2023.03
module load conda_envs
mamba activate UPNGS-refinement

checkm2 predict --threads $SLURM_NTASKS --input initial_bins \
    --output-directory checkm2_results --extension fa \
    --database_path ~/coyte_lab_sequencing/Databases/CheckM2_database/uniref100.KO.1.dmnd --force
