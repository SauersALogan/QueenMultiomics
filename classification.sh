#!/bin/bash --login
#SBATCH -p himem   # This allows us access to the high memory nodes
#SBATCH -C icelake
#SBATCH -n 24          # (or --ntasks=) Number of cores (2--168 on AMD)
#SBATCH -t 1-0 # This sets the time limit for the job at 24 hours if we did 0-1 it would be one hour
#SBATCH -J Bin_classification
#SBATCH -o SLURM_outputs/Classification.out
#SBATCH -e SLURM_errors/Classification.err
module use -a /mnt/bmh01-rds/coyte_lab_sequencing/software/common/modulesfiles
module load apps/binapps/anaconda3/2023.03
module load conda_envs
mamba activate GTDB

export GTDBTK_DATA_PATH=/mnt/iusers01/merman01/p26650ls/scratch/Databases/GTDB_reference/release226

gtdbtk classify_wf --genome_dir species_representative_bins --out_dir species_classifications \
    --extension .fa --mash_db mash_db --cpus 8 --pplacer_cpus 4
