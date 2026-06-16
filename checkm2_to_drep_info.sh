#!/bin/bash --login
#SBATCH -p serial
#SBATCH -n 1
#SBATCH -t 0-0:10
#SBATCH -J conversion
#SBATCH -o SLURM_outputs/conversion.out
#SBATCH -e SLURM_errors/conversion.err

tail -n +2 checkm2_results/quality_report.tsv | \
  awk -v OFS=',' 'BEGIN{print "genome,completeness,contamination"} 
  {print $1".fa",$2,$3}' > genome_info.csv
