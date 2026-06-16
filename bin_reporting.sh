#!/bin/bash --login
#SBATCH -p serial
#SBATCH -n 1
#SBATCH -t 0-0:10
#SBATCH -J count_bins
#SBATCH -o SLURM_outputs/count_bins.out
#SBATCH -e SLURM_errors/count_bins.err

# Count bins from different binning methods per sample
echo -e "Sample_ID\tMetabat2\tMaxbin2\tCONCOCT" > bins_per_sample.txt

while read sample; do
  mb2=$(ls binning/${sample}/metabat2_bins/*.fa 2>/dev/null | wc -l)
  mx2=$(ls binning/${sample}/maxbin2_bins/*.fa 2>/dev/null | wc -l)
  con=$(ls binning/${sample}/concoct_bins/*.fa 2>/dev/null | wc -l)
  echo -e "${sample}\t${mb2}\t${mx2}\t${con}" >> bins_per_sample.txt
done < samples.txt

echo "Bin counting complete. Results saved to bins_per_sample.txt"
cat bins_per_sample.txt
