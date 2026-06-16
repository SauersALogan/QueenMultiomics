#!/bin/bash --login
#SBATCH -p serial
#SBATCH -n 1
#SBATCH -t 0-0:10
#SBATCH -J parse_quast
#SBATCH -o SLURM_outputs/parse_quast.out
#SBATCH -e SLURM_errors/parse_quast.err

# Parse QUAST reports for assembly statistics
echo -e "Sample_ID\tNum_Contigs\tTotal_Length\tN50\tLargest_Contig\tGC%" > assembly_report.txt

while read sample; do
  quast_file="assembly/${sample}/QUAST_out/report.txt"
  
  if [ -f "$quast_file" ]; then
    # Extract key statistics
    num_contigs=$(grep "^# contigs (>= 0 bp)" "$quast_file" | awk '{print $NF}')
    total_length=$(grep "^Total length (>= 0 bp)" "$quast_file" | awk '{print $NF}')
    n50=$(grep "^N50" "$quast_file" | awk '{print $NF}')
    largest=$(grep "^Largest contig" "$quast_file" | awk '{print $NF}')
    gc=$(grep "^GC (%)" "$quast_file" | awk '{print $NF}')
    
    echo -e "${sample}\t${num_contigs}\t${total_length}\t${n50}\t${largest}\t${gc}" >> assembly_report.txt
  else
    echo -e "${sample}\tMISSING\tMISSING\tMISSING\tMISSING\tMISSING" >> assembly_report.txt
  fi
done < samples.txt

echo "Statistics extracted from QUAST reports and saved to assembly_report.txt"
cat assembly_report.txt
