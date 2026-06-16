#!/usr/bin/env python3

import os
import sys
import csv
import argparse

def merge_genome_info(input_dir, output_file):
    
    # Find all genome_info.tsv files
    files = []
    for root, dirs, filenames in os.walk(input_dir):
        for f in filenames:
            if "genome_info.tsv" in f:
                files.append(os.path.join(root, f))
    
    print(f"Found {len(files)} genome_info.tsv files")
    
    rows = []
    
    for f in files:
        # Extract sample name from filename
        # Assumes filename: SAMPLENAME_genome_info.tsv
        sample_name = os.path.basename(f).replace("_genome_info.tsv", "")
        
        try:
            with open(f, "r") as fh:
                reader = csv.DictReader(fh, delimiter="\t")
                for row in reader:
                    rows.append({
                        "Sample"         : sample_name,
                        "Genome"         : row["genome"],
                        "Coverage"       : row["coverage"],
                        "Nucl_diversity" : row["nucl_diversity"]
                    })
        except Exception as e:
            print(f"Failed to read {f}: {e}")
    
    print(f"Total rows: {len(rows)}")
    print(f"Samples: {len(set(r['Sample'] for r in rows))}")
    print(f"Genomes: {len(set(r['Genome'] for r in rows))}")
    
    # Write output
    with open(output_file, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=["Sample", "Genome", 
                                                  "Coverage", "Nucl_diversity"])
        writer.writeheader()
        writer.writerows(rows)
    
    print(f"Written to: {output_file}")

if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description="Merge inStrain genome_info.tsv files")
    parser.add_argument("--input_dir",   required=True,
                        help="Directory containing genome_info.tsv files")
    parser.add_argument("--output_file", required=True,
                        help="Output CSV filename")
    args = parser.parse_args()
    
    merge_genome_info(args.input_dir, args.output_file)
