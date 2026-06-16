#!/usr/bin/env python3
"""
Parse Bakta GFF3 annotation files to create:
1. A summary CSV with annotation statistics
2. A merged GFF3 file containing all annotations
"""

import os
import sys
import glob
import re
from pathlib import Path
import csv

def parse_gff3_file(gff_path):
    """
    Parse a single Bakta GFF3 file and extract summary statistics.
    
    Returns:
        dict: Summary statistics for the bin
    """
    stats = {
        'bin_name': '',
        'bin_locus_id': '',
        'bin_taxonomy': '',
        'genome_size': 0,
        'num_contigs': 0,
        'n50': 0,
        'gaps': 0,
        'trnas': 0,
        'coding_sequences': 0,
        'coding_density': 0.0,
        'hypothetical_genes': 0,
        'pseudogenes': 0,
        'crispr_arrays': 0
    }
    
    # Store contig lengths for N50 calculation
    contig_lengths = []
    coding_length = 0
    total_length = 0
    
    with open(gff_path, 'r') as f:
        for line in f:
            line = line.strip()
            
            # Skip empty lines and comments (except sequence-region)
            if not line or (line.startswith('#') and not line.startswith('##sequence-region')):
                continue
            
            # Parse sequence-region for contig info
            if line.startswith('##sequence-region'):
                parts = line.split()
                if len(parts) >= 4:
                    contig_name = parts[1]
                    contig_length = int(parts[3])
                    contig_lengths.append(contig_length)
                    total_length += contig_length
                continue
            
            # Parse feature lines
            fields = line.split('\t')
            if len(fields) < 9:
                continue
            
            seqid, source, feature_type, start, end, score, strand, phase, attributes = fields
            
            # Extract bin locus ID from the first feature if not already set
            if not stats['bin_locus_id'] and 'locus_tag=' in attributes:
                match = re.search(r'locus_tag=([^;]+)', attributes)
                if match:
                    locus_tag = match.group(1)
                    # Extract the bin locus prefix (e.g., "Bin.0.locus" from "Bin.0.locus_00001")
                    locus_prefix = re.sub(r'_\d+$', '', locus_tag)
                    stats['bin_locus_id'] = locus_prefix
            
            # Count features
            if feature_type == 'region':
                stats['num_contigs'] += 1
            elif feature_type == 'tRNA':
                stats['trnas'] += 1
            elif feature_type == 'CDS':
                stats['coding_sequences'] += 1
                # Calculate coding length
                cds_length = int(end) - int(start) + 1
                coding_length += cds_length
                
                # Check if hypothetical
                if 'product=hypothetical protein' in attributes:
                    stats['hypothetical_genes'] += 1
            elif feature_type == 'pseudogene':
                stats['pseudogenes'] += 1
            elif feature_type == 'repeat_region' and 'CRISPR' in attributes:
                stats['crispr_arrays'] += 1
            elif feature_type == 'gap':
                stats['gaps'] += 1
    
    # Calculate N50
    if contig_lengths:
        contig_lengths.sort(reverse=True)
        target_length = sum(contig_lengths) / 2
        cumulative_length = 0
        for length in contig_lengths:
            cumulative_length += length
            if cumulative_length >= target_length:
                stats['n50'] = length
                break
    
    # Set genome size
    stats['genome_size'] = total_length
    
    # Calculate coding density
    if total_length > 0:
        stats['coding_density'] = round((coding_length / total_length) * 100, 1)
    
    # Extract bin name from file path
    bin_name = Path(gff_path).parent.name
    stats['bin_name'] = bin_name
    
    return stats

def merge_gff3_files(gff_files, output_path):
    """
    Merge multiple GFF3 files into a single file.
    
    Args:
        gff_files: List of paths to GFF3 files
        output_path: Path for the merged output file
    """
    with open(output_path, 'w') as outf:
        # Write header
        outf.write("##gff-version 3\n")
        outf.write("##feature-ontology https://github.com/The-Sequence-Ontology/SO-Ontologies/blob/v3.1/so.obo\n")
        outf.write("# Merged Bakta annotations\n")
        
        for gff_file in sorted(gff_files):
            # Write separator comment
            bin_name = Path(gff_file).parent.name
            outf.write(f"\n# Annotations from {bin_name}\n")
            
            with open(gff_file, 'r') as inf:
                for line in inf:
                    # Skip the header lines from individual files
                    if line.startswith('##gff-version'):
                        continue
                    if line.startswith('##feature-ontology'):
                        continue
                    if line.startswith('# Annotated with Bakta'):
                        continue
                    if line.startswith('# Software:'):
                        continue
                    if line.startswith('# Database:'):
                        continue
                    if line.startswith('# DOI:'):
                        continue
                    if line.startswith('# URL:')):
                        continue
                    
                    # Write everything else
                    outf.write(line)

def main():
    """Main function to process all GFF3 files."""
    
    # Set up paths
    annotation_dir = "bin_annota	tions"
    output_csv = "bakta_annotation_summary.csv"
    output_gff = "merged_annotations.gff3"
    
    if not os.path.exists(annotation_dir):
        print(f"Error: Directory '{annotation_dir}' not found", file=sys.stderr)
        sys.exit(1)
    
    # Find all GFF3 files
    gff_pattern = os.path.join(annotation_dir, "*", "*.gff3")
    gff_files = glob.glob(gff_pattern)
    
    if not gff_files:
        print(f"Error: No GFF3 files found in {annotation_dir}", file=sys.stderr)
        sys.exit(1)
    
    print(f"Found {len(gff_files)} GFF3 files")
    
    # Parse all files and collect statistics
    all_stats = []
    for gff_file in sorted(gff_files):
        print(f"Processing {gff_file}...")
        stats = parse_gff3_file(gff_file)
        all_stats.append(stats)
    
    # Write summary CSV
    print(f"\nWriting summary to {output_csv}...")
    with open(output_csv, 'w', newline='') as csvfile:
        fieldnames = [
            'Bin name', 'Bin Loci ID', 'Bin Taxonomy', 'Genome size',
            'Number of Contigs', 'N50', 'Gaps', 'tRNAs',
            'Coding sequences', 'Coding Density', 'Hypothetical genes',
            'Pseudogenes', 'CRISPR arrays'
        ]
        writer = csv.DictWriter(csvfile, fieldnames=fieldnames)
        
        writer.writeheader()
        for stats in all_stats:
            writer.writerow({
                'Bin name': stats['bin_name'],
                'Bin Loci ID': stats['bin_locus_id'],
                'Bin Taxonomy': stats['bin_taxonomy'],
                'Genome size': stats['genome_size'],
                'Number of Contigs': stats['num_contigs'],
                'N50': stats['n50'],
                'Gaps': stats['gaps'],
                'tRNAs': stats['trnas'],
                'Coding sequences': stats['coding_sequences'],
                'Coding Density': stats['coding_density'],
                'Hypothetical genes': stats['hypothetical_genes'],
                'Pseudogenes': stats['pseudogenes'],
                'CRISPR arrays': stats['crispr_arrays']
            })
    
    print(f"Summary written to {output_csv}")
    
    # Merge all GFF3 files
    print(f"\nMerging GFF3 files to {output_gff}...")
    merge_gff3_files(gff_files, output_gff)
    print(f"Merged GFF3 written to {output_gff}")
    
    print("\nDone!")
    print(f"  - Processed {len(gff_files)} bins")
    print(f"  - Summary: {output_csv}")
    print(f"  - Merged GFF3: {output_gff}")

if __name__ == "__main__":
    main()
