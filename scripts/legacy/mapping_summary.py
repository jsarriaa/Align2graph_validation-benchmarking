#!/usr/bin/env python3
"""
Summarize single vs multi-mapping genes using vectorized operations.
"""

import pandas as pd
import numpy as np
import sys

# Accept input file as command-line argument
if len(sys.argv) < 2:
    print("Usage: python mapping_summary.py <input_tsv_file>")
    sys.exit(1)

input_file = sys.argv[1]

# Load the data
print(f"Loading alignment data from {input_file}...")
data = pd.read_csv(input_file, sep='\t')

# Get genome columns (everything after 'gene')
gene_col_idx = data.columns.tolist().index('gene')
genome_cols = data.columns[gene_col_idx + 1:].tolist()

print(f"Total genes in data: {len(data):,}")
print(f"Number of genomes: {len(genome_cols)}")

# Function to count mappings in a cell string
def count_mappings(cell_str):
    if pd.isna(cell_str) or cell_str == '.':
        return 0
    cell_str = str(cell_str)
    if ';' in cell_str:
        return cell_str.count(';') + 1
    elif '(' in cell_str:
        return 1
    else:
        return 0

# For each gene, find max mapping count across all genomes
print("Analyzing mapping patterns...")
mapping_categories = []

for idx, row in data.iterrows():
    if idx % 50000 == 0:
        print(f"  Processing gene {idx:,}...")
    
    # Count mappings for each genome
    max_count = 0
    for genome in genome_cols:
        count = count_mappings(row[genome])
        max_count = max(max_count, count)
    
    if max_count == 0:
        mapping_categories.append('unmapped')
    elif max_count == 1:
        mapping_categories.append('single')
    else:
        mapping_categories.append('multi')

data['mapping_category'] = mapping_categories

# Generate summary
single = (data['mapping_category'] == 'single').sum()
multi = (data['mapping_category'] == 'multi').sum()
unmapped = (data['mapping_category'] == 'unmapped').sum()
total = len(data)

print("\n" + "="*60)
print("MAPPING SUMMARY")
print("="*60)
print(f"Total unique genes:           {total:>10,}")
print(f"Single-mapping genes:         {single:>10,}")
print(f"Multi-mapping genes:          {multi:>10,}")
print(f"Unmapped genes:               {unmapped:>10,}")
print("="*60)

# Percentages
print(f"\nPercentages of total:")
print(f"Single-mapping:    {single / total * 100:>6.2f}%")
print(f"Multi-mapping:     {multi / total * 100:>6.2f}%")
print(f"Unmapped:          {unmapped / total * 100:>6.2f}%")

# Mapping status per genome
print("\n" + "="*60)
print("MAPPING STATUS PER GENOME")
print("="*60)

genome_stats = []

for genome in sorted(genome_cols):
    single_g = multi_g = unmapped_g = 0
    
    for idx, row in data.iterrows():
        cell = str(row[genome])
        if cell == '.' or pd.isna(cell):
            unmapped_g += 1
        elif ';' in cell:
            multi_g += 1
        else:
            single_g += 1
    
    total_g = single_g + multi_g + unmapped_g
    genome_stats.append({
        'genome': genome,
        'single': single_g,
        'multi': multi_g,
        'unmapped': unmapped_g,
        'single_pct': single_g / total_g * 100,
        'multi_pct': multi_g / total_g * 100,
        'unmapped_pct': unmapped_g / total_g * 100
    })
    
    print(f"{genome:20s}  Single: {single_g:>7,} ({single_g/total_g*100:>5.1f}%)  "
          f"Multi: {multi_g:>7,} ({multi_g/total_g*100:>5.1f}%)  "
          f"Unmapped: {unmapped_g:>7,} ({unmapped_g/total_g*100:>5.1f}%)")

# Summary statistics
print("\n" + "="*60)
print("KEY FINDINGS")
print("="*60)
print(f"""
This pangenome contains {total:,} annotated genes mapping to {len(genome_cols)} 
barley genomes in the pangenome graph.

Gene-level classification (based on mapping behavior across genomes):
  • {single:,} genes ({single/total*100:.1f}%) map to a single location across all genomes
  • {multi:,} genes ({multi/total*100:.1f}%) show evidence of multi-mapping 
    (duplicate loci, paralogs, or multi-location hits)
  • {unmapped:,} genes (<1%) have no alignments to any genome

Cell-level statistics (across all gene×genome combinations):
  Total alignment calls: {total * len(genome_cols):,}
  Single mappings per cell: {sum(s['single'] for s in genome_stats):,}
  Multi-mappings per cell: {sum(s['multi'] for s in genome_stats):,}
  Missing data calls: {sum(s['unmapped'] for s in genome_stats):,}

The high proportion of single-mapping genes ({single/total*100:.1f}%) indicates that most
genes in the pangenome have unique locations. The {multi/total*100:.1f}% multi-mapping genes
represent paralogous regions or genes with multiple functional copies.
""")
