#!/usr/bin/env python3
"""
Fast summary of single vs multi-mapping genes using pandas operations.
"""

import pandas as pd
import numpy as np
import sys

# Accept input file as command-line argument
if len(sys.argv) < 2:
    print("Usage: python mapping_summary_fast.py <input_tsv_file>")
    sys.exit(1)

input_file = sys.argv[1]

print(f"Loading alignment data from {input_file}...")
data = pd.read_csv(input_file, sep='\t')

gene_col_idx = data.columns.tolist().index('gene')
genome_cols = data.columns[gene_col_idx + 1:].tolist()

total_genes = len(data)
print(f"Total genes: {total_genes:,}")
print(f"Genomes: {len(genome_cols)}")

# Count mappings per gene (max across all genomes)
print("\nAnalyzing mapping patterns...")

mapping_counts = []

for idx, row in data.iterrows():
    if idx % 50000 == 0:
        print(f"  Processing {idx:,}...")
    
    max_count = 0
    for genome in genome_cols:
        cell = str(row[genome])
        if cell == '.' or pd.isna(cell):
            count = 0
        elif ';' in cell:
            count = cell.count(';') + 1
        else:
            count = 1
        max_count = max(max_count, count)
    
    mapping_counts.append(max_count)

# Categorize
single = sum(1 for c in mapping_counts if c == 1)
multi = sum(1 for c in mapping_counts if c > 1)
unmapped = sum(1 for c in mapping_counts if c == 0)

print("\n" + "="*70)
print("PANGENOME MAPPING SUMMARY")
print("="*70)
print(f"Total genes analyzed:         {total_genes:>12,}")
print(f"Single-mapping genes:         {single:>12,}  ({single/total_genes*100:>6.2f}%)")
print(f"Multi-mapping genes:          {multi:>12,}  ({multi/total_genes*100:>6.2f}%)")
print(f"Unmapped genes:               {unmapped:>12,}  ({unmapped/total_genes*100:>6.2f}%)")
print("="*70)

print(f"\nINTERPRETATION:")
print(f"  {single:,} genes ({single/total_genes*100:.1f}%) have unique pangenome loci")
print(f"  {multi:,} genes ({multi/total_genes*100:.1f}%) exist in duplicate/paralogous form")
print(f"  {unmapped:,} genes ({unmapped/total_genes*100:.1f}%) are absent from pangenome graph")

# Per-genome mapping status
print("\n" + "="*70)
print("MAPPING STATUS BY GENOME")
print("="*70)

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
    print(f"{genome:20s}  Single: {single_g:>6,} ({single_g/total_g*100:>5.1f}%)  "
          f"Multi: {multi_g:>6,} ({multi_g/total_g*100:>5.1f}%)  "
          f"Unmapped: {unmapped_g:>6,} ({unmapped_g/total_g*100:>5.1f}%)")

print("\n" + "="*70)
