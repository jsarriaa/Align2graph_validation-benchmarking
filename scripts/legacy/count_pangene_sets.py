#!/usr/bin/env python3
"""
Count pangene sets (logs) and genes within them.
Each pangene set is a group of homologous genes with at least 18 members.
"""

import pandas as pd
import re
from collections import defaultdict

print("Loading data...")
data = pd.read_csv('distances/anno_vs_a2m.tsv', sep='\t')

# Extract pangene set ID from gene names
# Gene format: BaRT2v18chr1HG000020.cdna.fna
# Pangene ID appears to be the numeric identifier (e.g., HG000020 = 000020)

pangene_sets = defaultdict(list)

for idx, row in data.iterrows():
    gene = row['gene']
    
    # Extract numeric ID from gene name
    # Pattern: HG followed by numbers
    match = re.search(r'HG(\d+)', gene)
    if match:
        pangene_id = match.group(1)
        pangene_sets[pangene_id].append(gene)

print(f"\nTotal unique pangenes: {len(pangene_sets):,}")

# Filter for pangene sets with at least 18 genes
valid_pangene_sets = {pid: genes for pid, genes in pangene_sets.items() if len(genes) >= 18}

print(f"Pangene sets with ≥18 genes: {len(valid_pangene_sets):,}")
print(f"Total genes in valid sets: {sum(len(g) for g in valid_pangene_sets.values()):,}")

# Statistics on pangene set sizes
set_sizes = [len(genes) for genes in pangene_sets.values()]
valid_set_sizes = [len(genes) for genes in valid_pangene_sets.values()]

print(f"\n" + "="*70)
print("PANGENE SET SIZE DISTRIBUTION")
print("="*70)
print(f"All pangene sets:")
print(f"  Min size: {min(set_sizes):,}")
print(f"  Max size: {max(set_sizes):,}")
print(f"  Mean size: {sum(set_sizes)/len(set_sizes):.1f}")
print(f"  Median size: {sorted(set_sizes)[len(set_sizes)//2]:,}")

print(f"\nValid pangene sets (≥18 genes):")
if valid_set_sizes:
    print(f"  Min size: {min(valid_set_sizes):,}")
    print(f"  Max size: {max(valid_set_sizes):,}")
    print(f"  Mean size: {sum(valid_set_sizes)/len(valid_set_sizes):.1f}")
    print(f"  Median size: {sorted(valid_set_sizes)[len(valid_set_sizes)//2]:,}")

# Breakdown by size
print(f"\n" + "="*70)
print("PANGENE SETS BY SIZE CATEGORY")
print("="*70)

size_categories = {
    '18-20': 0,
    '21-25': 0,
    '26-30': 0,
    '31-40': 0,
    '40+': 0
}

for pid, genes in valid_pangene_sets.items():
    size = len(genes)
    if 18 <= size <= 20:
        size_categories['18-20'] += 1
    elif 21 <= size <= 25:
        size_categories['21-25'] += 1
    elif 26 <= size <= 30:
        size_categories['26-30'] += 1
    elif 31 <= size <= 40:
        size_categories['31-40'] += 1
    else:
        size_categories['40+'] += 1

for cat, count in size_categories.items():
    print(f"  {cat:10s}: {count:>7,} sets")

# Summary
print(f"\n" + "="*70)
print("SUMMARY")
print("="*70)
pangenes_count = sum(len(g) for g in valid_pangene_sets.values())
print(f"Pangene sets (LOGs):    {len(valid_pangene_sets):>10,}")
print(f"Genes in pangene sets:  {pangenes_count:>10,}")
print(f"Min genes per set:      {min(valid_set_sizes) if valid_set_sizes else 0:>10,}")
print(f"Max genes per set:      {max(valid_set_sizes) if valid_set_sizes else 0:>10,}")
print("="*70)
