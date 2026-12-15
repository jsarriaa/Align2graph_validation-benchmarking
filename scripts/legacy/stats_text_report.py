#!/usr/bin/env python3
"""
stats_text_report.py
--------------------
Generate text-based statistics from anno_vs_a2m.tsv:
- Per combo (thresh × aligner): n, zero count, percentiles for start/end
- Per genome: similar breakdown
"""

import argparse
import os
import re

import pandas as pd
import numpy as np


def parse_cell_first(cell: str) -> tuple:
    """Extract first (start, end) from cell. Return (start, end) or (None, None)."""
    if cell in ('.', '?', ''):
        return (None, None)
    match = re.search(r'\((-?\d+),(-?\d+)\)', cell)
    if match:
        return (int(match.group(1)), int(match.group(2)))
    return (None, None)


def compute_stats(values):
    """Return dict with n, zeros, and percentiles."""
    if len(values) == 0:
        return {
            'n': 0,
            'n_zero': 0,
            'pct_le_100': 0,
            'pct_le_1k': 0,
            'pct_le_10k': 0,
            'pct_le_100k': 0,
            'pct_le_1m': 0,
            'min': None,
            'max': None,
            'mean': None,
            'median': None,
        }
    
    abs_vals = np.abs(values)
    return {
        'n': len(values),
        'n_zero': int((abs_vals == 0).sum()),
        'pct_le_100': 100 * (abs_vals <= 100).sum() / len(values),
        'pct_le_1k': 100 * (abs_vals <= 1_000).sum() / len(values),
        'pct_le_10k': 100 * (abs_vals <= 10_000).sum() / len(values),
        'pct_le_100k': 100 * (abs_vals <= 100_000).sum() / len(values),
        'pct_le_1m': 100 * (abs_vals <= 1_000_000).sum() / len(values),
        'min': int(abs_vals.min()),
        'max': int(abs_vals.max()),
        'mean': float(abs_vals.mean()),
        'median': float(np.median(abs_vals)),
    }


def main():
    ap = argparse.ArgumentParser(description='Text-based stats from anno_vs_a2m.tsv')
    ap.add_argument('--tsv', required=True, help='Input TSV file (required)')
    ap.add_argument('--outfile', help='Output text file (default: stats_report.txt in same dir as input)')
    ap.add_argument('--exclude-genomes', default='HOR_10350', help='Comma-separated genomes to exclude')
    args = ap.parse_args()

    # Set default output path if not provided
    if args.outfile is None:
        outdir = os.path.dirname(args.tsv) or '.'
        args.outfile = os.path.join(outdir, 'stats_report.txt')

    os.makedirs(os.path.dirname(args.outfile) or '.', exist_ok=True)
    exclude_set = {x.strip() for x in args.exclude_genomes.split(',') if x.strip()}

    # Read TSV
    df = pd.read_csv(args.tsv, sep='\t')
    print(f"Loaded {len(df)} rows from {args.tsv}")

    # Parse all cells, keep first result only
    genome_cols = df.columns[3:]
    
    records = []
    for idx, row in df.iterrows():
        thresh = row['thresh']
        mapper = row['mapper']
        
        for genome in genome_cols:
            if genome in exclude_set:
                continue
            cell = row[genome]
            start, end = parse_cell_first(cell)
            if start is not None and end is not None:
                records.append({
                    'thresh': str(thresh),
                    'mapper': mapper,
                    'genome': genome,
                    'start': start,
                    'end': end,
                })
    
    data_df = pd.DataFrame(records)
    print(f"Parsed {len(data_df)} valid observations (first result per cell)")

    # Build report
    report = []
    report.append("=" * 100)
    report.append("ANNOTATION vs A2G DISTANCE STATISTICS")
    report.append("=" * 100)
    report.append("")

    # ────────────────────────────────────────────────────────────────────────────
    # Per combo (thresh × aligner)
    # ────────────────────────────────────────────────────────────────────────────
    report.append("PER COMBO (THRESHOLD × ALIGNER) STATISTICS")
    report.append("-" * 100)
    
    combos = sorted(data_df.groupby(['thresh', 'mapper']).size().index,
                    key=lambda x: (int(x[0]), x[1]))
    
    for thresh, mapper in combos:
        sub = data_df[(data_df['thresh'] == thresh) & (data_df['mapper'] == mapper)]
        start_vals = sub['start'].to_numpy()
        end_vals = sub['end'].to_numpy()
        
        start_stats = compute_stats(start_vals)
        end_stats = compute_stats(end_vals)
        
        report.append(f"\nCOMBO: thresh={thresh}, mapper={mapper}")
        report.append(f"  n={start_stats['n']:,}")
        report.append(f"\n  START DIFF:")
        report.append(f"    zeros: {start_stats['n_zero']:,} ({100*start_stats['n_zero']/max(1,start_stats['n']):.1f}%)")
        report.append(f"    ≤100 bp: {start_stats['pct_le_100']:.1f}%")
        report.append(f"    ≤1k bp: {start_stats['pct_le_1k']:.1f}%")
        report.append(f"    ≤10k bp: {start_stats['pct_le_10k']:.1f}%")
        report.append(f"    ≤100k bp: {start_stats['pct_le_100k']:.1f}%")
        report.append(f"    ≤1M bp: {start_stats['pct_le_1m']:.1f}%")
        report.append(f"    range: [{start_stats['min']:,}, {start_stats['max']:,}] bp")
        report.append(f"    mean: {start_stats['mean']:.0f} bp, median: {start_stats['median']:.0f} bp")
        
        report.append(f"\n  END DIFF:")
        report.append(f"    zeros: {end_stats['n_zero']:,} ({100*end_stats['n_zero']/max(1,end_stats['n']):.1f}%)")
        report.append(f"    ≤100 bp: {end_stats['pct_le_100']:.1f}%")
        report.append(f"    ≤1k bp: {end_stats['pct_le_1k']:.1f}%")
        report.append(f"    ≤10k bp: {end_stats['pct_le_10k']:.1f}%")
        report.append(f"    ≤100k bp: {end_stats['pct_le_100k']:.1f}%")
        report.append(f"    ≤1M bp: {end_stats['pct_le_1m']:.1f}%")
        report.append(f"    range: [{end_stats['min']:,}, {end_stats['max']:,}] bp")
        report.append(f"    mean: {end_stats['mean']:.0f} bp, median: {end_stats['median']:.0f} bp")

    report.append("\n")
    report.append("=" * 100)
    report.append("PER GENOME STATISTICS")
    report.append("-" * 100)
    
    genomes = sorted(data_df['genome'].unique())
    for genome in genomes:
        sub = data_df[data_df['genome'] == genome]
        start_vals = sub['start'].to_numpy()
        end_vals = sub['end'].to_numpy()
        
        start_stats = compute_stats(start_vals)
        end_stats = compute_stats(end_vals)
        
        report.append(f"\nGENOME: {genome}")
        report.append(f"  n={start_stats['n']:,}")
        report.append(f"\n  START DIFF:")
        report.append(f"    zeros: {start_stats['n_zero']:,} ({100*start_stats['n_zero']/max(1,start_stats['n']):.1f}%)")
        report.append(f"    ≤100 bp: {start_stats['pct_le_100']:.1f}%")
        report.append(f"    ≤1k bp: {start_stats['pct_le_1k']:.1f}%")
        report.append(f"    ≤10k bp: {start_stats['pct_le_10k']:.1f}%")
        report.append(f"    ≤100k bp: {start_stats['pct_le_100k']:.1f}%")
        report.append(f"    ≤1M bp: {start_stats['pct_le_1m']:.1f}%")
        report.append(f"    range: [{start_stats['min']:,}, {start_stats['max']:,}] bp")
        report.append(f"    mean: {start_stats['mean']:.0f} bp, median: {start_stats['median']:.0f} bp")
        
        report.append(f"\n  END DIFF:")
        report.append(f"    zeros: {end_stats['n_zero']:,} ({100*end_stats['n_zero']/max(1,end_stats['n']):.1f}%)")
        report.append(f"    ≤100 bp: {end_stats['pct_le_100']:.1f}%")
        report.append(f"    ≤1k bp: {end_stats['pct_le_1k']:.1f}%")
        report.append(f"    ≤10k bp: {end_stats['pct_le_10k']:.1f}%")
        report.append(f"    ≤100k bp: {end_stats['pct_le_100k']:.1f}%")
        report.append(f"    ≤1M bp: {end_stats['pct_le_1m']:.1f}%")
        report.append(f"    range: [{end_stats['min']:,}, {end_stats['max']:,}] bp")
        report.append(f"    mean: {end_stats['mean']:.0f} bp, median: {end_stats['median']:.0f} bp")

    report.append("\n")
    report.append("=" * 100)

    # Write report
    report_text = "\n".join(report)
    with open(args.outfile, 'w') as f:
        f.write(report_text)

    print(f"Report written to {args.outfile}")
    print("\n" + report_text)


if __name__ == '__main__':
    main()
