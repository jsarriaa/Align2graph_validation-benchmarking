#!/usr/bin/env python3
"""
stats_tsv_report.py
-------------------
Generate TSV statistics from anno_vs_a2m.tsv:
- Per combo (thresh × mapper)
- Per genome
- Uses mismatch definition requested by user: abs(distance) < 1,000,000
"""

import argparse
import os
import re

import numpy as np
import pandas as pd


def parse_cell_first(cell: str):
    if pd.isna(cell):
        return None, None
    cell = str(cell)
    if cell in ('.', '?', ''):
        return None, None
    m = re.search(r'\((-?\d+),(-?\d+)\)', cell)
    if not m:
        return None, None
    return int(m.group(1)), int(m.group(2))


def load_long_data(tsv_path: str, exclude_set: set):
    df = pd.read_csv(tsv_path, sep='\t')
    genome_cols = [c for c in df.columns[3:] if c not in exclude_set]

    records = []
    for _, row in df.iterrows():
        thresh = str(row['thresh'])
        mapper = str(row['mapper'])
        gene = row['gene']
        for genome in genome_cols:
            start, end = parse_cell_first(row[genome])
            if start is None:
                continue
            records.append({
                'thresh': thresh,
                'mapper': mapper,
                'gene': gene,
                'genome': genome,
                'start': start,
                'end': end,
            })

    out = pd.DataFrame.from_records(records)
    out['abs_start'] = out['start'].abs()
    out['abs_end'] = out['end'].abs()
    return out


def summarize_series(abs_vals: np.ndarray):
    n = len(abs_vals)
    if n == 0:
        return {
            'n': 0,
            'n_zero': 0,
            'pct_zero': 0.0,
            'pct_le_100': 0.0,
            'pct_le_1k': 0.0,
            'pct_le_10k': 0.0,
            'pct_le_100k': 0.0,
            'pct_le_1m': 0.0,
            'pct_mismatch_under_1mb': 0.0,
            'min_bp': np.nan,
            'max_bp': np.nan,
            'mean_bp': np.nan,
            'median_bp': np.nan,
        }

    return {
        'n': int(n),
        'n_zero': int((abs_vals == 0).sum()),
        'pct_zero': 100.0 * float((abs_vals == 0).sum()) / n,
        'pct_le_100': 100.0 * float((abs_vals <= 100).sum()) / n,
        'pct_le_1k': 100.0 * float((abs_vals <= 1_000).sum()) / n,
        'pct_le_10k': 100.0 * float((abs_vals <= 10_000).sum()) / n,
        'pct_le_100k': 100.0 * float((abs_vals <= 100_000).sum()) / n,
        'pct_le_1m': 100.0 * float((abs_vals <= 1_000_000).sum()) / n,
        'pct_mismatch_under_1mb': 100.0 * float((abs_vals < 1_000_000).sum()) / n,
        'min_bp': int(abs_vals.min()),
        'max_bp': int(abs_vals.max()),
        'mean_bp': float(abs_vals.mean()),
        'median_bp': float(np.median(abs_vals)),
    }


def make_group_summary(data_df: pd.DataFrame, group_cols: list[str]):
    rows = []
    grouped = data_df.groupby(group_cols, sort=True)

    for keys, sub in grouped:
        if not isinstance(keys, tuple):
            keys = (keys,)
        base = {col: val for col, val in zip(group_cols, keys)}

        start_stats = summarize_series(sub['abs_start'].to_numpy())
        end_stats = summarize_series(sub['abs_end'].to_numpy())

        row = dict(base)
        row['n'] = int(len(sub))

        for k, v in start_stats.items():
            if k == 'n':
                continue
            row[f'start_{k}'] = v

        for k, v in end_stats.items():
            if k == 'n':
                continue
            row[f'end_{k}'] = v

        rows.append(row)

    out = pd.DataFrame(rows)
    return out


def main():
    ap = argparse.ArgumentParser(description='Export stats analysis as TSV')
    ap.add_argument('--tsv', required=True, help='Input TSV file (required)')
    ap.add_argument('--outdir', help='Output directory (default: same dir as input TSV)')
    ap.add_argument('--exclude-genomes', default='HOR_10350', help='Comma-separated genomes to exclude')
    ap.add_argument('--thresh', default=None, help='Optional filter: threshold value (e.g., 98)')
    ap.add_argument('--mapper', default=None, help='Optional filter: mapper value (e.g., both)')
    ap.add_argument('--genome-only', action='store_true', help='Write only per-genome summary')
    args = ap.parse_args()

    # Set default output directory if not provided
    if args.outdir is None:
        args.outdir = os.path.dirname(args.tsv) or '.'

    os.makedirs(args.outdir, exist_ok=True)
    exclude_set = {x.strip() for x in args.exclude_genomes.split(',') if x.strip()}

    print(f'Loading {args.tsv} ...')
    data_df = load_long_data(args.tsv, exclude_set)
    print(f'Parsed {len(data_df):,} observations')

    if args.thresh is not None:
        data_df = data_df[data_df['thresh'] == str(args.thresh)]
    if args.mapper is not None:
        data_df = data_df[data_df['mapper'] == str(args.mapper)]

    if data_df.empty:
        raise SystemExit('No rows left after applying filters.')

    print('Computing per-genome summary ...')
    genome_df = make_group_summary(data_df, ['genome'])
    genome_df = genome_df.sort_values('genome')

    suffix_parts = []
    if args.thresh is not None:
        suffix_parts.append(f"thresh{args.thresh}")
    if args.mapper is not None:
        suffix_parts.append(f"mapper{args.mapper}")
    suffix = ('_' + '_'.join(suffix_parts)) if suffix_parts else ''

    combo_out = os.path.join(args.outdir, f'stats_report_combo{suffix}.tsv')
    genome_out = os.path.join(args.outdir, f'stats_report_genome{suffix}.tsv')

    if not args.genome_only:
        print('Computing per-combo summary ...')
        combo_df = make_group_summary(data_df, ['thresh', 'mapper'])
        combo_df = combo_df.sort_values(by=['thresh', 'mapper'], key=lambda s: s.astype(str))
        combo_df.to_csv(combo_out, sep='\t', index=False)
        print(f'Wrote {combo_out}')

    genome_df.to_csv(genome_out, sep='\t', index=False)
    print(f'Wrote {genome_out}')
    print('Mismatch rule used: abs(distance) < 1,000,000')


if __name__ == '__main__':
    main()
