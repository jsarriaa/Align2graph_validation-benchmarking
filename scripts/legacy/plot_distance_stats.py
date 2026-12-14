#!/usr/bin/env python3
"""
plot_distance_stats.py
----------------------
Generate unified bar plot from anno_vs_a2m.tsv:
- Single plot with all 9 combos (95/98/100 × gmap/minimap/both)
- Shows =0 and ≤100bp distance thresholds only
- Mappers color-coded (gmap/minimap/both)
- Side-by-side bars for start vs end distances
"""
import matplotlib
matplotlib.use('Agg')  # Use non-interactive backend
import matplotlib.pyplot as plt

import argparse
import os
import re

import pandas as pd
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import seaborn as sns


def parse_cell_first(cell: str) -> tuple:
    """Extract first (start, end) from cell. Return (start, end) or (None, None)."""
    if cell in ('.', '?', ''):
        return (None, None)
    match = re.search(r'\((-?\d+),(-?\d+)\)', cell)
    if match:
        return (int(match.group(1)), int(match.group(2)))
    return (None, None)


def load_data(tsv_path, exclude_set):
    """Load and parse TSV, keeping first result per cell."""
    df = pd.read_csv(tsv_path, sep='\t')
    genome_cols = df.columns[3:]
    
    records = []
    for idx, row in df.iterrows():
        thresh = row['thresh']
        mapper = row['mapper']
        gene = row['gene']
        
        for genome in genome_cols:
            if genome in exclude_set:
                continue
            cell = row[genome]
            start, end = parse_cell_first(cell)
            if start is not None and end is not None:
                records.append({
                    'thresh': str(thresh),
                    'mapper': mapper,
                    'gene': gene,
                    'genome': genome,
                    'start': start,
                    'end': end,
                })
    
    return pd.DataFrame(records)


def compute_percentiles(values):
    """Compute percentiles at distance thresholds."""
    if len(values) == 0:
        return {0: 0, 100: 0, 1_000: 0, 10_000: 0, 100_000: 0, 1_000_000: 0}
    
    abs_vals = np.abs(values)
    total = len(abs_vals)
    return {
        0: 100 * (abs_vals == 0).sum() / total,
        100: 100 * (abs_vals <= 100).sum() / total,
        1_000: 100 * (abs_vals <= 1_000).sum() / total,
        10_000: 100 * (abs_vals <= 10_000).sum() / total,
        100_000: 100 * (abs_vals <= 100_000).sum() / total,
        1_000_000: 100 * (abs_vals <= 1_000_000).sum() / total,
    }


def ecdf_xy(values):
    """Return x/y for ECDF using absolute bp distances; starts at (0,0) and ends at 100%."""
    if len(values) == 0:
        return np.array([0.0]), np.array([0.0])

    abs_vals = np.abs(values.astype(np.int64))
    uniq_x, counts = np.unique(abs_vals, return_counts=True)
    cum_pct = 100.0 * np.cumsum(counts) / counts.sum()

    if uniq_x[0] == 0:
        x = uniq_x.astype(float)
        y = cum_pct.astype(float)
    else:
        x = np.concatenate(([0.0], uniq_x.astype(float)))
        y = np.concatenate(([0.0], cum_pct.astype(float)))

    return x, y


def plot_unified_start_end(data_df, outdir):
    """Cumulative distribution plot: x=bp distance, y=%, lines for each combo colored by mapper."""
    thresholds = ['95', '98', '100']
    mappers = ['gmap', 'minimap', 'both']

    # Color map: one color per mapper
    mapper_colors = {'gmap': '#1f77b4', 'minimap': '#ff7f0e', 'both': '#2ca02c'}

    fig, (ax_start, ax_end) = plt.subplots(1, 2, figsize=(18, 7), sharey=True)

    # Prepare data for both start and end
    for ax, col_name in zip([ax_start, ax_end], ['start', 'end']):
        # Plot cumulative distribution for each combo
        for thresh in thresholds:
            for mapper in mappers:
                thresh_str = str(thresh)
                mapper_str = str(mapper)
                sub = data_df[(data_df['thresh'] == thresh_str) & (data_df['mapper'] == mapper_str)]

                vals = sub[col_name].to_numpy()
                x_bp, y_pct = ecdf_xy(vals)

                # Plot line
                color = mapper_colors[mapper]
                linestyle = '-' if thresh == '95' else ('--' if thresh == '98' else ':')
                label = f'{thresh}/{mapper}'
                ax.plot(x_bp, y_pct, color=color, linewidth=2,
                       linestyle=linestyle, label=label, alpha=0.8)

        # Labels and formatting
        ax.set_xlabel('bp difference', fontsize=11)
        ax.set_ylabel('%', fontsize=11)
        ax.set_title(f'{col_name.upper()}_diff', fontsize=12)
        ax.grid(True, linewidth=0.3, alpha=0.3)
        ax.set_xscale('symlog', linthresh=1)
        ax.set_xlim(0, 1_000_000)
        ax.set_xticks([0, 10, 100, 1_000, 10_000, 100_000, 1_000_000])
        ax.set_xticklabels(['0', '10', '100', '1k', '10k', '100k', '1M'])
        ax.set_ylim([80, 100])

        # Legend only on first subplot
        if ax == ax_start:
            ax.legend(fontsize=9, loc='lower right', ncol=2)

    fig.suptitle('Cumulative distribution of distance differences', fontsize=14, y=0.98)
    fig.tight_layout()
    fig.savefig(os.path.join(outdir, 'plot_unified_start_end.png'), dpi=300)
    plt.close(fig)
    print(f"  Saved plot_unified_start_end.png")


def plot_genome_distribution(data_df, outdir, thresh='98', mapper='both', require_genome=None, suffix=''):
    """Cumulative distribution (ECDF) comparing start/end absolute differences per genome."""
    sub = data_df[(data_df['thresh'] == str(thresh)) & (data_df['mapper'] == mapper)]

    if require_genome:
        keep_genes = set(sub.loc[sub['genome'] == require_genome, 'gene'])
        sub = sub[sub['gene'].isin(keep_genes)]

    if sub.empty:
        print(f"  No data for thresh={thresh}, mapper={mapper}; skipping genome plot")
        return

    counts = (
        sub.groupby('genome', as_index=False)
        .size()
        .rename(columns={'size': 'n'})
        .sort_values('n', ascending=False)
    )

    order = counts['genome'].tolist()
    n_map = {row['genome']: int(row['n']) for _, row in counts.iterrows()}

    fig, (ax_start, ax_end) = plt.subplots(1, 2, figsize=(18, 7), sharey=True)
    y_at_zero = []

    for ax, col_name in zip([ax_start, ax_end], ['start', 'end']):
        for genome in order:
            vals = sub.loc[sub['genome'] == genome, col_name].to_numpy()
            x_bp, y_pct = ecdf_xy(vals)
            ax.plot(x_bp, y_pct, linewidth=1.4, alpha=0.9, label=f"{genome} (n={n_map[genome]})")
            y_at_zero.append(y_pct[0])

        ax.set_title(f'{col_name}_diff', fontsize=12)
        ax.set_xlabel('bp difference', fontsize=11)
        ax.set_ylabel('%', fontsize=11)
        ax.grid(True, linewidth=0.3, alpha=0.3)
        ax.set_xscale('symlog', linthresh=1)
        ax.set_xlim(0, 1_000_000)
        ax.set_xticks([0, 10, 100, 1_000, 10_000, 100_000, 1_000_000])
        ax.set_xticklabels(['0', '10', '100', '1k', '10k', '100k', '1M'])

    y_min = max(0, min(y_at_zero) - 2)
    ax_start.set_ylim(y_min, 100)

    ax_end.legend(loc='lower right', fontsize=8, title='Genome')

    extra = f', genes with {require_genome}' if require_genome else ''
    fig.suptitle(f'Genome cumulative distribution (thresh={thresh}, mapper={mapper}{extra})', fontsize=14, y=0.98)
    fig.tight_layout(rect=[0, 0, 1.0, 0.96])
    out_name = f'plot_genomes_cumulative_{thresh}_{mapper}{suffix}.png'
    fig.savefig(os.path.join(outdir, out_name), dpi=300)
    plt.close(fig)
    print(f"  Saved {out_name}")


def main():
    ap = argparse.ArgumentParser(description='Generate grouped bar plot from anno_vs_a2m.tsv')
    ap.add_argument('--tsv', default='distances/anno_vs_a2m.tsv', help='Input TSV file')
    ap.add_argument('--outdir', default='distance_plots', help='Output directory')
    ap.add_argument('--exclude-genomes', default='HOR_10350', help='Comma-separated genomes to exclude')
    args = ap.parse_args()

    os.makedirs(args.outdir, exist_ok=True)
    exclude_set = {x.strip() for x in args.exclude_genomes.split(',') if x.strip()}

    print(f"Loading data from {args.tsv}...")
    data_df = load_data(args.tsv, exclude_set)
    print(f"Parsed {len(data_df):,} valid observations (first result per cell)")

    print("\nGenerating plot...")
    plot_unified_start_end(data_df, args.outdir)
    plot_genome_distribution(data_df, args.outdir, thresh='95', mapper='both')
    plot_genome_distribution(data_df, args.outdir, thresh='98', mapper='both')
    plot_genome_distribution(data_df, args.outdir, thresh='100', mapper='both')
    plot_genome_distribution(
        data_df,
        args.outdir,
        thresh='98',
        mapper='both',
        require_genome='MorexV3',
        suffix='_morexv3_only',
    )

    print(f"\nDone. Plot saved to {args.outdir}/")


if __name__ == '__main__':
    main()
