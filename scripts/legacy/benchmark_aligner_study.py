#!/usr/bin/env python3
import argparse
import os
import re

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from adjustText import adjust_text


def parse_cell_first(cell: str):
    if pd.isna(cell):
        return None, None
    cell = str(cell)
    if cell in {'.', '?', ''}:
        return None, None
    match = re.search(r'\((-?\d+),(-?\d+)\)', cell)
    if not match:
        return None, None
    return int(match.group(1)), int(match.group(2))


def load_long_data(tsv_path, exclude_genomes):
    df = pd.read_csv(tsv_path, sep='\t')
    genome_cols = [c for c in df.columns[3:] if c not in exclude_genomes]

    records = []
    for _, row in df.iterrows():
        thresh = str(row['thresh'])
        mapper = str(row['mapper'])
        gene = row['gene']
        for genome in genome_cols:
            start, end = parse_cell_first(row[genome])
            if start is None:
                continue
            abs_start = abs(start)
            abs_end = abs(end)
            records.append({
                'thresh': thresh,
                'mapper': mapper,
                'gene': gene,
                'genome': genome,
                'start': start,
                'end': end,
                'abs_start': abs_start,
                'abs_end': abs_end,
                'abs_both_mean': (abs_start + abs_end) / 2.0,
                'abs_both_max': max(abs_start, abs_end),
                'is_exact_start': abs_start == 0,
                'is_exact_end': abs_end == 0,
                'is_exact_both': abs_start == 0 and abs_end == 0,
                'is_within_100bp_both': abs_start <= 100 and abs_end <= 100,
                'is_mismatch_1mb': max(abs_start, abs_end) > 1_000_000,
            })

    out = pd.DataFrame.from_records(records)
    return out


def compute_metrics(data_df):
    combo = (
        data_df.groupby(['thresh', 'mapper'], as_index=False)
        .agg(
            n=('gene', 'size'),
            exact_start_rate=('is_exact_start', 'mean'),
            exact_end_rate=('is_exact_end', 'mean'),
            exact_both_rate=('is_exact_both', 'mean'),
            within_100bp_both_rate=('is_within_100bp_both', 'mean'),
            mismatch_1mb_rate=('is_mismatch_1mb', 'mean'),
            mean_abs_start=('abs_start', 'mean'),
            mean_abs_end=('abs_end', 'mean'),
            median_abs_start=('abs_start', 'median'),
            median_abs_end=('abs_end', 'median'),
            mean_abs_both=('abs_both_mean', 'mean'),
            median_abs_both=('abs_both_mean', 'median'),
        )
    )

    for col in ['exact_start_rate', 'exact_end_rate', 'exact_both_rate', 'within_100bp_both_rate', 'mismatch_1mb_rate']:
        combo[col] = combo[col] * 100.0

    return combo


def ecdf_xy(values):
    if len(values) == 0:
        return np.array([0.0]), np.array([0.0])
    uniq_x, counts = np.unique(values, return_counts=True)
    cum_pct = 100.0 * np.cumsum(counts) / counts.sum()
    if uniq_x[0] == 0:
        return uniq_x.astype(float), cum_pct.astype(float)
    return np.concatenate(([0.0], uniq_x.astype(float))), np.concatenate(([0.0], cum_pct.astype(float)))


def plot_ecdf(data_df, outdir):
    thresholds = ['95', '98', '100']
    mappers = ['gmap', 'minimap', 'both']
    mapper_colors = {'gmap': '#1f77b4', 'minimap': '#ff7f0e', 'both': '#2ca02c'}

    fig, axes = plt.subplots(1, 2, figsize=(16, 6), sharey=True)

    # Collect all y-values at x=0 to set dynamic y-axis lower bound
    y_at_zero = []

    for ax, col in zip(axes, ['abs_start', 'abs_end']):
        for t in thresholds:
            for m in mappers:
                sub = data_df[(data_df['thresh'] == t) & (data_df['mapper'] == m)]
                x, y = ecdf_xy(sub[col].to_numpy())
                ls = '-' if t == '95' else ('--' if t == '98' else ':')
                ax.plot(x, y, color=mapper_colors[m], linestyle=ls, linewidth=1.8, alpha=0.9, label=f'{t}/{m}')
                # y value at x=0 is how many were exactly zero
                y_at_zero.append(y[0])

        ax.set_title('start_diff' if col == 'abs_start' else 'end_diff')
        ax.set_xlabel('Distance from annotation (bp)')
        ax.set_ylabel('Cumulative %')
        ax.set_xscale('symlog', linthresh=1)
        ax.set_xlim(0, 1_000_000)
        ax.grid(True, linewidth=0.3, alpha=0.3)
        ax.set_xticks([0, 10, 100, 1_000, 10_000, 100_000, 1_000_000])
        ax.set_xticklabels(['0', '10', '100', '1k', '10k', '100k', '1M'])

    # Dynamic y-axis: start slightly below the lowest starting point
    y_min = max(0, min(y_at_zero) - 2)
    for ax in axes:
        ax.set_ylim(y_min, 100)

    axes[1].legend(loc='center left', bbox_to_anchor=(1.02, 0.5), fontsize=8, title='thresh/mapper')
    fig.suptitle('Cumulative Accuracy (ECDF)')
    fig.tight_layout(rect=[0, 0, 0.87, 0.95])
    fig.savefig(os.path.join(outdir, 'benchmark_ecdf_start_end.png'), dpi=150)
    plt.close(fig)


def plot_performance_frontier(combo_metrics, outdir):
    # 1. Global typography and style tweaks
    plt.rcParams['font.family'] = 'sans-serif'
    plt.rcParams['font.sans-serif'] = ['Arial', 'Helvetica', 'DejaVu Sans']
    
    fig, ax = plt.subplots(figsize=(8, 6))

    mapper_markers = {'gmap': 'o', 'minimap': 's', 'both': 'D'}
    
    # 2. Modern, muted color palette (Soft Blue, Emerald Green, Coral Red)
    thresh_colors = {'95': '#3182bd', '98': '#31a354', '100': '#e6550d'}

    scatters = []
    texts = []

    for _, row in combo_metrics.iterrows():
        x = row['n']
        y = row['exact_both_rate']
        
        # 3. Enhanced marker styling (slightly larger, softer edges, white inner glow effect)
        sc = ax.scatter(
            x, y,
            s=130,                                  # Slightly larger
            marker=mapper_markers.get(row['mapper'], 'o'),
            color=thresh_colors.get(str(row['thresh']), '#444444'),
            edgecolor='white',                      # White edge for a cleaner "cutout" look
            linewidth=1.2,
            alpha=0.85,
            zorder=4
        )
        scatters.append(sc)
        
        # 4. Muted label colors so they don't distract from the markers
        t = ax.text(x, y, f"{row['thresh']}/{row['mapper']}", 
                    fontsize=9, color='#333333', zorder=5)
        texts.append(t)

    # 5. Clean, weighted titles and axis labels
    ax.set_title('Completeness vs Precision', fontsize=14, fontweight='bold', pad=15, color='#1a1a1a')
    ax.set_xlabel('Mapped Observations (n)', fontsize=11, fontweight='500', color='#4a4a4a', labelpad=10)
    ax.set_ylabel('Exact Start & End Match Rate (%)', fontsize=11, fontweight='500', color='#4a4a4a', labelpad=10)

    # 6. Beautiful, subtle dashed grid
    ax.grid(True, linestyle='--', color='#e0e0e0', linewidth=0.7, alpha=0.7, zorder=1)

    # 7. Despine: Remove top and right borders entirely
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)
    ax.spines['left'].set_color('#cccccc')
    ax.spines['bottom'].set_color('#cccccc')
    ax.tick_params(colors='#4a4a4a', length=4, width=1) # Soften tick marks

    # Run the text adjustment
    adjust_text(
        texts, 
        ax=ax,
        add_objects=scatters,
        force_points=0.8,
        force_text=0.5,
        expand_points=(2.0, 2.0),
        expand_text=(1.3, 1.3),
        arrowprops=dict(arrowstyle="-", color='#b0b0b0', lw=0.8, alpha=0.8, zorder=1) 
    )

    # 8. Borderless Legends
    handles_thresh = [
        plt.Line2D([0], [0], marker='o', color='w', markerfacecolor=thresh_colors[t], 
                   markeredgecolor='white', markersize=9, label=f'≥{t}')
        for t in ['95', '98', '100']
    ]
    handles_mapper = [
        plt.Line2D([0], [0], marker=mapper_markers[m], color='w', markerfacecolor='#555555', 
                   markeredgecolor='white', markersize=9, label=m.capitalize())
        for m in ['gmap', 'minimap', 'both']
    ]
    
    # frameon=False removes the legend box entirely for a much cleaner look
    legend1 = ax.legend(handles=handles_thresh, title='Identity', loc='lower center', 
                        fontsize=9, title_fontsize=10, frameon=False)
    ax.add_artist(legend1)
    
    # Legend 2
    ax.legend(handles=handles_mapper, title='Mapper', loc='lower right', 
              fontsize=9, title_fontsize=10, frameon=False)

    fig.tight_layout()
    fig.savefig(os.path.join(outdir, 'benchmark_performance_frontier.png'), dpi=300, bbox_inches='tight')
    plt.close(fig)

def plot_n_and_within100(combo_metrics, outdir):
    order = (
        combo_metrics
        .assign(thresh_num=combo_metrics['thresh'].astype(int))
        .sort_values(['thresh_num', 'mapper'])
        .drop(columns=['thresh_num'])
        .copy()
    )
    order['label'] = order['thresh'] + '/' + order['mapper']

    x = np.arange(len(order))
    fig, ax1 = plt.subplots(figsize=(9.5, 5.5))

    ax1.bar(x, order['n'].to_numpy(), color='#4c78a8', alpha=0.8, width=0.65)
    ax1.set_xlabel('Configuration (threshold/mapper)')
    ax1.set_ylabel('n mapped observations', color='#4c78a8')
    ax1.tick_params(axis='y', labelcolor='#4c78a8')
    ax1.set_xticks(x)
    ax1.set_xticklabels(order['label'].tolist(), rotation=35, ha='right')
    ax1.grid(axis='y', linewidth=0.3, alpha=0.3)

    ax2 = ax1.twinx()
    ax2.plot(x, order['within_100bp_both_rate'].to_numpy(), color='#e45756', marker='o', linewidth=2.0)
    ax2.set_ylabel('% matches within 100 bp (start & end)', color='#e45756')
    ax2.tick_params(axis='y', labelcolor='#e45756')
    y_min = max(0, float(order['within_100bp_both_rate'].min()) - 2.0)
    ax2.set_ylim(y_min, 100)

    plt.title('Completeness vs Close-Match Accuracy')
    fig.tight_layout()
    fig.savefig(os.path.join(outdir, 'benchmark_n_and_within100_linebar.png'), dpi=150)
    plt.close(fig)


def write_summary(combo_metrics, outdir):
    combo_sorted = combo_metrics.sort_values('exact_both_rate', ascending=False)
    best = combo_sorted.iloc[0]

    lines = []
    lines.append('Benchmark Summary\n')
    lines.append('=================\n')
    lines.append(
        f"Best exact-match precision (start&end): thresh={best['thresh']}, mapper={best['mapper']}, "
        f"exact_both={best['exact_both_rate']:.2f}% (n={int(best['n'])})"
    )

    for t in ['95', '98', '100']:
        tdf = combo_metrics[combo_metrics['thresh'] == t].set_index('mapper')
        if 'gmap' in tdf.index and 'minimap' in tdf.index:
            gap = tdf.loc['gmap', 'mean_abs_both'] - tdf.loc['minimap', 'mean_abs_both']
            lines.append(f"Mapper stability gap at thresh={t} (gmap - minimap mean_abs_both): {gap:,.2f} bp")

    lines.append('\nOutlier fraction (>1 Mb mismatch rate):')
    for _, r in combo_metrics.sort_values(['thresh', 'mapper']).iterrows():
        lines.append(
            f"  {r['thresh']}/{r['mapper']}: {r['mismatch_1mb_rate']:.4f}%"
        )

    with open(os.path.join(outdir, 'benchmark_summary.txt'), 'w') as handle:
        handle.write('\n'.join(lines) + '\n')


def main():
    ap = argparse.ArgumentParser(description='Benchmark aligner distance outputs with robust metrics and plots')
    ap.add_argument('--tsv', default='distances/anno_vs_a2m.tsv')
    ap.add_argument('--outdir', default='distance_plots')
    ap.add_argument('--exclude-genomes', default='HOR_10350')
    args = ap.parse_args()

    os.makedirs(args.outdir, exist_ok=True)
    exclude_set = {x.strip() for x in args.exclude_genomes.split(',') if x.strip()}

    print(f'Loading {args.tsv}...')
    data_df = load_long_data(args.tsv, exclude_set)
    print(f'Parsed observations: {len(data_df):,}')

    print('Computing metrics...')
    combo_metrics = compute_metrics(data_df)
    combo_metrics.to_csv(os.path.join(args.outdir, 'benchmark_metrics_by_combo.tsv'), sep='\t', index=False)

    print('Generating ECDF plot...')
    plot_ecdf(data_df, args.outdir)

    print('Generating performance frontier plot...')
    plot_performance_frontier(combo_metrics, args.outdir)

    print('Generating n vs within-100bp line+bar plot...')
    plot_n_and_within100(combo_metrics, args.outdir)

    print('Writing benchmark summary...')
    write_summary(combo_metrics, args.outdir)

    print(f'Done. Outputs in {args.outdir}/')


if __name__ == '__main__':
    main()
