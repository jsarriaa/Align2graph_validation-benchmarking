#!/usr/bin/env python3
"""Accuracy vs completeness of align2graph placements, one panel per graph (Figure 3).

x: placements with graph coordinates, % of evaluable (n / (n + no coords + other)).
y: exact start, % of placements with coordinates (as stats_tsv_report.py).
Dashed iso-lines: exact start over all evaluable placements (x * y / 100).
Colour = minimum identity, shape = --add_ranges, hollow diamond = --add_ranges both with k-mer presorting.

Usage: python plot_accuracy_completeness.py results/analyses/no_coords.tsv results/figures/accuracy_completeness.png
"""
import csv, sys
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

tsv, out = sys.argv[1], sys.argv[2]
rows = list(csv.DictReader(open(tsv), delimiter='\t'))

COLOR = {'95': '#257de0', '98': '#f47230', '100': '#00b894'}   # validated slots 1-3
MARK = {'gmap': 'o', 'minimap': 's', 'both': 'D'}
GRAPHS = ['gmap_geno', 'gmap_pro', 'mmap_geno', 'mmap_pro']
TEXT, TEXT2, GRID = '#191919', '#666666', '#e6e6e6'

plt.rcParams.update({'font.family': 'sans-serif', 'font.sans-serif': ['Arial', 'Helvetica', 'DejaVu Sans'],
                     'font.size': 9, 'axes.edgecolor': '#bdbdbd', 'axes.labelcolor': TEXT,
                     'xtick.color': TEXT2, 'ytick.color': TEXT2})

def xy(r):
    n, ev = int(r['n']), int(r['evaluable'])
    return 100 * n / ev, float(r['exact_start'])

pts = [xy(r) for r in rows]
xmin, xmax = min(p[0] for p in pts) - 0.25, max(p[0] for p in pts) + 0.4
ymin, ymax = min(p[1] for p in pts) - 0.3, max(p[1] for p in pts) + 0.25

fig, axes = plt.subplots(2, 2, figsize=(9, 7.2), sharex=True, sharey=True)
for ax, graph in zip(axes.flat, GRAPHS):
    ax.set_facecolor('white')
    ax.grid(color=GRID, linewidth=0.6)
    ax.set_axisbelow(True)
    # iso-lines of overall exact start (incl. placements with no coordinates) = x * y / 100
    xs = np.linspace(xmin, xmax, 200)
    for level in (94, 95, 96, 97):
        ys = 100 * level / xs
        ax.plot(xs, ys, color='#c8c8c8', linewidth=0.8, linestyle=(0, (3, 3)), zorder=1)
        xl = xmax - 0.03
        yl = 100 * level / xl
        if ymin < yl < ymax:
            ax.text(xl, yl + 0.02, f'{level}%', color='#9a9a9a', fontsize=7, ha='right', va='bottom', zorder=2,
                    bbox=dict(facecolor='white', edgecolor='none', pad=0.5))
    for r in rows:
        if r['graph'] != graph:
            continue
        x, y = xy(r)
        c = COLOR[r['minident']]
        presort = r['presorting'] != 'none'
        ax.scatter(x, y, s=70, marker=MARK[r['add_ranges']], zorder=3,
                   facecolor='white' if presort else c, edgecolor=c if presort else 'white',
                   linewidth=1.6 if presort else 1.5)
    # one label per presorting pair (mem and kmer nearly overlap), centred above the pair (95%: below)
    for ident in ('95', '98', '100'):
        ps = [r for r in rows if r['graph'] == graph and r['minident'] == ident and r['presorting'] != 'none']
        if ps:
            px = sum(xy(r)[0] for r in ps) / len(ps)
            py = max(xy(r)[1] for r in ps)
            ax.annotate(', '.join(r['presorting'] for r in sorted(ps, key=lambda r: r['presorting'], reverse=True)),
                        (px, py), xytext=(0, -9 if ident == '95' else 8), textcoords='offset points',
                        fontsize=7, color=TEXT2, ha='center', va='top' if ident == '95' else 'bottom')
    # direct identity labels next to the 'both / none' point of each identity
    for r in rows:
        if r['graph'] == graph and r['add_ranges'] == 'both' and r['presorting'] == 'none':
            x, y = xy(r)
            # 95%: below right; 98%: above left; 100%: right (its presorting points sit to the left)
            off, ha, va = {'95': ((8, -12), 'left', 'baseline'), '98': ((-9, 7), 'right', 'baseline'),
                           '100': ((9, 0), 'left', 'center')}[r['minident']]
            ax.annotate(f"{r['minident']}%", (x, y), xytext=off, textcoords='offset points',
                        fontsize=8.5, fontweight='bold', color=TEXT, ha=ha, va=va)
    ax.set_title(graph, color=TEXT, fontsize=10, loc='left', fontweight='bold')
    ax.set_xlim(xmin, xmax)
    ax.set_ylim(ymin, ymax)

for ax in axes[1]:
    ax.set_xlabel('Placements with graph coordinates (% of evaluable)')
for ax in axes[:, 0]:
    ax.set_ylabel('Exact start (% of placements with coordinates)')

# legends: identity (colour) and add_ranges (shape), plus presorting
from matplotlib.lines import Line2D
h_id = [Line2D([], [], marker='o', linestyle='', markersize=7, markerfacecolor=COLOR[i], markeredgecolor='white',
               label=f'{i}%') for i in ('95', '98', '100')]
h_ar = [Line2D([], [], marker=MARK[m], linestyle='', markersize=7, markerfacecolor='#7a7a7a', markeredgecolor='white',
               label=lab) for m, lab in (('gmap', 'GMAP'), ('minimap', 'minimap2'), ('both', 'Both'))]
h_ps = [Line2D([], [], marker='D', linestyle='', markersize=7, markerfacecolor='white', markeredgecolor='#7a7a7a',
               markeredgewidth=1.4, label='Both + k-mer presorting')]
h_iso = [Line2D([], [], color='#c8c8c8', linestyle=(0, (3, 3)), label='Exact start over all evaluable (iso-line)')]
kw = dict(frameon=False, fontsize=8.5, title_fontsize=8.5, loc='lower center')
l1 = fig.legend(handles=h_id, title='Min. identity', ncol=3, bbox_to_anchor=(0.2, -0.005), **kw)
l2 = fig.legend(handles=h_ar, title='--add_ranges', ncol=3, bbox_to_anchor=(0.5, -0.005), **kw)
fig.legend(handles=h_ps + h_iso, ncol=1, bbox_to_anchor=(0.82, -0.005), **kw)
fig.tight_layout(rect=(0, 0.07, 1, 1))
fig.savefig(out, dpi=200)
print(out)
