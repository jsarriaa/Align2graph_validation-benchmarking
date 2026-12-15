#!/usr/bin/env python3
"""
Create visualization of mapping gene classification.
"""

import matplotlib.pyplot as plt
import matplotlib.patches as mpatches

# Data
categories = ['Pangenes\n(LOGs)', 'Outside LOGs']
counts = [34292, 239869]
percentages = [12.51, 87.49]
colors = ['#2ecc71', '#95a5a6']

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14, 5))

# Pie chart
wedges, texts, autotexts = ax1.pie(
    counts, 
    labels=categories,
    autopct='%1.2f%%',
    colors=colors,
    startangle=90,
    textprops={'fontsize': 11, 'weight': 'bold'}
)
ax1.set_title('Pangene Set Distribution\n(n=274,161 total genes; 34,292 LOGs)', 
              fontsize=13, weight='bold', pad=20)

# Make percentage text white and bold
for autotext in autotexts:
    autotext.set_color('white')
    autotext.set_weight('bold')
    autotext.set_fontsize(10)

# Bar chart with counts and percentages
x_pos = range(len(categories))
bars = ax2.bar(x_pos, counts, color=colors, edgecolor='black', linewidth=1.5)

# Add value labels on bars
for i, (bar, count, pct) in enumerate(zip(bars, counts, percentages)):
    height = bar.get_height()
    ax2.text(bar.get_x() + bar.get_width()/2., height,
             f'{count:,}\n({pct:.2f}%)',
             ha='center', va='bottom', fontsize=10, weight='bold')

ax2.set_xlabel('Gene Category', fontsize=11, weight='bold')
ax2.set_ylabel('Count', fontsize=11, weight='bold')
ax2.set_title('Gene Counts: Pangene Sets vs Other', fontsize=13, weight='bold', pad=20)
ax2.set_xticks(x_pos)
ax2.set_xticklabels(categories)
ax2.grid(axis='y', alpha=0.3, linestyle='--')
ax2.set_axisbelow(True)

plt.tight_layout()
plt.savefig('distance_plots/mapping_classification.png', dpi=100, bbox_inches='tight')
print("Saved plot: distance_plots/mapping_classification.png")

# Also create a summary stats figure
fig, ax = plt.subplots(figsize=(10, 6))
ax.axis('off')

summary_text = """
PANGENOME STRUCTURE SUMMARY

274,161 total annotated genes → 34,292 pangene sets (LOGs)

━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━

Pangene Sets (LOGs):       34,292  (12.51%)
  Genes present in ≥18 of 20 genomes
  Each LOG = one reference gene + homologs

Genes outside LOGs:       239,869  (87.49%)
  Do not meet 18-of-20 genome threshold
  May be lineage-specific or rare paralogs

━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━

PANGENOME CORE:
  Pangene sets represent the pangenome's core
  structure - genes present in most genomes.
  
  12.51% of annotations form this stable core,
  while 87.49% are more sparse or lineage-specific.
"""

ax.text(0.05, 0.95, summary_text, transform=ax.transAxes,
        fontsize=11, verticalalignment='top', fontfamily='monospace',
        bbox=dict(boxstyle='round', facecolor='wheat', alpha=0.5))

plt.tight_layout()
plt.savefig('distance_plots/mapping_summary_text.png', dpi=100, bbox_inches='tight')
print("Saved plot: distance_plots/mapping_summary_text.png")
