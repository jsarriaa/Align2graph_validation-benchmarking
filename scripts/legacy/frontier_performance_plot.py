#!/usr/bin/env python3
import os
import sys
import argparse
import pandas as pd
import matplotlib.pyplot as plt
from adjustText import adjust_text

def plot_performance_frontier(combo_metrics, output_filename):
    # 1. Global typography and style tweaks
    plt.rcParams['font.family'] = 'sans-serif'
    plt.rcParams['font.sans-serif'] = ['Arial', 'Helvetica', 'DejaVu Sans']
    
    fig, ax = plt.subplots(figsize=(8.5, 6.5))

    # 2. Assign geometric shapes to the Mappers/Aligners
    mapper_markers = {'gmap': 'o', 'minimap': 's', 'both': 'D'}
    
    # 3. Dynamic color assignment for Databases (Modern, publication-ready palette)
    db_colors_palette = ['#1f77b4', '#2ca02c', '#9467bd', '#ff7f0e', '#e377c2']
    unique_dbs = sorted(combo_metrics['database'].dropna().unique())
    db_colors = {db: db_colors_palette[i % len(db_colors_palette)] for i, db in enumerate(unique_dbs)}

    scatters = []
    texts = []

    # Safe column fallback checks
    y_col = 'exact_start' if 'exact_start' in combo_metrics.columns else 'exact_both_rate'
    mapper_col = 'add_ranges' if 'add_ranges' in combo_metrics.columns else 'mapper'
    thresh_col = 'ident' if 'ident' in combo_metrics.columns else 'thresh'

    for _, row in combo_metrics.iterrows():
        x = row['n']
        y = row[y_col]
        current_db = str(row['database'])
        
        # 4. Enhanced marker styling (color based on database, shape based on mapper)
        sc = ax.scatter(
            x, y,
            s=140,                                  
            marker=mapper_markers.get(str(row[mapper_col]).lower(), 'o'), 
            color=db_colors.get(current_db, '#444444'),
            edgecolor='white',                      
            linewidth=1.2,
            alpha=0.9,
            zorder=4
        )
        scatters.append(sc)
        
        # 5. Clean, ultra-short text labels (Identity only)
        label_text = f""
        t = ax.text(x, y, label_text, fontsize=9, color='#222222', 
                    fontweight='500', ha='center', va='center', zorder=5)
        texts.append(t)

    # 6. Clean, weighted titles and axis labels
    ax.set_xlabel('Observations (n)', fontsize=11, fontweight='500', color='#4a4a4a', labelpad=10)
    ax.set_ylabel('Exact Match Rate (%)', fontsize=11, fontweight='500', color='#4a4a4a', labelpad=10)

    # 7. Subtle dashed grid background
    ax.grid(True, linestyle='--', color='#e0e0e0', linewidth=0.7, alpha=0.7, zorder=1)

    # 8. Despining (Open, minimalist plot canvas layout)
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)
    ax.spines['left'].set_color('#cccccc')
    ax.spines['bottom'].set_color('#cccccc')
    ax.tick_params(colors='#4a4a4a', length=4, width=1)

    # 9. Run the text adjustment physics engine
    adjust_text(
        texts, 
        ax=ax,
        add_objects=scatters,
        force_points=0.6,
        force_text=0.4,
        expand_points=(1.5, 1.5),
        expand_text=(1.2, 1.2),
        arrowprops=dict(arrowstyle="-", color='#b0b0b0', lw=0.8, alpha=0.7, zorder=1) 
    )

    # 10. Reconstructed Side-by-Side Legends enclosed in sharp boxes
    handles_db = [
        plt.Line2D([0], [0], marker='o', color='w', markerfacecolor=db_colors[db], 
                   markeredgecolor='white', markersize=9, label=db)
        for db in unique_dbs
    ]
    handles_mapper = [
        plt.Line2D([0], [0], marker=mapper_markers[m], color='w', markerfacecolor='#555555', 
                   markeredgecolor='white', markersize=9, label=m.capitalize())
        for m in ['gmap', 'minimap', 'both']
    ]
    
    # Custom styling parameters for sharp, crisp square boxes
    box_style = dict(
        frameon=True,          # Turn on the bounding box
        fancybox=False,         # Enforce sharp square edges (no round corners)
        facecolor='white',      # Solid background block out grid lines
        edgecolor='#cccccc',    # Clean, subtle gray border
        framealpha=1.0          # Opaque frame
    )

    # Legend 1: Databases (Color encoded)
    legend1 = ax.legend(handles=handles_db, title='Database Pipeline', loc='lower left', 
                        bbox_to_anchor=(0.8, 0.45), fontsize=9, title_fontsize=10, **box_style)
    ax.add_artist(legend1)
    
    # Legend 2: Mappers (Shape encoded)
    ax.legend(handles=handles_mapper, title='Alignment Mapper', loc='lower left', 
              bbox_to_anchor=(0.8, 0.3), fontsize=9, title_fontsize=10, **box_style)

    # Save visualization as SVG with high-res raster fallbacks
    fig.tight_layout()
    fig.savefig(output_filename, format='svg', dpi=300, bbox_inches='tight')
    print(f"📐 Success! Vector SVG plot saved to: {output_filename}")
    plt.close(fig)

def main():
    parser = argparse.ArgumentParser(description="Generate an optimized performance frontier plot from a TSV dataset.")
    parser.add_argument("input_file", help="Path to the input .tsv file containing benchmark metrics.")
    parser.add_argument("-o", "--output", help="Custom output filename for the image.")
    
    args = parser.parse_args()

    if not os.path.exists(args.input_file):
        print(f"Error: Target file '{args.input_file}' not found.", file=sys.stderr)
        sys.exit(1)

    try:
        df = pd.read_csv(args.input_file, sep='\t')
    except Exception as e:
        print(f"Error reading TSV file: {e}", file=sys.stderr)
        sys.exit(1)

    if 'n' in df.columns:
        df['n'] = df['n'].astype(str).str.replace(',', '').astype(int)
    else:
        print("Error: Missing required column 'n' in your TSV file.", file=sys.stderr)
        sys.exit(1)

    if args.output:
        out_name = args.output
    else:
        base_name = os.path.splitext(os.path.basename(args.input_file))[0]
        # Changed default extension output here from .png to .svg
        out_name = f"{base_name}_frontier.svg"

    plot_performance_frontier(df, out_name)

if __name__ == "__main__":
    main()