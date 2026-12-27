#!/usr/bin/env python3
"""Count placements with no graph coordinates, which stats_tsv_report.py leaves out of n.

For every finished run (<distances_root>/<yaml>/full_<ident>_<ranges>_<mode>/reports/anno_vs_a2m.tsv)
each pangene x genome cell is classified as:
  exact      start and end distance 0
  le1kb      off by at most 1 kb
  gt1kb      off by more than 1 kb
  no_coords  the genome has a transcript in the pangene FASTA, but align2graph gave no coordinate for it ('.')
  other      a value that is not a distance (translocation flag only, or '?')
'.' cells of genomes without a transcript in the pangene are not counted. HOR_10350 and multimap pangenes
are excluded, as in the benchmark (multimap pangenes are not in anno_vs_a2m.tsv).

exact_start / exact_end are given twice: over n (as stats_tsv_report.py) and over all evaluable placements
(n + no_coords + other), which counts the missing coordinates as failures.

Usage (from the align2graph_validation working directory):
  python count_no_coords.py --list pangenes/filtered_18of20_cdna.txt \
      --distances final_results/distances/by_yaml --tsv no_coords.tsv --md no_coords.md
"""
import argparse
import csv
import glob
import json
import os
import re
import sys
from concurrent.futures import ThreadPoolExecutor

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from summarize_annotation_vs_log_distances import parse_fasta_headers, canonical_norm_name

LABEL = {'Pan20_gmap_genoali_esplandian': 'gmap_geno', 'Pan20_proali_esplandian': 'mmap_pro',
         'Pan20_gmap_proali_esplandian': 'gmap_pro', 'Pan20_genoali_esplandian': 'mmap_geno'}
EXCLUDE = {'HOR_10350'}
DIST = re.compile(r'\((-?\d+),(-?\d+)\)')


def pangene_genomes(list_file, cache, threads):
    """Genomes with a transcript in each pangene FASTA, keyed by file name."""
    if cache and os.path.exists(cache):
        with open(cache) as fh:
            return {k: set(v) for k, v in json.load(fh).items()}
    with open(list_file) as fh:
        files = [line.strip() for line in fh if line.strip()]

    def genomes(path):
        return os.path.basename(path), sorted({canonical_norm_name(g) for _, g in parse_fasta_headers(path) if g})

    with ThreadPoolExecutor(threads) as ex:
        result = dict(ex.map(genomes, files))
    if cache:
        with open(cache, 'w') as fh:
            json.dump(result, fh)
    return {k: set(v) for k, v in result.items()}


def count_run(tsv, have):
    c = dict(exact=0, le1kb=0, gt1kb=0, no_coords=0, other=0, exact_start=0, exact_end=0)
    with open(tsv) as fh:
        reader = csv.DictReader(fh, delimiter='\t')
        cols = [g for g in reader.fieldnames[3:] if g not in EXCLUDE]
        for row in reader:
            genomes = have.get(row['gene'], set())
            for g in cols:
                cell = row[g]
                if cell == '.':
                    if canonical_norm_name(g) in genomes:
                        c['no_coords'] += 1
                    continue
                m = DIST.search(cell)  # first value, as stats_tsv_report.py
                if not m:
                    c['other'] += 1
                    continue
                s, e = abs(int(m.group(1))), abs(int(m.group(2)))
                c['exact_start'] += s == 0
                c['exact_end'] += e == 0
                if s == 0 and e == 0:
                    c['exact'] += 1
                elif max(s, e) <= 1000:
                    c['le1kb'] += 1
                else:
                    c['gt1kb'] += 1
    n = c['exact'] + c['le1kb'] + c['gt1kb']
    evaluable = n + c['no_coords'] + c['other']
    return dict(n=n, evaluable=evaluable, no_coords=c['no_coords'], other=c['other'],
                pct_no_coords=100 * c['no_coords'] / evaluable,
                exact_start=100 * c['exact_start'] / n, exact_end=100 * c['exact_end'] / n,
                exact_start_all=100 * c['exact_start'] / evaluable, exact_end_all=100 * c['exact_end'] / evaluable)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--list', required=True, help='input pangene FASTA list')
    ap.add_argument('--distances', required=True, help='distances/by_yaml folder of the grid')
    ap.add_argument('--cache', help='JSON cache of the genomes of each pangene (built on first use)')
    ap.add_argument('--suffix', default='', help="only runs whose folder ends in this suffix, e.g. pad2kb for the "
                    '2 kb padding runs (default: runs without suffix, 1 kb padding)')
    ap.add_argument('--threads', type=int, default=32)
    ap.add_argument('--tsv', required=True)
    ap.add_argument('--md', required=True)
    a = ap.parse_args()

    have = pangene_genomes(a.list, a.cache, a.threads)
    runs = {}
    for tsv in sorted(glob.glob(os.path.join(a.distances, '*', 'full_*', 'reports', 'anno_vs_a2m.tsv'))):
        yaml, run = tsv.split(os.sep)[-4:-2]
        if yaml not in LABEL:
            continue
        _, ident, ranges, mode, *suffix = run.split('_')
        if '_'.join(suffix) != a.suffix:
            continue
        runs[(LABEL[yaml], ident, ranges, mode)] = count_run(tsv, have)

    fields = ['evaluable', 'n', 'no_coords', 'other', 'pct_no_coords',
              'exact_start', 'exact_end', 'exact_start_all', 'exact_end_all']
    with open(a.tsv, 'w') as out:
        out.write('\t'.join(['graph', 'minident', 'add_ranges', 'presorting'] + fields) + '\n')
        for k, r in sorted(runs.items()):
            out.write('\t'.join(list(k) + [f'{r[f]:.2f}' if isinstance(r[f], float) else str(r[f]) for f in fields]) + '\n')

    head = ('| ident | add_ranges | presorting | evaluable | n (benchmark) | no coords | % no coords | '
            'exact_start (benchmark) | exact_end (benchmark) | **exact_start incl. no coords** | **exact_end incl. no coords** |')
    with open(a.md, 'w') as out:
        for graph in ['gmap_geno', 'mmap_pro', 'gmap_pro', 'mmap_geno']:
            out.write(f'### {graph}\n\n{head}\n' + '|---' * 11 + '|\n')
            for ident in ['95', '98', '100']:
                for ranges in ['both', 'minimap', 'gmap']:
                    modes = ['none', 'mem', 'kmer'] if ranges == 'both' else ['none']
                    for mode in modes:
                        r = runs.get((graph, ident, ranges, mode))
                        if r is None:
                            continue
                        out.write(f"| {ident} | {ranges} | {mode} | {r['evaluable']:,} | {r['n']:,} | {r['no_coords']:,} | "
                                  f"{r['pct_no_coords']:.2f} | {r['exact_start']:.2f} | {r['exact_end']:.2f} | "
                                  f"**{r['exact_start_all']:.2f}** | **{r['exact_end_all']:.2f}** |\n")
            out.write('\n')


if __name__ == '__main__':
    main()
