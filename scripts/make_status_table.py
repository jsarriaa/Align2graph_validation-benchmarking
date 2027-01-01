#!/usr/bin/env python3
"""Print a Markdown status table of the final validation grid.

Reads the run list (grid_runs.txt), the per-run results (final_grid_summary.tsv) and the
latest block of the health log (health.log) and writes one row per run: done / running
(with batch progress) / queued, plus the headline metrics of finished runs.

Usage (from the align2graph_validation working directory):
  python make_status_table.py --runs final_results/logs/grid_runs.txt \
      --summary final_results/final_grid_summary.tsv --health final_results/logs/health.log
"""
import argparse
import csv
import os

LABEL = {'Pan20_proali_esplandian': 'mmap_pro', 'Pan20_genoali_esplandian': 'mmap_geno',
         'Pan20_gmap_proali_esplandian': 'gmap_pro', 'Pan20_gmap_genoali_esplandian': 'gmap_geno'}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--runs', required=True)
    ap.add_argument('--summary', required=True)
    ap.add_argument('--health', required=True)
    ap.add_argument('--earlier', help='summary TSV of runs computed before the grid (same columns); shown as done')
    a = ap.parse_args()

    done, earlier = {}, {}
    for path, store in ((a.earlier, earlier), (a.summary, done)):
        if path and os.path.exists(path):
            with open(path) as fh:
                for r in csv.DictReader(fh, delimiter='\t'):
                    store[(r['graph'], r['minident'], r['add_ranges'], r['presorting'])] = r

    # last health block: "   <yaml>.<ident>.<ranges>.<mode>: N/686 batches, ..."
    progress, block = {}, []
    with open(a.health) as fh:
        for line in fh:
            if line.startswith('=='):
                block = [line]
            else:
                block.append(line)
    for line in block[1:]:
        key, _, rest = line.strip().partition(': ')
        parts = key.split('.')
        if len(parts) == 4:
            progress[(LABEL.get(parts[0], parts[0]), parts[1], parts[2], parts[3])] = rest.split(',')[0]

    print('| # | graph | minident | add_ranges | presorting | status | n | exact_start | exact_end | start ≤1 kb | end ≤1 kb | multimap files | batch hours |')
    print('|---|---|---|---|---|---|---|---|---|---|---|---|---|')
    with open(a.runs) as fh:
        for i, line in enumerate(l for l in fh if l.strip()):
            y, ident, ranges, mode = line.split()
            g = LABEL.get(os.path.basename(y).replace('.yaml', ''), y)
            k = (g, ident, ranges, mode)
            if k in done or k in earlier:
                r = done.get(k, earlier.get(k))
                st = '✅ done' if k in done else '✅ done (earlier run, re-summary queued)'
                print(f"| {i+1} | {g} | {ident} | {ranges} | {mode} | {st} | {int(r['n']):,} | {r['exact_start']} | "
                      f"{r['exact_end']} | {r['start_le_1kb']} | {r['end_le_1kb']} | {int(r['files_multimap']):,} | {r['cpu_hours']} |")
            elif k in progress:
                print(f"| {i+1} | {g} | {ident} | {ranges} | {mode} | ⏳ running ({progress[k]}) | | | | | | | |")
            else:
                print(f"| {i+1} | {g} | {ident} | {ranges} | {mode} | 🕓 queued | | | | | | | |")


if __name__ == '__main__':
    main()
