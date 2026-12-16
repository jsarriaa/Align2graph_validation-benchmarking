#!/usr/bin/env python3
"""Landing-genome metrics of align2graph runs (k-mer presorting vs none).

The landing genome is the genome of the GMAP hit reported for a query (column 6 of the first row of
the query in the align2graph log). For every evaluated placement (pangene x genome g, as in
anno_vs_a2m.tsv: multimap pangenes and HOR_10350 excluded) the query is the first transcript of g in
the pangene FASTA, and its landing genome is classed as:
  own        the genome the transcript is annotated on (g)
  reference  MorexV3 (when g is not MorexV3)
  other      any other genome
  no_hit     the query has no row (no GMAP hit passing --minident/--mincover)
The hit is in graph when its row has reference coordinates (ref_chr is not '.').
Outcome of the placement in anno_vs_a2m.tsv: exact (start and end), le1kb, gt1kb, no_coords, other.

Outputs:
  <out>.summary.tsv     per run: landing class counts and %, % in graph, outcome % per landing class
  <out>.genomes.tsv     per run and landing genome: number of placements, % exact, % no_coords
  <out>.md              Markdown table per graph: landing class n and % per run, the 'other' class split
                        by landing genome
  <out>.placements.tsv  one line per placement (run, pangene, genome, query, landing genome,
                        landing class, in_graph, outcome), with --placements

Usage (from align2graph_validation/, where --root and --list default to final_results/ and
pangenes/filtered_18of20_cdna.txt):
  python landing_genome_metrics.py --root final_results --list pangenes/filtered_18of20_cdna.txt \
      --out final_results/landing/landing_98_both
  python landing_genome_metrics.py --runs Pan20_proali_esplandian:full_98_both_kmer --out test
"""
import argparse
import csv
import json
import os
import re
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor

from summarize_annotation_vs_log_distances import parse_fasta_headers, canonical_norm_name

BASE = os.path.dirname(os.path.abspath(__file__))
LABEL = {'Pan20_gmap_genoali_esplandian': 'gmap_geno', 'Pan20_proali_esplandian': 'mmap_pro',
         'Pan20_gmap_proali_esplandian': 'gmap_pro', 'Pan20_genoali_esplandian': 'mmap_geno'}
DEFAULT_RUNS = [f'{y}:full_98_both_{m}' for y in ('Pan20_gmap_genoali_esplandian', 'Pan20_proali_esplandian')
                for m in ('none', 'mem', 'kmer')]
REFERENCE = 'MorexV3'
EXCLUDE = {'HOR_10350'}
LANDING = ['own', 'reference', 'other', 'no_hit']
OUTCOMES = ['exact', 'le1kb', 'gt1kb', 'no_coords', 'other']
DIST = re.compile(r'\((-?\d+),(-?\d+)\)')


def pangene_queries(list_file, cache, threads):
    """[(query, normalised genome)] of each pangene FASTA, in file order, keyed by file name."""
    if cache and os.path.exists(cache):
        with open(cache) as fh:
            return json.load(fh)
    with open(list_file) as fh:
        files = [line.strip() for line in fh if line.strip()]

    def read(path):
        return os.path.basename(path), [(q, canonical_norm_name(g)) for q, g in parse_fasta_headers(path) if g]

    with ThreadPoolExecutor(threads) as ex:
        result = dict(ex.map(read, files))
    if cache:
        with open(cache, 'w') as fh:
            json.dump(result, fh)
    return result


def log_rows(log_file):
    """First output row of each query in an align2graph log: {query: columns}."""
    rows = {}
    if not os.path.exists(log_file):
        return rows
    with open(log_file) as fh:
        for line in fh:
            if line.startswith('#') or not line.strip():
                continue
            cols = line.rstrip('\n').split('\t')
            rows.setdefault(cols[0], cols)
    return rows


def outcome(cell):
    if cell == '.':
        return 'no_coords'
    m = DIST.search(cell)
    if not m:
        return 'other'
    s, e = abs(int(m.group(1))), abs(int(m.group(2)))
    return 'exact' if s == e == 0 else 'le1kb' if max(s, e) <= 1000 else 'gt1kb'


def find_logs_dir(run_dir):
    for root, dirs, _ in os.walk(run_dir):
        if os.path.basename(root) == 'logs':
            return root
    return ''


def analyse_run(yaml, run, root, queries, placements_out):
    tsv = os.path.join(root, 'distances', 'by_yaml', yaml, run, 'reports', 'anno_vs_a2m.tsv')
    logs = find_logs_dir(os.path.join(root, 'pangenes', 'by_yaml', yaml, run))
    land, in_graph, cross = Counter(), Counter(), Counter()
    per_genome = defaultdict(Counter)
    other_genome = Counter()
    tag = f'{LABEL.get(yaml, yaml)}\t{run}'

    with open(tsv) as fh:
        reader = csv.DictReader(fh, delimiter='\t')
        cols = [g for g in reader.fieldnames[3:] if g not in EXCLUDE]
        for row in reader:
            gene = row['gene']
            first_query = {}
            for q, g in queries.get(gene, []):
                first_query.setdefault(g, q)
            todo = [g for g in cols if canonical_norm_name(g) in first_query]
            if not todo:
                continue
            rows = log_rows(os.path.join(logs, gene + '.log'))
            for g in todo:
                query = first_query[canonical_norm_name(g)]
                cols_q = rows.get(query)
                if cols_q is None:
                    landing_genome, cls, graph = '.', 'no_hit', 'no'
                else:
                    landing_genome = cols_q[5]
                    if canonical_norm_name(landing_genome) == canonical_norm_name(g):
                        cls = 'own'
                    elif landing_genome == REFERENCE:
                        cls = 'reference'
                    else:
                        cls = 'other'
                    graph = 'no' if cols_q[1] == '.' else 'yes'
                res = outcome(row[g])
                land[cls] += 1
                if cls == 'other':
                    other_genome[landing_genome] += 1
                in_graph[(cls, graph)] += 1
                cross[(cls, res)] += 1
                if landing_genome != '.':
                    per_genome[landing_genome]['n'] += 1
                    per_genome[landing_genome][res] += 1
                if placements_out:
                    placements_out.write(f'{tag}\t{gene}\t{g}\t{query}\t{landing_genome}\t{cls}\t{graph}\t{res}\n')
    return land, in_graph, cross, per_genome, other_genome


def write_markdown(path, results):
    """One table per graph: rows are landing classes, with 'other' split by landing genome; columns n and %
    of each run of that graph."""
    names = {'own': 'own genome', 'reference': f'{REFERENCE} (query from another genome)',
             'other': 'other genome', 'no_hit': 'no hit'}
    with open(path, 'w') as out:
        for graph in dict.fromkeys(g for g, _ in results):
            runs = [r for g, r in results if g == graph]
            prefix = os.path.commonprefix(runs)
            prefix = prefix[:prefix.rfind('_') + 1] if len(runs) > 1 else ''
            tags = [r[len(prefix):] for r in runs]
            out.write(f'#### {graph}\n\n| landing genome | ' + ' | '.join(f'{t} n | {t} %' for t in tags) + ' |\n')
            out.write('|---' * (1 + 2 * len(runs)) + '|\n')
            totals = {r: sum(results[(graph, r)][0].values()) for r in runs}

            def cells(get):
                return ' | '.join(f'{get(r):,} | {100 * get(r) / totals[r]:.2f}' for r in runs)

            out.write(f'| placements | ' + ' | '.join(f'{totals[r]:,} | 100' for r in runs) + ' |\n')
            for cls in LANDING:
                out.write(f'| **{names[cls]}** | ' + cells(lambda r: results[(graph, r)][0][cls]) + ' |\n')
                if cls == 'other':
                    split = Counter()
                    for r in runs:
                        split.update(results[(graph, r)][1])
                    for genome, _ in split.most_common():
                        out.write(f'| &nbsp;&nbsp;{genome} | ' + cells(lambda r: results[(graph, r)][1][genome]) + ' |\n')
            out.write('\n')


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--runs', nargs='+', default=DEFAULT_RUNS,
                    help='yaml_tag:run_tag, default: gmap_geno and mmap_pro 98 both none/mem/kmer')
    ap.add_argument('--root', default=os.path.join(BASE, 'final_results'), help='grid output folder')
    ap.add_argument('--list', default=os.path.join(BASE, 'pangenes/filtered_18of20_cdna.txt'))
    ap.add_argument('--cache', default='', help='JSON cache of pangene FASTA headers (built on first use)')
    ap.add_argument('--threads', type=int, default=32)
    ap.add_argument('--out', required=True, help='output prefix')
    ap.add_argument('--placements', action='store_true', help='also write one line per placement')
    a = ap.parse_args()

    os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
    queries = pangene_queries(a.list, a.cache, a.threads)
    placements_out = None
    if a.placements:
        placements_out = open(a.out + '.placements.tsv', 'w')
        placements_out.write('graph\trun\tpangene\tgenome\tquery\tlanding_genome\tlanding\tin_graph\toutcome\n')

    summary = open(a.out + '.summary.tsv', 'w')
    head = ['graph', 'run', 'placements']
    head += [f'{c}_n' for c in LANDING] + [f'{c}_%' for c in LANDING]
    head += [f'{c}_in_graph_%' for c in LANDING[:3]]
    head += [f'{c}_{o}_%' for c in LANDING for o in ('exact', 'no_coords')]
    summary.write('\t'.join(head) + '\n')
    genomes = open(a.out + '.genomes.tsv', 'w')
    genomes.write('graph\trun\tlanding_genome\tplacements\t%_of_run\texact_%\tno_coords_%\n')

    results = {}
    for spec in a.runs:
        yaml, run = spec.split(':')
        land, in_graph, cross, per_genome, other_genome = analyse_run(yaml, run, a.root, queries, placements_out)
        results[(LABEL.get(yaml, yaml), run)] = (land, other_genome)
        total = sum(land.values())
        pct = lambda x, n: f'{100 * x / n:.2f}' if n else 'NA'
        line = [LABEL.get(yaml, yaml), run, str(total)]
        line += [str(land[c]) for c in LANDING] + [pct(land[c], total) for c in LANDING]
        line += [pct(in_graph[(c, 'yes')], land[c]) for c in LANDING[:3]]
        line += [pct(cross[(c, o)], land[c]) for c in LANDING for o in ('exact', 'no_coords')]
        summary.write('\t'.join(line) + '\n')
        for genome, c in sorted(per_genome.items(), key=lambda kv: -kv[1]['n']):
            genomes.write(f"{LABEL.get(yaml, yaml)}\t{run}\t{genome}\t{c['n']}\t{pct(c['n'], total)}\t"
                          f"{pct(c['exact'], c['n'])}\t{pct(c['no_coords'], c['n'])}\n")
        print(f'# {LABEL.get(yaml, yaml)} {run}: {total} placements, landing ' +
              ', '.join(f'{c} {pct(land[c], total)}%' for c in LANDING))

    summary.close()
    genomes.close()
    write_markdown(a.out + '.md', results)
    if placements_out:
        placements_out.close()


if __name__ == '__main__':
    main()
