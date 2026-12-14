#!/usr/bin/env python3
"""Runs align2graph_kmerprofile.py on many pangene FASTA files at once (batches) and writes
one log per input file, with the same layout as the per-file runs of
run_align2graph_18of20_9combos.sh, so the distance and summary scripts work unchanged.

Each batch concatenates N files into one FASTA, renaming every sequence F<index>__<name>,
runs align2graph once (one GMAP call per genome, one ropebwt3 call, one load of the graph
tables for the whole batch) and splits the output back:
- lines without an F<index>__ tag (header, column names) go to every log of the batch,
  with '# fasta_file:' set to the original file;
- lines with a tag go to that file's log, with the tag removed.

Example:
  python3 run_a2g_kmer_batched.py --yaml /scratch/PHG_barleymap/Pan20_proali_esplandian.yaml \\
      --kmer_mode kmer --run_tag kmer_batched
"""

import argparse
import concurrent.futures
import os
import random
import re
import shutil
import subprocess
import sys
import tempfile
import time

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
ENV_BIN_DEFAULT = '/scratch/software-phgv2/miniconda3/envs/align2graph_env/bin'
TAG_RE = re.compile(r'F(\d{6})__')


def read_fasta_records(path):
    """Returns list of (header_line_without_>, sequence_lines) of a FASTA file."""
    records = []
    with open(path) as fh:
        for line in fh:
            line = line.rstrip('\n')
            if line.startswith('>'):
                records.append([line[1:], []])
            elif records and line:
                records[-1][1].append(line)
    return records


def log_path(logs_dir, fasta):
    return os.path.join(logs_dir, os.path.basename(fasta) + '.log')


def run_batch(batch_id, files, args, logs_dir, tmp_root):
    """Runs one batch, writes per-file logs. Returns (batch_id, n_files, n_seqs, seconds, rc)."""
    work = tempfile.mkdtemp(prefix=f'batch{batch_id:05d}.', dir=tmp_root)
    t0 = time.time()
    n_seqs = 0
    try:
        batch_fasta = os.path.join(work, 'batch.fa')
        with open(batch_fasta, 'w') as out:
            for idx, fasta in enumerate(files):
                for header, seq_lines in read_fasta_records(fasta):
                    out.write(f'>F{idx:06d}__{header}\n' + '\n'.join(seq_lines) + '\n')
                    n_seqs += 1

        command = [os.path.join(args.env_bin, 'python'), args.a2g_script, batch_fasta,
                   '--graph_yaml', args.yaml,
                   '--minident', str(args.minident), '--mincover', str(args.mincover),
                   '--add_ranges', args.add_ranges, '--cor', str(args.cores_per_job),
                   '--tmp_path', work + '/']
        if args.kmer_mode != 'none':
            command += ['--kmer-presorting', '--kmer_mode', args.kmer_mode]
        env = dict(os.environ, PATH=args.env_bin + os.pathsep + os.environ.get('PATH', ''))
        result = subprocess.run(command, env=env, text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        seconds = time.time() - t0

        # split output into per-file logs
        per_file = [[] for _ in files]
        for line in result.stdout.splitlines():
            tags = set(TAG_RE.findall(line))
            if not tags:
                if line.startswith('# fasta_file:'):
                    for idx, fasta in enumerate(files):
                        per_file[idx].append(f'# fasta_file: {fasta}')
                else:
                    for lines in per_file:
                        lines.append(line)
                continue
            clean = TAG_RE.sub('', line)
            for tag in tags:
                idx = int(tag)
                if idx < len(files):
                    per_file[idx].append(clean)

        failed_log = os.path.join(logs_dir, f'../batch{batch_id:05d}.failed.log')
        if result.returncode != 0:
            # no per-file logs for a failed batch, so a rerun (resume) runs it again
            with open(failed_log, 'w') as fh:
                fh.write(result.stdout)
        else:
            for idx, fasta in enumerate(files):
                with open(log_path(logs_dir, fasta), 'w') as fh:
                    fh.write('\n'.join(per_file[idx]) + '\n')
            if os.path.isfile(failed_log):
                os.remove(failed_log)
        return batch_id, len(files), n_seqs, seconds, result.returncode
    finally:
        shutil.rmtree(work, ignore_errors=True)


def main():
    default_cores = max(1, (os.cpu_count() or 1) * 70 // 100)
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--list', default=os.path.join(BASE_DIR, 'pangenes/filtered_18of20_cdna.txt'),
                    help='file with one pangene .cdna.fna path per line')
    ap.add_argument('--yaml', required=True,
                    help='graph YAML; with --kmer_mode kmer|mem it must have ropebwt_fmd and ropebwt_len')
    ap.add_argument('--kmer_mode', choices=['kmer', 'mem', 'none'], required=True,
                    help='none = no --kmer-presorting (baseline)')
    ap.add_argument('--a2g_script', default='/scratch/PHG_barleymap/barleygraph/align2graph_kmerprofile.py')
    ap.add_argument('--env_bin', default=ENV_BIN_DEFAULT,
                    help=f'bin folder of align2graph_env (python, gmap, ropebwt3...), default: {ENV_BIN_DEFAULT}')
    ap.add_argument('--minident', default='98')
    ap.add_argument('--mincover', default='95')
    ap.add_argument('--add_ranges', default='both', choices=['gmap', 'minimap', 'both'])
    ap.add_argument('--batch_size', type=int, default=50, help='pangene files per align2graph run, default: 50')
    ap.add_argument('--jobs', type=int, default=default_cores,
                    help=f'batches run in parallel, default: 70%% of cores ({default_cores})')
    ap.add_argument('--cores_per_job', type=int, default=1, help='--cor passed to align2graph, default: 1')
    ap.add_argument('--run_tag', required=True, help='name of the run folder')
    ap.add_argument('--out_root', default=os.path.join(BASE_DIR, 'pangenes/by_yaml'))
    ap.add_argument('--subset', type=int, default=0, help='only N random files (pilot), default: all')
    ap.add_argument('--seed', type=int, default=42)
    ap.add_argument('--order_by', default='',
                    help='batches.tsv of an earlier run with the same list and batch size: start the batches '
                         'that took longest there first, so slow batches do not pile up at the end '
                         '(only the order changes, not the batch contents)')
    ap.add_argument('--tmp_root', default='', help='folder for temporary batch files, default: <run folder>/tmp')
    args = ap.parse_args()

    if not os.path.isfile(os.path.join(args.env_bin, 'python')):
        sys.exit(f'ERROR: no python in --env_bin {args.env_bin}')
    for path in (args.list, args.yaml, args.a2g_script):
        if not os.path.isfile(path):
            sys.exit(f'ERROR: not found: {path}')

    files = [l.strip() for l in open(args.list) if l.strip()]
    if args.subset:
        files = sorted(random.Random(args.seed).sample(files, min(args.subset, len(files))))

    yaml_tag = re.sub(r'[^A-Za-z0-9_.-]', '_', os.path.splitext(os.path.basename(args.yaml))[0])
    run_dir = os.path.join(args.out_root, yaml_tag, args.run_tag)
    logs_dir = os.path.join(run_dir, str(args.minident), args.add_ranges, 'logs')
    tmp_root = args.tmp_root or os.path.join(run_dir, 'tmp')
    os.makedirs(logs_dir, exist_ok=True)
    os.makedirs(tmp_root, exist_ok=True)
    with open(os.path.join(run_dir, 'files.txt'), 'w') as fh:
        fh.write('\n'.join(files) + '\n')

    batches = [files[i:i + args.batch_size] for i in range(0, len(files), args.batch_size)]
    todo = [(b, fs) for b, fs in enumerate(batches)
            if not all(os.path.isfile(log_path(logs_dir, f)) and os.path.getsize(log_path(logs_dir, f)) > 0
                       for f in fs)]
    if args.order_by:
        prev = {}
        with open(args.order_by) as fh:
            next(fh)
            for line in fh:
                c = line.rstrip('\n').split('\t')
                prev[int(c[0])] = float(c[3])
        # unknown batches first, then longest first
        todo.sort(key=lambda t: -prev.get(t[0], float('inf')))
        print(f'# order: longest first, from {args.order_by}')

    print(f'# run_dir: {run_dir}')
    print(f'# files: {len(files)}  batches: {len(batches)} (size {args.batch_size})  '
          f'to run: {len(todo)}  parallel jobs: {args.jobs}')
    print(f'# kmer_mode: {args.kmer_mode}  yaml: {args.yaml}  minident: {args.minident}  '
          f'add_ranges: {args.add_ranges}  env: {args.env_bin}', flush=True)

    stats_file = os.path.join(run_dir, 'batches.tsv')
    new_stats = not os.path.isfile(stats_file)
    t0 = time.time()
    done = failed = 0
    with open(stats_file, 'a') as stats, \
            concurrent.futures.ThreadPoolExecutor(max_workers=args.jobs) as pool:
        if new_stats:
            stats.write('batch\tfiles\tsequences\tseconds\treturncode\n')
        futures = [pool.submit(run_batch, b, fs, args, logs_dir, tmp_root) for b, fs in todo]
        for fut in concurrent.futures.as_completed(futures):
            batch_id, n_files, n_seqs, seconds, rc = fut.result()
            stats.write(f'{batch_id}\t{n_files}\t{n_seqs}\t{seconds:.1f}\t{rc}\n')
            stats.flush()
            done += 1
            failed += rc != 0
            elapsed = time.time() - t0
            eta = elapsed / done * (len(todo) - done)
            print(f'# batch {batch_id} done: {n_files} files, {n_seqs} seqs, {seconds:.0f}s, rc={rc} | '
                  f'{done}/{len(todo)} batches, elapsed {elapsed/3600:.2f}h, ETA {eta/3600:.2f}h', flush=True)

    shutil.rmtree(tmp_root, ignore_errors=True)
    print(f'# finished: {done} batches, {failed} failed, {(time.time() - t0)/3600:.2f}h')


if __name__ == '__main__':
    main()
