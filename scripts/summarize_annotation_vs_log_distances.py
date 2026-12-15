#!/usr/bin/env python3

import argparse
import glob
import os
import re
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor, as_completed


def normalize_name(name: str) -> str:
    return name.replace("_", "").upper()


ALIAS_TO_CANONICAL = {
    "RGTPLANET": "PLANET",
    "ZDM01467": "DULIHUANG",
    "ZDM02064": "CHIBA",
}


def canonical_norm_name(name: str) -> str:
    norm = normalize_name(name)
    return ALIAS_TO_CANONICAL.get(norm, norm)


def extract_fasta_path(log_file: str) -> str:
    with open(log_file, "r") as handle:
        for line in handle:
            if line.startswith("# fasta_file:"):
                return line.split(":", 1)[1].strip()
    return ""


def parse_fasta_headers(fasta_file: str):
    headers = []
    if not fasta_file or not os.path.isfile(fasta_file):
        return headers

    patt = re.compile(r"^>(\S+).+\[([^\[\]]+)\]\s*$")
    with open(fasta_file, "r") as handle:
        for line in handle:
            if not line.startswith(">"):
                continue
            match = patt.search(line.strip())
            if match:
                query = match.group(1)
                genome_in_brackets = match.group(2)
                headers.append((query, genome_in_brackets))
            else:
                query = line[1:].strip().split()[0]
                headers.append((query, ""))
    return headers


def parse_log_queries(log_file: str):
    queries = []
    has_multmap_yes = False
    with open(log_file, "r") as handle:
        for line in handle:
            line = line.rstrip("\n")
            if not line or line.startswith("#"):
                continue
            cols = line.split("\t")
            if cols:
                queries.append(cols[0])
            if len(cols) > 12 and cols[12].strip().lower() == "yes":
                has_multmap_yes = True
    return queries, has_multmap_yes


def parse_distance_file(distance_file: str):
    with open(distance_file, "r") as handle:
        lines = [x.rstrip("\n") for x in handle if x.strip()]
    if not lines:
        return [], []
    header = lines[0].split("\t")
    rows = [line.split("\t") for line in lines[1:]]
    return header, rows


def pick_distance_value(cell: str) -> str:
    if cell == "." or cell == "?":
        return cell

    values = []
    values.extend([f"({a},{b})" for a, b in re.findall(r"\((-?\d+),(-?\d+)\)", cell)])
    values.extend([f"TRANSLOCATION:{src}->{dst}" for src, dst in re.findall(r"\[chr-mismatch:([^!=\]]+)!=(.*?)\]", cell)])

    if not values:
        return "?"
    return ";".join(values)


def summarize_one_pair(log_file: str, distance_file: str, thresh: str, mapper: str):
    fasta_file = extract_fasta_path(log_file)
    fasta_headers = parse_fasta_headers(fasta_file)
    log_queries, has_multmap_yes = parse_log_queries(log_file)
    distance_header, distance_rows = parse_distance_file(distance_file)

    if not distance_header or not distance_rows:
        return None

    if len(log_queries) != len(distance_rows):
        usable = min(len(log_queries), len(distance_rows))
        log_queries = log_queries[:usable]
        distance_rows = distance_rows[:usable]

    col_by_norm = {}
    for i, col in enumerate(distance_header):
        col_by_norm[normalize_name(col)] = i

    index_by_query = defaultdict(list)
    for idx, q in enumerate(log_queries):
        index_by_query[q].append(idx)

    used_count_by_query = defaultdict(int)

    values_by_genome = defaultdict(list)
    for query, bracket_genome in fasta_headers:
        if not bracket_genome:
            continue

        q_used = used_count_by_query[query]
        if q_used >= len(index_by_query.get(query, [])):
            continue

        row_idx = index_by_query[query][q_used]
        used_count_by_query[query] += 1

        norm_genome = canonical_norm_name(bracket_genome)
        col_idx = col_by_norm.get(norm_genome)
        if col_idx is None:
            continue

        row = distance_rows[row_idx]
        if col_idx >= len(row):
            continue

        dist_value = pick_distance_value(row[col_idx])
        values_by_genome[distance_header[col_idx]].append(dist_value)

    fasta_base = os.path.basename(fasta_file) if fasta_file else os.path.basename(log_file).replace(".log", "")

    out = {
        "thresh": thresh,
        "mapper": mapper,
        "gene": fasta_base,
        "has_multmap": "Yes" if has_multmap_yes else "No",
    }
    for genome_col in distance_header[1:]:
        vals = values_by_genome.get(genome_col, [])
        out[genome_col] = ";".join(vals) if vals else "."

    return out, distance_header[1:], has_multmap_yes


def worker_task(task):
    return summarize_one_pair(*task)


def main():
    parser = argparse.ArgumentParser(description="Summarize annotation-vs-log distances by genome for each log/fasta pair")
    parser.add_argument("--input-dir", help="Directory containing .log files")
    parser.add_argument("--distance-dir", help="Directory containing .distance files")
    parser.add_argument("--thresh", default="", help="Threshold identifier (e.g., 98)")
    parser.add_argument("--mapper", default="", help="Mapper identifier (e.g., both)")
    parser.add_argument("--out", default="anno_vs_a2m.tsv", help="output TSV path for non-multimap logs")
    parser.add_argument("--out-multmap", default="anno_vs_a2m_multmap.tsv", help="output TSV path for logs with any multmaps=Yes")
    parser.add_argument("--threads", type=int, default=0, help="Parallel workers (0 => 70% of CPU threads)")
    args = parser.parse_args()

    if not args.input_dir or not args.distance_dir:
        parser.error("--input-dir and --distance-dir are required")

    log_dir = os.path.abspath(args.input_dir)
    dist_dir = os.path.abspath(args.distance_dir)

    if not os.path.isdir(log_dir):
        parser.error(f"input directory not found: {log_dir}")
    if not os.path.isdir(dist_dir):
        parser.error(f"distance directory not found: {dist_dir}")

    combos = [(log_dir, dist_dir)]

    tasks = []
    for log_dir, dist_dir in combos:
        for log_file in sorted(glob.glob(os.path.join(log_dir, "*.log"))):
            base = os.path.basename(log_file).replace(".log", "")
            distance_file = os.path.join(dist_dir, f"{base}.distance")
            if os.path.isfile(distance_file):
                tasks.append((log_file, distance_file, args.thresh, args.mapper))

    cpu_total = os.cpu_count() or 1
    default_threads = max(1, int(cpu_total * 0.7))
    workers = args.threads if args.threads and args.threads > 0 else default_threads
    workers = max(1, min(workers, cpu_total))

    print(f"Tasks: {len(tasks)} | CPU: {cpu_total} | Workers: {workers}")

    summary_rows = []
    summary_rows_multmap = []
    genome_cols_master = None

    with ProcessPoolExecutor(max_workers=workers) as executor:
        futures = [executor.submit(worker_task, task) for task in tasks]
        for future in as_completed(futures):
            parsed = future.result()
            if not parsed:
                continue
            out, genome_cols, has_multmap_yes = parsed
            if genome_cols_master is None:
                genome_cols_master = genome_cols
            if has_multmap_yes:
                summary_rows_multmap.append(out)
            else:
                summary_rows.append(out)

    summary_rows.sort(key=lambda x: (x.get("thresh", ""), x.get("mapper", ""), x.get("gene", "")))
    summary_rows_multmap.sort(key=lambda x: (x.get("thresh", ""), x.get("mapper", ""), x.get("gene", "")))

    if genome_cols_master is None:
        genome_cols_master = []

    out_path = os.path.abspath(args.out)
    out_multmap_path = os.path.abspath(args.out_multmap)
    os.makedirs(os.path.dirname(out_path), exist_ok=True)
    os.makedirs(os.path.dirname(out_multmap_path), exist_ok=True)

    header = ["thresh", "mapper", "gene"] + genome_cols_master

    with open(out_path, "w") as out_handle:
        out_handle.write("\t".join(header) + "\n")
        for row in summary_rows:
            values = [row.get(col, ".") for col in header]
            out_handle.write("\t".join(values) + "\n")

    with open(out_multmap_path, "w") as out_handle:
        out_handle.write("\t".join(header) + "\n")
        for row in summary_rows_multmap:
            values = [row.get(col, ".") for col in header]
            out_handle.write("\t".join(values) + "\n")

    print(f"Wrote {len(summary_rows)} rows to {out_path}")
    print(f"Wrote {len(summary_rows_multmap)} rows to {out_multmap_path}")


if __name__ == "__main__":
    main()
