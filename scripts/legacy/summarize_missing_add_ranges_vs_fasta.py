#!/usr/bin/env python3

import argparse
import csv
import glob
import os
import re
from typing import Iterable, List, Set, Tuple


def normalize_name(name: str) -> str:
    return re.sub(r"[_\-]", "", name).upper()


ALIAS_TO_CANONICAL = {
    "RGTPLANET": "PLANET",
    "ZDM01467": "DULIHUANG",
    "ZDM02064": "CHIBA",
    "BARKEBART2V18": "BARKE",
    "MOREX": "MOREXV3",
}


def canonical_norm_name(name: str) -> str:
    norm = normalize_name(name)
    return ALIAS_TO_CANONICAL.get(norm, norm)


def parse_log_metadata(log_file: str) -> Tuple[str, List[str]]:
    fasta_file = ""
    ranked = []
    with open(log_file, "r") as handle:
        for line in handle:
            if line.startswith("# fasta_file:"):
                fasta_file = line.split(":", 1)[1].strip()
            elif line.startswith("# ranked pangenome genomes:"):
                value = line.split(":", 1)[1].strip()
                ranked = [x.strip() for x in value.split(",") if x.strip()]
    return fasta_file, ranked


def resolve_fasta_path(raw_fasta_path: str, log_file: str, fallback_dir: str, allow_remote: bool) -> str:
    basename = os.path.basename(raw_fasta_path) if raw_fasta_path else os.path.basename(log_file).replace(".log", "")

    local_candidate = os.path.join(fallback_dir, basename)
    if os.path.isfile(local_candidate):
        return local_candidate

    if allow_remote and raw_fasta_path and os.path.isfile(raw_fasta_path):
        return raw_fasta_path

    # Try path relative to log directory as a last attempt
    rel_candidate = os.path.join(os.path.dirname(log_file), basename)
    if os.path.isfile(rel_candidate):
        return rel_candidate

    return ""


def parse_fasta_expected_genomes(fasta_file: str) -> Set[str]:
    expected = set()
    if not fasta_file or not os.path.isfile(fasta_file):
        return expected

    bracket_re = re.compile(r"\[([^\[\]]+)\]\s*$")
    with open(fasta_file, "r") as handle:
        for line in handle:
            if not line.startswith(">"):
                continue
            match = bracket_re.search(line.strip())
            if not match:
                continue
            genome = canonical_norm_name(match.group(1))
            expected.add(genome)
    return expected


def parse_found_genomes_from_graph_ranges(log_file: str, allowed_genomes: Set[str]) -> Tuple[Set[str], int]:
    found = set()
    data_rows = 0
    has_graph_ranges_col = False
    ranges_re = re.compile(r"@([^:;]+):")

    with open(log_file, "r") as handle:
        for line in handle:
            if line.startswith("#query"):
                headers = line[1:].rstrip("\n").split("\t")
                has_graph_ranges_col = "graph_ranges" in headers
                continue

            if not line.strip() or line.startswith("#"):
                continue

            data_rows += 1
            cols = line.rstrip("\n").split("\t")
            if not has_graph_ranges_col or not cols:
                continue

            field = cols[-1].strip()
            if not field or field == ".":
                continue

            for genome in ranges_re.findall(field):
                canon = canonical_norm_name(genome)
                if not allowed_genomes or canon in allowed_genomes:
                    found.add(canon)

    return found, data_rows


def parse_thresh_mapper_from_path(log_file: str) -> Tuple[str, str]:
    norm = log_file.replace("\\", "/")
    match = re.search(r"/pangenes/([^/]+)/([^/]+)/logs/", norm)
    if not match:
        return "", ""
    return match.group(1), match.group(2)


def sorted_join(values: Iterable[str]) -> str:
    return ";".join(sorted(values)) if values else "."


def main() -> None:
    parser = argparse.ArgumentParser(
        description=(
            "For each align2graph log, compare expected genomes in the source FASTA "
            "against genomes recovered in add_ranges (graph_ranges), and report missing %."
        )
    )
    parser.add_argument("--workdir", default=".", help="align2graph_validation directory")
    parser.add_argument(
        "--logs-glob",
        default="pangenes/*/*/logs/*.log",
        help="Glob (relative to --workdir) to select logs",
    )
    parser.add_argument(
        "--fasta-fallback-dir",
        default="flowering_genes",
        help="Directory (relative to --workdir) with local FASTA copies",
    )
    parser.add_argument(
        "--only-gene",
        default="",
        help="Optional substring filter for log basename (e.g., 2HG0166090)",
    )
    parser.add_argument(
        "--out",
        default="distances/missing_add_ranges_vs_fasta.tsv",
        help="Output TSV path (relative to --workdir)",
    )
    parser.add_argument(
        "--allow-remote-fasta",
        action="store_true",
        help="Allow reading FASTAs from raw paths in logs (e.g., /genoma). By default, only local fallback FASTAs are used.",
    )
    args = parser.parse_args()

    workdir = os.path.abspath(args.workdir)
    logs_pattern = os.path.join(workdir, args.logs_glob)
    fallback_dir = os.path.join(workdir, args.fasta_fallback_dir)
    expected_by_fasta = {}

    rows = []
    for log_file in sorted(glob.glob(logs_pattern)):
        gene_name = os.path.basename(log_file).replace(".log", "")
        if args.only_gene and args.only_gene not in gene_name:
            continue

        raw_fasta_path, ranked_genomes = parse_log_metadata(log_file)
        allowed_genomes = {canonical_norm_name(x) for x in ranked_genomes}

        fasta_file = resolve_fasta_path(raw_fasta_path, log_file, fallback_dir, args.allow_remote_fasta)
        if fasta_file not in expected_by_fasta:
            expected_by_fasta[fasta_file] = parse_fasta_expected_genomes(fasta_file)
        expected_all = expected_by_fasta[fasta_file]
        expected = (expected_all & allowed_genomes) if allowed_genomes else expected_all
        found, total_rows = parse_found_genomes_from_graph_ranges(log_file, allowed_genomes)

        if not fasta_file:
            fasta_source = "missing"
        elif fasta_file.startswith(fallback_dir):
            fasta_source = "local"
        else:
            fasta_source = "remote"

        missing = expected - found
        expected_count = len(expected)
        found_count = len(found & expected)
        missing_count = len(missing)
        missing_pct = (100.0 * missing_count / expected_count) if expected_count else 0.0

        thresh, mapper = parse_thresh_mapper_from_path(log_file)

        rows.append(
            {
                "thresh": thresh,
                "mapper": mapper,
                "gene": gene_name,
                "log_file": os.path.relpath(log_file, workdir),
                "fasta_file": os.path.relpath(fasta_file, workdir) if fasta_file else raw_fasta_path,
                "log_rows": str(total_rows),
                "fasta_source": fasta_source,
                "expected_genomes_count": str(expected_count),
                "found_genomes_count": str(found_count),
                "missing_genomes_count": str(missing_count),
                "missing_pct": f"{missing_pct:.2f}",
                "expected_genomes": sorted_join(expected),
                "found_genomes": sorted_join(found & expected),
                "missing_genomes": sorted_join(missing),
            }
        )

    out_path = os.path.join(workdir, args.out)
    os.makedirs(os.path.dirname(out_path), exist_ok=True)

    header = [
        "thresh",
        "mapper",
        "gene",
        "log_file",
        "fasta_file",
        "log_rows",
        "fasta_source",
        "expected_genomes_count",
        "found_genomes_count",
        "missing_genomes_count",
        "missing_pct",
        "expected_genomes",
        "found_genomes",
        "missing_genomes",
    ]

    with open(out_path, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=header, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)

    print(f"Processed logs: {len(rows)}")
    print(f"Output: {out_path}")


if __name__ == "__main__":
    main()
