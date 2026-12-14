#!/usr/bin/env python3

import argparse
import csv
import glob
import os
import re
from collections import Counter
from typing import Dict, Iterable, List, Set, Tuple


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


def has_annotation(cell: str) -> bool:
    if cell is None:
        return False
    value = str(cell).strip()
    if not value:
        return False
    tokens = [x.strip() for x in value.split(";") if x.strip()]
    if not tokens:
        return False
    for token in tokens:
        if token not in {".", "?"}:
            return True
    return False


def parse_log_fasta_path(log_file: str) -> str:
    if not os.path.isfile(log_file):
        return ""
    with open(log_file, "r") as handle:
        for line in handle:
            if line.startswith("# fasta_file:"):
                return line.split(":", 1)[1].strip()
    return ""


def resolve_fasta_path(raw_fasta_path: str, gene: str, fallback_dir: str, allow_remote: bool) -> str:
    basename = os.path.basename(raw_fasta_path) if raw_fasta_path else gene

    local_candidate = os.path.join(fallback_dir, basename)
    if os.path.isfile(local_candidate):
        return local_candidate

    if allow_remote and raw_fasta_path and os.path.isfile(raw_fasta_path):
        return raw_fasta_path

    return ""


def parse_fasta_genome_counts(fasta_file: str) -> Tuple[int, Set[str]]:
    header_count = 0
    genomes = set()
    if not fasta_file or not os.path.isfile(fasta_file):
        return header_count, genomes

    bracket_re = re.compile(r"\[([^\[\]]+)\]\s*$")
    with open(fasta_file, "r") as handle:
        for line in handle:
            if not line.startswith(">"):
                continue
            header_count += 1
            match = bracket_re.search(line.strip())
            if not match:
                continue
            genomes.add(canonical_norm_name(match.group(1)))

    return header_count, genomes


def sorted_join(values: Iterable[str]) -> str:
    return ";".join(sorted(values)) if values else "."


def build_log_index(workdir: str, logs_glob: str) -> Dict[Tuple[str, str, str], str]:
    index = {}
    pattern = os.path.join(workdir, logs_glob)
    for log_file in glob.glob(pattern):
        rel = os.path.relpath(log_file, workdir).replace("\\", "/")
        match = re.search(r"pangenes/([^/]+)/([^/]+)/logs/(.+)\.log$", rel)
        if not match:
            continue
        thresh, mapper, gene = match.group(1), match.group(2), match.group(3)
        index[(thresh, mapper, gene)] = log_file
    return index


def main() -> None:
    parser = argparse.ArgumentParser(
        description=(
            "Compare anno_vs_a2m annotated genome-column counts against original FASTA content "
            "for each (thresh, mapper, gene) row."
        )
    )
    parser.add_argument("--workdir", default=".", help="align2graph_validation directory")
    parser.add_argument("--anno", default="distances/anno_vs_a2m.tsv", help="Input anno-vs-a2m TSV (relative to --workdir)")
    parser.add_argument("--logs-glob", default="pangenes/*/*/logs/*.log", help="Log glob used to map rows to FASTA files")
    parser.add_argument("--fasta-fallback-dir", default="flowering_genes", help="Local FASTA directory (relative to --workdir)")
    parser.add_argument("--allow-remote-fasta", action="store_true", help="Allow FASTA reads from raw log paths (e.g. /genoma)")
    parser.add_argument("--only-gene", default="", help="Optional substring filter on gene")
    parser.add_argument("--max-rows", type=int, default=0, help="Optional cap on input rows (0 = all)")
    parser.add_argument("--out", default="distances/anno_vs_a2m_vs_fasta_counts.tsv", help="Output TSV (relative to --workdir)")
    args = parser.parse_args()

    workdir = os.path.abspath(args.workdir)
    anno_path = os.path.join(workdir, args.anno)
    fallback_dir = os.path.join(workdir, args.fasta_fallback_dir)
    out_path = os.path.join(workdir, args.out)

    log_index = build_log_index(workdir, args.logs_glob)

    fasta_meta_cache: Dict[str, Tuple[int, Set[str]]] = {}
    raw_fasta_by_log: Dict[str, str] = {}
    rows_out: List[dict] = []
    status_counter = Counter()

    with open(anno_path, "r", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        genome_cols = [c for c in (reader.fieldnames or []) if c not in {"thresh", "mapper", "gene"}]

        for i, row in enumerate(reader, start=1):
            if args.max_rows and i > args.max_rows:
                break

            thresh = str(row.get("thresh", "")).strip()
            mapper = str(row.get("mapper", "")).strip()
            gene = str(row.get("gene", "")).strip()

            if args.only_gene and args.only_gene not in gene:
                continue

            annotated = {
                canonical_norm_name(g)
                for g in genome_cols
                if has_annotation(row.get(g, "."))
            }

            log_file = log_index.get((thresh, mapper, gene), "")
            if log_file:
                if log_file not in raw_fasta_by_log:
                    raw_fasta_by_log[log_file] = parse_log_fasta_path(log_file)
                raw_fasta = raw_fasta_by_log[log_file]
            else:
                raw_fasta = ""
            fasta_file = resolve_fasta_path(raw_fasta, gene, fallback_dir, args.allow_remote_fasta)

            if fasta_file not in fasta_meta_cache:
                fasta_meta_cache[fasta_file] = parse_fasta_genome_counts(fasta_file)
            fasta_headers_count, fasta_genomes = fasta_meta_cache[fasta_file]

            missing_in_anno = fasta_genomes - annotated
            extra_in_anno = annotated - fasta_genomes

            if not log_file:
                status = "missing_log"
            elif not fasta_file:
                status = "missing_fasta"
            elif len(annotated) == len(fasta_genomes) and not missing_in_anno and not extra_in_anno:
                status = "match"
            else:
                status = "mismatch"
            status_counter[status] += 1

            rows_out.append(
                {
                    "thresh": thresh,
                    "mapper": mapper,
                    "gene": gene,
                    "status": status,
                    "log_file": os.path.relpath(log_file, workdir) if log_file else ".",
                    "fasta_file": os.path.relpath(fasta_file, workdir) if fasta_file else raw_fasta,
                    "fasta_headers_count": str(fasta_headers_count),
                    "fasta_genomes_count": str(len(fasta_genomes)),
                    "anno_annotated_genomes_count": str(len(annotated)),
                    "count_diff_anno_minus_fasta": str(len(annotated) - len(fasta_genomes)),
                    "missing_in_anno_count": str(len(missing_in_anno)),
                    "extra_in_anno_count": str(len(extra_in_anno)),
                    "missing_in_anno": sorted_join(missing_in_anno),
                    "extra_in_anno": sorted_join(extra_in_anno),
                }
            )

    os.makedirs(os.path.dirname(out_path), exist_ok=True)

    header = [
        "thresh",
        "mapper",
        "gene",
        "status",
        "log_file",
        "fasta_file",
        "fasta_headers_count",
        "fasta_genomes_count",
        "anno_annotated_genomes_count",
        "count_diff_anno_minus_fasta",
        "missing_in_anno_count",
        "extra_in_anno_count",
        "missing_in_anno",
        "extra_in_anno",
    ]

    with open(out_path, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=header, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows_out)

    print(f"Rows processed: {len(rows_out)}")
    print(f"Output: {out_path}")
    print("Status counts:")
    for key in ["match", "mismatch", "missing_fasta", "missing_log"]:
        print(f"  {key}: {status_counter.get(key, 0)}")


if __name__ == "__main__":
    main()
