#!/usr/bin/env python3

import argparse
import csv
import os
import re
from pathlib import Path
from typing import Optional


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


def load_failed_tasks(failed_tasks_file: Path) -> set[tuple[str, str, str]]:
    """Return a set of (gene_basename, thresh, mapper) for jobs that failed."""
    failed: set[tuple[str, str, str]] = set()
    if not failed_tasks_file.exists():
        return failed
    with failed_tasks_file.open("r") as handle:
        for line in handle:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split("\t")
            if len(parts) < 3:
                continue
            gene = os.path.basename(parts[0])
            thresh = parts[1]
            mapper = parts[2]
            failed.add((gene, thresh, mapper))
    return failed


def load_expected_counts(filtered_fasta_list: Path) -> tuple[dict[str, int], int]:
    bracket_re = re.compile(r"\[([^\[\]]+)\]\s*$")
    expected_by_gene: dict[str, int] = {}
    missing_files = 0

    with filtered_fasta_list.open("r") as handle:
        for line in handle:
            fasta_path = line.strip()
            if not fasta_path or fasta_path.startswith("#"):
                continue

            gene = os.path.basename(fasta_path)
            genomes = set()
            try:
                with open(fasta_path, "r") as fasta_handle:
                    for fasta_line in fasta_handle:
                        if not fasta_line.startswith(">"):
                            continue
                        match = bracket_re.search(fasta_line.strip())
                        if match:
                            genomes.add(canonical_norm_name(match.group(1)))
            except FileNotFoundError:
                missing_files += 1
                continue

            expected_by_gene[gene] = len(genomes)

    return expected_by_gene, missing_files


def has_annotation(cell: str) -> bool:
    value = str(cell).strip()
    if not value or value in {".", "?"}:
        return False
    for token in value.split(";"):
        if token.strip() not in {"", ".", "?"}:
            return True
    return False


def run_summary(
    anno_tsv: Path,
    expected_by_gene: dict[str, int],
    out_counts: Path,
    out_summary: Path,
    thresh_filter: str,
    mapper_filter: str,
    failed_tasks: Optional[set] = None,
) -> dict[str, str]:
    if failed_tasks is None:
        failed_tasks = set()

    rows_out = []

    with anno_tsv.open("r", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        genome_cols = [c for c in (reader.fieldnames or []) if c not in {"thresh", "mapper", "gene"}]

        for row in reader:
            thresh = str(row["thresh"])
            mapper = str(row["mapper"])
            gene = str(row["gene"])

            if thresh_filter and thresh != thresh_filter:
                continue
            if mapper_filter and mapper != mapper_filter:
                continue
            if gene not in expected_by_gene:
                continue

            is_failed = (gene, thresh, mapper) in failed_tasks
            expected = expected_by_gene[gene]
            found = sum(1 for col in genome_cols if has_annotation(row.get(col, ".")))
            # For failed tasks the whole job was never completed; do not count
            # its expected genomes as "missing" — track them separately.
            if is_failed:
                missing = 0
                extra = 0
            else:
                missing = max(expected - found, 0)
                extra = max(found - expected, 0)

            rows_out.append(
                {
                    "thresh": thresh,
                    "mapper": mapper,
                    "gene": gene,
                    "failed_task": "1" if is_failed else "0",
                    "expected_genomes": expected,
                    "found_annotated_genomes": found,
                    "missing_genomes": missing,
                    "extra_genomes": extra,
                }
            )

    out_counts.parent.mkdir(parents=True, exist_ok=True)
    with out_counts.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=[
                "thresh",
                "mapper",
                "gene",
                "failed_task",
                "expected_genomes",
                "found_annotated_genomes",
                "missing_genomes",
                "extra_genomes",
            ],
            delimiter="\t",
        )
        writer.writeheader()
        writer.writerows(rows_out)

    failed_rows = [x for x in rows_out if x["failed_task"] == "1"]
    ok_rows     = [x for x in rows_out if x["failed_task"] == "0"]

    expected_total  = sum(x["expected_genomes"] for x in ok_rows)
    found_total     = sum(x["found_annotated_genomes"] for x in ok_rows)
    missing_total   = sum(x["missing_genomes"] for x in ok_rows)
    extra_total     = sum(x["extra_genomes"] for x in ok_rows)
    failed_rows_cnt = len(failed_rows)
    failed_genomes  = sum(x["expected_genomes"] for x in failed_rows)

    found_pct   = (100.0 * found_total   / expected_total) if expected_total else 0.0
    missing_pct = (100.0 * missing_total / expected_total) if expected_total else 0.0
    failed_pct  = (100.0 * failed_genomes / (expected_total + failed_genomes)) if (expected_total + failed_genomes) else 0.0

    summary = {
        "rows_matched": str(len(rows_out)),
        "failed_task_rows": str(failed_rows_cnt),
        "failed_task_genomes_excluded": str(failed_genomes),
        "failed_task_pct_of_total": f"{failed_pct:.2f}",
        "expected_total_genomes": str(expected_total),
        "found_total_annotated": str(found_total),
        "missing_total_genomes": str(missing_total),
        "extra_total_genomes": str(extra_total),
        "found_pct_vs_expected": f"{found_pct:.2f}",
        "missing_pct_vs_expected": f"{missing_pct:.2f}",
    }

    with out_summary.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["metric", "value"])
        for key, value in summary.items():
            writer.writerow([key, value])

    return summary


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Compare anno_vs_a2m against expected genome counts from filtered FASTA list, with optional thresh/mapper filtering."
    )
    parser.add_argument("--workdir", default=".", help="align2graph_validation directory")
    parser.add_argument(
        "--filtered-fasta-list",
        default="pangenes/filtered_18of20_cdna.txt",
        help="Text file with one FASTA path per line",
    )
    parser.add_argument("--anno", default="distances/anno_vs_a2m.tsv", help="Input anno_vs_a2m TSV")
    parser.add_argument("--thresh", default="", help="Optional thresh filter, e.g. 98")
    parser.add_argument("--mapper", default="", help="Optional mapper filter, e.g. both")
    parser.add_argument(
        "--failed-tasks",
        default="pangenes/failed_tasks_9combos.tsv",
        help="TSV of failed alignment tasks (fasta_path, thresh, mapper, count); used to exclude failed jobs from missing count",
    )
    parser.add_argument(
        "--out-counts",
        default="distances/anno_vs_a2m_vs_filtered18of20_counts.tsv",
        help="Detailed output TSV",
    )
    parser.add_argument(
        "--out-summary",
        default="distances/anno_vs_a2m_vs_filtered18of20_summary.tsv",
        help="Summary output TSV",
    )
    args = parser.parse_args()

    workdir = Path(args.workdir).resolve()
    filtered_fasta_list = workdir / args.filtered_fasta_list
    anno_tsv = workdir / args.anno
    out_counts = workdir / args.out_counts
    out_summary = workdir / args.out_summary
    failed_tasks_file = workdir / args.failed_tasks

    expected_by_gene, missing_fasta_files = load_expected_counts(filtered_fasta_list)
    failed_tasks = load_failed_tasks(failed_tasks_file)
    print(f"failed_tasks_loaded\t{len(failed_tasks)}")

    summary = run_summary(
        anno_tsv=anno_tsv,
        expected_by_gene=expected_by_gene,
        out_counts=out_counts,
        out_summary=out_summary,
        thresh_filter=str(args.thresh).strip(),
        mapper_filter=str(args.mapper).strip(),
        failed_tasks=failed_tasks,
    )

    print(f"filtered_fasta_entries\t{len(expected_by_gene)}")
    print(f"missing_fasta_files\t{missing_fasta_files}")
    for key, value in summary.items():
        print(f"{key}\t{value}")
    print(f"out_counts\t{out_counts}")
    print(f"out_summary\t{out_summary}")


if __name__ == "__main__":
    main()
