# Align2graph validation and benchmarking

This repository benchmarks how accurately [align2graph](https://github.com/eead-csic-compbio/barleygraph) places barley transcripts on the **Pan20 PHGv2 pangenome graph**.

- **Queries:** 34,292 pangene clusters (cDNA) present in at least 18 of the 20 Pan20 genomes.
- **Test:** for every pangene and genome, the coordinates align2graph reports in that genome are compared with the coordinates annotated in that genome.

It holds the code, configs, input list and result tables, plus documentation of the bugs found along the way:
- [docs/METHODS.md](docs/METHODS.md): the pipeline, the metrics, the bugs and fixes, k-mer presorting and code versions.
- [docs/DATA.md](docs/DATA.md): where the input sequences, graph and software come from. **The FASTA files are not in this repository.**

## Current status (2026-12-16 07:56)

The **final grid** began on 2026-12-09 at 12:54. It runs 28 configurations, all with the fixed code (`align2graph_kmerprofile.py`, md5 `70830f82…`).
- **Graphs:** the 4 graphs at 3 identities with `--add_ranges both`; gmap_geno and mmap_pro also with `gmap` only and `minimap` only.
- **Presorting:** the 98%/`both` runs also with k-mer presorting (`mem`, `kmer`).
- **Progress:** 26 of 28 configurations are done, including the two 98%/`both`/`none` runs and the 4 presorting runs computed earlier and re-summarised by the grid. The last 2 (`mmap_pro`, 98%, `gmap` and `minimap`) are running. No batch has failed and no run has raised a Python error.
- **ETA:** early on 2026-12-17 (about 01:00–04:30), judging from the same two runs on `gmap_geno` at 98% (30.2 h and 23.8 h). Batches run longest first, so the batch counts below rise faster near the end of each run.
- **Queued next:** k-mer presorting (`mem`, `kmer`) at 95% and 100%, `--add_ranges both`, on gmap_geno and mmap_pro: 8 more configurations with the same code and inputs ([`scripts/run_presort_95_100.sh`](scripts/run_presort_95_100.sh)). They start automatically when the grid ends, 3 at a time with 14 processes each (42 cores, the rest of the server stays free), and should take about 6 days (≈ 700–830 CPU h each, from the 98% presorting and the 95%/100% `none` runs).

`exact_start` / `exact_end` are the % of placements whose start or end matches the annotation exactly, and `≤1 kb` the % within 1 kb. `n` is the number of placements evaluated, one per pangene and genome, with HOR_10350 excluded. Multimap pangenes are excluded from n; see [below](#why-n-grows-with-identity).

| # | graph | minident | add_ranges | presorting | status | n | exact_start | exact_end | start ≤1 kb | end ≤1 kb | multimap files | CPU h |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 1 | gmap_geno | 100 | both | none | ✅ done | 603,061 | 98.03 | 98.02 | 99.25 | 99.29 | 1,017 | 621 |
| 2 | mmap_pro | 100 | both | none | ✅ done | 601,195 | 98.03 | 98.05 | 99.25 | 99.31 | 1,021 | 657 |
| 3 | gmap_pro | 100 | both | none | ✅ done | 601,530 | 98.02 | 98.04 | 99.24 | 99.30 | 1,016 | 630 |
| 4 | mmap_geno | 100 | both | none | ✅ done | 597,194 | 98.03 | 98.04 | 99.25 | 99.30 | 1,025 | 623 |
| 5 | gmap_geno | 100 | gmap | none | ✅ done | 600,118 | 96.79 | 96.84 | 98.88 | 98.92 | 1,017 | 512 |
| 6 | gmap_geno | 100 | minimap | none | ✅ done | 597,724 | 97.85 | 97.87 | 99.21 | 99.27 | 1,017 | 442 |
| 7 | mmap_pro | 100 | gmap | none | ✅ done | 598,246 | 96.78 | 96.86 | 98.88 | 98.94 | 1,021 | 562 |
| 8 | mmap_pro | 100 | minimap | none | ✅ done | 595,846 | 97.85 | 97.89 | 99.21 | 99.28 | 1,021 | 476 |
| 9 | gmap_geno | 95 | both | none | ✅ done | 502,132 | 97.58 | 97.46 | 98.90 | 98.91 | 7,135 | 681 |
| 10 | mmap_pro | 95 | both | none | ✅ done | 498,507 | 97.61 | 97.48 | 98.93 | 98.93 | 7,120 | 700 |
| 11 | gmap_pro | 95 | both | none | ✅ done | 499,677 | 97.57 | 97.45 | 98.89 | 98.90 | 7,132 | 702 |
| 12 | mmap_geno | 95 | both | none | ✅ done | 497,170 | 97.60 | 97.47 | 98.91 | 98.92 | 7,121 | 686 |
| 13 | gmap_geno | 95 | gmap | none | ✅ done | 502,085 | 96.23 | 96.18 | 98.60 | 98.65 | 7,135 | 517 |
| 14 | gmap_geno | 95 | minimap | none | ✅ done | 501,958 | 97.38 | 97.33 | 98.88 | 98.89 | 7,135 | 404 |
| 15 | mmap_pro | 95 | gmap | none | ✅ done | 498,462 | 96.25 | 96.20 | 98.62 | 98.67 | 7,120 | 530 |
| 16 | mmap_pro | 95 | minimap | none | ✅ done | 498,324 | 97.40 | 97.35 | 98.90 | 98.91 | 7,120 | 414 |
| 17 | gmap_geno | 98 | both | none | ✅ done | 566,539 | 97.73 | 97.59 | 99.01 | 99.02 | 3,398 | 580 |
| 18 | mmap_pro | 98 | both | none | ✅ done | 562,894 | 97.74 | 97.60 | 99.01 | 99.02 | 3,375 | 596 |
| 19 | gmap_pro | 98 | both | none | ✅ done | 563,983 | 97.71 | 97.58 | 98.99 | 99.01 | 3,384 | 553 |
| 20 | mmap_geno | 98 | both | none | ✅ done | 560,758 | 97.74 | 97.61 | 99.01 | 99.02 | 3,383 | 541 |
| 21 | gmap_geno | 98 | gmap | none | ✅ done | 566,314 | 96.17 | 96.07 | 98.61 | 98.63 | 3,398 | 420 |
| 22 | gmap_geno | 98 | minimap | none | ✅ done | 566,024 | 97.53 | 97.45 | 98.98 | 98.98 | 3,398 | 332 |
| 23 | mmap_pro | 98 | gmap | none | ⏳ running (115/686 batches) | | | | | | | |
| 24 | mmap_pro | 98 | minimap | none | ⏳ running (21/686 batches) | | | | | | | |
| 25 | gmap_geno | 98 | both | mem | ✅ done | 557,316 | 97.88 | 97.77 | 99.11 | 99.14 | 4,003 | 610 |
| 26 | gmap_geno | 98 | both | kmer | ✅ done | 557,513 | 97.89 | 97.78 | 99.12 | 99.14 | 3,998 | 666 |
| 27 | mmap_pro | 98 | both | mem | ✅ done | 553,089 | 97.90 | 97.78 | 99.13 | 99.14 | 4,007 | 687 |
| 28 | mmap_pro | 98 | both | kmer | ✅ done | 553,767 | 97.89 | 97.79 | 99.13 | 99.15 | 4,003 | 713 |

Rows 17, 18 and 25–28 were computed on 2026-12-03 to 12-06 with the same fixes (padding fix, same parameters). The grid only re-summarised them.

To regenerate this table, run [`scripts/make_status_table.py`](scripts/make_status_table.py) on `grid_runs.txt`, `final_grid_summary.tsv` and `health.log`. The raw files are in [`results/final_grid/`](results/final_grid).

## Main findings so far

1. **Fixing the code matters much more than any parameter.**
   - With the missing 1 kb minimum padding in `get_overlap_ranges_pangenome` fixed (see [METHODS](docs/METHODS.md#bugs-found-and-fixed)):
     - at 98%/`both`, exact matches go from 95.4 to 97.7;
     - at 100%/`both`, they go from 83.9 to 98.0.
   - The old 100% results were bad because of this bug, not because of the identity threshold.
2. **The four graphs perform the same.** `mmap_pro`, `mmap_geno`, `gmap_pro` and `gmap_geno` are within 0.03 points of each other at 100%/`both` (98.02–98.03 exact_start), within 0.03 at 98%/`both` (97.71–97.74) and within 0.04 at 95%/`both` (97.57–97.61).
3. **`--add_ranges both` is best.** At 100%: `both` gives 98.0, `minimap` gives 97.9 and `gmap` gives 96.8, on both graphs tested. At 98% (gmap_geno; mmap_pro still running): `both` 97.7, `minimap` 97.5, `gmap` 96.2. At 95%: `both` gives 97.6, `minimap` 97.4 and `gmap` 96.2, on both graphs. `minimap` alone is the cheapest, at about 330–480 CPU h against about 540–700.
4. **Identity:**
   - On this benchmark, 100% scores best, then 98%, then 95%. On the same 26,753 pangenes, exact_start is 98.07, 97.86 and 97.73.
   - 100% also loses the fewest pangenes to multimapping: 3%, against 10% at 98% and 21% at 95%.
   - The benchmark favours 100%, because each transcript is queried against the genome it was annotated on.
   - At 100%, 69 pangenes get no hit at all, even against their own genome, because of GMAP artifacts such as non-canonical introns and small indels ([details](docs/METHODS.md#why-69-pangenes-have-no-hit-at-100-identity)).
   - So 98% is likely the more robust choice for real queries.
5. **k-mer presorting adds almost nothing** once the padding is fixed: +0.15 points against `none` at 98%, about +0.04 on common pangenes. It costs 5–20% more CPU and adds about 600 multimap pangenes.

### Why n grows with identity

A pangene is excluded when any of its transcripts multimaps. Lower identity accepts more paralogous hits, so more pangenes are excluded:

| Graph | Identity | Multimap pangenes (excluded) | No hit | Pangenes evaluated | n | exact_start | exact_end |
|---|---|---|---|---|---|---|---|
| gmap_geno | 95 | 7,135 (20.8%) | 1 | 27,156 | 502,132 | 97.58 | 97.46 |
| gmap_geno | 98 | 3,398 (9.9%) | 5 | 30,889 | 566,539 | 97.73 | 97.59 |
| gmap_geno | 100 | 1,017 (3.0%) | 69 | 33,206 | 603,061 | 98.03 | 98.02 |
| mmap_pro | 95 | 7,120 (20.8%) | 1 | 27,171 | 498,507 | 97.61 | 97.48 |
| mmap_pro | 98 | 3,375 (9.8%) | 5 | 30,912 | 562,894 | 97.74 | 97.60 |
| mmap_pro | 100 | 1,021 (3.0%) | 69 | 33,202 | 601,195 | 98.03 | 98.05 |

Placements per pangene stay at about 18 at every threshold.

On the pangenes common to all three thresholds, the ranking is unchanged, so it does not come from evaluating different subsets:

| Graph | Common pangenes | 95% exact_start / end | 98% | 100% |
|---|---|---|---|---|
| gmap_geno | 26,753 | 97.73 / 97.61 | 97.86 / 97.77 | **98.07 / 98.08** |
| mmap_pro | 26,767 | 97.73 / 97.62 | 97.87 / 97.78 | **98.07 / 98.10** |

([`results/analyses/`](results/analyses))

### k-mer presorting (98%, both)

| Graph | Presorting | n | exact_start | exact_end | Multimap pangenes | CPU h | s per file |
|---|---|---|---|---|---|---|---|
| gmap_geno | none | 566,539 | 97.73 | 97.59 | 3,398 | 580 | 60.9 |
| gmap_geno | mem | 557,316 | 97.88 | 97.77 | 4,003 | 610 | 64.0 |
| gmap_geno | kmer | 557,513 | 97.89 | 97.78 | 3,998 | 666 | 69.9 |
| mmap_pro | none | 562,894 | 97.74 | 97.60 | 3,375 | 596 | 62.6 |
| mmap_pro | mem | 553,089 | 97.90 | 97.78 | 4,007 | 687 | 72.2 |
| mmap_pro | kmer | 553,767 | 97.89 | 97.79 | 4,003 | 713 | 74.9 |

([`results/presorting_98/`](results/presorting_98))

### Placements with no graph coordinates

`stats_tsv_report.py` drops `.` cells before counting, so `n` and the exact % above leave out placements where align2graph gave **no coordinate** for a genome that has a transcript in the pangene. They are 22–47% of all non-exact placements, and 1.2–3.5% of all placements. The last two columns count them as failures.

- **evaluable:** every pangene × genome where that genome has a transcript (multimap pangenes and HOR_10350 excluded).
- **n (benchmark):** placements counted by `stats_tsv_report.py`. The gap to *evaluable* is *no coords* plus 140–600 cells per run that are not a distance (translocation flag only, or `?`).
- The grid ran `minimap` / `gmap` only for gmap_geno and mmap_pro. mmap_pro 98% `minimap` / `gmap` are still running; this table is not updated until the grid ends.

#### gmap_geno

| ident | add_ranges | presorting | evaluable | n (benchmark) | no coords | % no coords | exact_start (benchmark) | exact_end (benchmark) | **exact_start incl. no coords** | **exact_end incl. no coords** |
|---|---|---|---|---|---|---|---|---|---|---|
| 95 | both | none | 508,588 | 502,132 | 6,031 | 1.19 | 97.58 | 97.46 | **96.34** | **96.22** |
| 95 | minimap | none | 508,588 | 501,958 | 6,219 | 1.22 | 97.38 | 97.33 | **96.11** | **96.06** |
| 95 | gmap | none | 508,588 | 502,085 | 6,089 | 1.20 | 96.23 | 96.18 | **95.00** | **94.95** |
| 98 | both | none | 575,850 | 566,539 | 8,981 | 1.56 | 97.73 | 97.59 | **96.15** | **96.01** |
| 98 | both | mem | 564,633 | 557,316 | 7,140 | 1.26 | 97.88 | 97.77 | **96.61** | **96.50** |
| 98 | both | kmer | 564,750 | 557,513 | 7,044 | 1.25 | 97.89 | 97.78 | **96.63** | **96.52** |
| 98 | minimap | none | 575,850 | 566,024 | 9,519 | 1.65 | 97.53 | 97.45 | **95.86** | **95.79** |
| 98 | gmap | none | 575,850 | 566,314 | 9,206 | 1.60 | 96.17 | 96.07 | **94.58** | **94.48** |
| 100 | both | none | 617,546 | 603,061 | 14,347 | 2.32 | 98.03 | 98.02 | **95.73** | **95.72** |
| 100 | minimap | none | 617,546 | 597,724 | 19,634 | 3.18 | 97.85 | 97.87 | **94.71** | **94.73** |
| 100 | gmap | none | 617,546 | 600,118 | 17,286 | 2.80 | 96.79 | 96.84 | **94.06** | **94.11** |

#### mmap_pro

| ident | add_ranges | presorting | evaluable | n (benchmark) | no coords | % no coords | exact_start (benchmark) | exact_end (benchmark) | **exact_start incl. no coords** | **exact_end incl. no coords** |
|---|---|---|---|---|---|---|---|---|---|---|
| 95 | both | none | 508,856 | 498,507 | 9,838 | 1.93 | 97.61 | 97.48 | **95.62** | **95.50** |
| 95 | minimap | none | 508,856 | 498,324 | 10,041 | 1.97 | 97.40 | 97.35 | **95.39** | **95.33** |
| 95 | gmap | none | 508,856 | 498,462 | 9,893 | 1.94 | 96.25 | 96.20 | **94.29** | **94.24** |
| 98 | both | none | 576,269 | 562,894 | 12,959 | 2.25 | 97.74 | 97.60 | **95.47** | **95.33** |
| 98 | both | mem | 564,558 | 553,089 | 11,241 | 1.99 | 97.90 | 97.78 | **95.91** | **95.80** |
| 98 | both | kmer | 564,646 | 553,767 | 10,676 | 1.89 | 97.89 | 97.79 | **96.01** | **95.91** |
| 100 | both | none | 617,468 | 601,195 | 16,119 | 2.61 | 98.03 | 98.05 | **95.45** | **95.46** |
| 100 | minimap | none | 617,468 | 595,846 | 21,418 | 3.47 | 97.85 | 97.89 | **94.42** | **94.46** |
| 100 | gmap | none | 617,468 | 598,246 | 19,065 | 3.09 | 96.78 | 96.86 | **93.77** | **93.85** |

#### gmap_pro (`both` only)

| ident | add_ranges | presorting | evaluable | n (benchmark) | no coords | % no coords | exact_start (benchmark) | exact_end (benchmark) | **exact_start incl. no coords** | **exact_end incl. no coords** |
|---|---|---|---|---|---|---|---|---|---|---|
| 95 | both | none | 508,644 | 499,677 | 8,511 | 1.67 | 97.57 | 97.45 | **95.85** | **95.74** |
| 98 | both | none | 576,110 | 563,983 | 11,742 | 2.04 | 97.71 | 97.58 | **95.65** | **95.53** |
| 100 | both | none | 617,551 | 601,530 | 15,863 | 2.57 | 98.02 | 98.04 | **95.48** | **95.49** |

#### mmap_geno (`both` only)

| ident | add_ranges | presorting | evaluable | n (benchmark) | no coords | % no coords | exact_start (benchmark) | exact_end (benchmark) | **exact_start incl. no coords** | **exact_end incl. no coords** |
|---|---|---|---|---|---|---|---|---|---|---|
| 95 | both | none | 508,840 | 497,170 | 11,072 | 2.18 | 97.60 | 97.47 | **95.36** | **95.23** |
| 98 | both | none | 576,113 | 560,758 | 14,841 | 2.58 | 97.74 | 97.61 | **95.14** | **95.00** |
| 100 | both | none | 617,400 | 597,194 | 19,922 | 3.23 | 98.03 | 98.04 | **94.83** | **94.83** |

Counted this way:
- **gmap_geno is the best graph at every identity** (96.15 exact_start at 98%/`both`, against 95.47–95.65 for the others); the difference between graphs is almost all in the missing coordinates.
- **95% > 98% > 100% within each graph**: 100% has the most placements with no coordinates.
- **`both` > `minimap` > `gmap`** still holds.
- **Presorting gains about 0.5 points** at 98% (gmap_geno 96.15 → 96.6), not 0.15.

([`scripts/count_no_coords.py`](scripts/count_no_coords.py), [`results/analyses/no_coords.tsv`](results/analyses/no_coords.tsv))

### Accuracy and completeness (figure)

![Accuracy and completeness of align2graph placements](results/figures/accuracy_completeness.png)

One panel per graph. **x:** placements with graph coordinates, % of evaluable placements. **y:** exact start, % of placements with coordinates (the benchmark metric). **Dashed lines:** exact start over all evaluable placements (x × y), so points on the same line have the same overall result. Colour is the minimum identity, shape is `--add_ranges`, and hollow diamonds are `both` with k-mer presorting. mmap_pro 98% `gmap` / `minimap` are still running and not yet in the figure.

([`scripts/plot_accuracy_completeness.py`](scripts/plot_accuracy_completeness.py), from [`results/analyses/no_coords.tsv`](results/analyses/no_coords.tsv))

### Landing genome with k-mer presorting (98%, both)

The landing genome is the genome where GMAP found the hit that align2graph reports for a query. For each evaluated placement it is the transcript's **own genome**, **MorexV3** (for a transcript from another genome), **another genome** (split below by genome), or there is **no hit**.

#### gmap_geno

| landing genome | none n | none % | mem n | mem % | kmer n | kmer % |
|---|---|---|---|---|---|---|
| placements | 575,850 | 100 | 564,633 | 100 | 564,750 | 100 |
| **own genome** | 34,475 | 5.99 | 185,793 | 32.91 | 182,227 | 32.27 |
| **MorexV3 (query from another genome)** | 499,653 | 86.77 | 176,956 | 31.34 | 176,663 | 31.28 |
| **other genome** | 40,580 | 7.05 | 200,790 | 35.56 | 204,762 | 36.26 |
| &nbsp;&nbsp;HOR_21599 | 21,603 | 3.75 | 51,812 | 9.18 | 51,541 | 9.13 |
| &nbsp;&nbsp;GoldenPromise | 7,859 | 1.36 | 56,371 | 9.98 | 55,160 | 9.77 |
| &nbsp;&nbsp;Du_Li_Huang | 5,253 | 0.91 | 38,133 | 6.75 | 38,021 | 6.73 |
| &nbsp;&nbsp;Barke | 1,265 | 0.22 | 11,241 | 1.99 | 11,570 | 2.05 |
| &nbsp;&nbsp;HOR_7552 | 1,304 | 0.23 | 9,038 | 1.60 | 9,409 | 1.67 |
| &nbsp;&nbsp;HOR_13821 | 853 | 0.15 | 7,692 | 1.36 | 8,238 | 1.46 |
| &nbsp;&nbsp;OUN333 | 608 | 0.11 | 5,277 | 0.93 | 5,723 | 1.01 |
| &nbsp;&nbsp;Akashinriki | 234 | 0.04 | 4,908 | 0.87 | 5,143 | 0.91 |
| &nbsp;&nbsp;Igri | 326 | 0.06 | 4,510 | 0.80 | 4,789 | 0.85 |
| &nbsp;&nbsp;Hockett | 292 | 0.05 | 3,738 | 0.66 | 4,010 | 0.71 |
| &nbsp;&nbsp;HOR_8148 | 138 | 0.02 | 1,691 | 0.30 | 1,936 | 0.34 |
| &nbsp;&nbsp;HOR_3081 | 159 | 0.03 | 1,480 | 0.26 | 1,803 | 0.32 |
| &nbsp;&nbsp;HOR_9043 | 125 | 0.02 | 1,305 | 0.23 | 1,921 | 0.34 |
| &nbsp;&nbsp;Planet | 116 | 0.02 | 862 | 0.15 | 1,138 | 0.20 |
| &nbsp;&nbsp;HOR_3365 | 75 | 0.01 | 744 | 0.13 | 1,121 | 0.20 |
| &nbsp;&nbsp;HOR_13942 | 120 | 0.02 | 656 | 0.12 | 1,062 | 0.19 |
| &nbsp;&nbsp;B1K-04-12 | 149 | 0.03 | 570 | 0.10 | 725 | 0.13 |
| &nbsp;&nbsp;HOR_10350 | 59 | 0.01 | 416 | 0.07 | 824 | 0.15 |
| &nbsp;&nbsp;Chiba | 42 | 0.01 | 346 | 0.06 | 628 | 0.11 |
| **no hit** | 1,142 | 0.20 | 1,094 | 0.19 | 1,098 | 0.19 |

#### mmap_pro

| landing genome | none n | none % | mem n | mem % | kmer n | kmer % |
|---|---|---|---|---|---|---|
| placements | 576,269 | 100 | 564,558 | 100 | 564,646 | 100 |
| **own genome** | 34,487 | 5.98 | 185,298 | 32.82 | 182,051 | 32.24 |
| **MorexV3 (query from another genome)** | 499,909 | 86.75 | 174,971 | 30.99 | 174,882 | 30.97 |
| **other genome** | 40,739 | 7.07 | 203,184 | 35.99 | 206,604 | 36.59 |
| &nbsp;&nbsp;Hockett | 20,093 | 3.49 | 76,652 | 13.58 | 75,353 | 13.35 |
| &nbsp;&nbsp;Du_Li_Huang | 6,732 | 1.17 | 39,005 | 6.91 | 39,079 | 6.92 |
| &nbsp;&nbsp;Igri | 6,982 | 1.21 | 31,705 | 5.62 | 31,220 | 5.53 |
| &nbsp;&nbsp;HOR_9043 | 1,531 | 0.27 | 10,197 | 1.81 | 10,794 | 1.91 |
| &nbsp;&nbsp;Planet | 1,467 | 0.25 | 9,853 | 1.75 | 10,197 | 1.81 |
| &nbsp;&nbsp;HOR_13821 | 903 | 0.16 | 7,366 | 1.30 | 7,811 | 1.38 |
| &nbsp;&nbsp;HOR_21599 | 784 | 0.14 | 4,638 | 0.82 | 5,045 | 0.89 |
| &nbsp;&nbsp;Chiba | 195 | 0.03 | 4,737 | 0.84 | 4,977 | 0.88 |
| &nbsp;&nbsp;HOR_3365 | 426 | 0.07 | 3,580 | 0.63 | 4,005 | 0.71 |
| &nbsp;&nbsp;HOR_7552 | 176 | 0.03 | 3,113 | 0.55 | 3,441 | 0.61 |
| &nbsp;&nbsp;Barke | 372 | 0.06 | 2,607 | 0.46 | 2,938 | 0.52 |
| &nbsp;&nbsp;OUN333 | 84 | 0.01 | 2,222 | 0.39 | 2,526 | 0.45 |
| &nbsp;&nbsp;HOR_13942 | 241 | 0.04 | 1,872 | 0.33 | 2,304 | 0.41 |
| &nbsp;&nbsp;B1K-04-12 | 406 | 0.07 | 1,498 | 0.27 | 1,525 | 0.27 |
| &nbsp;&nbsp;HOR_10350 | 116 | 0.02 | 1,464 | 0.26 | 1,845 | 0.33 |
| &nbsp;&nbsp;HOR_8148 | 145 | 0.03 | 1,408 | 0.25 | 1,621 | 0.29 |
| &nbsp;&nbsp;GoldenPromise | 60 | 0.01 | 569 | 0.10 | 828 | 0.15 |
| &nbsp;&nbsp;Akashinriki | 19 | 0.00 | 416 | 0.07 | 616 | 0.11 |
| &nbsp;&nbsp;HOR_3081 | 7 | 0.00 | 282 | 0.05 | 479 | 0.08 |
| **no hit** | 1,134 | 0.20 | 1,105 | 0.20 | 1,109 | 0.20 |

- Presorting lands on the transcript's own genome for about a third of the placements (32–33%), against 6% without presorting. MorexV3 still takes about 31%, and about 36% land on another genome.
- The other genomes are mostly the ones at the top of each graph's ranking by number of ranges (HOR_21599, GoldenPromise, Du_Li_Huang in gmap_geno; Hockett, Du_Li_Huang, Igri in mmap_pro), as expected when several genomes share the query's k-mers equally.
- "No hit" uses the first transcript of each genome; the benchmark falls back to the next transcript of that genome, so a few of these placements still have a result.

([`scripts/landing_genome_metrics.py`](scripts/landing_genome_metrics.py), [`results/analyses/landing_98_both.summary.tsv`](results/analyses/landing_98_both.summary.tsv) with % in graph and % exact / no coords per landing class, [`results/analyses/landing_98_both.genomes.tsv`](results/analyses/landing_98_both.genomes.tsv) per landing genome)

## Timeline

| Date (2026) | Step |
|---|---|
| Feb–Jun | Original benchmark: upstream `align2graph.py`, one process per pangene, 9 identity × add_ranges combinations ([`results/old_results/`](results/old_results), [`scripts/legacy/`](scripts/legacy)) |
| Dec 3 | `align2graph_kmerprofile.py`: k-mer presorting via ropebwt3, in-memory range lookups, padding fix, AGC chunking. Batched wrapper and 200-file pilots |
| Dec 3–6 | Full runs at 98%/`both`: {gmap_geno, mmap_pro} × {none, mem, kmer}. All 686 batches done in each, 0 failed |
| Dec 5–9 | GMAP pairwise crash traced to empty AGC ranges (blocks past contig ends); fixed by skipping them |
| Dec 9 | Old results moved aside. Final grid launched (28 configurations, fixed code, no presorting) |
| Dec 14 | 10 new configurations done; analysis of multimap counts and the 69 pangenes with no hit at 100% |
| Dec 15 | 15 new configurations done (all 95% runs except `mmap_pro`/`minimap`); 98%/`both`/`none` runs re-summarised |
| Dec 16 | 26 of 28 configurations done: all 95% runs, all 98%/`both` runs (4 graphs, plus presorting re-summarised) and `gmap_geno` 98% `gmap`/`minimap`. Last 2 (`mmap_pro` 98% `gmap`/`minimap`) running. Placements with no coordinates counted and classified; landing-genome metrics; new accuracy vs completeness figure. Presorting at 95% and 100% queued |

## Repository layout

```
align2graph/align2graph_kmerprofile.py   modified align2graph used for every run here
                                         (k-mer presorting, padding fix, empty-range fix)
align2graph/align2graph.py               align2graph v2 (later cleanup of the above; not used for the grid)
align2graph/CHANGELOG.md                 list of code changes, upstream align2graph.py -> v2
configs/                                 the 4 Pan20 graph YAMLs (local paths on esplandian)
data/filtered_18of20_cdna.list           the 34,292 input pangene files (paths only, no FASTAs; see docs/DATA.md)
data/flowering_genes.MorexV3.expanded.tsv  flowering-gene set used in early tests
scripts/
  run_final_grid.sh                      driver of the final grid (5 runs in parallel, health log)
  run_final_one.sh                       one configuration: align2graph -> distances -> summary -> stats
  run_a2g_kmer_batched.py                batched align2graph wrapper (50 files per call, resumable)
  run_full_kmer_presorting*.sh           drivers of the Dec 3–6 98% presorting runs
  run_process_distances_supernew.sh      .log -> .distance (runs ali2graph_ranges_process_distance_panbart.py)
  summarize_annotation_vs_log_distances.py   distances -> anno_vs_a2m(.multmap).tsv
  stats_tsv_report.py                    anno_vs_a2m.tsv -> exact / ≤1 kb statistics
  make_status_table.py                   builds the status table above
  count_no_coords.py                     placements with no graph coordinates, exact % with and without them
  landing_genome_metrics.py              genome where GMAP lands for each query (own, MorexV3, other, none)
  plot_accuracy_completeness.py          accuracy vs completeness figure (results/figures/)
  run_presort_95_100.sh                  presorting (mem, kmer) at 95% and 100%, queued after the grid
  legacy/                                scripts and HOWTOs of the original benchmark
results/
  final_grid/                            final_grid_summary.tsv, run list, driver log, health log
  presorting_98/                         98% none/mem/kmer runs: summary and driver logs
  analyses/                              identity on common pangenes, pangene accounting, no-hit list
  old_results/                           pre-fix benchmark table and frontier plot (kept for comparison)
docs/                                    METHODS.md, DATA.md
```

## Reproducing

1. **Get the inputs.** Get the pangene FASTAs and the Pan20 graph files ([DATA.md](docs/DATA.md)), and edit the paths in `configs/*.yaml` and in the scripts.
2. **Set up the environment.** Create the `align2graph_env` conda environment with GMAP 2013-09-30, minimap2, AGC, ropebwt3 and Python 3 (pandas, numpy, tqdm). Copy `align2graph_kmerprofile.py` into a barleygraph checkout.
3. **Run one configuration:**

   ```bash
   bash scripts/run_final_one.sh configs/Pan20_gmap_genoali_esplandian.yaml 98 both none 14
   ```

4. **Run the whole grid**, with the run list in `results/final_grid/grid_runs.txt`:

   ```bash
   nohup bash scripts/run_final_grid.sh > final_results/logs/run_final_grid.log 2>&1 &
   ```

The scripts expect to be run from the `align2graph_validation` working folder. `run_process_distances_supernew.sh` looks for `ali2graph_ranges_process_distance_panbart.py` one level up, and the distance script reads a PanBaRT–HORVU mapping table from a local path.
