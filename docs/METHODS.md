# Methods

## What is benchmarked

`align2graph` places a query sequence (here a cDNA transcript) on the Pan20 PHGv2 barley pangenome graph in four steps:

1. GMAP aligns the query to the assemblies in a fixed genome order (MorexV3 first). It stops at the first genome with a hit that passes `--minident` / `--mincover`.
2. The hit is projected onto graph haplotype blocks through the hVCF BED files and `hapIDranges`.
3. With `--add_ranges`, the matching block sequence is fetched from AGC in each other genome, and the query is re-aligned to it with GMAP, minimap2 or both. This adds the query's coordinates in every Pan20 genome to the `graph_ranges` column.
4. The output is one row per query, with the reference coordinates and `graph_ranges` (the coordinates in every genome).

**Validation.** Every transcript of a pangene cluster carries its annotated coordinates in its own genome (see [DATA.md](DATA.md)). For each pangene and each genome, we compare the coordinates align2graph gives in that genome (from `graph_ranges`) with the annotated coordinates of that genome's transcript:

- **exact_start / exact_end:** % of placements where the start (or end) is identical.
- **start ≤1 kb / end ≤1 kb:** % of placements within 1 kb.
- **n:** number of placements evaluated, one per pangene and genome, with HOR_10350 excluded.

Pangenes where any transcript gets `multmaps=Yes` are excluded from n and reported apart (`anno_vs_a2m_multmap.tsv`).

**Parameters, kept fixed except for those varied below:** `--mincover 95` and batches of 50 pangene files per align2graph process.

**Parameters varied:**

| Parameter | Values |
|---|---|
| `--minident` | 95, 98, 100 |
| `--add_ranges` | `both`, `gmap`, `minimap` |
| graph | `mmap_pro`, `mmap_geno`, `gmap_pro`, `gmap_geno` |
| `--kmer-presorting` | none, `mem`, `kmer` |

## Pipeline

```
data/filtered_18of20_cdna.list  (34,292 pangene .cdna.fna files)
   │  scripts/run_a2g_kmer_batched.py   → align2graph_kmerprofile.py on 50 files per call
   ▼
pangenes/by_yaml/<yaml>/<run>/<ident>/<ranges>/logs/<pangene>.log   (one log per pangene)
   │  scripts/run_process_distances_supernew.sh → ali2graph_ranges_process_distance_panbart.py
   ▼
distances/.../<pangene>.distance      (align2graph coordinates against annotated coordinates, per genome)
   │  scripts/summarize_annotation_vs_log_distances.py
   ▼
reports/anno_vs_a2m.tsv  +  anno_vs_a2m_multmap.tsv
   │  scripts/stats_tsv_report.py  (HOR_10350 excluded)
   ▼
reports/stats_report_combo_thresh<ident>_mapper<ranges>.tsv   → one row of final_grid_summary.tsv
```

- **`run_final_one.sh <yaml> <ident> <ranges> <mode> <jobs>`** runs this whole chain for one configuration and appends a row to `final_results/final_grid_summary.tsv`. You can stop and restart it: finished batches and existing `.distance` files are skipped.
- **`run_final_grid.sh`** runs the 28 configurations of the final grid (list in [`results/final_grid/grid_runs.txt`](../results/final_grid/grid_runs.txt)):
  - 5 at a time, 14 jobs each, on a 100-core server;
  - the slowest batches first, using `--order_by` with the batch times of an earlier run;
  - it records the md5s and tool versions;
  - it writes a health check to `final_results/logs/health.log` every 30 min: load, process count, free memory and disk, and batches done or failed per run.
- **`make_status_table.py`** turns those files into the status table of the main README.

### Batched wrapper: `run_a2g_kmer_batched.py`

The old benchmark ran one align2graph process per pangene file (`scripts/legacy/run_align2graph_18of20_9combos.sh`). The wrapper instead:

1. joins 50 files into one FASTA, renaming each sequence `F<index>__<name>`;
2. runs `align2graph_kmerprofile.py` once on that FASTA;
3. splits the output back into one log per pangene file, removing the tag and restoring the `# fasta_file:` header line.

This saves repeated setup per process (hapIDtable loading, ropebwt3 index mapping) and groups GMAP calls by genome. Because the tags are unique, each query is processed as it would be in a one-file run.

## Bugs found and fixed

### 1. Minimum padding missing in `get_overlap_ranges_pangenome` (padding bug)

- **What:** when align2graph picks the graph block for a hit outside MorexV3, it pads the block by 5% of its length before re-aligning with `--add_ranges`.
  - `get_overlap_ranges_reference` adds at least 1 kb of padding.
  - `get_overlap_ranges_pangenome` did not.
- **Consequence:** for short blocks, the transcript ends could fall outside the padded window and the start or end was clipped. This was the main reason the old benchmark looked worse, especially at 100% identity.
- **Fix:** applied in `align2graph_kmerprofile.py` (`MIN_PADDING_DEFAULT = 1000`, around line 1233). `align2graph.py` upstream still lacks it.
- **Effect, gmap_geno at 98% with both:** exact_start / exact_end went from 95.42 / 95.22 (old run) to 97.73 / 97.59. The 30,026 pangenes common to both runs give 95.61 against 97.90.

### 2. GMAP crash on empty ranges

- **What:** `align_single_range_gmap` runs `gmap -t 1 -n 1 -2` (pairwise mode) on the block sequence returned by AGC. When a `.h.bed` block starts past the end of the assembled contig, AGC returns an empty sequence, and GMAP aborts on it (SIGABRT in `Sequence_fulllength`, with a core dump).
- **Consequence:** align2graph treated the abort as "no GMAP hit" and kept the minimap2 hit, so results were barely affected. But it wrote about 3,400 core dumps per run.

  | Genome | Ranges | Crashes |
  |---|---|---|
  | HOR_10350 | 32 | 1,604 |
  | HOR_21599 | 8 | 650 |
  | Hockett | 15 | 582 |
  | Barke | 9 | 510 |
  | HOR_3365 | 3 | 57 |
  | B1K-04-12 | 1 | 35 |
  | Igri | 1 | 2 |

- **Fix:** in `align_sequence_to_ranges`, Step 2 of `align2graph_kmerprofile.py`, empty AGC sequences are now skipped before GMAP and minimap2 run. Output is identical; this was checked on `4HG0415620`. `align2graph.py` upstream still has this bug.

### 3. AGC "argument list too long" (Errno 7)

Very repetitive queries produced too many ranges for one `agc getctg` command line. AGC calls are now split into chunks.

## k-mer presorting (`--kmer-presorting`)

- **Default order:** GMAP visits genomes in one global order: MorexV3 first, then genomes ranked by number of ranges.
- **With `--kmer-presorting`:** each query is first looked up in the ropebwt3 FMD index of the graph haplotypes, the same index PHGv2 builds for imputation. GMAP then visits first the genome most similar to that query.
- **Similarity score:**
  - `--kmer_mode kmer` counts the query's 31-mers found in each genome;
  - `--kmer_mode mem` counts the bases covered by maximal exact matches of at least 31 bp. It is faster.
  - In both modes, k-mers with more than 500 hits are ignored as repetitive.
- **Result:** see the [presorting table](../README.md#k-mer-presorting-98-both) in the README.
  - On the same pangenes, presorting adds only about 0.03–0.05 points of exact matches over the fixed `none` baseline.
  - It costs 5–20% more batch hours (sum of batch durations, not CPU time).
  - It adds about 600 multimap pangenes: a query now often finds its best hit in its own genome, where paralogues also pass the threshold.
  - So the final grid runs without presorting. The 98%/`both` presorting runs are kept in the figure for comparison.

## Why 69 pangenes have no hit at 100% identity

At 100% identity, 69 pangenes (0.2%) give no row at all; at 98% only 5 do. The list is in [`results/analyses/no_hit_at_100_gmap_geno.list`](../results/analyses/no_hit_at_100_gmap_geno.list).

- **What GMAP does:** it finds them in all 20 genomes but never at 100% identity with ≥95% coverage, not even for each transcript against the genome it was annotated on. A verbose rerun of `1HG0045720` shows this.
- **Method:** one transcript per pangene aligned with GMAP to its own genome.

| Cause | Pangenes | Detail |
|---|---|---|
| Non-canonical intron (not GT-AG) | about 14 | GMAP shifts the exon boundary to a canonical splice site and creates artificial mismatches. In the example, exon 8 aligns at 94%. The intron is conserved, so every genome fails the same way. |
| Only 1–3 small indels | about 20 | 99.8–99.9% identity, around short exons or homopolymers. |
| Many mismatches (15–76) | about 12 | The transcript and its genome differ, probably from annotation projection or assembly version. |
| 100% identity but coverage below 95% | 4 | Short transcripts (243–501 bp) whose terminal exons are too short for GMAP to place, giving 81–94% coverage. |
| Mixed | rest | — |

This is why 98% identity is likely more robust than 100% for real queries, even though 100% scores best on this self-annotated benchmark.

## Code versions

All md5s refer to `align2graph/align2graph_kmerprofile.py`.

| md5 | Used for |
|---|---|
| `5d18eedd943506bf15c3216a74d4e55e` | 98% presorting runs (none / mem / kmer), until 2026-12-05 17:52 |
| `efea8788e0cd9616c365a6483d01d7fa` | Same runs after 2026-12-05 17:52. Comment-only change; see `results/final_grid/NOTE_md5_change.txt` |
| `70830f82d14b3d1a8e08704fad056520` | Final grid (2026-12-09 onwards). Adds the empty-range fix; this is the version in the repo |
| `315c4a273c5f1a4aa6bec1a6b0c59c52` | 2 kb padding runs (2026-12-21 onwards). Same as `70830f82…` except `MIN_PADDING_DEFAULT = 2000`; not in the repo as a separate file |

The final grid's other scripts: `run_a2g_kmer_batched.py` md5 `bffe7469238a716f6e8a70dbb2f655c0` and `run_final_one.sh` md5 `0e80cce8126def4a2428aefad3ff640a`.

## Old results (before the fixes)

[`results/old_results/databases_pangenes_comparison.tsv`](../results/old_results/databases_pangenes_comparison.tsv) holds the pre-fix benchmark: one process per file, the upstream `align2graph.py` with the padding bug, run in 2026 from February to June.

- The rows labelled `mmap_pro` were in fact run with `Pan20_esplandian.yaml`, which by then pointed to the gmap_genoAli graph. So they are not a clean mmap_pro baseline.
- These results are kept only to show how much the fixes changed. The paper figure uses `final_grid_summary.tsv`.
