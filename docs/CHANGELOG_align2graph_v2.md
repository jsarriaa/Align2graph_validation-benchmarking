# align2graph v2: changes with respect to upstream `align2graph.py`

In this repository, `align2graph/align2graph.py` was first added as the upstream version (barleygraph commit `aa71bff`, md5 `1e32fd58…`). It was then replaced by the v2 code (`align2graph_kmerprofile_v2.py`, md5 `0fcdbb30…`), so the pull request diff shows every change.

`align2graph_kmerprofile_v2.py` is meant to replace `align2graph.py`. The command line stays compatible: every existing option works as before, and new options are off by default except `--max_paths`, whose default (5) is the value GMAP already used.

Summary (1,610 → 1,933 lines):

- New: optional k-mer presorting of genomes (`--kmer-presorting`) and a configurable number of GMAP hits per genome (`--max_paths`).
- Behaviour: **every GMAP hit of a query is now reported in its own row**, instead of only the first one.
- Fixed: 7 bugs. The padding bug changed results the most (see "Bug fixes", item 1).
- Faster: about 16% faster on queries with many hits; results unchanged.

---

## New options

| Option | Default | What it does |
|---|---|---|
| `--kmer-presorting` | off | Before GMAP, each query's k-mers are looked up in the ropebwt3 index of the graph haplotypes (`phg rope-bwt-index`). Genomes are then scanned in order of shared k-mers for each query, instead of by number of ranges. Needs `ropebwt_fmd` (or `ropebwt_len` / `ropebwt_ssa`) in the graph YAML; one key is enough. |
| `--kmer_mode kmer\|mem` | `kmer` | `kmer`: score genomes by shared 31-mers (graded scores). `mem`: score by bp covered by maximal exact matches of the whole query (faster). |
| `--kmer_step` | 1 | kmer mode: take a k-mer every N bp. Use 5–20 for long genomic queries. |
| `--kmer_max_hits` | 500 | k-mers with more hits than this are ignored as repetitive (`ropebwt3 mem -p`). |
| `--ropebwt3_exe` | `ropebwt3` | Path to ropebwt3. |
| `--no_ref_refine` | off | With presorting, a hit in a non-reference genome gets exact reference coordinates by aligning the query to the reference haplotype of its range. If `--add_ranges` already aligned it there, that hit is reused. This flag turns the refinement off and reports the range bounds instead. |
| `--max_paths` | 5 | Max GMAP alignments (copies) per query and genome (`gmap -n`). The old script used GMAP's default, also 5, without saying so. When a query reaches the limit, a `# WARN` line says more copies may exist. |

## Output changes

1. **One row per GMAP hit.** The old script computed graph ranges for every hit but printed only the first in-graph one. Each copy of a multi-copy gene is now its own row, with its own reference coordinates, identity and `graph_ranges`.
   - Order: in-graph rows first, best GMAP hit first, then hits without graph coordinates. The first row of each query is the same row the old script printed.
   - Downstream scripts that take the first row per query give identical results; checked with the pangene distance/summary pipeline.
2. `# genomes ranked by ranges: …` replaces `# ranked pangenome genomes: …`. With `--kmer-presorting` it adds that each query follows its own order.
3. New header lines: `# max_paths: N`, `# kmer_presorting: …`, `# ropebwt3: …`, `# ref_refine: …`.
4. The k-mer profile, genome order and timing per query are printed only with `--verb`.
5. New `# WARN` lines:
   - a query reached `--max_paths` in a genome;
   - a `.h.bed` file is missing or bedtools fails on it (printed once per file).

## Bug fixes

1. **Missing minimum padding for non-reference matches.** `get_overlap_ranges_pangenome` padded graph blocks by 5% only. The reference function also enforced a 1 kb minimum. Queries longer than a short block (e.g. a UTR) were therefore clipped at the block ends.
   - This was the largest single effect in the pangene benchmark: exact start coordinates at 98%/`both` went from 95.4% to 97.7%, and at 100%/`both` from 83.9% to 98.0%.
2. **Empty agc ranges.** When a `.h.bed` block lies beyond the end of its assembly, agc returns an empty sequence and `gmap -2` aborted (SIGABRT, thousands of times per run). Such ranges are now skipped.
3. **"Argument list too long".** Very repetitive queries could overlap thousands of ranges and exceed the OS limit for one agc command. agc is now called in chunks of 500 ranges.
4. **`--tmp_path` was ignored** for the temporary FASTA files of each range alignment, which went to `/tmp`.
5. **Order of `graph_ranges` changed between runs** for reference matches (`list(set(...))`). Ranges are now sorted, so output is reproducible.
6. **`--force_ranges` used the genomes of all queries together.** A genome searched for one query, or present in another query's ranges, was skipped for every query. It now works per query.
7. **Bedtools errors were silent.** A missing `.h.bed` made every match in that genome look "out of graph" without any message. There is now a warning.

## Performance (same results)

- **Repeated lookups are cached.** `grep hapID file` and `bedtools intersect` run once per distinct command: `functools.lru_cache`, size set by `CACHE_SIZE`, currently unlimited. Example: the overlap check made during GMAP is reused when ranges are added later.
- **FASTA parsing is no longer quadratic.** Query FASTA and agc output were built by repeated string concatenation, quadratic in sequence length. They are now joined once. On a multi-copy pangene file (105 rows): 619 s → 520 s (−16%).
- **grep runs with `-F`** (fixed string) on MD5 hapIDs.

## Code structure

- `get_overlap_ranges_reference` and `get_overlap_ranges_pangenome` (about 80% duplicated) are merged into **`get_overlap_ranges`**. It picks `hapIDranges` or `<genome>.h.bed` from the match genome, with two helpers:
  - `hapID_genomes`: hapID → genomes;
  - `padded_agc_ranges`: block lookup, padding, nesting filter.
- `run_gmap_genomes` takes an optional per-query genome order (`seq_orders`) and returns the genomes searched for each query.
- New k-mer functions:
  - `check_ropebwt_index`, `run_ropebwt3`, `hap_ids_to_genomes`;
  - `kmer_profile_genomes`, `sort_genomes_by_kmer_profile`, `kmer_presort_genomes`, `print_kmer_profile`.
- New reference refinement functions: `reference_hit_from_ranges`, `refine_reference_coords`.
- All imports are at the top of the file, so it can be imported for testing.
- Removed unused parameters and variables (`all_graph_matches`, `best_keys`, `keys`, `graph_keys`, `start_time`).

## Validation

- **Pangene benchmark:** 34,292 pangene clusters (cDNA) in at least 18 of the 20 Pan20 genomes, placed on 4 graphs, at 95/98/100% identity and with `--add_ranges` set to `gmap`, `minimap` or `both`. It was run with the previous version of this script (`align2graph_kmerprofile.py`), which already had fixes 1–3. Results: see the [README](../README.md) and [`results/`](../results)
- **v2 checks:** every v2 change was checked by diffing the result rows against the version before it, on:
  - the 26 flowering-time genes;
  - VRN2;
  - small batches of multi-copy pangenes;
  - with and without `--add_ranges`, `--kmer-presorting` and `--force_ranges`.

  Only the intended changes appeared (extra rows for extra hits, extra `--force_ranges` hits).
- **k-mer presorting:** after the padding fix it changes accuracy very little (+0.03–0.05 points on the same pangenes) and costs 5–20% more CPU.

## Known limitations / to do

- **More copies cost more time.** With `--add_ranges`, every reported copy is aligned to the ranges of all genomes, so a large `--max_paths` on big gene families is slow.
- **Reference columns for reference hits.** For hits in the reference genome, `ref_start`/`ref_end` are the bounds of the graph range. These can differ slightly from the GMAP hit when the range is smaller.
- **One minimap2 call per range.** Calling minimap2 once for all ranges would be about 7× faster (needs `-p 0` and a larger `-N`); not done.
