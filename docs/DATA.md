# Input data and references

This repository holds no FASTA files. This page says where they come from and how the input list was built.

## Query sequences: barley pangene cDNA clusters

- **Source:** barley pangene clusters built with `get_pangenes.pl` from
  [plant-scripts](https://github.com/Ensembl/plant-scripts) (Contreras-Moreira *et al.*, 2023,
  *Genome Biology* 24:223, [doi:10.1186/s13059-023-03071-z](https://doi.org/10.1186/s13059-023-03071-z)),
  run on the `barley22_BPGv2` annotation set with MorexV3 as reference:

  ```bash
  get_pangenes.pl -d barley22_BPGv2 -s '^chr\d+H' -m cluster -r MorexV3 -H -t 0
  ```

- **Output folder used here:**
  `barley22_BPGv2_pangenes/MorexV3_highrep_0taxa_2neigh_algMmap_split_/MorexV3/`.
  It has one `*.cdna.fna` file per pangene cluster. In-house copy:
  `/genoma/nfs/pangenes/barley22_BPGv2/`.
- **FASTA headers:** each header holds the transcript ID, the gene ID, the annotated coordinates and the source genome:

  ```
  >HORVU.IGRI.PROJ.1HG00039520.1 HORVU.IGRI.PROJ.1HG00039520 chr1H:304158098-304169202(+) [Igri]
  ```

  These **annotated coordinates are the ground truth** that the align2graph coordinates are compared with.
- **File names:** a cluster file is named after one member gene (`BaRT2v18…`, `gene:HORVU.MOREX.r3…`, `HORVU.AKASHINRIKI.PROJ…`, …). The name does not tell you which genome the transcripts come from.
- **Genomes outside Pan20:** clusters also contain transcripts from genomes that are not in Pan20, such as `ZDM01467`, `ZDM02064` and `Morex` (the older `Horvu_MOREX_*` annotation). Those transcripts are aligned, but they have no annotated coordinates in the Pan20 genomes, so they do not count in the statistics.

## Input list: pangenes in at least 18 of the 20 Pan20 genomes

- **List:** [`data/filtered_18of20_cdna.list`](../data/filtered_18of20_cdna.list) has 34,292 `.cdna.fna` files. Paths are relative to `barley22_BPGv2_pangenes/`.
- **Filter:** a cluster is kept when its FASTA headers include transcripts from at least 18 of the 20 Pan20 genomes:
  Akashinriki, B1K-04-12, Barke, Chiba, Du_Li_Huang, GoldenPromise, Hockett, HOR_10350, HOR_13821, HOR_13942, HOR_21599, HOR_3081, HOR_3365, HOR_7552, HOR_8148, HOR_9043, Igri, MorexV3, OUN333 and Planet.
  See `scripts/legacy/HOWTO.txt` (step 0) and `scripts/legacy/run_align2graph_18of20_9combos.sh`.
- **Rebuilding the full paths:**

  ```bash
  sed 's#^#/path/to/barley22_BPGv2/barley22_BPGv2_pangenes/#' data/filtered_18of20_cdna.list > filtered_18of20_cdna.txt
  ```

## Graph: Pan20 PHGv2 barley pangenome

- **Configs:** the four graph YAMLs are in [`configs/`](../configs). Each one gives the graph files that align2graph reads.

  | Label | YAML | Assembly alignment to MorexV3 (PHGv2 / AnchorWave) | Reference CDS anchors placed with |
  |---|---|---|---|
  | `mmap_pro` | `Pan20_proali_esplandian.yaml` | `proali` | minimap2 |
  | `mmap_geno` | `Pan20_genoali_esplandian.yaml` | `genoAli` | minimap2 |
  | `gmap_pro` | `Pan20_gmap_proali_esplandian.yaml` | `proali` | GMAP |
  | `gmap_geno` | `Pan20_gmap_genoali_esplandian.yaml` | `genoAli` | GMAP |

- **Graph files per YAML:**
  - the hVCF/BED folder (`hvcf_bed`) with one `<genome>.h.bed` per assembly;
  - `hapIDtable.tsv` and `hapIDrange.tsv`;
  - the AGC archive of the 20 assemblies (`assemblies.agc`);
  - the GMAP indexes of the 20 assemblies (`gmap_db`);
  - for `--kmer-presorting` only, the ropebwt3 FMD index of the graph haplotypes (`ropebwt_fmd`, `ropebwt_len`, `ropebwt_ssa`).
- **Paths:** they are local to the `esplandian` server (EEAD-CSIC). Edit them to reproduce elsewhere.

### Notes on assemblies

- **HOR_10350.** The graph uses ENA assembly GCA_903970645.1 (v2). The pangene annotation was made on IPK `HOR10350_pseudomolecules_v1`. Coordinates do not match, so **HOR_10350 is excluded from every statistic** (`stats_tsv_report.py --exclude-genomes HOR_10350`, the default).
- **B1K-04-12.** The assembly is 4.3076 Gbp with its 505 unplaced contigs; its 7 chromosomes alone are 4.2662 Gbp. That is above 2³² bp ≈ 4.295 Gbp, so its GMAP index was built in large-genome mode (`gmapl`, 8-byte positions, about 13 GB against about 7 GB for the other genomes), and align2graph calls `gmapl` for it. All other Pan20 assemblies have only the 7 chromosomes (4.15–4.24 Gbp).
- **Blocks beyond the chromosome end.** In several genomes, a few `.h.bed` blocks sit past the end of the assembled chromosome and carry MorexV3 coordinates. AGC returns an empty sequence for them. See [METHODS.md](METHODS.md#gmap-crash-on-empty-ranges) for how this is handled.

| Genome | Blocks beyond the chromosome end |
|---|---|
| Barke | 23 |
| Hockett | 17 |
| HOR_21599 | 14 |
| OUN333 | 13 |
| HOR_13942 | 5 |
| HOR_3365 | 4 |
| Igri | 4 |
| HOR_13821 | 2 |
| B1K-04-12 | 1 |
| HOR_10350 | several (different assembly) |

## Software

| Tool | Version |
|---|---|
| align2graph (barleygraph) | [eead-csic-compbio/barleygraph](https://github.com/eead-csic-compbio/barleygraph); this work uses the modified `align2graph_kmerprofile.py` in [`align2graph/`](../align2graph), with md5s listed in [METHODS.md](METHODS.md#code-versions) |
| GMAP | 2013-09-30, the same version as BARLEYMAP |
| minimap2 | 2.28-r1209 |
| AGC | from the `align2graph_env` conda environment |
| ropebwt3 | from the `align2graph_env` conda environment; `--kmer-presorting` only |
| Python | 3.12.10, with pandas, numpy and tqdm |
