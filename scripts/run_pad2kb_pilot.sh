#!/bin/bash
# Pilot: MIN_PADDING_DEFAULT 2000 (grid: 1000) on 2,000 random pangene files (seed 42),
# gmap_geno 98% --add_ranges both, no presorting, 14 jobs. Baseline = the grid's 1 kb logs of the same files,
# put through the same distances -> summary -> stats steps.
set -u
cd /scratch/PHG_barleymap/align2graph_validation
ulimit -c 0
ENV_BIN=/scratch/software-phgv2/miniconda3/envs/align2graph_env/bin
export PATH=$ENV_BIN:$PATH
P=pilot_pad2kb; Y=/scratch/PHG_barleymap/Pan20_gmap_genoali_esplandian.yaml; YT=Pan20_gmap_genoali_esplandian
TAG=pad2kb_98_both_none
echo "# [$(date '+%F %T')] start pilot; script md5 $(md5sum $P/a2g/align2graph_kmerprofile_pad2kb.py | cut -c1-8)"
python run_a2g_kmer_batched.py --list $PWD/pangenes/filtered_18of20_cdna.txt --yaml $Y --kmer_mode none \
    --a2g_script $PWD/$P/a2g/align2graph_kmerprofile_pad2kb.py --minident 98 --mincover 95 --add_ranges both \
    --batch_size 50 --jobs 14 --subset 2000 --seed 42 --env_bin $ENV_BIN --out_root $PWD/$P/pangenes --run_tag $TAG > $P/a2g.log 2>&1
echo "# [$(date '+%F %T')] align2graph: $(tail -1 $P/a2g.log)"

L2=$P/pangenes/$YT/$TAG/98/both/logs
# baseline: grid 1 kb logs of the same files
L1=$P/baseline_1kb/logs; mkdir -p $L1
G=final_results/pangenes/by_yaml/$YT/full_98_both_none/98/both/logs
while read -r f; do ln -sf $PWD/$G/$(basename $f).log $L1/; done < $P/pangenes/$YT/$TAG/files.txt
echo "# baseline logs linked: $(ls $L1 | wc -l)"

for run in pad2kb:$L2 baseline_1kb:$L1; do
  n=${run%%:*}; L=${run#*:}; D=$P/distances/$n; R=$P/reports/$n; mkdir -p $D $R
  bash run_process_distances_supernew.sh --input-root $L --output-root $D > $P/$n.distances.log 2>&1
  python summarize_annotation_vs_log_distances.py --input-dir $L --distance-dir $D --thresh 98 --mapper both \
      --out $R/anno_vs_a2m.tsv --out-multmap $R/anno_vs_a2m_multmap.tsv > $P/$n.summary.log 2>&1
  python stats_tsv_report.py --tsv $R/anno_vs_a2m.tsv --thresh 98 --mapper both > $P/$n.stats.log 2>&1
  echo "# [$(date '+%F %T')] $n stats: $(ls $R)"
done
echo "# [$(date '+%F %T')] pilot done"
