#!/bin/bash
# Full pangene validation of align2graph_kmerprofile.py at minident 98, add_ranges both,
# for Pan20 minimap2 proali and gmap genoali graphs x {no presorting, mem, kmer}.
# Same input list, thresholds and downstream scripts as the older per-file runs
# (run_align2graph_18of20_9combos.sh -> run_process_distances_supernew.sh ->
#  summarize_annotation_vs_log_distances.py -> stats_tsv_report.py), so results are comparable.
#
# Run from align2graph_validation/:
#   nohup bash run_full_kmer_presorting.sh > logs_full/run_full_kmer_presorting.log 2>&1 &
#
# Per run it writes:
#   pangenes/by_yaml/<yaml>/full_98_both_<mode>/98/both/logs/*.log    align2graph output, one per pangene
#   pangenes/by_yaml/<yaml>/full_98_both_<mode>/batches.tsv           wall time per batch
#   distances/by_yaml/<yaml>/full_98_both_<mode>/98/both/*.distance
#   distances/by_yaml/<yaml>/full_98_both_<mode>/reports/             anno_vs_a2m*.tsv, stats_report_*.tsv
#   logs_full/<yaml>.<mode>.{a2g,distances,summary,stats}.log
# Rerunning the script resumes: finished batches and existing .distance files are skipped.

set -u
cd "$(dirname "$(readlink -f "$0")")"
V=$PWD
ENV_BIN=/scratch/software-phgv2/miniconda3/envs/align2graph_env/bin
export PATH=$ENV_BIN:$PATH
A2G=/scratch/PHG_barleymap/barleygraph/align2graph_kmerprofile.py
LIST=$V/pangenes/filtered_18of20_cdna.txt
JOBS=70
BATCH=50
TAG=full_98_both
mkdir -p logs_full

echo "# start: $(date)"
echo "# host: $(hostname)  cores: $(nproc)  jobs: $JOBS  batch size: $BATCH"
echo "# align2graph_kmerprofile.py md5: $(md5sum $A2G | cut -d' ' -f1)"
echo "# barleygraph git: $(git -C /scratch/PHG_barleymap/barleygraph log -1 --format='%h %ad' --date=short 2>/dev/null)"
echo "# python: $($ENV_BIN/python --version 2>&1)  gmap: $($ENV_BIN/gmap --version 2>&1 | head -1)"
echo "# ropebwt3: $($ENV_BIN/ropebwt3 version 2>&1 | head -1)  minimap2: $($ENV_BIN/minimap2 --version 2>&1)"
echo "# input files: $(wc -l < $LIST)"

# order: mem (recommended), kmer, then the no-presorting baselines with the same fixed code
for MODE in mem kmer none; do
  for Y in /scratch/PHG_barleymap/Pan20_gmap_genoali_esplandian.yaml /scratch/PHG_barleymap/Pan20_proali_esplandian.yaml; do
    YT=$(basename $Y .yaml)
    L=pangenes/by_yaml/$YT/${TAG}_$MODE/98/both/logs
    D=distances/by_yaml/$YT/${TAG}_$MODE/98/both
    R=distances/by_yaml/$YT/${TAG}_$MODE/reports
    P=logs_full/$YT.$MODE

    echo "# [$(date '+%F %T')] align2graph $YT $MODE"
    $ENV_BIN/python run_a2g_kmer_batched.py --list $LIST --yaml $Y --kmer_mode $MODE \
        --minident 98 --mincover 95 --add_ranges both --batch_size $BATCH --jobs $JOBS \
        --env_bin $ENV_BIN --run_tag ${TAG}_$MODE > $P.a2g.log 2>&1
    echo "# [$(date '+%F %T')]   $(tail -1 $P.a2g.log)"

    echo "# [$(date '+%F %T')] distances $YT $MODE"
    bash run_process_distances_supernew.sh --input-root $L --output-root $D > $P.distances.log 2>&1

    echo "# [$(date '+%F %T')] summary + stats $YT $MODE"
    python summarize_annotation_vs_log_distances.py --input-dir $L --distance-dir $D --thresh 98 --mapper both \
        --out $R/anno_vs_a2m.tsv --out-multmap $R/anno_vs_a2m_multmap.tsv > $P.summary.log 2>&1
    python stats_tsv_report.py --tsv $R/anno_vs_a2m.tsv --thresh 98 --mapper both > $P.stats.log 2>&1
    awk -F'\t' -v r="$YT $MODE" 'NR==2{printf "# RESULT %s n=%s exact_start=%.2f exact_end=%.2f\n", r, $3, $5, $17}' \
        $R/stats_report_combo_thresh98_mapperboth.tsv
  done
done
echo "# end: $(date)"
