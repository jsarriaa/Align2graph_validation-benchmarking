#!/bin/bash
# Part 2 of the full pangene validation of align2graph_kmerprofile.py (minident 98, add_ranges both).
# Run 1 (Pan20_gmap_genoali_esplandian x mem) was started by run_full_kmer_presorting.sh on 2026-12-03 20:03.
# This script runs the other 5 combinations at the same time instead of one after another:
#   {Pan20_gmap_genoali_esplandian, Pan20_proali_esplandian} x {mem, kmer, none}, except geno x mem.
# Same list, batch size (50), thresholds, code and downstream scripts as run 1, so all 6 runs are comparable.
# Only the order in which batches start changes: longest first, using the batch times of run 1
# (logs_full/batch_order_from_gmap_geno_mem.tsv), so slow batches do not pile up at the end.
#
# Before launching, stop only the bash driver of run 1 (not its python children), so its
# last batch keeps running and its logs are written:
#   kill <pid of "bash run_full_kmer_presorting.sh">
# Then, from align2graph_validation/:
#   nohup bash run_full_kmer_presorting_part2.sh <pid of run 1 run_a2g_kmer_batched.py> \
#       > logs_full/run_full_kmer_presorting_part2.log 2>&1 &
# The script waits for that pid to exit and then runs distances/summary/stats for run 1 too.
# Rerunning resumes: finished batches and existing .distance files are skipped.

set -u
cd "$(dirname "$(readlink -f "$0")")"
V=$PWD
ENV_BIN=/scratch/software-phgv2/miniconda3/envs/align2graph_env/bin
export PATH=$ENV_BIN:$PATH
A2G=/scratch/PHG_barleymap/barleygraph/align2graph_kmerprofile.py
LIST=$V/pangenes/filtered_18of20_cdna.txt
ORDER=$V/logs_full/batch_order_from_gmap_geno_mem.tsv
JOBS_EACH=14          # 5 runs x 14 = 70 parallel align2graph processes
BATCH=50
TAG=full_98_both
GENO=/scratch/PHG_barleymap/Pan20_gmap_genoali_esplandian.yaml
PRO=/scratch/PHG_barleymap/Pan20_proali_esplandian.yaml
RUN1_PID=${1:-}
mkdir -p logs_full

echo "# start: $(date)"
echo "# host: $(hostname)  cores: $(nproc)  jobs per run: $JOBS_EACH  batch size: $BATCH"
echo "# align2graph_kmerprofile.py md5: $(md5sum $A2G | cut -d' ' -f1)"
echo "# run_a2g_kmer_batched.py md5: $(md5sum run_a2g_kmer_batched.py | cut -d' ' -f1)"
echo "# python: $($ENV_BIN/python --version 2>&1)  gmap: $($ENV_BIN/gmap --version 2>&1 | head -1)"
echo "# ropebwt3: $($ENV_BIN/ropebwt3 version 2>&1 | head -1)  minimap2: $($ENV_BIN/minimap2 --version 2>&1)"
echo "# input files: $(wc -l < $LIST)  run 1 wrapper pid: ${RUN1_PID:-none}"

post() {   # distances, summary and stats of one run
  local YT=$1 MODE=$2
  local L=pangenes/by_yaml/$YT/${TAG}_$MODE/98/both/logs
  local D=distances/by_yaml/$YT/${TAG}_$MODE/98/both
  local R=distances/by_yaml/$YT/${TAG}_$MODE/reports
  local P=logs_full/$YT.$MODE
  mkdir -p $D $R
  echo "# [$(date '+%F %T')] distances $YT $MODE"
  bash run_process_distances_supernew.sh --input-root $L --output-root $D > $P.distances.log 2>&1
  echo "# [$(date '+%F %T')] summary + stats $YT $MODE"
  python summarize_annotation_vs_log_distances.py --input-dir $L --distance-dir $D --thresh 98 --mapper both \
      --out $R/anno_vs_a2m.tsv --out-multmap $R/anno_vs_a2m_multmap.tsv > $P.summary.log 2>&1
  python stats_tsv_report.py --tsv $R/anno_vs_a2m.tsv --thresh 98 --mapper both > $P.stats.log 2>&1
  awk -F'\t' -v r="$YT $MODE" 'NR==2{printf "# RESULT %s n=%s exact_start=%.2f exact_end=%.2f\n", r, $3, $5, $17}' \
      $R/stats_report_combo_thresh98_mapperboth.tsv
}

run() {    # align2graph + post for one run
  local Y=$1 MODE=$2
  local YT=$(basename $Y .yaml)
  echo "# [$(date '+%F %T')] align2graph $YT $MODE"
  python run_a2g_kmer_batched.py --list $LIST --yaml $Y --kmer_mode $MODE \
      --minident 98 --mincover 95 --add_ranges both --batch_size $BATCH --jobs $JOBS_EACH \
      --order_by $ORDER --env_bin $ENV_BIN --run_tag ${TAG}_$MODE > logs_full/$YT.$MODE.a2g.log 2>&1
  echo "# [$(date '+%F %T')] $YT $MODE: $(tail -1 logs_full/$YT.$MODE.a2g.log)"
  post $YT $MODE
}

# run 1: wait for its wrapper to finish the last batch, then post-process
(
  if [ -n "$RUN1_PID" ]; then while kill -0 $RUN1_PID 2>/dev/null; do sleep 300; done; fi
  echo "# [$(date '+%F %T')] Pan20_gmap_genoali_esplandian mem: $(tail -1 logs_full/Pan20_gmap_genoali_esplandian.mem.a2g.log)"
  post Pan20_gmap_genoali_esplandian mem
) &

run $PRO mem &
run $GENO kmer &
run $PRO kmer &
run $GENO none &
run $PRO none &
wait
echo "# end: $(date)"
