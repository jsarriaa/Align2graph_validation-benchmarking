#!/bin/bash
# 2 kb padding, blocks B, E and D (18 runs, all --add_ranges both), after block A (run_pad2kb_95.sh):
#   B: gmap_geno, mmap_pro  98/100/95  no presorting     E: same graphs, presorting kmer
#   D: gmap_pro, mmap_geno  98/100/95  no presorting
# Same code and per-run script as blocks A and run_pad2kb_rerun.sh. Runs start in list order, 14 jobs each, as long
# as the total (block A's 21-job runs included) stays within 42 jobs while Pan76-gmap_geno/finish_gmap_geno.sh
# (index, 44 threads) is running, and within 70 jobs after it.
# Stops launching if a run ends with an error or failed batches, or if final_results/logs/STOP_BED exists.
# Runs already in pad2kb_summary.tsv are skipped; an interrupted run resumes at its finished batches.
# Run from align2graph_validation/:
#   setsid nohup bash run_pad2kb_BED.sh > final_results/logs/run_pad2kb_BED.log 2>&1 &
set -u
cd "$(dirname "$(readlink -f "$0")")"
ulimit -c 0
LOGS=final_results/logs; SUM=final_results/pad2kb_summary.tsv; STOP=$LOGS/STOP_BED
IDXLOCK=/scratch/PHG_barleymap/Pan76/Pan76-gmap_geno/finish_logs/finish.lock
Y=/scratch/PHG_barleymap; J=14
exec 7> $LOGS/run_pad2kb_BED.lock; flock -n 7 || { echo "already running"; exit 1; }
rm -f $STOP
log() { echo "# [$(date '+%F %T')] $*"; }
RUNS=()
for I in 98 100 95; do for G in gmap_genoali proali; do RUNS+=("$Y/Pan20_${G}_esplandian.yaml $I both none"); done; done   # B
for I in 98 100 95; do for G in gmap_genoali proali; do RUNS+=("$Y/Pan20_${G}_esplandian.yaml $I both kmer"); done; done   # E
for I in 98 100 95; do for G in gmap_proali genoali; do RUNS+=("$Y/Pan20_${G}_esplandian.yaml $I both none"); done; done   # D
for r in "${RUNS[@]}"; do [ -s "${r%% *}" ] || { log "ERROR: missing ${r%% *}"; exit 1; }; done

cap()  { if flock -n $IDXLOCK true; then echo 70; else echo 42; fi; }
used() { echo $(( $(jobs -rp | wc -l) * J + $(pgrep -fc '^bash run_pad2kb_one.sh .* 95 both mem 21$') * 21 )); }
one() {
  local yt; yt=$(basename $1 .yaml)
  bash run_pad2kb_one.sh "$1" "$2" "$3" "$4" $J 7>&-
  awk -F'\t' -v y=$yt -v i=$2 -v r=$3 -v m=$4 '$2==i && $3==r && $4==m && $NF==y && $(NF-1)==0{ok=1} END{exit !ok}' $SUM \
    || { log "PROBLEM in $yt $2 $3 $4: no result or failed batches. No more launches"; touch $STOP; }
}
log "queue: ${#RUNS[@]} runs"
for r in "${RUNS[@]}"; do
  set -- $r
  if awk -F'\t' -v y=$(basename $1 .yaml) -v i=$2 -v r=$3 -v m=$4 '$2==i && $3==r && $4==m && $NF==y{ok=1} END{exit !ok}' $SUM; then
    log "skip, already in summary: $r"; continue; fi
  until (( $(used) + J <= $(cap) )) || [ -e $STOP ]; do sleep 120; done
  [ -e $STOP ] && { log "STOP: no more launches"; break; }
  one "$@" &
  sleep 20
done
wait
[ -e $STOP ] && log "BED_STOPPED" || log "BED_FINISHED"
