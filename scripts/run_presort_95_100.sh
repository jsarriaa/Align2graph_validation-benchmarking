#!/bin/bash
# k-mer presorting (mem, kmer) at 95% and 100% identity, --add_ranges both, gmap_geno and mmap_pro:
# 8 runs that extend the final grid (which has them only at 98%). Same code, inputs and downstream
# scripts as the grid (run_final_one.sh), results appended to final_results/final_grid_summary.tsv.
# Waits until the final grid (run_final_grid.sh) has ended, then runs 3 configurations at a time with
# 14 align2graph processes each (42 cores), leaving the rest of the server free.
#
# Run from align2graph_validation/:
#   nohup bash run_presort_95_100.sh > final_results/logs/run_presort_95_100.log 2>&1 &
#
# Output: as run_final_grid.sh, plus
#   final_results/logs/grid_runs_presort_95_100.txt   run list
#   final_results/logs/health_presort_95_100.log      health check every 30 min

set -u
cd "$(dirname "$(readlink -f "$0")")"
ulimit -c 0
OUT=final_results
PARALLEL_RUNS=3       # runs at the same time
JOBS_EACH=14          # align2graph processes per run: 3 x 14 = 42
A2G=/scratch/PHG_barleymap/barleygraph/align2graph_kmerprofile.py
Y=/scratch/PHG_barleymap
PRO=$Y/Pan20_proali_esplandian.yaml
GGENO=$Y/Pan20_gmap_genoali_esplandian.yaml
RUNS=$OUT/logs/grid_runs_presort_95_100.txt
HEALTH=$OUT/logs/health_presort_95_100.log

# wait for the final grid to end
echo "# [$(date '+%F %T')] queued, waiting for run_final_grid.sh to end"
while [ -e $OUT/logs/.grid_running ] || pgrep -f "^bash run_final_grid.sh" > /dev/null; do
    sleep 300
done

DONE_FLAG=$OUT/logs/.presort_95_100_running
touch $DONE_FLAG
echo "# start: $(date)"
echo "# host: $(hostname)  cores: $(nproc)  parallel runs: $PARALLEL_RUNS x $JOBS_EACH jobs, batch size 50"
echo "# align2graph_kmerprofile.py md5: $(md5sum $A2G | cut -d' ' -f1)"
echo "# run_a2g_kmer_batched.py md5: $(md5sum run_a2g_kmer_batched.py | cut -d' ' -f1)"
echo "# run_final_one.sh md5: $(md5sum run_final_one.sh | cut -d' ' -f1)"

# 100% first (slower), then 95%
{
  for I in 100 95; do
    for G in $GGENO $PRO; do
      for M in mem kmer; do echo "$G $I both $M"; done
    done
  done
} > $RUNS
echo "# runs: $(wc -l < $RUNS)"

# health check every 30 min until these runs end
(
  while [ -e $DONE_FLAG ]; do
    {
      echo "== $(date '+%F %T')  load: $(cut -d' ' -f1-3 /proc/loadavg)  align2graph procs: $(pgrep -fc align2graph_kmerprofile.py)  mem avail: $(free -g | awk '/^Mem/{print $7}') GB  /scratch free: $(df -h /scratch | awk 'NR==2{print $4}')"
      while read -r G I R M; do
        f=$OUT/logs/$(basename $G .yaml).$I.$R.$M.a2g.log
        [ -e "$f" ] || { echo "   $(basename $G .yaml).$I.$R.$M: queued"; continue; }
        echo "   $(basename $G .yaml).$I.$R.$M: $(grep -c 'done:' $f)/686 batches, failed $(grep -c 'rc=[1-9-]' $f), tracebacks $(grep -c Traceback $f)$(grep -q finished $f && echo ', FINISHED')"
      done < $RUNS
    } >> $HEALTH
    sleep 1800
  done
) &


xargs -P $PARALLEL_RUNS -L 1 bash -c 'bash run_final_one.sh "$0" "$1" "$2" "$3" '$JOBS_EACH < $RUNS

rm -f $DONE_FLAG
echo "# end: $(date)"
awk -F'\t' '($2==95 || $2==100) && $3=="both" && ($4=="mem" || $4=="kmer")' $OUT/final_grid_summary.tsv
