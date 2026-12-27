#!/bin/bash
# 2 kb padding rerun: gmap_geno and mmap_pro at 98% and 100%, --add_ranges both, k-mer presorting mem.
# Same code, inputs and downstream scripts as the grid (run_final_one.sh -> run_pad2kb_one.sh), except
# align2graph_kmerprofile.py has MIN_PADDING_DEFAULT = 2000 (pilot copy, md5 315c4a27).
# Waits until the presorting runs (run_presort_95_100.sh) have ended, then runs 3 configurations at a
# time with 14 align2graph processes each (42 cores).
#
# Run from align2graph_validation/:
#   setsid nohup bash run_pad2kb_rerun.sh > final_results/logs/run_pad2kb_rerun.log 2>&1 &
#
# Output: final_results/pangenes/by_yaml/<yaml>/full_<ident>_both_mem_pad2kb/, reports under
# final_results/distances/by_yaml/..., one line per run in final_results/pad2kb_summary.tsv
#   final_results/logs/grid_runs_pad2kb.txt   run list
#   final_results/logs/health_pad2kb.log      health check every 30 min

set -u
cd "$(dirname "$(readlink -f "$0")")"
ulimit -c 0
OUT=final_results
PARALLEL_RUNS=3       # runs at the same time
JOBS_EACH=14          # align2graph processes per run: 3 x 14 = 42
A2G=$PWD/pilot_pad2kb/a2g/align2graph_kmerprofile_pad2kb.py
Y=/scratch/PHG_barleymap
PRO=$Y/Pan20_proali_esplandian.yaml
GGENO=$Y/Pan20_gmap_genoali_esplandian.yaml
RUNS=$OUT/logs/grid_runs_pad2kb.txt
HEALTH=$OUT/logs/health_pad2kb.log

# wait for the presorting runs to end
echo "# [$(date '+%F %T')] queued, waiting for run_presort_95_100.sh to end"
while [ -e $OUT/logs/.presort_95_100_running ] || pgrep -f "^bash run_presort_95_100.sh" > /dev/null; do
    sleep 300
done

DONE_FLAG=$OUT/logs/.pad2kb_running
touch $DONE_FLAG
echo "# start: $(date)"
echo "# host: $(hostname)  cores: $(nproc)  parallel runs: $PARALLEL_RUNS x $JOBS_EACH jobs, batch size 50"
echo "# align2graph_kmerprofile_pad2kb.py md5: $(md5sum $A2G | cut -d' ' -f1)"
echo "# run_a2g_kmer_batched.py md5: $(md5sum run_a2g_kmer_batched.py | cut -d' ' -f1)"
echo "# run_pad2kb_one.sh md5: $(md5sum run_pad2kb_one.sh | cut -d' ' -f1)"

# 98% first, then 100%
{
  for I in 98 100; do
    for G in $GGENO $PRO; do echo "$G $I both mem"; done
  done
} > $RUNS
echo "# runs: $(wc -l < $RUNS)"

# health check every 30 min until these runs end
(
  while [ -e $DONE_FLAG ]; do
    {
      echo "== $(date '+%F %T')  load: $(cut -d' ' -f1-3 /proc/loadavg)  align2graph procs: $(pgrep -fc align2graph_kmerprofile)  mem avail: $(free -g | awk '/^Mem/{print $7}') GB  /scratch free: $(df -h /scratch | awk 'NR==2{print $4}')"
      while read -r G I R M; do
        f=$OUT/logs/$(basename $G .yaml).$I.$R.$M.pad2kb.a2g.log
        [ -e "$f" ] || { echo "   $(basename $G .yaml).$I.$R.$M.pad2kb: queued"; continue; }
        echo "   $(basename $G .yaml).$I.$R.$M.pad2kb: $(grep -c 'done:' $f)/686 batches, failed $(grep -c 'rc=[1-9-]' $f), tracebacks $(grep -c Traceback $f)$(grep -q finished $f && echo ', FINISHED')"
      done < $RUNS
    } >> $HEALTH
    sleep 1800
  done
) &

xargs -P $PARALLEL_RUNS -L 1 bash -c 'bash run_pad2kb_one.sh "$0" "$1" "$2" "$3" '$JOBS_EACH < $RUNS

rm -f $DONE_FLAG
echo "# end: $(date)"
cat $OUT/pad2kb_summary.tsv
