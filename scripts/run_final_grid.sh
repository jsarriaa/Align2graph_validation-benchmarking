#!/bin/bash
# Final pangene validation grid of align2graph_kmerprofile.py (padding fix + empty-range fix), for the paper.
#   - 4 graphs (mmap_pro, mmap_geno, gmap_pro, gmap_geno) x minident {95, 98, 100}, add_ranges both, no presorting
#   - gmap_geno and mmap_pro also with add_ranges gmap and minimap only, minident {95, 98, 100}, no presorting
#   - gmap_geno and mmap_pro at 98 both with --kmer-presorting (mem and kmer), already run on 2026-12-03/06
# Runs already finished (full_98_both_* moved here from logs_full) are only re-summarized, not recomputed.
# Same input list (pangenes/filtered_18of20_cdna.txt, 34,292 pangenes), batch size 50, mincover 95 and
# downstream scripts (run_process_distances_supernew.sh, summarize_annotation_vs_log_distances.py,
# stats_tsv_report.py) for every run.
#
# Run from align2graph_validation/:
#   nohup bash run_final_grid.sh > final_results/logs/run_final_grid.log 2>&1 &
#
# Output:
#   final_results/pangenes/by_yaml/<yaml>/full_<ident>_<ranges>_<mode>/   align2graph logs + batches.tsv
#   final_results/distances/by_yaml/<yaml>/full_<ident>_<ranges>_<mode>/  .distance files + reports/
#   final_results/final_grid_summary.tsv                                   one row per run
#   final_results/logs/run_final_grid.log                                  progress, RESULT lines
#   final_results/logs/health.log                                          health check every 30 min

set -u
cd "$(dirname "$(readlink -f "$0")")"
ulimit -c 0
V=$PWD
OUT=final_results
PARALLEL_RUNS=5       # runs at the same time
JOBS_EACH=14          # align2graph processes per run: 5 x 14 = 70
ENV_BIN=/scratch/software-phgv2/miniconda3/envs/align2graph_env/bin
A2G=/scratch/PHG_barleymap/barleygraph/align2graph_kmerprofile.py
Y=/scratch/PHG_barleymap
PRO=$Y/Pan20_proali_esplandian.yaml
GENO=$Y/Pan20_genoali_esplandian.yaml
GPRO=$Y/Pan20_gmap_proali_esplandian.yaml
GGENO=$Y/Pan20_gmap_genoali_esplandian.yaml
mkdir -p $OUT/logs
DONE_FLAG=$OUT/logs/.grid_running
touch $DONE_FLAG

echo "# start: $(date)"
echo "# host: $(hostname)  cores: $(nproc)  parallel runs: $PARALLEL_RUNS x $JOBS_EACH jobs, batch size 50"
echo "# align2graph_kmerprofile.py md5: $(md5sum $A2G | cut -d' ' -f1)"
echo "# run_a2g_kmer_batched.py md5: $(md5sum run_a2g_kmer_batched.py | cut -d' ' -f1)"
echo "# run_final_one.sh md5: $(md5sum run_final_one.sh | cut -d' ' -f1)"
echo "# python: $($ENV_BIN/python --version 2>&1)  gmap: $($ENV_BIN/gmap --version 2>&1 | head -1)"
echo "# minimap2: $($ENV_BIN/minimap2 --version 2>&1)  agc: $($ENV_BIN/agc 2>&1 | grep -m1 -i version)"
echo "# input files: $(wc -l < pangenes/filtered_18of20_cdna.txt)"

[ -s $OUT/final_grid_summary.tsv ] || printf "graph\tminident\tadd_ranges\tpresorting\tn\texact_start\texact_end\tstart_le_1kb\tend_le_1kb\tfiles_used\tfiles_multimap\tcpu_hours\ts_per_file\tfailed_batches\tyaml\n" > $OUT/final_grid_summary.tsv

# health check every 30 min until the grid ends
(
  while [ -e $DONE_FLAG ]; do
    {
      echo "== $(date '+%F %T')  load: $(cut -d' ' -f1-3 /proc/loadavg)  align2graph procs: $(pgrep -fc align2graph_kmerprofile.py)  mem avail: $(free -g | awk '/^Mem/{print $7}') GB  /scratch free: $(df -h /scratch | awk 'NR==2{print $4}')"
      for f in $OUT/logs/*.*.*.*.a2g.log; do
        [ -e "$f" ] || continue
        echo "   $(basename $f .a2g.log): $(grep -c 'done:' $f)/686 batches, failed $(grep -c 'rc=[1-9-]' $f), tracebacks $(grep -c Traceback $f)$(grep -q finished $f && echo ', FINISHED')"
      done
    } >> $OUT/logs/health.log
    sleep 1800
  done
) &

# heaviest first (100%, then 95%), the already finished 98 runs last
{
  for I in 100 95 98; do
    for G in $GGENO $PRO $GPRO $GENO; do echo "$G $I both none"; done
    for G in $GGENO $PRO; do echo "$G $I gmap none"; echo "$G $I minimap none"; done
  done
  for G in $GGENO $PRO; do echo "$G 98 both mem"; echo "$G 98 both kmer"; done
} > $OUT/logs/grid_runs.txt
echo "# runs: $(wc -l < $OUT/logs/grid_runs.txt)"

xargs -P $PARALLEL_RUNS -L 1 bash -c 'bash run_final_one.sh "$0" "$1" "$2" "$3" '$JOBS_EACH < $OUT/logs/grid_runs.txt

rm -f $DONE_FLAG
echo "# end: $(date)"
cat $OUT/final_grid_summary.tsv
