#!/bin/bash
# 2 kb padding, block A: gmap_geno and mmap_pro at 95%, --add_ranges both, presorting mem.
# Same code and per-run script as run_pad2kb_rerun.sh (98% and 100%). 2 runs x 21 jobs = 42 cores, to leave
# room for the Pan76-gmap_geno ropebwt3 index (44 threads). Resumes: finished batches are skipped.
# Run from align2graph_validation/:
#   setsid nohup bash run_pad2kb_95.sh > final_results/logs/run_pad2kb_95.log 2>&1 &
# Results: one line per run in final_results/pad2kb_summary.tsv
set -u
cd "$(dirname "$(readlink -f "$0")")"
ulimit -c 0
JOBS_EACH=21
Y=/scratch/PHG_barleymap
echo "# start: $(date)  host: $(hostname)  2 runs x $JOBS_EACH jobs, batch size 50"
echo "# md5: $(md5sum pilot_pad2kb/a2g/align2graph_kmerprofile_pad2kb.py run_a2g_kmer_batched.py run_pad2kb_one.sh | awk '{print $2"="$1}' | xargs)"
printf '%s\n' "$Y/Pan20_gmap_genoali_esplandian.yaml 95 both mem" "$Y/Pan20_proali_esplandian.yaml 95 both mem" \
  | xargs -P 2 -L 1 bash -c 'bash run_pad2kb_one.sh "$0" "$1" "$2" "$3" '$JOBS_EACH
echo "# end: $(date)"
