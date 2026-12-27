#!/bin/bash
# One run of the 2 kb padding rerun (copy of run_final_one.sh; only changes: --a2g_script with MIN_PADDING_DEFAULT=2000,
# run tag suffix _pad2kb, summary to final_results/pad2kb_summary.tsv). Original header:
# One run of the final pangene validation grid: align2graph_kmerprofile.py (batched) -> distances -> summary -> stats.
# Usage: bash run_final_one.sh <graph.yaml> <minident> <add_ranges: both|gmap|minimap> <kmer_mode: none|mem|kmer> <jobs>
# Called by run_final_grid.sh. Resumes: finished batches and existing .distance files are skipped.

set -u
cd "$(dirname "$(readlink -f "$0")")"
ulimit -c 0
Y=$1; IDENT=$2; RANGES=$3; MODE=$4; JOBS=$5
ENV_BIN=/scratch/software-phgv2/miniconda3/envs/align2graph_env/bin
export PATH=$ENV_BIN:$PATH
OUT=final_results
LIST=$PWD/pangenes/filtered_18of20_cdna.txt
ORDER=$PWD/$OUT/logs/batch_order_from_gmap_geno_mem.tsv
YT=$(basename $Y .yaml)
case $YT in
  Pan20_proali_esplandian)       G=mmap_pro ;;
  Pan20_genoali_esplandian)      G=mmap_geno ;;
  Pan20_gmap_proali_esplandian)  G=gmap_pro ;;
  Pan20_gmap_genoali_esplandian) G=gmap_geno ;;
  *) G=$YT ;;
esac
TAG=full_${IDENT}_${RANGES}_${MODE}_pad2kb
A2G=$PWD/pilot_pad2kb/a2g/align2graph_kmerprofile_pad2kb.py
L=$OUT/pangenes/by_yaml/$YT/$TAG/$IDENT/$RANGES/logs
D=$OUT/distances/by_yaml/$YT/$TAG/$IDENT/$RANGES
R=$OUT/distances/by_yaml/$YT/$TAG/reports
P=$OUT/logs/$YT.$IDENT.$RANGES.$MODE.pad2kb
mkdir -p $D $R

echo "# [$(date '+%F %T')] start $G $IDENT $RANGES $MODE pad2kb (a2g md5 $(md5sum $A2G | cut -c1-8))"
python run_a2g_kmer_batched.py --list $LIST --yaml $Y --kmer_mode $MODE --a2g_script $A2G \
    --minident $IDENT --mincover 95 --add_ranges $RANGES --batch_size 50 --jobs $JOBS \
    --order_by $ORDER --env_bin $ENV_BIN --out_root $PWD/$OUT/pangenes/by_yaml --run_tag $TAG > $P.a2g.log 2>&1
echo "# [$(date '+%F %T')] align2graph $G $IDENT $RANGES $MODE: $(tail -1 $P.a2g.log)"

bash run_process_distances_supernew.sh --input-root $L --output-root $D > $P.distances.log 2>&1
python summarize_annotation_vs_log_distances.py --input-dir $L --distance-dir $D --thresh $IDENT --mapper $RANGES \
    --out $R/anno_vs_a2m.tsv --out-multmap $R/anno_vs_a2m_multmap.tsv > $P.summary.log 2>&1
python stats_tsv_report.py --tsv $R/anno_vs_a2m.tsv --thresh $IDENT --mapper $RANGES > $P.stats.log 2>&1

S=$R/stats_report_combo_thresh${IDENT}_mapper${RANGES}.tsv
if [ -s $S ]; then
  ok=$(awk -F'\t' -v t=$IDENT 'NR>1 && $1==t' $R/anno_vs_a2m.tsv | wc -l)
  mm=$(awk -F'\t' -v t=$IDENT 'NR>1 && $1==t' $R/anno_vs_a2m_multmap.tsv | wc -l)
  cpu=$(awk 'NR>1{s+=$4; f+=$2}END{printf "%.0f\t%.1f", s/3600, s/f}' $OUT/pangenes/by_yaml/$YT/$TAG/batches.tsv)
  fail=$(awk 'NR>1 && $5!=0' $OUT/pangenes/by_yaml/$YT/$TAG/batches.tsv | wc -l)
  line=$(awk -F'\t' 'NR==2{printf "%s\t%.2f\t%.2f\t%.2f\t%.2f", $3, $5, $17, $7, $19}' $S)
  printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n" $G $IDENT $RANGES $MODE "$line" $ok $mm "$cpu" $fail $YT >> $OUT/pad2kb_summary.tsv
  echo "# [$(date '+%F %T')] RESULT $G $IDENT $RANGES $MODE $(echo "$line" | awk -F'\t' '{printf "n=%s exact_start=%s exact_end=%s", $1, $2, $3}') failed_batches=$fail"
else
  echo "# [$(date '+%F %T')] ERROR $G $IDENT $RANGES $MODE: no stats report, see $P.*.log"
fi
