#!/usr/bin/env bash
set -euo pipefail

BASE_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

LIST_IN="$BASE_DIR/pangenes/filtered_18of20_fastas.txt"
LIST_CDNA="$BASE_DIR/pangenes/filtered_18of20_cdna.txt"
OUT_ROOT="$BASE_DIR/pangenes"
A2G_SCRIPT="/scratch/PHG_scripts/barleygraph/align2graph.py"
GRAPH_YAML="/scratch/PHG_barleymap/Pan20_esplandian.yaml"
CONDA_ENV="align2graph_env"
RUN_TAG=""

MINCOVER="95"
MINIDENTS=(95 98 100)
TOOLS=(gmap minimap both)
CORES_PER_JOB=1
CORE_PERCENT=70

usage() {
  cat <<EOF
Usage: $(basename "$0") [options]

Runs align2graph for 9 combinations:
  minident in {95,98,100} x add_ranges in {gmap,minimap,both}

Options:
  --list FILE            Input list with >=18/20 filtered FASTAs
                         (default: $LIST_IN)
  --cdna-list FILE       Output .cdna-only list
                         (default: $LIST_CDNA)
  --out-root DIR         Output root directory
                         (default: $OUT_ROOT)
  --script PATH          align2graph.py path
                         (default: $A2G_SCRIPT)
  --graph-yaml PATH      Graph YAML path
                         (default: $GRAPH_YAML)
  --yaml PATH            Alias for --graph-yaml
  --conda-env NAME       Conda env used to run align2graph
                         (default: $CONDA_ENV)
  --run-tag NAME         Optional run tag for output folder naming.
                         Default: current timestamp (YYYYmmdd_HHMMSS)
  --add-ranges LIST      Comma-separated range aligner modes to run.
                         Allowed: gmap,minimap,both
                         (default: gmap,minimap,both)
  --minidents LIST       Comma-separated minident values to run (e.g. 98)
                         (default: 95,98,100)
  --mincover FLOAT       mincover value (default: $MINCOVER)
  --cores-per-job INT    Passed to --cor in align2graph (default: $CORES_PER_JOB)
  --core-percent INT     Percent of total machine cores to use globally (default: $CORE_PERCENT)
  --dry-run              Only build lists/task table and print run plan
  -h, --help             Show this help

Notes:
  - Uses a global parallel queue with xargs.
  - Max parallel jobs is computed as:
      floor(total_cores * core_percent/100 / cores_per_job)
EOF
}

DRY_RUN=0
while [[ $# -gt 0 ]]; do
  case "$1" in
    --list)
      LIST_IN="$2"; shift 2 ;;
    --cdna-list)
      LIST_CDNA="$2"; shift 2 ;;
    --out-root)
      OUT_ROOT="$2"; shift 2 ;;
    --script)
      A2G_SCRIPT="$2"; shift 2 ;;
    --graph-yaml)
      GRAPH_YAML="$2"; shift 2 ;;
    --yaml)
      GRAPH_YAML="$2"; shift 2 ;;
    --conda-env)
      CONDA_ENV="$2"; shift 2 ;;
    --run-tag)
      RUN_TAG="$2"; shift 2 ;;
    --add-ranges)
      IFS=',' read -r -a TOOLS <<< "$2"; shift 2 ;;
    --minidents)
      IFS=',' read -r -a MINIDENTS <<< "$2"; shift 2 ;;
    --mincover)
      MINCOVER="$2"; shift 2 ;;
    --cores-per-job)
      CORES_PER_JOB="$2"; shift 2 ;;
    --core-percent)
      CORE_PERCENT="$2"; shift 2 ;;
    --dry-run)
      DRY_RUN=1; shift ;;
    -h|--help)
      usage; exit 0 ;;
    *)
      echo "ERROR: Unknown option: $1" >&2
      usage
      exit 1 ;;
  esac
done

if [[ ! -f "$LIST_IN" ]]; then
  echo "ERROR: Input list not found: $LIST_IN" >&2
  exit 1
fi
if [[ ! -f "$A2G_SCRIPT" ]]; then
  echo "ERROR: align2graph script not found: $A2G_SCRIPT" >&2
  exit 1
fi
if [[ ! -f "$GRAPH_YAML" ]]; then
  echo "ERROR: graph YAML not found: $GRAPH_YAML" >&2
  exit 1
fi
if [[ -z "$CONDA_ENV" ]]; then
  echo "ERROR: --conda-env cannot be empty" >&2
  exit 1
fi
if ! command -v conda >/dev/null 2>&1; then
  echo "ERROR: conda not found in PATH. Activate your conda setup first." >&2
  exit 1
fi
if ! conda run -n "$CONDA_ENV" python3 -c "import sys" >/dev/null 2>&1; then
  echo "ERROR: Conda env '$CONDA_ENV' is not available or not runnable." >&2
  exit 1
fi
if ! [[ "$CORES_PER_JOB" =~ ^[0-9]+$ ]] || [[ "$CORES_PER_JOB" -lt 1 ]]; then
  echo "ERROR: --cores-per-job must be an integer >= 1" >&2
  exit 1
fi
if ! [[ "$CORE_PERCENT" =~ ^[0-9]+$ ]] || [[ "$CORE_PERCENT" -lt 1 ]] || [[ "$CORE_PERCENT" -gt 100 ]]; then
  echo "ERROR: --core-percent must be an integer between 1 and 100" >&2
  exit 1
fi

if [[ -z "$RUN_TAG" ]]; then
  RUN_TAG="$(date +%Y%m%d_%H%M%S)"
fi

YAML_BASE="$(basename "$GRAPH_YAML")"
YAML_TAG="${YAML_BASE%.*}"
YAML_TAG="${YAML_TAG//[^[:alnum:]_.-]/_}"
RUN_ROOT="$OUT_ROOT/by_yaml/$YAML_TAG/$RUN_TAG"

VALID_TOOLS=(gmap minimap both)
for tool in "${TOOLS[@]}"; do
  if [[ -z "$tool" ]]; then
    continue
  fi
  is_valid=0
  for valid_tool in "${VALID_TOOLS[@]}"; do
    if [[ "$tool" == "$valid_tool" ]]; then
      is_valid=1
      break
    fi
  done
  if [[ "$is_valid" -ne 1 ]]; then
    echo "ERROR: Invalid --add-ranges mode: $tool (allowed: gmap,minimap,both)" >&2
    exit 1
  fi
done

# Deduplicate tools while preserving order
UNIQ_TOOLS=()
for tool in "${TOOLS[@]}"; do
  [[ -z "$tool" ]] && continue
  seen=0
  for t in "${UNIQ_TOOLS[@]}"; do
    if [[ "$t" == "$tool" ]]; then
      seen=1
      break
    fi
  done
  if [[ "$seen" -eq 0 ]]; then
    UNIQ_TOOLS+=("$tool")
  fi
done
TOOLS=("${UNIQ_TOOLS[@]}")
if [[ "${#TOOLS[@]}" -eq 0 ]]; then
  echo "ERROR: No valid --add-ranges modes selected" >&2
  exit 1
fi

# Validate MINIDENTS values (must be integers)
for ident in "${MINIDENTS[@]}"; do
  if [[ -z "$ident" ]]; then
    continue
  fi
  if ! [[ "$ident" =~ ^[0-9]+$ ]]; then
    echo "ERROR: Invalid minident value: $ident (must be integer)" >&2
    exit 1
  fi
done

mkdir -p "$(dirname "$LIST_CDNA")" "$RUN_ROOT"

TOTAL_CORES=""
if command -v nproc >/dev/null 2>&1; then
  TOTAL_CORES="$(nproc)"
elif command -v getconf >/dev/null 2>&1; then
  TOTAL_CORES="$(getconf _NPROCESSORS_ONLN)"
fi

if [[ -z "$TOTAL_CORES" ]] || ! [[ "$TOTAL_CORES" =~ ^[0-9]+$ ]] || [[ "$TOTAL_CORES" -lt 1 ]]; then
  echo "ERROR: Could not detect total CPU cores." >&2
  exit 1
fi

CORE_BUDGET=$(( TOTAL_CORES * CORE_PERCENT / 100 ))
if [[ "$CORE_BUDGET" -lt 1 ]]; then
  CORE_BUDGET=1
fi
MAX_JOBS=$(( CORE_BUDGET / CORES_PER_JOB ))
if [[ "$MAX_JOBS" -lt 1 ]]; then
  MAX_JOBS=1
fi

echo "[1/4] Building .cdna list from: $LIST_IN"
grep -E '\.cdna\.fna$' "$LIST_IN" | awk 'NF' | sort -u > "$LIST_CDNA"
CDNA_COUNT="$(wc -l < "$LIST_CDNA")"
echo "      .cdna entries: $CDNA_COUNT"
if [[ "$CDNA_COUNT" -eq 0 ]]; then
  echo "ERROR: No .cdna.fna entries found after filtering." >&2
  exit 1
fi

echo "[2/4] Preparing output folders"
for ident in "${MINIDENTS[@]}"; do
  for tool in "${TOOLS[@]}"; do
    mkdir -p "$RUN_ROOT/$ident/$tool/logs"
  done
done

TASKS_FILE="$RUN_ROOT/tasks_9combos.tsv"
FAILED_FILE="$RUN_ROOT/failed_tasks_9combos.tsv"
: > "$TASKS_FILE"
: > "$FAILED_FILE"

echo "[3/4] Building task table"
while IFS= read -r fasta; do
  for ident in "${MINIDENTS[@]}"; do
    for tool in "${TOOLS[@]}"; do
      printf '%s\t%s\t%s\n' "$fasta" "$ident" "$tool" >> "$TASKS_FILE"
    done
  done
done < "$LIST_CDNA"

TOTAL_TASKS="$(wc -l < "$TASKS_FILE")"
echo "      total tasks: $TOTAL_TASKS"
echo "      total cores: $TOTAL_CORES"
echo "      core budget (${CORE_PERCENT}%): $CORE_BUDGET"
echo "      cores per job: $CORES_PER_JOB"
echo "      max parallel jobs: $MAX_JOBS"
echo "      add_ranges modes: ${TOOLS[*]}"
echo "      conda env: $CONDA_ENV"
echo "      yaml tag: $YAML_TAG"
echo "      run tag : $RUN_TAG"
echo "      output root: $RUN_ROOT"

if [[ "$DRY_RUN" -eq 1 ]]; then
  echo "[DRY-RUN] No align2graph jobs launched."
  exit 0
fi

echo "[4/4] Running tasks with global parallelism = $MAX_JOBS"
export RUN_ROOT A2G_SCRIPT GRAPH_YAML MINCOVER CORES_PER_JOB FAILED_FILE CONDA_ENV

cat "$TASKS_FILE" | xargs -d '\n' -P "$MAX_JOBS" -I{} bash -c '
  IFS=$'"'"'\t'"'"' read -r fasta ident tool <<< "$1"
  base=$(basename "$fasta")
  outdir="$RUN_ROOT/$ident/$tool"
  logfile="$outdir/logs/${base}.log"

  conda run --no-capture-output -n "$CONDA_ENV" python3 "$A2G_SCRIPT" "$fasta" \
    --graph_yaml "$GRAPH_YAML" \
    --minident "$ident" \
    --mincover "$MINCOVER" \
    --cor "$CORES_PER_JOB" \
    --add_ranges "$tool" \
    > "$logfile" 2>&1

  rc=$?
  if [[ $rc -ne 0 ]]; then
    printf "%s\t%s\t%s\t%s\n" "$fasta" "$ident" "$tool" "$rc" >> "$FAILED_FILE"
  fi
  exit $rc
' _ "{}" || true

FAILED_COUNT="$(wc -l < "$FAILED_FILE")"
SUCCESS_COUNT=$(( TOTAL_TASKS - FAILED_COUNT ))

echo "Done."
echo "  Success: $SUCCESS_COUNT"
echo "  Failed : $FAILED_COUNT"
echo "  Failed list: $FAILED_FILE"
echo "  Task table : $TASKS_FILE"
