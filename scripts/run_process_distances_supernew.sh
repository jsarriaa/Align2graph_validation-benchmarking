#!/bin/bash

set -u

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
INPUT_ROOT="pangenes"
OUTPUT_ROOT="distances"
FORCE_OVERWRITE=0

usage() {
    cat <<EOF
Usage: $(basename "$0") [options]

Options:
  --input-root DIR   Directory with align2graph .log files
  --output-root DIR  Directory for .distance outputs
  --force            Recompute existing .distance outputs (default: skip existing)
  -h, --help         Show this help

Examples:
  $(basename "$0") --input-root /path/to/logs --output-root /path/to/output
  $(basename "$0") --input-root /path/to/logs --output-root /path/to/output --force
EOF
}

while [[ $# -gt 0 ]]; do
    case "$1" in
        --input-root)
            INPUT_ROOT="$2"; shift 2 ;;
        --output-root)
            OUTPUT_ROOT="$2"; shift 2 ;;
        --force)
            FORCE_OVERWRITE=1; shift ;;
        -h|--help)
            usage; exit 0 ;;
        *)
            echo "ERROR: Unknown option: $1" >&2
            usage
            exit 1 ;;
    esac
done

# Use 70% of available CPU threads
TOTAL_THREADS="$(nproc --all)"
MAX_JOBS=$(( TOTAL_THREADS * 70 / 100 ))
if (( MAX_JOBS < 1 )); then
    MAX_JOBS=1
fi

PROCESS_SCRIPT="${SCRIPT_DIR}/../ali2graph_ranges_process_distance_panbart.py"

cd "$SCRIPT_DIR"

export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1

if [[ ! -f "$PROCESS_SCRIPT" ]]; then
    echo "ERROR: process script not found: $PROCESS_SCRIPT" >&2
    exit 1
fi

echo "Starting distance extraction..."
echo "Total CPU threads: $TOTAL_THREADS | Parallel jobs (70%): $MAX_JOBS"
echo "Input dir : $INPUT_ROOT"
echo "Output dir: $OUTPUT_ROOT"
echo "Force overwrite existing outputs: $FORCE_OVERWRITE"

# Use input/output directories directly
IN_DIR="$INPUT_ROOT"
OUT_DIR="$OUTPUT_ROOT"

if [[ ! -d "$IN_DIR" ]]; then
    echo "ERROR: input directory not found: $IN_DIR" >&2
    exit 1
fi

# Create the output directory
mkdir -p "$OUT_DIR"

echo "Processing logs in $IN_DIR -> Saving to $OUT_DIR"

log_count="$(find "$IN_DIR" -maxdepth 1 -type f -name '*.log' | wc -l)"
if [[ "$log_count" -eq 0 ]]; then
    echo "ERROR: no .log files found in $IN_DIR" >&2
    exit 1
fi

export PROCESS_SCRIPT
export OUT_DIR
export FORCE_OVERWRITE

find "$IN_DIR" -maxdepth 1 -type f -name '*.log' -print0 |
    xargs -0 -P "$MAX_JOBS" -I{} bash -c '
        log_file="$1"
        base_name="$(basename "$log_file" .log)"
        safe_base_name="${base_name//\//_}"
        out_file="${OUT_DIR}/${safe_base_name}.distance"
        if [[ "${FORCE_OVERWRITE}" != "1" && -s "$out_file" ]]; then
            exit 0
        fi
        mkdir -p "$(dirname "$out_file")"
        python "$PROCESS_SCRIPT" "$log_file" --Pan20 --processes 1 > "$out_file"
    ' _ {}

echo "Successfully processed all logs in $IN_DIR"
