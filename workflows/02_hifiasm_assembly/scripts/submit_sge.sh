#!/bin/bash

set -euo pipefail

if [[ $# -lt 1 ]]; then
  echo "Usage: $0 SAMPLES.tsv [SAMPLE_ID ...]" >&2
  exit 2
fi

MANIFEST=$1
shift
[[ -r "$MANIFEST" ]] || {
  echo "ERROR: manifest is not readable: $MANIFEST" >&2
  exit 1
}
command -v qsub >/dev/null 2>&1 || {
  echo "ERROR: qsub is not available" >&2
  exit 1
}

MANIFEST_DIR=$(cd -- "$(dirname -- "$MANIFEST")" && pwd)
MANIFEST=$MANIFEST_DIR/$(basename -- "$MANIFEST")
SCRIPT_DIR=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
export REPRO_ROOT=${REPRO_ROOT:-$(cd -- "$SCRIPT_DIR/.." && pwd)}
export RUN_ROOT=${RUN_ROOT:-$PWD/hifiasm-runs}
export THREADS=${THREADS:-150}
export HIFIASM_ACTIVATE=${HIFIASM_ACTIVATE:-}
export HIFIASM_ENV_NAME=${HIFIASM_ENV_NAME:-}
export HIFIASM_BIN=${HIFIASM_BIN:-hifiasm}
export EXPECTED_HIFIASM_VERSION=${EXPECTED_HIFIASM_VERSION:-0.25.0-r726}
export ALLOW_VERSION_MISMATCH=${ALLOW_VERSION_MISMATCH:-0}

[[ "$THREADS" =~ ^[1-9][0-9]*$ ]] || {
  echo "ERROR: THREADS must be a positive integer" >&2
  exit 1
}

SGE_PE=${SGE_PE:-smp}
LOG_DIR=${LOG_DIR:-$RUN_ROOT/qsub-logs}
mkdir -p "$LOG_DIR"

if [[ $# -eq 0 ]]; then
  mapfile -t SAMPLES < <(awk -F '\t' 'NR > 1 && $1 !~ /^#/ && NF { print $1 }' "$MANIFEST")
else
  SAMPLES=("$@")
fi

[[ ${#SAMPLES[@]} -gt 0 ]] || {
  echo "ERROR: no samples found in manifest" >&2
  exit 1
}

for sample in "${SAMPLES[@]}"; do
  count=$(awk -F '\t' -v sample="$sample" '
    NR > 1 && $1 !~ /^#/ && $1 == sample { count++ }
    END { print count + 0 }
  ' "$MANIFEST")
  if [[ "$count" -ne 1 ]]; then
    echo "ERROR: expected exactly one manifest row for $sample; found $count" >&2
    exit 1
  fi

  job_name=$(printf 'ha_%s' "$sample" | tr -c '[:alnum:]_' '_' | cut -c1-100)
  qsub_args=(
    -terse
    -N "$job_name"
    -pe "$SGE_PE" "$THREADS"
    -o "$LOG_DIR"
    -e "$LOG_DIR"
    -V
  )
  if [[ -n "${SGE_RESOURCE:-}" ]]; then
    qsub_args+=(-l "$SGE_RESOURCE")
  fi

  job_id=$(qsub "${qsub_args[@]}" "$SCRIPT_DIR/sge_job.sh" "$MANIFEST" "$sample")
  printf '%s\t%s\n' "$job_id" "$sample"
done
