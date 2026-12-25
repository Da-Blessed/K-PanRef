#!/bin/bash

set -euo pipefail

if [[ $# -eq 0 ]]; then
  echo "Usage: $0 GRAPH_NAME [GRAPH_NAME ...]" >&2
  echo "Available graphs:" >&2
  "$(dirname "$0")/make_seqfile.py" --list-graphs >&2
  exit 2
fi

SCRIPT_DIR=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
export REPRO_ROOT=${REPRO_ROOT:-$(cd -- "$SCRIPT_DIR/.." && pwd)}
: "${ASSEMBLY_ROOT:?Set ASSEMBLY_ROOT to the directory containing the FASTA hierarchy}"
export ASSEMBLY_ROOT
export RUN_ROOT=${RUN_ROOT:-$PWD/minigraph-cactus-runs}
export TOTAL_CORES=${TOTAL_CORES:-128}
export MG_CORES=${MG_CORES:-128}
export MAP_CORES=${MAP_CORES:-32}
export CONS_CORES=${CONS_CORES:-128}
export INDEX_CORES=${INDEX_CORES:-128}
export CACTUS_ACTIVATE=${CACTUS_ACTIVATE:-}

SGE_PE=${SGE_PE:-smp}
LOG_DIR=$RUN_ROOT/qsub-logs
mkdir -p "$LOG_DIR"

for graph in "$@"; do
  "$SCRIPT_DIR/make_seqfile.py" \
    --graph "$graph" \
    --assembly-root "$ASSEMBLY_ROOT" \
    --validate-only
  job_name=$(printf 'mc_%s' "$graph" | cut -c1-100)
  job_id=$(qsub -terse \
    -N "$job_name" \
    -pe "$SGE_PE" "$TOTAL_CORES" \
    -o "$LOG_DIR" \
    -e "$LOG_DIR" \
    -V \
    "$SCRIPT_DIR/sge_job.sh")
  printf '%s\t%s\n' "$job_id" "$graph"
done
