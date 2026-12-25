#!/bin/bash
#$ -S /bin/bash
#$ -V
#$ -cwd

set -euo pipefail

if [[ $# -ne 2 ]]; then
  echo "Usage: $0 SAMPLES.tsv SAMPLE_ID" >&2
  exit 2
fi

: "${REPRO_ROOT:?REPRO_ROOT was not exported by submit_sge.sh}"
exec "$REPRO_ROOT/scripts/run_sample.sh" "$1" "$2"
