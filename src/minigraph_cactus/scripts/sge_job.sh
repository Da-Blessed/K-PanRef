#!/bin/bash
#$ -S /bin/bash
#$ -V
#$ -cwd

set -euo pipefail

: "${GRAPH:?GRAPH was not exported by submit_sge.sh}"
: "${REPRO_ROOT:?REPRO_ROOT was not exported by submit_sge.sh}"

exec "$REPRO_ROOT/scripts/run_graph.sh" "$GRAPH"
