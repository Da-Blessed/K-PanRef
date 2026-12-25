#!/bin/bash

set -euo pipefail

if [[ $# -lt 2 || $# -gt 3 ]]; then
  echo "Usage: $0 GRAPH_NAME RESULT_DIR [--deep]" >&2
  exit 2
fi

GRAPH=$1
RESULT_DIR=$2
MODE=${3:-quick}

REQUIRED=(
  "$GRAPH.gfa.gz"
  "$GRAPH.full.gfa.gz"
  "$GRAPH.gbz"
  "$GRAPH.full.gbz"
  "$GRAPH.vcf.gz"
  "$GRAPH.vcf.gz.tbi"
  "$GRAPH.GRCh38.vcf.gz"
  "$GRAPH.GRCh38.vcf.gz.tbi"
  "$GRAPH.paf"
)

for relative in "${REQUIRED[@]}"; do
  path=$RESULT_DIR/$relative
  if [[ ! -s "$path" ]]; then
    echo "ERROR: missing or empty required output: $path" >&2
    exit 1
  fi
done

if [[ -e "$RESULT_DIR/succeeded.log" && ! -s "$RESULT_DIR/succeeded.log" ]]; then
  echo "ERROR: succeeded.log exists but is empty: $RESULT_DIR/succeeded.log" >&2
  exit 1
fi

if [[ "$MODE" == "--deep" ]]; then
  gzip -t "$RESULT_DIR/$GRAPH.gfa.gz"
  gzip -t "$RESULT_DIR/$GRAPH.full.gfa.gz"
  gzip -t "$RESULT_DIR/$GRAPH.vcf.gz"
  gzip -t "$RESULT_DIR/$GRAPH.GRCh38.vcf.gz"
elif [[ "$MODE" != "quick" ]]; then
  echo "ERROR: third argument must be --deep when supplied" >&2
  exit 2
fi

if command -v bcftools >/dev/null 2>&1; then
  bcftools index -n "$RESULT_DIR/$GRAPH.vcf.gz" >/dev/null
  bcftools index -n "$RESULT_DIR/$GRAPH.GRCh38.vcf.gz" >/dev/null
fi

echo "Verification passed for $GRAPH"
