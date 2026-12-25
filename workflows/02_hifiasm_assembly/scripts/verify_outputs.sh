#!/bin/bash

set -euo pipefail

if [[ $# -ne 2 ]]; then
  echo "Usage: $0 trio|hic|standard OUTPUT_PREFIX" >&2
  exit 2
fi

MODE=$1
OUTPUT_PREFIX=$2

case "$MODE" in
  trio) GFA_INFIX=dip ;;
  hic) GFA_INFIX=hic ;;
  standard) GFA_INFIX=bp ;;
  *)
    echo "ERROR: unsupported mode: $MODE" >&2
    exit 1
    ;;
esac

for haplotype in 1 2; do
  gfa=$OUTPUT_PREFIX.$GFA_INFIX.hap${haplotype}.p_ctg.gfa
  [[ -s "$gfa" ]] || {
    echo "ERROR: required haplotype graph is missing or empty: $gfa" >&2
    exit 1
  }
  LC_ALL=C awk -F '\t' '
    $1 == "S" && NF >= 3 && $3 != "*" { found = 1; exit }
    END { exit(found ? 0 : 1) }
  ' "$gfa" || {
    echo "ERROR: no GFA segment with embedded sequence was found: $gfa" >&2
    exit 1
  }
done

printf 'Validated two %s haplotype graphs for prefix %s\n' "$MODE" "$OUTPUT_PREFIX"
