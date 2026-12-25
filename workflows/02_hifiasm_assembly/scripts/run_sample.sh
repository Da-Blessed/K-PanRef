#!/bin/bash

set -euo pipefail

usage() {
  echo "Usage: $0 SAMPLES.tsv SAMPLE_ID" >&2
}

if [[ $# -ne 2 ]]; then
  usage
  exit 2
fi

MANIFEST=$1
TARGET_SAMPLE=$2
SCRIPT_DIR=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)

[[ -r "$MANIFEST" ]] || {
  echo "ERROR: manifest is not readable: $MANIFEST" >&2
  exit 1
}

MANIFEST_DIR=$(cd -- "$(dirname -- "$MANIFEST")" && pwd)
MANIFEST=$MANIFEST_DIR/$(basename -- "$MANIFEST")

match_count=$(awk -F '\t' -v sample="$TARGET_SAMPLE" '
  NR > 1 && $1 !~ /^#/ && $1 == sample { count++ }
  END { print count + 0 }
' "$MANIFEST")

if [[ "$match_count" -ne 1 ]]; then
  echo "ERROR: expected exactly one manifest row for $TARGET_SAMPLE; found $match_count" >&2
  exit 1
fi

row=$(awk -F '\t' -v sample="$TARGET_SAMPLE" '
  NR > 1 && $1 !~ /^#/ && $1 == sample { print; exit }
' "$MANIFEST")
row=${row%$'\r'}

IFS=$'\t' read -r \
  sample mode hifi ont_ul paternal_yak maternal_yak hic_r1 hic_r2 extra <<< "$row"

if [[ -n "${extra:-}" || -z "${hic_r2:-}" ]]; then
  echo "ERROR: manifest row for $TARGET_SAMPLE must contain exactly eight non-empty columns" >&2
  echo "Use a literal '.' for inputs that do not apply." >&2
  exit 1
fi

resolve_path() {
  local value=$1
  if [[ "$value" == "." || "$value" == /* ]]; then
    printf '%s\n' "$value"
  else
    printf '%s/%s\n' "$MANIFEST_DIR" "$value"
  fi
}

hifi=$(resolve_path "$hifi")
ont_ul=$(resolve_path "$ont_ul")
paternal_yak=$(resolve_path "$paternal_yak")
maternal_yak=$(resolve_path "$maternal_yak")
hic_r1=$(resolve_path "$hic_r1")
hic_r2=$(resolve_path "$hic_r2")

args=(
  --sample "$sample"
  --mode "$mode"
  --hifi "$hifi"
  --ont-ul "$ont_ul"
)

case "$mode" in
  trio)
    args+=(--paternal-yak "$paternal_yak" --maternal-yak "$maternal_yak")
    ;;
  hic)
    args+=(--hic-r1 "$hic_r1" --hic-r2 "$hic_r2")
    ;;
  standard)
    ;;
  *)
    echo "ERROR: unsupported mode '$mode' for $sample" >&2
    exit 1
    ;;
esac

exec "$SCRIPT_DIR/run_hifiasm.sh" "${args[@]}"
