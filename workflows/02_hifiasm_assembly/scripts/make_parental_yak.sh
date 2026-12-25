#!/bin/bash

set -euo pipefail

if [[ $# -lt 2 || $# -gt 3 ]]; then
  echo "Usage: $0 PARENT.fastq.gz OUTPUT.yak [THREADS=31]" >&2
  exit 2
fi

READS=$1
OUTPUT=$2
THREAD_COUNT=${3:-31}
YAK_BIN=${YAK_BIN:-yak}

[[ "$THREAD_COUNT" =~ ^[1-9][0-9]*$ ]] || {
  echo "ERROR: THREADS must be a positive integer" >&2
  exit 1
}
[[ -r "$READS" && -s "$READS" ]] || {
  echo "ERROR: parental FASTQ is missing, empty, or unreadable: $READS" >&2
  exit 1
}
[[ ! -e "$OUTPUT" ]] || {
  echo "ERROR: refusing to overwrite existing yak database: $OUTPUT" >&2
  exit 1
}
command -v "$YAK_BIN" >/dev/null 2>&1 || {
  echo "ERROR: yak is not available; activate environment/environment.yml" >&2
  exit 1
}

yak_version=$("$YAK_BIN" version 2>&1)
expected_prefix=${EXPECTED_YAK_VERSION_PREFIX:-0.1-r69}
if [[ "$yak_version" != "$expected_prefix"* && "${ALLOW_VERSION_MISMATCH:-0}" != "1" ]]; then
  echo "ERROR: expected yak version beginning with $expected_prefix, found $yak_version" >&2
  exit 1
fi

mkdir -p "$(dirname -- "$OUTPUT")"
CMD=("$YAK_BIN" count -b37 -t "$THREAD_COUNT" -o "$OUTPUT" "$READS")
printf 'Running: '
printf '%q ' "${CMD[@]}"
printf '\n'
"${CMD[@]}"

[[ -s "$OUTPUT" ]] || {
  echo "ERROR: yak did not produce a non-empty database: $OUTPUT" >&2
  exit 1
}
