#!/bin/bash

set -euo pipefail

if [[ $# -ne 2 ]]; then
  echo "Usage: $0 INPUT.gfa OUTPUT.fasta" >&2
  exit 2
fi

INPUT_GFA=$1
OUTPUT_FASTA=$2

[[ -r "$INPUT_GFA" && -s "$INPUT_GFA" ]] || {
  echo "ERROR: input GFA is missing, empty, or unreadable: $INPUT_GFA" >&2
  exit 1
}
[[ ! -e "$OUTPUT_FASTA" ]] || {
  echo "ERROR: refusing to overwrite existing FASTA: $OUTPUT_FASTA" >&2
  exit 1
}

mkdir -p "$(dirname -- "$OUTPUT_FASTA")"
temporary_output=$(mktemp "${OUTPUT_FASTA}.tmp.XXXXXX")
cleanup() {
  if [[ -n "${temporary_output:-}" && -e "$temporary_output" ]]; then
    rm -f -- "$temporary_output"
  fi
}
trap cleanup EXIT

LC_ALL=C awk -F '\t' '
  $1 == "S" {
    if (NF < 3 || $3 == "*") {
      print "ERROR: GFA segment has no embedded sequence: " $2 > "/dev/stderr"
      invalid = 1
      next
    }
    print ">" $2
    print $3
    count++
  }
  END {
    if (invalid || count == 0) {
      exit 1
    }
  }
' "$INPUT_GFA" > "$temporary_output"

[[ -s "$temporary_output" ]] || {
  echo "ERROR: conversion produced an empty FASTA" >&2
  exit 1
}
mv -- "$temporary_output" "$OUTPUT_FASTA"
temporary_output=
