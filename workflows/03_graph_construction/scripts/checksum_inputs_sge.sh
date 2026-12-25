#!/bin/bash
#$ -N kp_input_sha256
#$ -S /bin/bash
#$ -V
#$ -cwd
#$ -pe smp 1

set -euo pipefail

: "${REPRO_ROOT:?Export REPRO_ROOT as the workflows/03_graph_construction directory}"
: "${ASSEMBLY_ROOT:?Export ASSEMBLY_ROOT as the FASTA hierarchy root}"
: "${CHECKSUM_OUTPUT:?Export CHECKSUM_OUTPUT as the destination TSV}"

python3 "$REPRO_ROOT/scripts/checksum_inputs.py" \
  --assembly-root "$ASSEMBLY_ROOT" \
  --output "$CHECKSUM_OUTPUT"
