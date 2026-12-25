#!/bin/bash

set -euo pipefail

usage() {
  cat >&2 <<'EOF'
Usage: run_hifiasm.sh --sample ID --mode trio|hic|standard \
  --hifi HIFI.fastq.gz --ont-ul ONT_UL.fastq.gz \
  [--paternal-yak PAT.yak --maternal-yak MAT.yak] \
  [--hic-r1 R1.fastq.gz --hic-r2 R2.fastq.gz] \
  [--threads N] [--run-root DIR]
EOF
}

SAMPLE=
MODE=
HIFI=
ONT_UL=
PATERNAL_YAK=
MATERNAL_YAK=
HIC_R1=
HIC_R2=
THREAD_COUNT=${THREADS:-${NSLOTS:-150}}
RUN_DIRECTORY=${RUN_ROOT:-$PWD/hifiasm-runs}

while [[ $# -gt 0 ]]; do
  case "$1" in
    --sample)
      SAMPLE=${2:?Missing value for --sample}
      shift 2
      ;;
    --mode)
      MODE=${2:?Missing value for --mode}
      shift 2
      ;;
    --hifi)
      HIFI=${2:?Missing value for --hifi}
      shift 2
      ;;
    --ont-ul)
      ONT_UL=${2:?Missing value for --ont-ul}
      shift 2
      ;;
    --paternal-yak)
      PATERNAL_YAK=${2:?Missing value for --paternal-yak}
      shift 2
      ;;
    --maternal-yak)
      MATERNAL_YAK=${2:?Missing value for --maternal-yak}
      shift 2
      ;;
    --hic-r1)
      HIC_R1=${2:?Missing value for --hic-r1}
      shift 2
      ;;
    --hic-r2)
      HIC_R2=${2:?Missing value for --hic-r2}
      shift 2
      ;;
    --threads)
      THREAD_COUNT=${2:?Missing value for --threads}
      shift 2
      ;;
    --run-root)
      RUN_DIRECTORY=${2:?Missing value for --run-root}
      shift 2
      ;;
    -h|--help)
      usage
      exit 0
      ;;
    *)
      echo "ERROR: unknown argument: $1" >&2
      usage
      exit 2
      ;;
  esac
done

[[ -n "$SAMPLE" && -n "$MODE" && -n "$HIFI" && -n "$ONT_UL" ]] || {
  usage
  exit 2
}
[[ "$SAMPLE" =~ ^[A-Za-z0-9._-]+$ ]] || {
  echo "ERROR: unsafe sample identifier: $SAMPLE" >&2
  exit 1
}
[[ "$THREAD_COUNT" =~ ^[1-9][0-9]*$ ]] || {
  echo "ERROR: --threads must be a positive integer" >&2
  exit 1
}

if [[ -n "${HIFIASM_ACTIVATE:-}" ]]; then
  [[ -r "$HIFIASM_ACTIVATE" ]] || {
    echo "ERROR: HIFIASM_ACTIVATE is not readable: $HIFIASM_ACTIVATE" >&2
    exit 1
  }
  # Conda activation scripts can reference unset shell variables.
  # shellcheck disable=SC1090
  set +u
  source "$HIFIASM_ACTIVATE"
  if [[ -n "${HIFIASM_ENV_NAME:-}" ]]; then
    conda activate "$HIFIASM_ENV_NAME"
  fi
  set -u
fi

HIFIASM_BIN=${HIFIASM_BIN:-hifiasm}
command -v "$HIFIASM_BIN" >/dev/null 2>&1 || {
  echo "ERROR: hifiasm is not available; activate environment/environment.yml" >&2
  exit 1
}

version_output=$("$HIFIASM_BIN" --version 2>&1)
HIFIASM_VERSION=${version_output%%$'\n'*}
EXPECTED_VERSION=${EXPECTED_HIFIASM_VERSION:-0.25.0-r726}
if [[ "$HIFIASM_VERSION" != "$EXPECTED_VERSION" && "${ALLOW_VERSION_MISMATCH:-0}" != "1" ]]; then
  echo "ERROR: expected hifiasm $EXPECTED_VERSION, found $HIFIASM_VERSION" >&2
  echo "Set ALLOW_VERSION_MISMATCH=1 only for a deliberate non-reproduction run." >&2
  exit 1
fi

require_input() {
  local label=$1
  local path=$2
  [[ "$path" != "." && -r "$path" && -s "$path" ]] || {
    echo "ERROR: $label is missing, empty, or unreadable: $path" >&2
    exit 1
  }
}

require_input "HiFi FASTQ" "$HIFI"
require_input "ONT-UL FASTQ" "$ONT_UL"

case "$MODE" in
  trio)
    require_input "paternal yak database" "$PATERNAL_YAK"
    require_input "maternal yak database" "$MATERNAL_YAK"
    GFA_INFIX=dip
    ;;
  hic)
    require_input "Hi-C read 1" "$HIC_R1"
    require_input "Hi-C read 2" "$HIC_R2"
    GFA_INFIX=hic
    ;;
  standard)
    GFA_INFIX=bp
    ;;
  *)
    echo "ERROR: unsupported mode: $MODE" >&2
    exit 1
    ;;
esac

SCRIPT_DIR=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
ANALYSIS_DIR=$RUN_DIRECTORY/analysis/$SAMPLE
RESULT_DIR=$RUN_DIRECTORY/results/$SAMPLE
OUTPUT_PREFIX=$RESULT_DIR/$SAMPLE.fasta
FASTA_DIR=$RESULT_DIR/fasta

for haplotype in 1 2; do
  expected_gfa=$OUTPUT_PREFIX.$GFA_INFIX.hap${haplotype}.p_ctg.gfa
  if [[ -e "$expected_gfa" ]]; then
    echo "ERROR: refusing to overwrite existing graph: $expected_gfa" >&2
    exit 1
  fi
  expected_fasta=$FASTA_DIR/$SAMPLE.hap${haplotype}.fasta
  if [[ -e "$expected_fasta" ]]; then
    echo "ERROR: refusing to overwrite existing FASTA: $expected_fasta" >&2
    exit 1
  fi
done

mkdir -p "$ANALYSIS_DIR" "$RESULT_DIR"

CMD=("$HIFIASM_BIN" -o "$OUTPUT_PREFIX" "-t${THREAD_COUNT}")
case "$MODE" in
  trio)
    CMD+=(-1 "$PATERNAL_YAK" -2 "$MATERNAL_YAK")
    ;;
  hic)
    CMD+=(--h1 "$HIC_R1" --h2 "$HIC_R2")
    ;;
esac
CMD+=(--ul "$ONT_UL" "$HIFI")

{
  printf '#!/bin/bash\n'
  printf '%q ' "${CMD[@]}"
  printf '\n'
} > "$ANALYSIS_DIR/command.sh"
chmod +x "$ANALYSIS_DIR/command.sh"

{
  printf 'property\tvalue\n'
  printf 'sample\t%s\n' "$SAMPLE"
  printf 'mode\t%s\n' "$MODE"
  printf 'started_at\t%s\n' "$(date --iso-8601=seconds)"
  printf 'host\t%s\n' "$(hostname)"
  printf 'threads\t%s\n' "$THREAD_COUNT"
  printf 'hifiasm_version\t%s\n' "$HIFIASM_VERSION"
  printf 'hifi_fastq\t%s\n' "$HIFI"
  printf 'ont_ul_fastq\t%s\n' "$ONT_UL"
  if [[ "$MODE" == "trio" ]]; then
    printf 'paternal_yak\t%s\nmaternal_yak\t%s\n' "$PATERNAL_YAK" "$MATERNAL_YAK"
  elif [[ "$MODE" == "hic" ]]; then
    printf 'hic_r1\t%s\nhic_r2\t%s\n' "$HIC_R1" "$HIC_R2"
  fi
} > "$ANALYSIS_DIR/run_metadata.tsv"

if [[ "${DRY_RUN:-0}" == "1" ]]; then
  printf 'Dry run; command written to %s\n' "$ANALYSIS_DIR/command.sh"
  exit 0
fi

set +e
"${CMD[@]}" > "$ANALYSIS_DIR/hifiasm.stdout" 2> "$ANALYSIS_DIR/hifiasm.stderr"
exit_code=$?
set -e
printf 'hifiasm_exit_code\t%s\n' "$exit_code" >> "$ANALYSIS_DIR/run_metadata.tsv"
if [[ "$exit_code" -ne 0 ]]; then
  echo "ERROR: hifiasm failed for $SAMPLE with exit code $exit_code" >&2
  echo "See $ANALYSIS_DIR/hifiasm.stderr" >&2
  exit "$exit_code"
fi

"$SCRIPT_DIR/verify_outputs.sh" "$MODE" "$OUTPUT_PREFIX"
mkdir -p "$FASTA_DIR"
for haplotype in 1 2; do
  "$SCRIPT_DIR/gfa_to_fasta.sh" \
    "$OUTPUT_PREFIX.$GFA_INFIX.hap${haplotype}.p_ctg.gfa" \
    "$FASTA_DIR/$SAMPLE.hap${haplotype}.fasta"
done

printf 'finished_at\t%s\n' "$(date --iso-8601=seconds)" >> "$ANALYSIS_DIR/run_metadata.tsv"
printf 'Completed %s (%s); results: %s\n' "$SAMPLE" "$MODE" "$RESULT_DIR"
