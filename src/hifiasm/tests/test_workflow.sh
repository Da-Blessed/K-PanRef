#!/bin/bash

set -euo pipefail

REPRO_ROOT=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)
TEST_ROOT=$(mktemp -d)
cleanup() {
  rm -rf -- "$TEST_ROOT"
}
trap cleanup EXIT

mkdir -p "$TEST_ROOT/bin" "$TEST_ROOT/inputs"
for input in hifi.fastq.gz ont.fastq.gz paternal.yak maternal.yak hic_R1.fastq.gz hic_R2.fastq.gz; do
  printf 'test\n' > "$TEST_ROOT/inputs/$input"
done

MOCK_HIFIASM=$TEST_ROOT/bin/hifiasm
cat > "$MOCK_HIFIASM" <<'EOF'
#!/bin/bash
set -euo pipefail
if [[ "${1:-}" == "--version" ]]; then
  echo '0.25.0-r726'
  exit 0
fi
prefix=
infix=bp
while [[ $# -gt 0 ]]; do
  case "$1" in
    -o) prefix=$2; shift 2 ;;
    -1|-2|--h1|--h2|--ul) [[ "$1" == "--h1" ]] && infix=hic; [[ "$1" == "-1" ]] && infix=dip; shift 2 ;;
    -t*) shift ;;
    *) shift ;;
  esac
done
for haplotype in 1 2; do
  printf 'H\tVN:Z:1.0\nS\tcontig%s\tACGT\n' "$haplotype" > "${prefix}.${infix}.hap${haplotype}.p_ctg.gfa"
done
EOF
chmod +x "$MOCK_HIFIASM"

MANIFEST=$TEST_ROOT/samples.tsv
cat > "$MANIFEST" <<EOF
sample_id	mode	hifi_fastq	ont_ul_fastq	paternal_yak	maternal_yak	hic_r1	hic_r2
TRIO	trio	inputs/hifi.fastq.gz	inputs/ont.fastq.gz	inputs/paternal.yak	inputs/maternal.yak	.	.
HIC	hic	inputs/hifi.fastq.gz	inputs/ont.fastq.gz	.	.	inputs/hic_R1.fastq.gz	inputs/hic_R2.fastq.gz
STANDARD	standard	inputs/hifi.fastq.gz	inputs/ont.fastq.gz	.	.	.	.
EOF

for sample in TRIO HIC STANDARD; do
  HIFIASM_BIN="$MOCK_HIFIASM" \
    RUN_ROOT="$TEST_ROOT/runs" \
    THREADS=4 \
    "$REPRO_ROOT/scripts/run_sample.sh" "$MANIFEST" "$sample"
  test -s "$TEST_ROOT/runs/results/$sample/fasta/$sample.hap1.fasta"
  test -s "$TEST_ROOT/runs/results/$sample/fasta/$sample.hap2.fasta"
  grep -q '^>contig1$' "$TEST_ROOT/runs/results/$sample/fasta/$sample.hap1.fasta"
done

grep -q -- '-1' "$TEST_ROOT/runs/analysis/TRIO/command.sh"
grep -q -- '--h1' "$TEST_ROOT/runs/analysis/HIC/command.sh"
if grep -Eq -- '(^| )(-1|--h1)( |$)' "$TEST_ROOT/runs/analysis/STANDARD/command.sh"; then
  echo "ERROR: standard command unexpectedly contains trio or Hi-C options" >&2
  exit 1
fi

printf 'hifiasm workflow smoke test passed\n'
