#!/usr/bin/env bash
#$ -N panacus_perm100
#$ -S /bin/bash
#$ -V
#$ -cwd
#$ -pe smp 16
#$ -t 1-100
#$ -tc 8

set -euo pipefail

if [[ $# -ne 3 ]]; then
  echo "usage: $0 GFA ORDER_DIR OUT_DIR" >&2
  exit 2
fi

script_dir=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
package_dir=$(cd "$script_dir/.." && pwd)
gfa=$1
order_dir=$2
out_dir=$3
subset=$package_dir/config/haplotypes_no_trio_child.txt
exclude=$package_dir/config/exclude_reference_haplotypes.txt
panacus=${PANACUS:-panacus}
threads=${NSLOTS:-${THREADS:-16}}
task_id=${SGE_TASK_ID:?This script must run as an SGE array task}

printf -v tag '%03d' "$task_id"
order=$order_dir/order_$tag.txt
output=$out_dir/permutation_$tag.bp.ordered-growth.tsv
tmp=$out_dir/.permutation_$tag.${JOB_ID:-local}.$task_id.tmp.tsv

test -s "$gfa"
test -s "$subset"
test -s "$exclude"
test -s "$order"
[[ $(wc -l < "$order") -eq 26 ]]
! grep -qx 'KPanRef-076#1' "$order"
! grep -qx 'KPanRef-076#2' "$order"

mkdir -p "$out_dir"
"$panacus" ordered-histgrowth \
  -c bp \
  -t "$threads" \
  -s "$subset" \
  -e "$exclude" \
  -H \
  -O "$order" \
  -l 1,1,1 \
  -q 0,0.1,0.95 \
  "$gfa" > "$tmp"

row_count=$(awk -F '\t' 'NF == 4 && $1 ~ /#[12]$/ {n++} END {print n + 0}' "$tmp")
[[ "$row_count" -eq 26 ]] || {
  echo "ERROR: expected 26 ordered growth rows, observed $row_count" >&2
  exit 1
}
mv "$tmp" "$output"
echo "$output"
