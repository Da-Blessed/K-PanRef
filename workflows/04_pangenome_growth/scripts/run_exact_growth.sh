#!/usr/bin/env bash
#$ -N panacus_exact
#$ -S /bin/bash
#$ -V
#$ -cwd
#$ -pe smp 32

set -euo pipefail

if [[ $# -lt 2 || $# -gt 4 ]]; then
  echo "usage: $0 GFA OUT_DIR [EXCLUDE_FILE] [OUTPUT_STEM]" >&2
  exit 2
fi

script_dir=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
package_dir=$(cd "$script_dir/.." && pwd)
gfa=$1
out_dir=$2
exclude_file=${3:-$package_dir/config/exclude_chm13_walks.txt}
output_stem=${4:-chm13_nonreference}
subset=$package_dir/config/haplotypes_no_trio_child.txt
panacus=${PANACUS:-panacus}
threads=${NSLOTS:-${THREADS:-32}}

hist=$out_dir/$output_stem.bp.hist.tsv
growth=$out_dir/$output_stem.bp.growth.tsv
tmp_tag=${JOB_ID:-local}.$$

test -s "$gfa"
test -s "$subset"
test -s "$exclude_file"
[[ $(wc -l < "$subset") -eq 26 ]]
! grep -qx 'KPanRef-076#1' "$subset"
! grep -qx 'KPanRef-076#2' "$subset"

mkdir -p "$out_dir"
"$panacus" hist \
  -c bp \
  -t "$threads" \
  -s "$subset" \
  -e "$exclude_file" \
  -H \
  "$gfa" > "$hist.$tmp_tag.tmp"
mv "$hist.$tmp_tag.tmp" "$hist"

"$panacus" growth \
  -l 1,1,1 \
  -q 0,0.1,0.95 \
  "$hist" > "$growth.$tmp_tag.tmp"

row_count=$(awk -F '\t' '$1 ~ /^[0-9]+$/ && $1 > 0 {n++} END {print n + 0}' \
  "$growth.$tmp_tag.tmp")
[[ "$row_count" -eq 26 ]] || {
  echo "ERROR: expected 26 exact growth rows, observed $row_count" >&2
  exit 1
}
mv "$growth.$tmp_tag.tmp" "$growth"

printf 'histogram\t%s\nexact_growth\t%s\n' "$hist" "$growth"
