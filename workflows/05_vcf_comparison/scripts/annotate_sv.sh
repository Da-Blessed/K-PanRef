#!/usr/bin/env bash
set -euo pipefail

if [[ $# -lt 3 ]]; then
    echo 'Usage: bash scripts/annotate_sv.sh ANNOTATIONS_DIR OUTDIR INPUT.vcf[.gz] ...' >&2
    exit 2
fi

annotations=$1
outdir=$2
shift 2
annotator=${ANNOTSV:-AnnotSV}
if [[ ! -d $annotations ]] || ! command -v "$annotator" >/dev/null; then
    echo 'Set ANNOTSV to the AnnotSV executable and supply its CHM13 annotations directory.' >&2
    exit 2
fi
for input in "$@"; do
    if [[ ! -r $input ]]; then
        echo "Unreadable input: $input" >&2
        exit 2
    fi
done

mkdir -p -- "$(dirname -- "$outdir")"
mkdir -- "$outdir"
for input in "$@"; do
    name=${input##*/}
    name=${name%.gz}
    name=${name%.vcf}
    output="$outdir/${name}_CHM13.tsv"
    if [[ -e $output ]]; then
        echo "Duplicate annotation output: $output" >&2
        exit 2
    fi
    "$annotator" -SVinputFile "$input" -outputFile "$output" \
        -genomeBuild CHM13 -annotationsDir "$annotations" -tx ENSEMBL
done
