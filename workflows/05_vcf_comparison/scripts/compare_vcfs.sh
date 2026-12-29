#!/usr/bin/env bash
set -euo pipefail

if [[ $# -ne 3 ]]; then
    echo 'Usage: bash scripts/compare_vcfs.sh KPANREF_PREPROCESSED CPC_HPRC_PREPROCESSED OUTDIR' >&2
    exit 2
fi

base=$1
comparison=$2
outdir=$3
for source in "$base" "$comparison"; do
    for class in small SV; do
        if [[ ! -r $source/$class.vcf.gz || ! -r $source/$class.vcf.gz.tbi ]]; then
            echo "Missing VCF or tabix index: $source/$class.vcf.gz" >&2
            exit 2
        fi
    done
done

for tool in bcftools truvari; do command -v "$tool" >/dev/null || {
    echo "Required command not found: $tool" >&2
    exit 127
}; done

mkdir -p -- "$(dirname -- "$outdir")"
mkdir -- "$outdir"
mkdir -- "$outdir/isec_stats" "$outdir/truvari_stats"

bcftools isec -c none "$base/small.vcf.gz" "$comparison/small.vcf.gz" -p "$outdir/isec"
truvari bench -b "$base/SV.vcf.gz" -c "$comparison/SV.vcf.gz" \
    -o "$outdir/truvari" --pctsize 0.8 --pctovl 0.8

for partition in 0000 0001 0002 0003; do
    vcf="$outdir/isec/$partition.vcf"
    bcftools stats "$vcf" > "$outdir/isec_stats/${partition}_vcf_stats.txt"
    bcftools stats -s - "$vcf" > "$outdir/isec_stats/${partition}_vcf_per_sample_stats.txt"
done
for partition in tp-base tp-comp fn fp; do
    vcf="$outdir/truvari/$partition.vcf.gz"
    bcftools stats "$vcf" > "$outdir/truvari_stats/${partition}_vcf_stats.txt"
    bcftools stats -s - "$vcf" > "$outdir/truvari_stats/${partition}_vcf_per_sample_stats.txt"
done
