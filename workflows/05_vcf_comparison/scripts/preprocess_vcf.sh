#!/usr/bin/env bash
set -euo pipefail

if [[ $# -ne 3 ]]; then
    echo 'Usage: bash scripts/preprocess_vcf.sh DATASET INPUT.vcf[.gz] OUTDIR' >&2
    exit 2
fi

dataset=$1
input=$2
outdir=$3
workflow_dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)
contig_prefix=$(awk -F '\t' -v dataset="$dataset" '$1 == dataset && NR > 1 {print $3}' \
    "$workflow_dir/config/datasets.tsv")
if [[ -z $contig_prefix || ! -r $input ]]; then
    echo "Unknown dataset or unreadable input: $dataset $input" >&2
    exit 2
fi
if [[ $contig_prefix == . ]]; then contig_prefix=; fi

for tool in vcfbub bgzip bcftools rtg python3; do command -v "$tool" >/dev/null || {
    echo "Required command not found: $tool" >&2
    exit 127
}; done

mkdir -p -- "$(dirname -- "$outdir")"
mkdir -- "$outdir"
outdir=$(cd -- "$outdir" && pwd)
mkdir -- "$outdir/chromosomes" "$outdir/stats"

flat_vcf="$outdir/vcfbub.vcf.gz"
vcfbub -i "$input" -l 0 -r 100000 -a 100000 | bgzip -c > "$flat_vcf"
bcftools index "$flat_vcf"
bcftools query -f '%CHROM\n' "$flat_vcf" | LC_ALL=C sort -u > "$outdir/chr.list"

mapfile -t chromosomes < "$workflow_dir/config/chromosomes.txt"
small_inputs=()
sv_inputs=()
for chromosome in "${chromosomes[@]}"; do
    contig=$contig_prefix$chromosome
    if ! grep -Fxq -- "$contig" "$outdir/chr.list"; then continue; fi

    preprocessed="$outdir/chromosomes/$chromosome.preprocessed.vcf.gz"
    bcftools view -r "$contig" "$flat_vcf" \
        | bcftools norm -m- \
        | rtg vcfdecompose --break-indels --break-mnps -Z -i - -o - \
        | python3 "$workflow_dir/scripts/merge_panscan_genotypes.py" "$contig" "$chromosome" \
        | bgzip -c > "$preprocessed"

    filtered="$outdir/chromosomes/$chromosome.filtered.vcf.gz"
    samples=$(bcftools query -l "$preprocessed")
    if grep -Fxq GRCh38 <<< "$samples"; then
        bcftools view -s '^GRCh38' "$preprocessed" \
            | bcftools view -e 'AC=0' -Oz -o "$filtered"
    else
        bcftools view -e 'AC=0' -Oz -o "$filtered" "$preprocessed"
    fi
    bcftools index -t "$filtered"

    sv="$outdir/chromosomes/$chromosome.SV.vcf.gz"
    small="$outdir/chromosomes/$chromosome.small.vcf.gz"
    bcftools view "$filtered" \
        | awk -F '\t' '/^#/ || length($5)-length($4) >= 50 || length($4)-length($5) >= 50' \
        | bgzip -c > "$sv"
    bcftools view "$filtered" \
        | awk -F '\t' '/^#/ || (length($5)-length($4) < 50 && length($4)-length($5) < 50)' \
        | bgzip -c > "$small"
    bcftools index -t "$sv"
    bcftools index -t "$small"
    # Retain the three entries per chromosome used with concat -a -D in the original jobs.
    sv_inputs+=("$sv" "$sv" "$sv")
    small_inputs+=("$small" "$small" "$small")
done

if [[ ${#small_inputs[@]} -eq 0 ]]; then
    echo "No configured $dataset chromosomes contain records after vcfbub." >&2
    exit 1
fi

bcftools concat -a -D -Oz -o "$outdir/small.vcf.gz" "${small_inputs[@]}"
bcftools concat -a -D -Oz -o "$outdir/SV.vcf.gz" "${sv_inputs[@]}"
for class in small SV; do
    vcf="$outdir/$class.vcf.gz"
    bcftools index -t "$vcf"
    bcftools stats "$vcf" > "$outdir/stats/${class}_stats.txt"
    bcftools stats -s - "$vcf" > "$outdir/stats/${class}_per_sample_stats.txt"
done
