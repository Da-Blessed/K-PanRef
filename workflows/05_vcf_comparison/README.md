# Minigraph-Cactus VCF preprocessing and comparison

This workflow starts with raw nested Minigraph-Cactus VCFs in CHM13
coordinates. It prepares KPanRef, CPC, CPC-HPRC, and HPRC callsets and
compares KPanRef with CPC-HPRC. The input filenames and their original contig
prefixes are recorded in [`config/datasets.tsv`](config/datasets.tsv).

Use the KPanRef CHM13-coordinate VCF used for the study and the matching CPC
Phase 1, joint CPC-HPRC Phase 1, and HPRC v1.1 inputs listed in the manifest.
The input VCFs must retain the `LV` and `PS` nesting fields consumed by
`vcfbub`. Input files can be plain VCF or BGZF-compressed VCF.

## Install the environment

From this directory, create the command-line environment:

```bash
conda env create -f environment/environment.yml
conda activate kpanref-vcf-comparison
```

[`environment/software_versions.tsv`](environment/software_versions.tsv)
records versions recovered from the study outputs and local installations.
For the optional SV annotation, install AnnotSV 3.5.8 and its CHM13 annotation
data separately, and make `bedtools` available on `PATH`. See the
[AnnotSV repository](https://github.com/lgmgeo/AnnotSV).

## Preprocess the VCFs

Set `DATA` to the input directory and `RUN` to a work directory on a filesystem
with space for the chromosome and comparison VCFs. Each output directory
passed to a script must be new.

```bash
DATA=/path/to/chm13-vcfs
RUN=/path/to/vcf-comparison-runs

bash scripts/preprocess_vcf.sh KPanRef "$DATA/KPanRef.vcf" "$RUN/KPanRef"
bash scripts/preprocess_vcf.sh CPC "$DATA/CPC.Phase1.CHM13v2.vcf" "$RUN/CPC"
bash scripts/preprocess_vcf.sh CPC-HPRC "$DATA/CPC.HPRC.Phase1.CHM13v2.vcf" "$RUN/CPC-HPRC"
bash scripts/preprocess_vcf.sh HPRC "$DATA/hprc-v1.1-mc-chm13.raw.vcf" "$RUN/HPRC"
```

1. Flatten nested variants with `vcfbub -l 0 -r 100000 -a 100000` and index
   the resulting VCF. Process the chromosomes with records in the order in
   `config/chromosomes.txt`.
2. Run `bcftools norm -m-` and `rtg vcfdecompose --break-indels --break-mnps`
   on each chromosome. The PanScan-derived merge combines consecutive records
   with identical position, REF, and ALT, preserving the study's haploid first
   sample and combining duplicate diploid genotypes by haplotype. It normalizes
   unphased diploid GT separators and keeps `chr*` names in both records and
   contig headers, including for CPC and CPC-HPRC.
3. Remove the `GRCh38` sample when present and drop records with `AC=0`.
   Classify each biallelic record by the absolute difference in REF and ALT
   lengths. The `SV` set contains differences of at least 50 bp, and the
   `small` set contains differences below 50 bp.
4. Concatenate each class with `bcftools concat -a -D`, retaining the study's
   input order and repeated chromosome entries. Each cohort directory contains
   `small.vcf.gz`, `SV.vcf.gz`, tabix indexes, and cohort-wide and per-sample
   stats under `stats/`. Per-chromosome files are written under `chromosomes/`.

The merge adapts the study's local `preprocessVCF.pl` from
[PanScan](https://github.com/CATG-Github/panscan). The portable version runs
without a PanScan installation. See [`scripts/PANSCAN_LICENSE`](scripts/PANSCAN_LICENSE).

## Compare KPanRef and CPC-HPRC

```bash
bash scripts/compare_vcfs.sh "$RUN/KPanRef" "$RUN/CPC-HPRC" "$RUN/comparison"
```

`bcftools isec -c none` compares small-variant alleles by exact match. Files
`0000.vcf` and `0001.vcf` contain the KPanRef-only and CPC-HPRC-only sites,
respectively. Files `0002.vcf` and `0003.vcf` contain shared sites with records
from KPanRef and CPC-HPRC, respectively.

`truvari bench` uses KPanRef as the baseline and CPC-HPRC as the comparison,
with `--pctsize 0.8 --pctovl 0.8` and the remaining Truvari 5.4.0 defaults.
Truvari selects the first sample of each VCF by default. The original run
selected `KOREF1-G-TTAGGA` and `HG002` for genotype comparisons. The
`truvari/` outputs include `summary.json` and the `tp-base`, `tp-comp`, `fn`,
and `fp` VCFs. The corresponding cohort-wide and per-sample statistics are
in `isec_stats/` and `truvari_stats/`.

## Annotate SVs with AnnotSV

Export `ANNOTSV` if the executable is outside `PATH`. Supply the installed
annotation data directory. The commands use CHM13 and ENSEMBL transcripts.

```bash
ANNOTATIONS=/path/to/AnnotSV/share/AnnotSV

bash scripts/annotate_sv.sh "$ANNOTATIONS" "$RUN/comparison-annotation" \
  "$RUN/comparison/truvari/"{tp-base,tp-comp,fn,fp}.vcf.gz

for dataset in KPanRef CPC CPC-HPRC HPRC; do
  bash scripts/annotate_sv.sh "$ANNOTATIONS" "$RUN/$dataset-annotation" \
    "$RUN/$dataset/chromosomes/"*.SV.vcf.gz
done
```

## Run on SGE or validate locally

Submit the same commands with `qsub -V -b y bash` using absolute script and
data paths. Run the comparison after the two input preprocessing jobs finish.
To run the dependency-free genotype merge test from this workflow directory:

```bash
python3 -m unittest discover -s tests -v
```
