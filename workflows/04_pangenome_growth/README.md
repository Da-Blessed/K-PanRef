# Reproducing the revised Panacus pangenome-growth analysis

This directory reproduces the revised K-PanRef pangenome-growth analysis used
for Figure 1B. The primary analysis uses Panacus `growth`, which calculates the
expected curve over subsets of each size without choosing a haplotype order.
It replaces the order-dependent `ordered-histgrowth` analysis used previously.

The workflow records the exact cohort, exclusion lists, software versions,
commands, observed result tables, plotting code, and an independent
100-random-order sensitivity analysis.

## Analysis cohort

The analysis contains 26 haplotypes from 13 Korean individuals. Both
haplotypes of the trio offspring, `KPanRef-076#1` and `KPanRef-076#2`, are
excluded because both parents are present in the graph. The two parents,
KOREF1-G-TTAGGA, and KOREF2-G remain in the cohort.

The exact ordered list is in `config/haplotypes_no_trio_child.txt`.

## Primary Figure 1B analysis

The final panel measures sequence traversed by the 26 Korean haplotypes after
removing graph sequence traversed by CHM13. The workflow is:

```bash
panacus hist \
  -c bp \
  -t 32 \
  -s config/haplotypes_no_trio_child.txt \
  -e config/exclude_chm13_walks.txt \
  -H \
  KPanRef.gfa > histogram.tsv

panacus growth \
  -l 1,1,1 \
  -q 0,0.1,0.95 \
  histogram.tsv > growth.tsv
```

`-H` groups contig walks by haplotype. At every subset size, the three quorum
curves represent pan (`q=0`), common-or-higher (`q=0.10`), and core
(`q=0.95`) sequence. The plot converts these nested curves into non-overlapping
stacked strata:

- core: `q=0.95`;
- common: `q=0.10` minus `q=0.95`;
- rare: `q=0` minus `q=0.10`.

The bar at each x value is therefore an exact expected quantity over all
haplotype subsets of that size rather than one arbitrary order. The observed
tables are provided in `results/exact_chm13_nonreference/`.

At 26 haplotypes, the observed CHM13-non-reference total is 84.807 Mb,
comprising 1.493 Mb core, 44.201 Mb common, and 39.113 Mb rare sequence.

## Install the recorded environment

The analysis used Panacus 0.4.2. A portable Conda environment is supplied:

```bash
conda env create -f environment/environment.yml
conda activate kpanref-panacus
```

The observed versions are in `environment/software_versions.tsv`.

## Re-run the exact analysis

From this directory:

```bash
export PANACUS=panacus
scripts/run_exact_growth.sh \
  /path/to/KPanRef.gfa \
  panacus-runs/exact_chm13_nonreference \
  config/exclude_chm13_walks.txt \
  chm13_nonreference

Rscript scripts/plot_stacked_growth.R \
  panacus-runs/exact_chm13_nonreference/chm13_nonreference.bp.growth.tsv \
  panacus-runs/exact_chm13_nonreference/chm13_nonreference_growth
```

The GFA is released through the Zenodo link in the repository root README. Its
expected SHA-256 is recorded in `config/input_gfa.sha256`.

```bash
cd /directory/containing/KPanRef.gfa
sha256sum -c /path/to/K-PanRef/workflows/04_pangenome_growth/config/input_gfa.sha256
```

For SGE, the exact calculation can be submitted directly:

```bash
qsub -V -pe smp 32 scripts/run_exact_growth.sh \
  /path/to/KPanRef.gfa \
  panacus-runs/exact_chm13_nonreference \
  config/exclude_chm13_walks.txt \
  chm13_nonreference
```

## Rebuild Figure 1

The repository's `figures/scripts/figure1.py` accepts the graph-statistics
table and the stacked-growth summary produced above. From this workflow
directory, run:

```bash
python ../../figures/scripts/figure1.py \
  --graph-stats results/figure1/graph_stats.tsv \
  --growth-summary results/exact_chm13_nonreference/stacked_growth.summary.tsv \
  --output-prefix panacus-runs/figure1
```

The observed growth summary needed to rebuild the panel without recomputing the
12-GB GFA is included as
`results/exact_chm13_nonreference/stacked_growth.summary.tsv`.
The graph statistics used for panel A are included in
`results/figure1/graph_stats.tsv`.

## 100-random-order sensitivity analysis

The random-order analysis is retained as a diagnostic. It uses a fixed seed
(`20261023`) and 100 unique permutations of the same 26 haplotypes. Generate
the orders and submit the SGE array as follows:

```bash
scripts/generate_permutation_orders.py \
  --paths config/haplotypes_no_trio_child.txt \
  --outdir panacus-runs/orders \
  --permutations 100 \
  --seed 20261023

qsub -V -t 1-100 -tc 8 -pe smp 16 \
  scripts/run_permutation_sge.sh \
  /path/to/KPanRef.gfa \
  panacus-runs/orders \
  panacus-runs/permutations
```

For this diagnostic, `config/exclude_reference_haplotypes.txt` excludes graph
sequence intersecting either CHM13 or GRCh38, matching the original 100-order
run. First calculate its exact reference curve with `run_exact_growth.sh`, then
summarize after all array jobs finish:

```bash
scripts/run_exact_growth.sh \
  /path/to/KPanRef.gfa \
  panacus-runs/exact_validation \
  config/exclude_reference_haplotypes.txt \
  reference_nonreference

scripts/summarize_permutations.py \
  --ordered-dir panacus-runs/permutations \
  --exact panacus-runs/exact_validation/reference_nonreference.bp.growth.tsv \
  --outdir panacus-runs/permutation_summary

Rscript scripts/plot_permutation_validation.R \
  panacus-runs/permutation_summary \
  panacus-runs/permutation_summary/panacus_100_permutation_validation
```

Panacus 0.4.2 `ordered-histgrowth` and `growth` use different effective
rounding at non-integer quorum thresholds. Consequently, only the `q=0` pan
curve is used to validate the exact expectation against the 100-order mean.
The `q=0.10` and `q=0.95` discrepancies are retained in
`results/permutation_validation/exact_agreement.tsv` rather than being hidden.
They do not affect the primary Figure 1B analysis, which is calculated directly
with `growth`.

The observed 100 curves and their summaries are included in
`results/permutation_validation/`. The validation figure can be regenerated
without rerunning the GFA analysis:

```bash
Rscript scripts/plot_permutation_validation.R \
  results/permutation_validation \
  panacus-runs/panacus_100_permutation_validation
```

## Validate the packaged results

```bash
python -m unittest discover -s tests -v
```

The tests verify the 26-haplotype cohort, trio-offspring exclusion, quorum-curve
nesting, stacked-category arithmetic, and the expected number of permutation
summary rows.

## References

- Panacus: <https://github.com/marschall-lab/panacus>
- Panacus paper: <https://doi.org/10.1093/bioinformatics/btae720>
