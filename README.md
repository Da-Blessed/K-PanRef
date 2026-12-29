# K-PanRef

K-PanRef is a graph-based Korean pangenome reference constructed from 13
haplotype-phased Korean genome assemblies and KOREF1-G-TTAGGA.

This repository contains reproducible analysis code, configuration files,
software environments, compact result tables, and figure scripts. Large
sequence data, assemblies, and pangenome graph files are distributed through
the archives listed in [`resources/README.md`](resources/README.md), not Git.

## Start here

```bash
git clone https://github.com/Da-Blessed/K-PanRef.git
cd K-PanRef
make test
```

Then choose the workflow you want to reproduce. Each numbered workflow is
self-contained and has its own README, environment, configuration, scripts,
and tests where applicable.

## Repository layout

```text
K-PanRef/
├── workflows/
│   ├── 01_read_processing/       Read filtering and read-QC utilities
│   ├── 02_hifiasm_assembly/      Trio, Hi-C, and standard hifiasm assembly
│   ├── 03_graph_construction/    Minigraph-Cactus graph construction
│   ├── 04_pangenome_growth/      Panacus growth and sensitivity analyses
│   └── 05_vcf_comparison/        CHM13 VCF preprocessing and comparison
├── figures/
│   ├── scripts/                  Main and supplementary figure scripts
│   └── environment.yml           Plotting environment
├── resources/                    Data accessions and released-file links
├── docs/                         End-to-end reproduction guidance
├── Makefile                      Repository-wide validation commands
└── README.md
```

## Workflow order

| Step | Workflow | Primary input | Primary output |
| --- | --- | --- | --- |
| 1 | [`01_read_processing`](workflows/01_read_processing/README.md) | raw FASTQ | filtered/trimmed FASTQ and read statistics |
| 2 | [`02_hifiasm_assembly`](workflows/02_hifiasm_assembly/README.md) | HiFi, ONT-UL, and phasing inputs | phased haplotype GFA/FASTA |
| 3 | [`03_graph_construction`](workflows/03_graph_construction/README.md) | curated haplotype FASTA | K-PanRef GFA, GBZ, and VCF files |
| 4 | [`04_pangenome_growth`](workflows/04_pangenome_growth/README.md) | released K-PanRef GFA | exact and permutation-based growth tables |
| 5 | [`05_vcf_comparison`](workflows/05_vcf_comparison/README.md) | raw CHM13-coordinate pangenome VCFs | small-variant and SV comparisons, statistics, and SV annotations |
| 6 | [`figures`](figures/README.md) | workflow result tables | publication figures (SVG; Figure 1 also PDF/PNG) |

The raw hifiasm graphs are not identical to the final curated assemblies used
for graph construction. Mitochondrial integration, contaminant/adaptor masking,
and assembly correction occurred between steps 2 and 3 and are not yet packaged
as an end-to-end workflow. This limitation is stated explicitly so that raw and
final assemblies are not accidentally treated as interchangeable.

For data placement, environment conventions, SGE adaptation, and a detailed
reproduction map, see
[`docs/REPRODUCIBILITY.md`](docs/REPRODUCIBILITY.md).

## Data availability

- Minigraph-Cactus graph files: [Zenodo, DOI 10.5281/zenodo.20810335](https://doi.org/10.5281/zenodo.20810335)
- Raw sequence data: Korea Sequence Read Archive, accession `KAP242397`
- Assembly FASTA data: Korea Nucleotide Sequence Archive, accession `KAP242400`

See [`resources/README.md`](resources/README.md) for details and checksums that
are already packaged with individual workflows.

## Publication

Publication information will be added when available.

## Contact

Correspondence: Jong Bhak (<jong.bhak@gmail.com>)
