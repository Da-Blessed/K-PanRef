# Reproducibility guide

## Principles used in this repository

1. Code and compact tables are version-controlled; large biological files are
   downloaded from their public archives.
2. Every major workflow keeps its configuration, environment, scripts, and
   tests together.
3. Input and output paths are supplied at runtime. No script contains a
   laboratory filesystem path.
4. Historical versions and settings are distinguished from later portable or
   recommended settings.
5. Existing output files are not silently overwritten by the assembly and
   graph-construction wrappers.

## Recommended directory layout outside Git

```text
K-PanRef-work/
├── data/
│   ├── reads/
│   ├── assemblies/
│   ├── released-graphs/
│   └── chm13-vcfs/
├── runs/
│   ├── hifiasm/
│   ├── minigraph-cactus/
│   ├── panacus/
│   ├── vcf-comparison/
│   └── figures/
└── software/
```

The repository itself can remain read-only after cloning.

## Reproduction map

### 1. Read processing

`workflows/01_read_processing` provides the original Python utilities for
deduplication, end trimming, read statistics, and read-QC plots. These are
individual command-line tools rather than a single cohort manifest workflow.
Use their `--help` output and the workflow README for the required options.

### 2. Haplotype assembly

`workflows/02_hifiasm_assembly` is a complete manifest-driven wrapper around
hifiasm `0.25.0-r726`. It reproduces trio, Hi-C-assisted, and standard
HiFi+ONT-UL modes, records commands and metadata, validates haplotype GFAs, and
converts them to FASTA. The SGE default is 150 slots per assembly.

### Assembly curation boundary

The deposited final haplotypes additionally underwent mitochondrial sequence
integration, contaminant/adaptor masking, and correction. Those steps are not
currently packaged here. To reproduce graph construction exactly, download the
final assembly FASTAs from KNA rather than using the raw hifiasm FASTAs without
curation.

### 3. Graph construction

`workflows/03_graph_construction` contains the exact ordered assembly manifest,
graph definitions, checksums, Cactus `3.0.0` installer, execution wrapper, SGE
submission wrapper, and output validation. Set `ASSEMBLY_ROOT` to the downloaded
and arranged final FASTAs.

### 4. Pangenome-growth analysis

`workflows/04_pangenome_growth` consumes the released K-PanRef GFA and
reproduces the exact order-independent Panacus result used in Figure 1B. It
also packages the fixed-seed 100-order sensitivity analysis and compact result
tables, so Figure 1 can be rebuilt without repeatedly reading the 12-GB GFA.

### 5. Pangenome VCF preprocessing and comparison

[`workflows/05_vcf_comparison`](../workflows/05_vcf_comparison/README.md)
prepares the CHM13-coordinate KPanRef, CPC, CPC-HPRC, and HPRC raw VCFs.
It reproduces the KPanRef versus CPC-HPRC small-variant intersection with
BCFtools and SV benchmarking with Truvari. It also provides the downstream
statistics and CHM13 AnnotSV commands.

### 6. Figures

`figures/scripts` contains command-line plotting programs. Figure 1 has its
compact input tables packaged in Git. The remaining scripts require analysis
tables that are not stored in Git and list those inputs in
`figures/README.md`.

## Software environments

Create environments independently for the workflow being reproduced. This
avoids mixing Cactus, hifiasm, Panacus, and plotting dependencies.

```bash
conda env create -f workflows/02_hifiasm_assembly/environment/environment.yml
conda env create -f workflows/04_pangenome_growth/environment/environment.yml
conda env create -f workflows/05_vcf_comparison/environment/environment.yml
conda env create -f figures/environment.yml
```

Minigraph-Cactus uses its official versioned binary bundle; follow the
installer instructions in that workflow rather than merging it into another
environment.

## HPC execution

The supplied cluster wrappers target Sun Grid Engine and use the `smp`
parallel environment. Resource names, queues, project codes, and node-selection
syntax are site-specific. Change scheduler resources through the documented
environment variables instead of editing biological parameters in the run
scripts.

## Repository validation

The following command performs dependency-free manifest tests, workflow smoke
tests, Python syntax checks, and shell syntax checks:

```bash
make test
```

This validation does not download data or start a large assembly/graph job.
