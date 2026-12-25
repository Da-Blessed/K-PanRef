# Reproducing the K-PanRef minigraph-cactus graphs

This directory reproduces the minigraph-cactus graph construction used for
K-PanRef. It contains the exact graph membership and input order, the command
line used in the study, the observed software environment, an installer for the
official Cactus v3.0.0 binary release, and wrappers for local or Sun Grid Engine
(SGE) execution.

Large FASTA inputs and graph outputs are not stored in Git. The assemblies are
available through the accessions listed in the repository root README, and the
released K-PanRef graph files are available from Zenodo
([10.5281/zenodo.20810335](https://doi.org/10.5281/zenodo.20810335)).

## Graphs reproduced here

| Graph | Inputs | Use |
| --- | --- | --- |
| `KPanRef` | CHM13, GRCh38, and all 28 Korean haplotypes | Main graph |
| `KPanRef_no_KOREF1_G_TTAGGA` | Main inputs excluding both KOREF1-G-TTAGGA haplotypes | KOREF1-G-TTAGGA leave-one-out graph |
| `KPanRef_no_KOREF2_G` | Main inputs excluding both KOREF2-G haplotypes | KOREF2-G leave-one-out graph |
| `KPanRef_CHM13_GRCh38_KOREF1_G_TTAGGA` | CHM13, GRCh38, and the two KOREF1-G-TTAGGA haplotypes | Sample-specific truth graph |
| `KPanRef_CHM13_GRCh38_KOREF2_G` | CHM13, GRCh38, and the two KOREF2-G haplotypes | Sample-specific truth graph |

The main graph includes the KPanRef-076 trio (mother, father, and child), as in
the graph released with the study. Trio-child exclusion used for a separate
pangenome-growth sensitivity analysis does not alter the graph membership
documented here.

For each sample-specific truth graph, the VCF named `<graph>.vcf.gz` is in CHM13
coordinates and was used as the assembly-derived benchmark truth set. The file
`<graph>.GRCh38.vcf.gz` is the corresponding GRCh38-coordinate output.

## Directory contents

- `config/assemblies.tsv`: ordered assembly manifest and expected FASTA layout.
- `config/graphs.tsv`: graph membership and purpose.
- `config/input_checksums.tsv`: byte sizes and SHA-256 values of the exact FASTAs
  used in the study.
- `environment/`: exact observed versions, execution host description, frozen
  Python packages, and the Cactus v3.0.0 installer.
- `scripts/make_seqfile.py`: generates the two-column Cactus seqfile while
  preserving the published input order.
- `scripts/run_graph.sh`: runs one graph using the study parameters.
- `scripts/submit_sge.sh`: submits one or more independent SGE jobs.
- `scripts/verify_outputs.sh`: checks required graph and VCF outputs.

## 1. Install the software environment

The study used the official x86-64 `cactus-bin-v3.0.0` release. Its official
release-asset checksum is verified by the installer.

```bash
cd workflows/03_graph_construction
environment/install_cactus_v3.0.0.sh /path/to/software
source /path/to/software/cactus-bin-v3.0.0/venv-cactus-v3.0.0/bin/activate
```

The installer downloads:

```text
https://github.com/ComparativeGenomicsToolkit/cactus/releases/download/v3.0.0/cactus-bin-v3.0.0.tar.gz
SHA-256: 2671bb3de22394c2dbc144c65d739793e9d126bc6cec0ea18b41473b5e311331
```

The original run used local binaries from this bundle rather than Docker or
Singularity. See `environment/software_versions.tsv` and
`environment/requirements.freeze.txt` for the complete recorded environment.

## 2. Arrange and verify the FASTA inputs

Set `ASSEMBLY_ROOT` to a directory with the relative paths in
`config/assemblies.tsv`. The expected layout begins as follows:

```text
$ASSEMBLY_ROOT/
├── CHM13/hap1/CHM13
├── GRCh38/hap1/GRCh38
├── KOREF1-G-TTAGGA/hap1/KOREF1-G-TTAGGA.1
├── KOREF1-G-TTAGGA/hap2/KOREF1-G-TTAGGA.2
├── KOREF2-G/hap1/KOREF2-G.1
└── ...
```

Inputs are uncompressed FASTA files. Confirm that files are complete and match
the study inputs:

```bash
export ASSEMBLY_ROOT=/path/to/6.change_to_pangenome_ID
scripts/checksum_inputs.py \
  --assembly-root "$ASSEMBLY_ROOT" \
  --output observed_input_checksums.tsv
diff -u config/input_checksums.tsv observed_input_checksums.tsv
```

For large shared filesystems, the same check can be submitted to SGE:

```bash
export REPRO_ROOT="$PWD"
export CHECKSUM_OUTPUT="$PWD/observed_input_checksums.tsv"
qsub -V scripts/checksum_inputs_sge.sh
```

The assembly IDs in the first seqfile column are significant and must not be
renamed. CHM13 and GRCh38 must remain `CHM13` and `GRCh38`, respectively.

## 3. Inspect or generate a seqfile

List the supported graphs:

```bash
scripts/make_seqfile.py --list-graphs
```

Generate the main graph seqfile without running Cactus:

```bash
scripts/make_seqfile.py \
  --graph KPanRef \
  --assembly-root "$ASSEMBLY_ROOT" \
  --output seqlist_KPanRef.tsv
```

The generated `KPanRef` seqfile contains 30 entries: two references followed by
28 Korean haplotypes. The manifest order is identical to the original run.

## 4. Run a graph

For a direct run on a machine where the Cactus environment is already active:

```bash
export ASSEMBLY_ROOT=/path/to/6.change_to_pangenome_ID
export RUN_ROOT=/path/to/minigraph-cactus-runs
scripts/run_graph.sh KPanRef
```

To resolve paths and inspect the complete command without starting Cactus, set
`DRY_RUN=1` and use an empty `RUN_ROOT`:

```bash
export DRY_RUN=1
export RUN_ROOT=/path/to/minigraph-cactus-dry-run
scripts/run_graph.sh KPanRef
cat "$RUN_ROOT/analysis/KPanRef/command.sh"
unset DRY_RUN
```

The exact common command is:

```bash
cactus-pangenome JOBSTORE SEQFILE \
  --outDir OUTDIR \
  --outName GRAPH_NAME \
  --reference CHM13 GRCh38 \
  --filter 3 \
  --haplo \
  --giraffe filter \
  --viz \
  --odgi \
  --chrom-vg clip filter \
  --chrom-og \
  --gbz clip filter full \
  --gfa clip full \
  --vcf \
  --vcfReference CHM13 GRCh38 \
  --mgCores 128 \
  --mapCores 32 \
  --consCores 128 \
  --indexCores 128
```

`run_graph.sh` records the fully resolved command, seqfile, versions, log, work
directory, and outputs beneath `RUN_ROOT`. Existing job stores and completed
output directories are not silently overwritten.

## 5. Submit with Sun Grid Engine

The original runs requested 128 slots from the SGE `smp` parallel environment.
Define the activation script so that each compute job enters the pinned Cactus
environment:

```bash
export ASSEMBLY_ROOT=/path/to/6.change_to_pangenome_ID
export RUN_ROOT=/path/to/minigraph-cactus-runs
export CACTUS_ACTIVATE=/path/to/software/cactus-bin-v3.0.0/venv-cactus-v3.0.0/bin/activate

scripts/submit_sge.sh KPanRef
```

Several independent graphs may be submitted together:

```bash
scripts/submit_sge.sh \
  KPanRef_no_KOREF1_G_TTAGGA \
  KPanRef_no_KOREF2_G \
  KPanRef_CHM13_GRCh38_KOREF1_G_TTAGGA \
  KPanRef_CHM13_GRCh38_KOREF2_G
```

Override `SGE_PE`, `TOTAL_CORES`, `MG_CORES`, `MAP_CORES`, `CONS_CORES`, or
`INDEX_CORES` only when adapting the workflow to another cluster. Changing these
values changes resource allocation but not graph membership or algorithmic
options.

## 6. Validate outputs

Every successful run performs a quick validation automatically. A deeper gzip
integrity check can be requested afterward:

```bash
scripts/verify_outputs.sh \
  KPanRef \
  "$RUN_ROOT/results/KPanRef" \
  --deep
```

The validator requires clipped and full GFA/GBZ files, CHM13- and
GRCh38-coordinate VCFs with indexes, and the PAF. When Cactus emits a
`succeeded.log` marker, it is also checked. If `bcftools` is active, the
validator confirms that both VCF indexes are readable.

## References

- Cactus v3.0.0 release: <https://github.com/ComparativeGenomicsToolkit/cactus/releases/tag/v3.0.0>
- Minigraph-Cactus documentation: <https://github.com/ComparativeGenomicsToolkit/cactus/blob/v3.0.0/doc/pangenome.md>
- Minigraph-Cactus paper: <https://doi.org/10.1038/s41587-023-01793-w>
