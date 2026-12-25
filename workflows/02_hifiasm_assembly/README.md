# Reproducing the K-PanRef hifiasm assemblies

This directory reproduces the hifiasm step used to assemble the 13 newly
sequenced Korean genomes in K-PanRef. The original commands were reconstructed
from the completed job scripts and logs, not inferred from output filenames.
All 13 logs report hifiasm `0.25.0-r726`.

Sequence reads, parental k-mer databases, assembly graphs, FASTA files, and run
logs are deliberately not stored in this repository. This workflow only
contains portable scripts, environment specifications, and path templates.

## Assembly strategies

| Strategy | Samples | hifiasm phasing input |
| --- | --- | --- |
| Trio | `KOREF-S2`, `KU10K-06200` | paternal and maternal yak databases (`-1`, `-2`) |
| Hi-C-assisted | `KU10K-01224`, `KU10K-05453`, `KU10K-05470`, `KU10K-05697`, `KU10K-05960`, `KU10K-06201`, `KU10K-06203`, `KU10K-06204` | paired Hi-C reads (`--h1`, `--h2`) |
| Standard HiFi+ONT-UL | `KU10K-06205`, `KU10K-06206`, `KU10K-06207` | no trio or Hi-C phasing input |

All strategies used PacBio HiFi reads as the positional input and ONT
ultra-long reads through `--ul`. The third strategy is called `standard` in
the scripts: it is a diploid hifiasm assembly without external trio or Hi-C
phasing data, not a haploid assembly.

## Exact commands used in the study

The output prefix ended in `.fasta` in the historical jobs. hifiasm treats
this value as a prefix, so its graph outputs have names such as
`SAMPLE.fasta.dip.hap1.p_ctg.gfa`.

Trio-phased:

```bash
hifiasm -o OUTDIR/SAMPLE.fasta -t150 \
  -1 PATERNAL.yak \
  -2 MATERNAL.yak \
  --ul ONT_UL.fastq.gz \
  HIFI.fastq.gz
```

Hi-C-assisted:

```bash
hifiasm -o OUTDIR/SAMPLE.fasta -t150 \
  --h1 HIC_R1.fastq.gz \
  --h2 HIC_R2.fastq.gz \
  --ul ONT_UL.fastq.gz \
  HIFI.fastq.gz
```

Standard HiFi+ONT-UL:

```bash
hifiasm -o OUTDIR/SAMPLE.fasta -t150 \
  --ul ONT_UL.fastq.gz \
  HIFI.fastq.gz
```

No other hifiasm options were present in the original commands; all remaining
settings therefore use the defaults from hifiasm `0.25.0-r726`.

## Input state

The hifiasm jobs consumed already processed, gzip-compressed FASTQ files:

- PacBio Revio HiFi reads had been merged, deduplicated, adapter-filtered, and
  trimmed by 100 bp from each end.
- ONT PromethION ultra-long reads had been merged, deduplicated, filtered, and
  trimmed by 500 bp from each end.
- Hi-C jobs used paired reads after fastp processing.
- Trio jobs used parental yak databases generated with `yak count -b37 -t 31`.

The read-processing code is maintained separately under
[`../01_read_processing`](../01_read_processing/README.md).
`make_parental_yak.sh` is included here because the resulting databases are
direct hifiasm inputs.

## Software and compute environment

Create the portable software environment with conda or mamba:

```bash
cd workflows/02_hifiasm_assembly
mamba env create -f environment/environment.yml
conda activate kpanref-hifiasm
```

The historical assembly logs recorded:

- hifiasm `0.25.0-r726` for all 13 assemblies;
- yak `0.1-r69-dirty` for parental k-mer counting;
- Sun Grid Engine (SGE), `smp` parallel environment, 150 slots per assembly;
- execution on the `Abe`, `Crane`, `Monkey`, and `Otter` compute nodes;
- peak RSS values from 163.759 to 291.887 GB.

The original SGE scripts did not contain an explicit memory resource request.
For a new run, use a node with at least 320 GB available memory and express
that requirement with the resource name used by the local cluster. The exact
historical operating-system release was not printed in the job logs. See
`environment/software_versions.tsv` and
`environment/execution_environment.tsv` for provenance and the distinction
between observed and recommended settings.

The conda environment uses the released yak `0.1` package. The original yak
binary identified itself as a locally modified (`dirty`) revision, so it
cannot be reconstructed byte-for-byte from a public package; the exact
observed revision is retained in the version table.

## Configure inputs

Copy the complete 13-sample template outside the Git checkout and replace each
`/path/to/...` value with the corresponding local file. A literal `.` denotes
an input that is not applicable to that strategy.

```bash
cp config/samples.template.tsv /path/to/samples.tsv
```

The manifest columns are:

```text
sample_id  mode  hifi_fastq  ont_ul_fastq  paternal_yak  maternal_yak  hic_r1  hic_r2
```

Accepted modes are `trio`, `hic`, and `standard`. Input paths may be absolute
or relative to the directory containing the manifest. Paths cannot contain
tabs or newlines.

If parental databases have not yet been made, generate each one as follows:

```bash
scripts/make_parental_yak.sh \
  /path/to/parent.fastq.gz \
  /path/to/parent.yak \
  31
```

## Run locally

Activate the environment, choose an output root, and run one manifest entry:

```bash
export RUN_ROOT=/path/to/hifiasm-runs
scripts/run_sample.sh /path/to/samples.tsv KOREF-S2
```

The wrapper verifies the hifiasm version and required inputs, records the
resolved command and run metadata, refuses to overwrite existing assembly
graphs, validates the two haplotype GFA files, and converts their segment
records to FASTA.

To inspect the resolved command without assembling, use:

```bash
DRY_RUN=1 scripts/run_sample.sh /path/to/samples.tsv KOREF-S2
cat "$RUN_ROOT/analysis/KOREF-S2/command.sh"
```

Version mismatches fail by default. `ALLOW_VERSION_MISMATCH=1` is available
only for deliberate compatibility testing and does not reproduce the study
environment.

## Submit with Sun Grid Engine

Submit all rows in the manifest:

```bash
export RUN_ROOT=/path/to/hifiasm-runs
scripts/submit_sge.sh /path/to/samples.tsv
```

Or submit selected samples:

```bash
scripts/submit_sge.sh /path/to/samples.tsv KOREF-S2 KU10K-06200
```

The defaults reproduce the historical `smp` request of 150 slots. They may be
adapted to another cluster:

```bash
export SGE_PE=smp
export THREADS=150
export SGE_RESOURCE='mem_free=320G'  # replace with the site's resource syntax
scripts/submit_sge.sh /path/to/samples.tsv
```

Do not set `h_vmem=320G` blindly: on some SGE installations `h_vmem` is
interpreted per slot. Ask the cluster administrator which memory resource is
node-wide before applying a value to a 150-slot job.

If activation is not inherited by compute jobs, set the activation script:

```bash
export HIFIASM_ACTIVATE=/path/to/miniconda3/etc/profile.d/conda.sh
export HIFIASM_ENV_NAME=kpanref-hifiasm
scripts/submit_sge.sh /path/to/samples.tsv
```

## Outputs

Each sample is written below `RUN_ROOT`:

```text
hifiasm-runs/
├── analysis/SAMPLE/
│   ├── command.sh
│   ├── hifiasm.stderr
│   ├── hifiasm.stdout
│   └── run_metadata.tsv
└── results/SAMPLE/
    ├── SAMPLE.fasta.*.hap1.p_ctg.gfa
    ├── SAMPLE.fasta.*.hap2.p_ctg.gfa
    └── fasta/
        ├── SAMPLE.hap1.fasta
        └── SAMPLE.hap2.fasta
```

The mode-specific GFA infix is `dip` for trio, `hic` for Hi-C, and `bp` for
standard assembly. `gfa_to_fasta.sh` converts only `S` records with embedded
sequence and fails if a graph contains no such records.

These are raw nuclear hifiasm outputs. Mitochondrial assembly integration,
contaminant/adaptor masking, later correction, and assembly QC are downstream
steps and are not performed by this directory.

## Directory contents

- `config/samples.template.tsv`: all 13 samples and their assembly strategy.
- `environment/environment.yml`: portable pinned software environment.
- `environment/software_versions.tsv`: observed and reproduction versions.
- `environment/execution_environment.tsv`: historical scheduler and resource
  observations.
- `scripts/run_sample.sh`: resolves and runs one manifest row.
- `scripts/run_hifiasm.sh`: validates inputs and executes the exact mode-specific
  hifiasm command.
- `scripts/submit_sge.sh` and `scripts/sge_job.sh`: SGE submission wrappers.
- `scripts/make_parental_yak.sh`: reproduces parental yak counting.
- `scripts/gfa_to_fasta.sh`: converts hifiasm GFA segment records to FASTA.
- `scripts/verify_outputs.sh`: validates mode-specific haplotype graphs.
- `tests/test_workflow.sh`: dependency-free smoke test with a mock hifiasm
  executable.

## Reference

- hifiasm: <https://github.com/chhylp123/hifiasm>
- yak: <https://github.com/lh3/yak>
