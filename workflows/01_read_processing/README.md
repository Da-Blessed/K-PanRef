# Read-processing utilities

These command-line utilities were adapted from code used in the study
“Telomere-to-Telomere Accurate and Gapless Korean Standard Reference Genome”
(bioRxiv, 2025). The original implementation is available from
<https://github.com/Yoonsung1203>.

This directory is a utility collection, not a single end-to-end cohort
workflow. Supply explicit input and output paths and keep large FASTQ and
pickle files outside the Git checkout.

## Environment

```bash
cd workflows/01_read_processing
conda env create -f environment/environment.yml
conda activate kpanref-read-processing
```

The exact historical Python package build was not recorded. The supplied
environment is a compatible, portable environment for these scripts and is
labelled as such rather than presented as an observed historical freeze.

## Utilities

| Script | Purpose | Key arguments |
| --- | --- | --- |
| `remove_duplicated_fastq_reads.py` | remove duplicated FASTQ records | `--input`, `--out` |
| `trim_fastq.py` | trim fixed bases from both read ends | `--input`, `--out`, `--trim_front`, `--trim_end`, `--min_length`, `--is_gzip` |
| `get_read_stats_as_pickle.py` | calculate read-length, quality, and k-mer summaries | `--input`, `--out`, `--n_cpu`, quality thresholds, `--is_gzip` |
| `plot_read_stats.py` | plot summaries from the statistics pickle | `--input`, `--check_length` |

Inspect all optional arguments with, for example:

```bash
python trim_fastq.py --help
python get_read_stats_as_pickle.py --help
```

## Study input state passed to hifiasm

The downstream assembly commands used merged, deduplicated, and filtered
reads. PacBio HiFi reads were trimmed by 100 bp from each end, and ONT
ultra-long reads were trimmed by 500 bp from each end. See
[`../02_hifiasm_assembly`](../02_hifiasm_assembly/README.md) for the exact
assembly inputs and commands.
