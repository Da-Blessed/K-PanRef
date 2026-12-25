# Figure scripts

All figure programs accept command-line paths and use a headless Matplotlib
backend, so they can run on an HPC compute node without a display.

## Environment

```bash
conda env create -f figures/environment.yml
conda activate kpanref-figures
```

## Packaged-input example

Figure 1 can be reproduced directly from compact tables committed with the
Panacus workflow:

```bash
python figures/scripts/figure1.py \
  --graph-stats workflows/04_pangenome_growth/results/figure1/graph_stats.tsv \
  --growth-summary workflows/04_pangenome_growth/results/exact_chm13_nonreference/stacked_growth.summary.tsv \
  --output-prefix figure-output/figure1
```

The program writes SVG, PDF, and 300-dpi PNG files.

## Script inputs

| Script | Required command-line inputs |
| --- | --- |
| `figure1.py` | graph-statistics TSV, Panacus growth-summary TSV, output prefix |
| `figure2.py` | per-sample variant TSV, K-PanRef/CPC/HPRC AnnotSV TSVs, Venn-count TSV, output SVG |
| `figure3.py` | per-sample variant TSV, Control/MI AnnotSV TSVs, Venn-count TSV, output SVG |
| `supplementary_figure1.py` | read-QC TSV and output path |
| `supplementary_figure2.py` | assembly-statistics TSV and output SVG |
| `supplementary_figure3.py` | per-sample graph-length TSV and output SVG |
| `supplementary_figure4.py` | per-chromosome graph-statistics TSV and output SVG |
| `supplementary_figure5.py` | per-sample chromosome-length TSV and output SVG |
| `supplementary_figure6.py` | K-PanRef/CPC/HPRC AnnotSV TSVs and output SVG |
| `supplementary_figure7.py` | ShinyGO enrichment CSV and output SVG |
| `supplementary_figure8.py` | Control/MI AnnotSV TSVs and output SVG |

Every program exposes its exact flags through `--help`, for example:

```bash
python figures/scripts/figure2.py --help
python figures/scripts/supplementary_figure6.py --help
```

Only compact Figure 1 input tables are currently distributed in Git. Other
figure scripts are executable, but their analysis tables must be supplied by
the corresponding upstream analysis.
