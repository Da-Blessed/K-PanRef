# K-PanRef workflows

The numbered directories follow the order in which the major analyses were
performed. Run commands from inside the selected workflow directory unless its
README says otherwise.

| Directory | Scope | Environment | Scheduler support |
| --- | --- | --- | --- |
| `01_read_processing` | FASTQ deduplication, trimming, and read statistics | `environment/environment.yml` | utility scripts; scheduler-neutral |
| `02_hifiasm_assembly` | 13 hifiasm assemblies using three phasing strategies | `environment/environment.yml` | local and SGE |
| `03_graph_construction` | five documented Minigraph-Cactus graphs | official Cactus installer and frozen environment records | local and SGE |
| `04_pangenome_growth` | exact Panacus growth and 100-order sensitivity analysis | `environment/environment.yml` | local and SGE |
| [`05_vcf_comparison`](05_vcf_comparison/README.md) | CHM13 VCF preprocessing, small-variant overlap, SV benchmarking, and annotation | `environment/environment.yml`; AnnotSV installed separately | local and SGE |

Large inputs and generated run directories should remain outside the Git
checkout. Each workflow accepts explicit input and output paths so it can be
run on local storage or an HPC shared filesystem.
