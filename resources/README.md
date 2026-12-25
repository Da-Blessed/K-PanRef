# Data and released files

Large biological inputs and generated outputs are not stored in this Git
repository.

| Resource | Accession or link | Used by |
| --- | --- | --- |
| Raw sequence reads | Korea Sequence Read Archive `KAP242397` at <https://kbds.re.kr/KRA> | read processing and assembly |
| Final assembly FASTA files | Korea Nucleotide Sequence Archive `KAP242400` at <https://kbds.re.kr/KNA> | graph construction |
| Released K-PanRef graph files | [Zenodo 10.5281/zenodo.20810335](https://doi.org/10.5281/zenodo.20810335) | Panacus and downstream analysis |

Do not copy downloaded FASTQ, FASTA, GFA, GBZ, VCF, or index files into the
repository. Keep them in a separate data directory and point workflow
manifests or environment variables at those paths.

Workflow-specific integrity information is stored next to the workflow:

- `workflows/03_graph_construction/config/input_checksums.tsv` contains sizes
  and SHA-256 values for the graph-construction FASTA inputs.
- `workflows/04_pangenome_growth/config/input_gfa.sha256` identifies the GFA
  used for the Panacus analysis.
