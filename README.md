# K-PanRef
## Introuction
The first graph-based Korean Pangenome Reference constructed by 13 haplotype-phased Korean genome assemblies and KOREF1-G-TTAGGA, the first complete Korean reference genome.  

&nbsp;

## Files
Minigraph-Cactus output files of the K-PanRef are available at zenodo.  

https://doi.org/10.5281/zenodo.20810335

The complete graph-construction workflow, including the ordered input manifest,
exact Cactus v3.0.0 environment, command-line options, local runner, Sun Grid
Engine submission wrapper, and output validation, is available in
[`src/minigraph_cactus`](src/minigraph_cactus/README.md).

The revised, order-independent pangenome-growth analysis using Panacus v0.4.2,
including the trio-offspring exclusion, exact quorum curves, 100-order
sensitivity analysis, observed result tables, and revised Figure 1 script, is
available in [`src/panacus`](src/panacus/README.md).

The reproducible hifiasm assembly workflow, including the three phasing
strategies, exact hifiasm version and options, input manifest template, SGE
submission wrapper, and GFA-to-FASTA conversion, is available in
[`src/hifiasm`](src/hifiasm/README.md).

&nbsp;

## Data
The raw sequence data reported in this project have been deposited in the Korea Sequence Read Archive (KRA) in Korea Bioinformation Center, Korea Research Institute of Bioscience and Biotechnology (KAP242397) that are publicly accessible at 

https://kbds.re.kr/KRA.

&nbsp;

The nucleotide sequence data (.fasta) reported in this project have been deposited in the Korea Nucleotide Sequence Archive (KNA) in Korea Bioinformation Center, Korea Research Institute of Bioscience and Biotechnology (KAP242400) that are publicly accessible at 

https://kbds.re.kr/KNA. 

&nbsp;

## Publication

&nbsp;

## Contact
Correspondence to Jong Bhak (jong.bhak@gmail.com)  
