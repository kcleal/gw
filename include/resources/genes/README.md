# Gene names built into GW

Used to find a gene by name when no open track has it (`src/gene_names.cpp`). About 28,000 genes for each
assembly: name, chromosome, start, end and strand, as compressed text (`gzip -dc hg38.genes.gz`).

| File | Genome | Source |
|---|---|---|
| `hg38.genes.gz` | GRCh38 | [GENCODE](https://www.gencodegenes.org) release 47, basic annotation |
| `hs1.genes.gz` | T2T-CHM13v2.0 | [NCBI RefSeq](https://www.ncbi.nlm.nih.gov/refseq/), GCF_009914755.1-RS_2024_08 |
| `hg19.genes.gz` | GRCh37 | NCBI RefSeq as given by UCSC, `ncbiRefSeq` of 2021-05-17 |

The mitochondrial genes of all three are GENCODE's, with their places on the chrM of UCSC's hg19 (NC_001807)
and of CHM13 (CP068254.1) worked out by aligning those sequences to hg38's.

`make_genes.py` makes the files and says what is kept.
