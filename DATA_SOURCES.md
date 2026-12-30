# Public Data Sources and Redistribution Policy

This package distributes **original analysis and verification code only**. Third-party datasets, summary statistics, transcript annotations, raw sequencing reads, and genotype-linked resources are **not redistributed** here and remain governed by their original providers' licenses and terms of use.

Users wishing to rerun upstream modules must obtain the required inputs directly from the official public sources listed below.

## 1. Disease GWAS and Fine-Mapping Summary Statistics

| Resource | Identifier / Release | Access URL | Notes |
| :--- | :--- | :--- | :--- |
| FinnGen RA GWAS & SuSiE fine-mapping | Release 13 (`M13_RHEUMA`, `RHEUMA_SEROPOS_STRICT`) | https://www.finngen.fi/en/access_results | Public summary statistics & fine-mapping release; subject to FinnGen data-use terms. |
| Ishigaki et al. European RA GWAS | `GCST90132223` (all RA), `GCST90132226` (seropositive RA) | https://www.ebi.ac.uk/gwas/ | GWAS Catalog summary statistics (GRCh37 coordinates lifted/matched as documented in scripts). |

## 2. Molecular QTL and Splicing Resources

| Resource | Identifier / Release | Access URL | Notes |
| :--- | :--- | :--- | :--- |
| eQTL Catalogue | Release 7 (discovery) & Release 8 (reprocessed follow-up, incl. GAinS `QTD001274`, BLUEPRINT, GTEx, Nassiri, etc.) | https://www.ebi.ac.uk/eqtl/Data_access/ | txrevise event usage, gene expression, and SuSiE credible-set / LBF tables. |
| txrevise Ensembl105 / CAGE25 annotation | Zenodo `6499127` | https://doi.org/10.5281/zenodo.6499127 | Frozen transcript-event coordinates used to inspect exon 23–25 junction structure. |
| eQTLGen | Whole-blood cis-eQTL summary statistics | https://www.eqtlgen.org/cis-eqtls.html | Historical supportive expression-proxy context. |
| MacroMap sQTL | Wellcome Sanger Institute FTP (`Ctrl_24`, `sLPS_24`, 24 macrophage conditions) | https://ftp.sanger.ac.uk/pub/project/humgen/summary_statistics/macromap_sqtl/FTP/ | Published macrophage sQTL summary statistics, colocalization, and phenotype tables. |

## 3. Long-Read Transcriptome Models

| Resource | Identifier / Release | Access URL | Notes |
| :--- | :--- | :--- | :--- |
| TRAILS immune-cell long-read atlas | Inamo et al., *Nature Communications* 2024 | https://doi.org/10.1038/s41467-024-48615-4 | Published immune-cell isoform models and counts. |
| Lymphocyte reference transcriptomes | NCBI GEO `GSE202329` (Woolley et al., *G3* 2022) | https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE202329 | NK and B cell long-read transcript annotations (reduced & filtered). |

## 4. Synovial Biopsies, Native Monocyte RNA Reads, and Genotype-Linked Cell Lines

| Resource | Identifier / Release | Access URL | Notes |
| :--- | :--- | :--- | :--- |
| Synovial RNA-seq compilations | NCBI GEO `GSE89408`, `GSE97165` via Snaptron / recount3 | https://snaptron.cs.jhu.edu/data.html | Aggregate junction counts only; no raw reads redistributed. |
| Native monocyte direct RNA sequencing | NCBI GEO `GSE297994` (6 libraries, 3 healthy donors) | https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE297994 | Raw FASTQ reads obtained from NCBI SRA; requires GRCh38 primary assembly FASTA (`GRCH38_FASTA`). No raw alignments, read IDs, or sequences are exported. |
| GEUVADIS lymphoblastoid cell lines & 1000 Genomes genotypes | ENA `ERP001942` + IGSR 1000 Genomes Phase 3 | https://www.internationalgenome.org/1000-genomes-summary/ | Public sample-identifier linkage run locally; individual genotypes and crosswalk tables are not redistributed. |

## 5. Redistribution Safeguards

- No individual-level genotypes, sample linkage crosswalks, raw BAM/FASTQ alignments, read names, nucleotide sequences, credentials, or internal review records are included in this release.
- Original project code is released under the MIT License (`LICENSE`). Third-party datasets retain their respective upstream licenses and terms.
