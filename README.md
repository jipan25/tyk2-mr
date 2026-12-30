# TYK2–RA RNA Evidence Reassessment (`r7` Analysis Code)

Analysis and verification scripts accompanying the manuscript:

> **From a shared genetic signal to a splice junction: reassessing RNA evidence at the *TYK2* locus in rheumatoid arthritis**  
> Author: Ziqi Yuan (Department of Rheumatology and Immunology, Heping Hospital Affiliated to Changzhi Medical College, Changzhi, Shanxi, China)

This repository/package contains **clean, portable analysis code and documentation** for the `r7` revision (replacing the earlier `v0.1.0` MR-only release, which does not cover the long-read, synovial, native-monocyte-read, GEUVADIS, and MacroMap junction analyses).

## Package Structure

| Directory | Scope | Key Scripts |
| :--- | :--- | :--- |
| `scripts/01_signal_colocalization/` | eQTL Catalogue r8 extraction, GAinS L1 signal-level colocalization, imputation-quality retention, and matched-window sensitivity (Python + independent R `coloc` verification) | `analyse.py`, `matched.py`, `verify.R`, `extract.py`, `screen.py` |
| `scripts/02_long_read_structure/` | Ordered internal splice-junction comparison across txrevise, TRAILS, and `GSE202329` long-read immune-cell models | `check.py`, `trails.py`, `compare.py`, `lymph.py`, `order.py` |
| `scripts/03_synovial_and_geuvadis/` | Synovial biopsy (`GSE89408`, `GSE97165`) junction detection and population-stratified GEUVADIS / 1000 Genomes `P1104A` carrier comparison | `validate.py`, `control.py`, `check.py`, `fetch.py`, `query.js` |
| `scripts/04_native_monocyte_reads/` | `GSE297994` native monocyte RNA alignment, 8-bp anchor counting, anchor sensitivity, and post-hoc local path realignment (`local_recheck/`) | `pipeline.py`, `count.py`, `final_qc.py`, `anchor_diagnostic.py`, `local_recheck/realign.py` |
| `scripts/05_macromap_context/` | MacroMap 24-condition `rs34536443` / exon 23–25 junction audit and matched 106-pair denominator comparison | `counts.js`, `public_region.js`, `macro.py`, `marker.py` |
| `scripts/06_figures_and_verification/` | Publication figure generation (Figures 1–4) and automated numerical/consistency verifiers | `figures.py`, `verify_results.py`, `verify_offline.py` |

## Environment Setup

1. **Python** (tested with Python 3.11):
   ```sh
   python3 -m venv .venv
   source .venv/bin/activate
   python3 -m pip install -r requirements.txt
   ```
2. **R and CLI tools** (for optional `coloc` R cross-checks, `tabix` extraction, and native-read alignment): see [ENVIRONMENT_R.txt](ENVIRONMENT_R.txt).
3. **Environment variables** (portable overrides; no local workstation paths are hardcoded):
   - `TABIX_BIN`: path to `tabix` binary if not on `PATH` (used by `03_synovial_and_geuvadis/fetch.py` and `05_macromap_context/marker.py`).
   - `GRCH38_FASTA`: path to `Homo_sapiens.GRCh38.dna.primary_assembly.fa.gz` (used by `04_native_monocyte_reads/local_recheck/realign.py`).

## Data Availability & Privacy Boundaries

- All upstream datasets are publicly available from their original repositories; see [DATA_SOURCES.md](DATA_SOURCES.md) for accessions, release versions, URLs, and terms of use.
- This package intentionally excludes third-party summary tables not cleared for redistribution, raw BAM/FASTQ alignments, read names/sequences, individual genotypes, sample linkage keys, credentials, and internal review records.
- File integrity checksums for every file in this package are recorded in [MANIFEST.sha256](MANIFEST.sha256).

## Licensing and Disclosure

- Original code is licensed under the [MIT License](LICENSE). Third-party data and annotations retain their upstream licenses.
- AI coding assistants were used to assist code structuring, verification scripts, and documentation; scientific decisions and interpretation remain the sole responsibility of the author.
