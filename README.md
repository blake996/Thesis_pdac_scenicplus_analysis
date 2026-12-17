# Single-cell multiomic characterisation of regulatory states in pancreatic ductal adenocarcinoma

Analysis code for the PhD thesis of Ryan Blake (CRUK Cambridge Institute, University of Cambridge, 2027).

The thesis applies single-cell multiome profiling (paired RNA and ATAC) and enhancer-driven
gene regulatory network inference with SCENIC+ in three settings: two PDAC cell lines that
differ in baseline gemcitabine sensitivity, a donor-matched pair of primary- and
metastasis-derived organoids, and malignant cells sorted from primary tumours.

## What is here, by chapter

| Thesis chapter | Directory | Contents |
|---|---|---|
| Chapter 3 — cell lines (AsPC-1, SUIT-2) | `notebooks/working/`, `notebooks/chapter3_final/` | `working/` holds the original pipeline, numbered in analysis order. `chapter3_final/` holds the analyses behind the final chapter, after the feature-selection correction |
| Chapter 4 — organoids (C25, 06A) | `notebooks/organoid/` | Peak union and matrix construction, topic modelling, region sets and DARs, eRegulon analysis, sensitivity analyses, chapter tables and figures |
| Chapter 5 — primary tumours | `chapter5/` | Recovered analysis pipeline, full tool log, audit notes and result tables for the matched-null preservation test |
| Appendix C — gemcitabine assay | `appendix_c/` | Dose–response refit in R |
| Figures | `figures/` | Standalone figure sources not tied to one notebook |
| All chapters — upstream processing | `hpc_pipeline/` | SLURM scripts for Cell Ranger ARC, cisTarget database construction and the SCENIC+ Snakemake runs |
| Superseded work | `notebooks/legacy/` | Earlier drafts and superseded methodology, kept for provenance |

`notebooks/README.md` describes every notebook individually, including which figure or table each
one produces and which were superseded.

## Important: these are run records, not a turnkey pipeline

Notebooks are committed **with their outputs**, because those outputs are the provenance for the
numbers reported in the thesis — cell counts, region counts, gate results and parameter values can
be read directly from them without re-running anything.

They will not execute as they stand. Paths are absolute and point at the CRUK CI cluster, and the
raw data are not in this repository (see Data availability). Treat the code as the record of what
was done and the basis for reimplementation, not as a package to install and run.

## Environment

The analyses ran in a single conda environment on the CRUK Cambridge Institute HPC.

| Software | Version |
|---|---|
| Cell Ranger ARC | 2.0.2 (reference `refdata-cellranger-arc-GRCh38-2024-A`) |
| SCENIC+ | 1.0a2 |
| pycisTopic | 2.0a0 |
| pycistarget | 1.1 |
| Snakemake | 8.5.5 |
| Python | 3.11.13 |
| Scanpy | 1.11.5 |
| anndata | 0.11.4 |
| mudata | 0.3.3 |
| harmonypy | 0.0.9 |
| leidenalg | 0.10.2 |
| SciPy / statsmodels | 1.12.0 / 0.14.5 |
| R (Appendix C) | 4.6.1, with `minpack.lm` |

SCENIC+ and pycisTopic are pre-release versions, and defaults changed between SCENIC+ releases,
so the parameters reported in the thesis belong to these releases specifically.

The Chapter 3 SCENIC+ run (27 November 2025) predates a February 2026 environment update and used
Scanpy 1.9.8, anndata 0.10.8 and mudata 0.2.4. Package versions before November 2025 were not
recorded.

The cisTarget motif databases were built *de novo* on each dataset's own peak set using
[create_cisTarget_databases](https://github.com/aertslab/create_cisTarget_databases) (commit
`304d5dc`), with 1 kb of flanking background sequence.

## Data availability

Raw sequencing data and processed matrices for the six multiome libraries are not in this
repository. They will be deposited in a public repository on publication, with the organoid data
under controlled access if required by the terms of the HCMI models. Until then they are available
from the author on request.

Public datasets used: DepMap Public 26Q1, GDSC1 and GDSC2 (release 8.4), CTRPv2, and GEO accessions
GSE124229 and GSE124230.

## Pipeline order

1. `hpc_pipeline/01_cellranger_arc_counts/` — Cell Ranger ARC count, per library
2. Sample combination and peak-set construction — `notebooks/working/01...` (cell lines),
   `notebooks/organoid/combining_primary_metastasis.ipynb` (organoids)
3. Topic modelling and binarisation — `notebooks/working/02...`, `03...`;
   `notebooks/organoid/LDA_Allocation_organoid_combined.ipynb`,
   `saving_LDA_allocation_object.ipynb`, `Topic_binarisation_DAR_and_motif_enrichment.ipynb`
4. `hpc_pipeline/02_cistarget_database/` — motif database construction
5. `hpc_pipeline/03_scenicplus_runs/` — SCENIC+ Snakemake workflow
6. Downstream analysis, candidate scoring, sensitivity analyses and figures — see the per-chapter
   directories above

## Citing this repository

Blake R. *Single-cell multiomic characterisation of regulatory states in pancreatic ductal
adenocarcinoma.* PhD thesis, University of Cambridge, 2027.

<!-- Add the Zenodo DOI badge here once a release is minted. -->

## Licence

<!-- TODO: choose one. Without a licence file, default copyright applies and others cannot
     legally reuse the code. MIT is the usual choice for analysis code; CC BY 4.0 suits
     documentation and figures. -->
