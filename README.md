# PDAC AsPC-1/SUIT-2 SCENIC+ Analysis — Code Repository

Code supporting the SCENIC+ regulatory-network analysis of AsPC-1 and SUIT-2 PDAC cell
lines (and the matched organoid comparison), as presented in the thesis SCENIC+ chapter.

This repo has two parts:

- `hpc_pipeline/` — SLURM scripts that ran on the CRUK CI cluster: raw 10x multiome
  processing (Cell Ranger ARC), cisTarget motif database construction, and the SCENIC+
  Snakemake pipeline itself.
- `notebooks/` — Jupyter notebooks that took SCENIC+ output and turned it into the
  downstream analysis, candidate gene ranking, sensitivity analysis and thesis figures.

## Pipeline at a glance

1. **Cell Ranger ARC count** (per sample; `hpc_pipeline/01_cellranger_arc_counts/`) —
   generates per-cell RNA + ATAC matrices from raw 10x multiome reads.
2. **Combine samples** (`notebooks/working/01_combine_aspc1_suit2_samples.ipynb`) — merges
   AsPC-1 and SUIT-2 into one joint object (union peak set, matched barcodes) so they can
   be run through SCENIC+ together and compared directly.
3. **Topic modelling / chromatin QC** (`notebooks/working/02...`, `03...`) — pycisTopic LDA
   topic allocation and topic binarisation / differential accessibility QC on the combined
   ATAC object.
4. **cisTarget database build** (`hpc_pipeline/02_cistarget_database/`) — builds the motif
   ranking database for the combined and per-sample regions, required by SCENIC+.
5. **SCENIC+ run** (`hpc_pipeline/03_scenicplus_runs/`) — the Snakemake SCENIC+ pipeline
   itself, run for the combined AsPC-1/SUIT-2 object and separately for the combined
   organoid object.
6. **Cluster balancing, adata assembly, provenance audit**
   (`notebooks/working/04...`, `05...`, `06...`) — rebalances shared clusters so each
   contains both cell lines, builds the adata object used for candidate ranking, and
   independently audits/reproduces the shared-cluster populations for stability
   (this is the notebook behind the "matched-state core" and stability-audit language in
   the chapter).
7. **SCENIC+ downstream / regulon analysis** (`notebooks/working/07...`) — eRegulon
   dimensionality reduction, specificity scores, enrichment plotting on the SCENIC+ mudata
   output.
8. **Candidate resistance scoring** (`notebooks/working/08...` through `12...`) — the
   iterative build-up of the `CandidateResistanceScore`: an initial validated
   re-analysis (08), the curated eRegulon-variant methodology and its first sensitivity
   pass (09), a global whole-cell-line version of the score (10), the corrected/final
   downstream reanalysis on the frozen matched-state core (11), and the final candidate
   table integrating the organoid cross-model comparison (12, → thesis Figures 12–13).
9. **Sensitivity / robustness analysis** (`notebooks/working/13...`) — the 28-specification
   gene-level sweep and 42-specification TF-programme sweep reported in the thesis
   sensitivity sections; this notebook generates the two rank-stability figures actually
   embedded in the chapter (`SCENIC_Chapter_media/image13.png`, `image14.png`).
10. **Final thesis figures** (`notebooks/working/14...`, `15...`, `16...`) — generates the
    main figure panels (composition, marker dot plot, TF-expression concordance,
    region-support bars, cross-model summary), the Figure 7 volcano plot, and pulls the
    specific numbers quoted in the chapter text.

See `hpc_pipeline/README.md` and `notebooks/README.md` for per-file detail.




## Additions (December 2026)

The repository now covers all three results chapters of the thesis:

- `notebooks/chapter3_final/`: the final Chapter 3 analysis after the HVG correction (corrected 363-cell population), external checks (CCLE, GDSC/CTRPv2, CDKN2B locus), the library-2 hold-out, the dissociation-stress check, and the final figure notebooks. Where these overlap with `notebooks/working/` 11–15, these are the versions behind the thesis.
- `notebooks/organoid/`: the Chapter 4 organoid (C25 vs 06A) pipeline, from sample combination to the final tables and figures.
- `chapter5/`: the Chapter 5 primary-tumour analysis (GSE124229/GSE124230), recovered pipeline, tool log and result tables.
- `figures/`: standalone figure sources (Figure 3.1 TikZ, Figure 3.2 script).
- `appendix_c/`: the gemcitabine dose–response refit (Appendix C).

Notebooks are committed with their outputs, which record the counts and checks quoted in the thesis.
