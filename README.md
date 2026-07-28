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

## Known gaps / things to check before treating this as complete

- **Missing Cell Ranger ARC count scripts for the samples actually used downstream.**
  The count scripts present are for `aspc1_2` / `suit2_2` (and the two organoid samples),
  but the combined analysis and cisTarget database scripts are all built on
  `aspc1_1` / `suit2_1` (see `combined_aspc1_1_suit2_1` paths throughout). The count
  scripts for the `_1` replicates don't appear to be among the files pulled from the
  cluster — worth checking whether they exist elsewhere, or whether `_2` was an
  earlier/repeat run that got superseded once `_1` was generated.
- **`006_target_genes.ipynb`** (kept in `legacy/` as
  `LEGACY_target_gene_scoring_early_method.ipynb`) is explicitly described in
  `notebooks/working/10_global_whole_cell_line_resistance_scores.ipynb` as an earlier,
  superseded per-cell-type scoring approach ("not 006's form..."), in favour of the
  curated eRegulon-variant methodology used from notebook 08 onward. Flagging in case any
  of its per-cell-type results are still wanted for the thesis.
- **`notebooks/working/09_eRegulon_variant_methodology_and_v1_sensitivity.ipynb`**
  (originally `Untitled1.ipynb`) establishes the "curated eRegulon-variant" methodology
  that later notebooks (08, 10, 13) explicitly build on and cite as validated — so it's
  kept as working, not legacy — but its own rank-stability plot output (an early,
  gene-only version) was superseded by notebook 13's more complete version. Worth a
  proper filename/title once you're happy with the above.
- **Two near-identical sensitivity analysis notebooks existed**
  (`candidateresistance_sensitivity_analysis.ipynb` and
  `candidateresistancescore_sensitivity_analysis.ipynb`). Only the first produces the
  exact plot titles/filenames matching the figures embedded in the thesis chapter
  (`image13.png`, `image14.png`), so that one is `13_candidate_and_TF_sensitivity_analysis_FINAL.ipynb`
  in `working/`; the second is filed under `legacy/` as an alternate draft. Worth a
  second pair of eyes to confirm before deleting the legacy copy for good.
- **`LEGACY_alternate_figure_draft_CandidateAssociationScore.ipynb`** (originally
  `016_figure_plotting_post_crissi.ipynb`) uses its own figure numbering and a
  differently-named score (`CandidateAssociationScore`, not `CandidateResistanceScore`),
  and references a "209-cell matched core" rather than the 231/185-cell cluster 4 used in
  the current chapter draft. This looks like an earlier chapter-structure iteration
  (possibly pre-supervisor-feedback, given the filename) rather than a dead end — check
  whether any of its panels (e.g. the eRegulon network figure) are still preferred over
  what's in the current `working/` figure notebooks.
- One exact byte-for-byte duplicate file (`ASPC1_SUIT2_final_corrected_downstream_reanalysis (1).ipynb`)
  was dropped entirely rather than kept as a second legacy copy.
- `Untitled.ipynb` (completely empty, 0 cells) was dropped.
- The original, unsorted files are untouched in `../Thesis_jupyter_notebooks/` and
  `../Thesis_HPC_scripts/` — nothing has been deleted. Once you're happy with this
  structure, those originals can be removed.

## Pushing to GitHub

This folder is not yet a git repository. Once you've reviewed the structure:

```bash
cd Thesis_Code_Repo
git init
git add .
git commit -m "Initial import of HPC scripts and analysis notebooks"
```

Then create an empty repo on GitHub (no README/license, to avoid conflicts) and:

```bash
git remote add origin <your-repo-url>
git branch -M main
git push -u origin main
```

Note: the `hpc_pipeline/` scripts contain your CRUK email and cluster scratch paths
(`/scratchc/fmlab/blake01/...`) but no credentials or data — fine for a public or private
repo, but worth a quick skim if this repo will be public.
